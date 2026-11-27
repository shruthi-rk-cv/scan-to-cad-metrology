#ifndef SCAN_TO_CAD_REGISTRATION_AUTO_REGISTRATION_HPP
#define SCAN_TO_CAD_REGISTRATION_AUTO_REGISTRATION_HPP

// Integrated automatic global-to-local registration (SPEC §8.1, §8.2, §8.5,
// §13, §14, §17). Orchestration only: every algorithm is an existing
// component (prepare_registration_cloud, run_ransac_global,
// run_icp_point_to_point, run_icp_open3d, estimate_cloud_normals,
// build_correspondences); none is reimplemented. Open3D is reached only
// through those components and their adapters (SPEC §3.2). No simulator
// header, simulation file or ground-truth transform is accepted (SPEC §10.4).
//
// Frames and direction (SPEC §2): the scan is the source, the CAD reference
// is the target, and the result is T_scan_to_cad_est with p_cad =
// T_scan_to_cad_est * p_scan. No scaling is estimated and no transform is
// repaired.
//
// Pipeline
// --------
//   1. Validate parameters (voxel sizes of preprocessing and global
//      registration must be exactly equal, because the global stage cannot
//      verify this itself; method selection; presence of the point-to-plane
//      settings iff that method is selected) and inputs (non-empty, every
//      coordinate finite; nothing is filtered or repaired).
//   2. Prepare the scan and the CAD cloud independently at the voxel size
//      (downsampling, normals, FPFH). These downsampled clouds are used ONLY
//      for global feature registration.
//   3. run_ransac_global. Only an accepted GlobalRegistrationResult
//      (GlobalRegistrationOutcome::Success) may initialise refinement; a
//      transformation rejected by the RANSAC quality gates exists only in
//      GlobalRegistrationDiagnostics and is never used. The gates are the
//      caller's configuration and are not modified or bypassed here.
//   4. Point-to-plane only: one unit normal per ORIGINAL CAD point
//      (estimate_cloud_normals; no downsampling, no FPFH), index-aligned with
//      the CAD cloud passed to refinement.
//   5. Local refinement with exactly the one explicitly selected method, on
//      the ORIGINAL full-resolution scan and CAD clouds, initialised
//      exclusively with the accepted coarse transformation. The ICP stopping
//      rule, cumulative bounds, divergence guard and quality gates are those
//      of the component and are unchanged.
//   6. Independent final assessment on the original input clouds: the
//      original scan transformed by the refined transformation is matched to
//      the original CAD cloud with build_correspondences and a KD-tree built
//      here. It reuses the ICP correspondence distance, minimum correspondence
//      count, fitness floor and maximum inlier RMSE (no separate thresholds)
//      and must agree with the local method's own final evaluation
//      (see "Agreement").
//   There is no retry, reseeding, automatic method selection, fallback chain
//   or multi-method execution.
//
// Agreement (step 6)
// ------------------
// For the full-resolution pair both evaluations apply the same transformation
// to the same points and use the same correspondence code, so they are
// expected to be identical. The counts must be exactly equal and the fitness
// and RMSE must agree to kAgreementRelativeTolerance (a numerical-domain
// rounding bound, 64 machine epsilons, relative; independent of every
// manufacturing tolerance, SPEC §12). Disagreement is a FinalAssessmentFailed
// result with outcome InconsistentWithLocal, never a success.
//
// Output contract
// ---------------
// `out` is modified only on AutoRegistrationOutcome::Success. `diagnostics`
// is fully reset at the start of every call and holds the component
// diagnostics themselves (not copies of their fields). The coarse
// transformation and the refined transformation are stored in the
// diagnostics with explicit availability flags; neither is the registration
// result unless the outcome is Success, and a failed refinement or final
// assessment never yields a result.
//
// Status mapping (SPEC §8.5): intentionally NOT provided. Component outcomes
// are preserved. Mappings are documented by the component headers; several
// are UNRESOLVED (preprocessing failures, RmseAboveBound, DegenerateGeometry,
// InvalidTransformation, InsufficientCorrespondences, and the final-assessment
// outcomes introduced here). No authoritative mapping is invented.
//
// Known limitations
// -----------------
//  * The conservative ICP divergence rule applies to point-to-plane (see
//    icp_open3d.hpp): a legitimate update that raises the geometric RMSE by
//    more than rmse_increase_tolerance_mm is reported as Diverged.
//  * The Open3D wrappers perform one backend update per call and rebuild the
//    target KD-tree each time (about twice the native per-iteration cost, see
//    icp_open3d.hpp).
//  * RANSAC repeatability is a same-build, single-thread observation
//    (adapters/global_registration.hpp); runs with several threads can differ.
//  * Non-finite scan or CAD coordinates are rejected; the point ledger
//    (SPEC §11) is not handled here.
//  * The pipeline asserts no accuracy, convergence or success-rate property
//    (SPEC §8.6, §16).

#include <cstddef>
#include <optional>
#include <string>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"
#include "registration/icp_open3d.hpp"
#include "registration/icp_trimmed.hpp"
#include "registration/preprocessing.hpp"
#include "registration/ransac_global.hpp"

namespace scan_to_cad::registration {

// Relative agreement bound between the final assessment and the local
// method's own evaluation: 64 double-precision machine epsilons.
inline constexpr double kAgreementRelativeTolerance =
    64.0 * 2.220446049250313e-16;

enum class LocalRefinementMethod {
    EigenPointToPoint,
    Open3dPointToPoint,
    Open3dPointToPlane,
    // Additive robust method (registration/icp_trimmed.hpp); requires
    // AutoRegistrationParameters::trimmed.
    EigenTrimmedPointToPoint
};

// Required iff method == Open3dPointToPlane; rejected for the other methods.
struct PointToPlaneSettings {
    NormalEstimationParameters target_normals;  // explicit; no defaults
    PointToPlaneObservability observability;
};

// Required iff method == EigenTrimmedPointToPoint; rejected otherwise. The
// divergence tolerance of that method is params.icp.rmse_increase_tolerance_mm.
struct TrimmedSettings {
    double retained_fraction;                  // rho in (0, 1]
    std::size_t min_retained_correspondences;  // >= 3
};

// Every field is required configuration; there are no defaults. The final
// assessment reuses icp.correspondence (distance, minimum count),
// icp.min_fitness and icp.max_inlier_rmse_mm.
struct AutoRegistrationParameters {
    PreprocessingParameters preprocessing;
    GlobalRegistrationParameters global;
    LocalRefinementMethod method;
    IcpParameters icp;
    std::optional<PointToPlaneSettings> point_to_plane;
    std::optional<TrimmedSettings> trimmed;
};

enum class AutoRegistrationOutcome {
    Success,
    InvalidParameters,
    InvalidInput,
    NonFiniteInput,
    ScanPreprocessingFailed,
    CadPreprocessingFailed,
    GlobalRegistrationFailed,
    TargetNormalsFailed,
    LocalRefinementFailed,
    FinalAssessmentFailed,
    InternalFailure
};

enum class FailedComponent {
    None,
    Parameters,
    Input,
    ScanPreprocessing,
    CadPreprocessing,
    GlobalRegistration,
    TargetNormals,
    LocalRefinement,
    FinalAssessment
};

enum class FinalAssessmentOutcome {
    NotRun,
    Success,
    // build_correspondences did not succeed; see correspondence_outcome.
    CorrespondenceFailed,
    FitnessBelowFloor,
    RmseAboveBound,
    // Counts differ, or fitness / RMSE differ by more than
    // kAgreementRelativeTolerance, from the local method's own evaluation.
    InconsistentWithLocal,
    InternalFailure
};

struct FinalAssessmentDiagnostics {
    FinalAssessmentOutcome outcome = FinalAssessmentOutcome::NotRun;
    CorrespondenceOutcome correspondence_outcome =
        CorrespondenceOutcome::InvalidInput;
    double max_distance_mm = 0.0;       // the ICP correspondence distance
    std::size_t scan_point_count = 0;   // original scan
    std::size_t cad_point_count = 0;    // original CAD cloud
    std::optional<IcpEvaluation> evaluation;  // when the search completed
    bool compared_with_local = false;   // agreement check performed
};

// Wall-clock seconds (std::chrono::steady_clock). A stage that did not run is
// 0. total_s covers the whole call.
struct AutoRegistrationTimes {
    double scan_preprocessing_s = 0.0;
    double cad_preprocessing_s = 0.0;
    double global_registration_s = 0.0;
    double target_normals_s = 0.0;
    double local_refinement_s = 0.0;
    double final_assessment_s = 0.0;
    double total_s = 0.0;
};

struct AutoRegistrationDiagnostics {
    AutoRegistrationOutcome outcome = AutoRegistrationOutcome::InvalidParameters;
    FailedComponent failed_component = FailedComponent::Parameters;
    std::string message;  // Status message of the failing stage; empty on Success

    LocalRefinementMethod method = LocalRefinementMethod::EigenPointToPoint;
    bool method_recorded = false;

    std::size_t scan_input_count = 0;  // original scan points
    std::size_t cad_input_count = 0;   // original CAD points

    // Global stage: downsampled counts are in the preprocessing diagnostics.
    bool scan_preprocessing_ran = false;
    PreprocessingDiagnostics scan_preprocessing;
    bool cad_preprocessing_ran = false;
    PreprocessingDiagnostics cad_preprocessing;
    bool global_ran = false;
    GlobalRegistrationDiagnostics global;
    // True only for an accepted GlobalRegistrationResult. This is the sole
    // initialiser of refinement; it is not a registration result.
    bool coarse_transform_valid = false;
    RigidTransform T_scan_to_cad_coarse;

    // Point-to-plane target normals (full-resolution CAD cloud).
    bool target_normals_ran = false;
    NormalEstimationDiagnostics target_normals;

    // Local refinement on the original clouds. Exactly one of icp_eigen /
    // icp_open3d is populated, according to `method`; icp() selects it.
    std::size_t local_source_count = 0;
    std::size_t local_target_count = 0;
    bool local_ran = false;
    IcpDiagnostics icp_eigen;
    Open3dIcpDiagnostics icp_open3d;
    TrimmedIcpDiagnostics icp_trimmed;  // populated for EigenTrimmedPointToPoint
    // True only when the local method returned IcpOutcome::Success. The
    // refined transformation is then a candidate; it is the registration
    // result only if outcome == Success (the final assessment may reject it).
    bool refined_transform_valid = false;
    RigidTransform T_scan_to_cad_refined;
    IcpEvaluation local_final_evaluation;  // meaningful iff refined_transform_valid

    FinalAssessmentDiagnostics final_assessment;
    AutoRegistrationTimes times;

    [[nodiscard]] const IcpDiagnostics& icp() const {
        if (method == LocalRefinementMethod::EigenPointToPoint) return icp_eigen;
        if (method == LocalRefinementMethod::EigenTrimmedPointToPoint) {
            return icp_trimmed.icp;
        }
        return icp_open3d.icp;
    }
};

struct AutoRegistrationResult {
    RigidTransform T_scan_to_cad_est;
    // Independent final assessment on the original clouds (inliers within
    // icp.correspondence.max_distance_mm).
    IcpEvaluation final_evaluation;
};

[[nodiscard]] Status run_auto_registration(
    const PointCloud& scan_mm, const PointCloud& cad_mm,
    const AutoRegistrationParameters& params, AutoRegistrationResult& out,
    AutoRegistrationDiagnostics& diagnostics);

// Agreement predicate of the final assessment (exposed for verification):
// source, accepted and rejected counts exactly equal; fitness and inlier
// RMSE equal within kAgreementRelativeTolerance (relative); presence of each
// optional value equal.
[[nodiscard]] bool evaluations_agree(const IcpEvaluation& a, const IcpEvaluation& b);

[[nodiscard]] const char* auto_registration_outcome_name(
    AutoRegistrationOutcome outcome);
[[nodiscard]] const char* failed_component_name(FailedComponent component);
[[nodiscard]] const char* local_refinement_method_name(
    LocalRefinementMethod method);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_AUTO_REGISTRATION_HPP
