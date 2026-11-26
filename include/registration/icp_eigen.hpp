#ifndef SCAN_TO_CAD_REGISTRATION_ICP_EIGEN_HPP
#define SCAN_TO_CAD_REGISTRATION_ICP_EIGEN_HPP

// Custom Eigen-based point-to-point ICP (SPEC §8.2, §8.3, §8.5, §13).
//
// The source is the prepared scan cloud and the target is the CAD reference
// cloud (SPEC §2). The result is T_scan_to_cad_est, which maps scan
// coordinates into CAD coordinates. The original source cloud is never
// modified. Nearest-neighbour search uses the adapter KD-tree (SPEC §24 D1),
// built once per call. Open3D's ICP is not used. Depends on core, the
// adapter header, kabsch.hpp and correspondences.hpp only (SPEC §3.2).
//
// Algorithm
// ---------
//   T_0 = initial transform.
//   Evaluation(T): transform the original source by T, build correspondences
//   (build_correspondences) and report count, fitness and inlier RMSE.
//   The initial evaluation is Evaluation(T_0). For update k = 1..max_iterations:
//     1. Delta_k = Kabsch(pairs of Evaluation(T_{k-1}))      [incremental]
//     2. T_k     = Delta_k . T_{k-1}   (RigidTransform::compose; column
//                  vectors; p_cad = Delta_k (T_{k-1} p_scan))
//     3. T_k is checked for finiteness, then validated at
//        kabsch.rotation_tolerance (no repair, no re-orthonormalisation).
//     4. Increments of Delta_k and cumulative bounds of T_k are computed.
//     5. Evaluation(T_k) is built. It is the post-update evaluation of
//        update k and is reused as the pre-update evaluation of update k+1,
//        so a run with n completed updates performs n + 1 searches.
//     6. Divergence and stopping rule are evaluated (order below).
//
// Metrics and timing
// ------------------
//   rotation_increment_rad   geodesic angle of Delta_k.R, in [0, pi]:
//                            atan2(|vee(R - R^T)| / 2, (tr R - 1) / 2).
//                            Absolute error is of order machine epsilon at
//                            every angle (acos((tr-1)/2) is not used).
//   translation_increment_mm |Delta_k.t| (stable norm). When Delta_k.R is not
//                            the identity, Delta_k.t depends on the
//                            coordinate origin; it is the translation block
//                            of the incremental transform, not an
//                            origin-independent displacement.
//   fitness / inlier RMSE    registration fitness accepted/source_count and
//                            sqrt(sum d^2 / accepted) in mm, from
//                            build_correspondences. "pre_update" metrics are
//                            evaluated at T_{k-1} (the pairs Kabsch used);
//                            "post_update" metrics at T_k. Final reported
//                            metrics are the post-update evaluation of the
//                            returned transform.
//   cumulative bounds        T_relative = T_k . inverse(T_initial). Its
//                            rotation angle (rad, same formula) and
//                            translation norm (mm) are compared inclusively
//                            with the configured limits. The relative
//                            translation depends on the coordinate origin
//                            when the relative rotation is non-zero; it is
//                            not an origin-independent physical bound.
//
// Termination order within update k (first matching rule applies)
// ---------------------------------------------------------------
//   Kabsch / transform failure  -> NonFinite, EstimatorDegenerate or
//                                  InternalFailure (see IcpOutcome)
//   relative-transform failure  -> NonFinite or InternalFailure
//   bound exceeded              -> Diverged (post-update evaluation not built)
//   post-update evaluation fails-> NonFinite, InsufficientCorrespondences or
//                                  InternalFailure
//   RMSE_post - RMSE_pre > rmse_increase_tolerance_mm
//                               -> Diverged (non-finite arithmetic: NonFinite)
//   rotation_increment_rad < rotation_threshold_rad AND
//   translation_increment_mm < translation_threshold_mm
//                               -> converged: quality checks, then Success or
//                                  QualityFailed
//   update k == max_iterations  -> NotConverged (always a failure)
// Zero thresholds are permitted; with strict "<" they can never be met.
// Quality checks (post-update evaluation of the final transform) are
// fitness >= min_fitness and inlier_rmse_mm <= max_inlier_rmse_mm; they run
// only after the stopping rule is met (SPEC §8.2). The RMSE guard compares
// consecutive completed evaluations; it is a configurable divergence guard
// and not a monotonicity guarantee when the accepted set changes.
//
// Output contract
// ---------------
// `out` is modified only on IcpOutcome::Success. `diagnostics` is fully reset
// at the start of every call and is populated on every outcome. No best
// intermediate transform is ever returned as a result.
//
// SPEC §8.5 mapping (documented; no pipeline RegistrationStatus exists yet)
//   Success                      SUCCESS
//   NonFinite                    NON_FINITE
//   EstimatorDegenerate          ESTIMATOR_DEGENERATE
//   NotConverged                 ICP_NOT_CONVERGED
//   QualityFailed                ICP_QUALITY_FAILED
//   Diverged                     ICP_DIVERGED
//   InsufficientCorrespondences  UNRESOLVED: SPEC §8.5 defines no
//                                corresponding status. It is not geometric
//                                degeneracy and is not mapped to
//                                ESTIMATOR_DEGENERATE.
//   InvalidInput, InternalFailure  input/configuration or internal error
//                                  (SPEC §17), not a §8.5 status

#include <cstddef>
#include <optional>
#include <vector>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/kabsch.hpp"

namespace scan_to_cad::registration {

// Every field is supplied by the caller; there are no defaults (SPEC §8.5).
// Nested Kabsch and correspondence parameters are validated before any work
// begins, with the same rules as their own contracts.
struct IcpParameters {
    CorrespondenceParameters correspondence;
    // kabsch.rotation_tolerance is also used to validate every cumulative and
    // relative transform produced by composition.
    KabschParameters kabsch;
    std::size_t max_iterations;           // >= 1; maximum completed updates
    double rotation_threshold_rad;        // tau_rot, finite, >= 0
    double translation_threshold_mm;      // tau_trans, finite, >= 0
    double min_fitness;                   // finite, in [0, 1]; inclusive floor
    double max_inlier_rmse_mm;            // finite, >= 0; inclusive bound
    double rmse_increase_tolerance_mm;    // finite, >= 0
    double max_translation_from_initial_mm;  // finite, >= 0; inclusive
    double max_rotation_from_initial_rad;    // finite, >= 0; inclusive
};

enum class IcpOutcome {
    // Stopping rule met, quality checks passed, all values finite.
    Success,
    // Invalid parameters, empty or default source/target cloud, or an initial
    // transform that fails validation at kabsch.rotation_tolerance.
    InvalidInput,
    // Non-finite source/target coordinate, transformed coordinate, transform,
    // metric or divergence arithmetic; also Kabsch/correspondence NonFinite.
    NonFinite,
    // The completed search accepted no correspondence or fewer than
    // correspondence.min_correspondences. Distinct from EstimatorDegenerate.
    InsufficientCorrespondences,
    // Kabsch reported a geometric degeneracy (SPEC §8.3).
    EstimatorDegenerate,
    // max_iterations updates completed without meeting the stopping rule.
    NotConverged,
    // Stopping rule met; final fitness or inlier RMSE fails its check.
    QualityFailed,
    // RMSE increase beyond tolerance, or a cumulative bound exceeded.
    Diverged,
    // Kabsch numerical/invalid-input failure, nearest-neighbour backend or
    // query failure, or a finite transform failing orthonormality/determinant
    // validation.
    InternalFailure
};

// Metrics of one completed correspondence search at one transform. An
// IcpEvaluation exists only when the search completed (every source point
// queried); an aborted search is represented by an empty optional and by
// IcpDiagnostics::last_correspondence (partial counts).
struct IcpEvaluation {
    std::size_t source_count = 0;
    std::size_t accepted_count = 0;
    std::size_t rejected_by_distance_count = 0;
    // accepted/source_count; available for every completed search.
    std::optional<double> fitness;
    // mm; unavailable when no correspondence was accepted.
    std::optional<double> inlier_rmse_mm;
};

// One COMPLETED TRANSFORMATION UPDATE: Delta_k was estimated and T_k = Delta_k
// . T_{k-1} was finite and valid. It is created before the cumulative bounds
// are checked, so a record can exist for an update that then terminates as
// Diverged; in that case post_update is empty because no evaluation was built.
// An update attempt that failed before T_k was established (Kabsch failure,
// non-finite or invalid composition) produces no record; see
// IcpDiagnostics::failure_iteration.
struct IcpIterationRecord {
    std::size_t iteration = 0;  // 1-based update index
    // Evaluation at T_{k-1}: the correspondences Kabsch used. Equals the
    // initial evaluation for k = 1 and post_update of record k-1 otherwise.
    IcpEvaluation pre_update;
    double rotation_increment_rad = 0.0;    // of Delta_k, finite, in [0, pi]
    double translation_increment_mm = 0.0;  // |Delta_k.t|, finite, >= 0
    // Evaluation at T_k. Empty when the post-update search did not complete
    // or was not attempted (bound violation).
    std::optional<IcpEvaluation> post_update;
};

struct IcpResult {
    // T_scan_to_cad_est.
    RigidTransform T_scan_to_cad_est;
    std::size_t iteration_count = 0;  // completed updates
    // Post-update evaluation of T_scan_to_cad_est.
    IcpEvaluation final_evaluation;
};

struct IcpDiagnostics {
    // Reset on every call. Initial outcome is InvalidInput.
    IcpOutcome outcome = IcpOutcome::InvalidInput;
    // Evaluation at the initial transform; empty if that search did not
    // complete or was never run.
    std::optional<IcpEvaluation> initial_evaluation;
    // One record per completed transformation update, in order.
    std::vector<IcpIterationRecord> iterations;
    // 1-based index of the update attempt during which a failure occurred.
    // Empty for failures before the first attempt (invalid input, failure of
    // the initial evaluation) and for Success. Set also when the failing
    // attempt has an iteration record (e.g. Diverged).
    std::optional<std::size_t> failure_iteration;
    // Transform at which the most recent correspondence search COMPLETED
    // (initial or post-update). Updated only when a search completed, even
    // if that search then failed the minimum-correspondence requirement.
    // NOT a registration result: it is never validated against quality,
    // convergence or divergence rules and must not be used as an estimate.
    bool has_last_evaluated_transform = false;
    RigidTransform last_evaluated_transform;
    // True when the evaluation at last_evaluated_transform satisfied
    // correspondence.min_correspondences (outcome Success of the search).
    bool last_evaluated_met_min_correspondences = false;
    // Most recent Kabsch call and most recent correspondence search,
    // including partial counts for an aborted search.
    KabschDiagnostics last_kabsch;
    CorrespondenceDiagnostics last_correspondence;
};

// Runs ICP. Returns an error Status for every outcome other than Success;
// diagnostics.outcome gives the typed classification and callers must not
// parse messages. `out` is modified only on Success.
[[nodiscard]] Status run_icp_point_to_point(
    const PointCloud& source_scan_mm, const PointCloud& target_cad_mm,
    const RigidTransform& initial_T_scan_to_cad, const IcpParameters& params,
    IcpResult& out, IcpDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_ICP_EIGEN_HPP
