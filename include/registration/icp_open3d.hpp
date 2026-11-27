#ifndef SCAN_TO_CAD_REGISTRATION_ICP_OPEN3D_HPP
#define SCAN_TO_CAD_REGISTRATION_ICP_OPEN3D_HPP

// Open3D-backed local ICP: point-to-point (no scaling) and point-to-plane with
// validated target normals (SPEC §8.1 step 5, §8.2, §8.4, §8.5, §13).
//
// The source is the prepared scan cloud and the target is the CAD reference
// cloud (SPEC §2). The result is T_scan_to_cad_est, p_cad = T_scan_to_cad_est
// p_scan. The original source cloud is never modified. No ground truth, `sim`
// header or simulation file is accepted (SPEC §10.4). Open3D is reached only
// through adapters/local_registration.hpp (SPEC §3.2). RANSAC and its quality
// gates are not involved. Robust kernels, trimming and global-to-local
// orchestration are outside this module.
//
// Algorithm (the loop, termination order, divergence guard, cumulative bounds
// and quality checks follow registration/icp_eigen.hpp exactly)
// ---------------------------------------------------------------------------
//   T_0 = initial transform. Evaluation(T) is the project's independent
//   geometric evaluation (build_correspondences with the adapter KD-tree): the
//   original source is transformed by T and every point matched to its nearest
//   target point; fitness = accepted / source count, inlier RMSE =
//   sqrt(sum d^2 / accepted) (mm). For update k = 1..max_iterations:
//     1. Precheck on the project-side pairs of Evaluation(T_{k-1}):
//          point-to-point: the Kabsch degeneracy criteria (SPEC §8.3);
//          point-to-plane: the local observability criteria below.
//        A failing precheck stops the run before the backend is called.
//     2. One backend update (adapters/local_registration.hpp): the source
//        transformed by T_{k-1} is passed with an identity initial
//        transformation, so the returned matrix is the increment Delta_k.
//     3. Delta_k is validated as a rigid transform at kabsch.rotation_tolerance
//        (finiteness, exact bottom row, orthonormality, det = +1); nothing is
//        repaired or re-orthonormalised.
//     4. T_k = Delta_k . T_{k-1} (RigidTransform::compose), then finiteness
//        and validation as for the Eigen ICP.
//     5. Increments of Delta_k, cumulative bounds, post-update Evaluation(T_k),
//        divergence guard and stopping rule exactly as in icp_eigen.hpp:
//          rotation_increment_rad < rotation_threshold_rad AND
//          translation_increment_mm < translation_threshold_mm
//        (strict, logical AND, SPEC §8.2), then the independent quality checks
//        (fitness >= min_fitness, inlier RMSE <= max_inlier_rmse_mm), then
//        Success or QualityFailed; update max_iterations without convergence is
//        NotConverged.
//   Open3D's own relative-fitness / relative-RMSE criteria are never used to
//   stop: they measure the change of fitness and RMSE, not the size of the
//   transformation update, and are not equivalent to the SPEC §8.2 rule. The
//   backend performs exactly one update per call.
//
// Cost of the single-update wrapper (measured, Open3D 0.19.0, one thread,
// point-to-plane, box-like clouds; wall time per iteration of the backend call
// alone, 5 single-update calls versus one 5-iteration call):
//     5 000 source / 20 000 target     13.7 ms  vs  5.5 ms
//    20 000 source / 80 000 target     71.6 ms  vs  32.4 ms
//   100 000 source / 200 000 target   397.7 ms  vs 194.9 ms
// i.e. about twice the native per-iteration cost, because each call rebuilds
// the target KD-tree and performs two internal search passes. The project's
// independent evaluation adds one further pass per iteration. No caching or
// other optimisation is introduced.
//
// Correspondences: project-side and backend-side
// ----------------------------------------------
// The backend builds its own correspondences. They are not claimed identical to
// the project's: equidistant target points are resolved arbitrarily by either
// search, and the boundary convention for a distance exactly equal to the
// maximum may differ (the project accepts distance <= maximum). The project's
// prechecks and diagnostics are computed on the PROJECT-side pairs; they are
// prechecks, not proof of the backend's internal system rank. The final
// quality gates always use the project's independent evaluation, never the
// backend's fitness or RMSE (which are recorded for comparison only).
//
// Point-to-plane: target normals
// ------------------------------
// target_normals must hold one normal per target point (index i belongs to
// target point i), every component finite and | ||n|| - 1 | <= kUnitNormTolerance
// (registration/preprocessing.hpp). Normals are never normalised or repaired.
// The sign of a normal does not affect the point-to-plane objective, so the
// orientation heuristic of preprocessing is irrelevant here. For
// point-to-point, NON-EMPTY target normals are rejected (InvalidInput).
//
// Point-to-plane: residual versus geometric RMSE
// ----------------------------------------------
// The point-to-plane objective is sum r_i^2 with r_i = (T p_i - q_i) . n_i, the
// distance of a transformed source point to the plane of its matched target
// point. The geometric nearest-neighbour RMSE (the quantity used for the
// quality gates and for the divergence guard) is sqrt(mean |T p_i - q_i|^2).
// For unit normals and the SAME correspondence set, |r_i| <= |T p_i - q_i| for
// every pair, so plane RMS <= geometric RMSE. The inequality does not compare
// quantities over different correspondence sets (the set can change from one
// iteration to the next). Point-to-plane ICP does NOT minimise the geometric
// RMSE: tangential residual is invisible to it.
//
// DIVERGENCE RULE (provisional, SPEC §8.5 ICP_DIVERGED). The rule of the Eigen
// ICP is retained unchanged for both methods: RMSE_post - RMSE_pre >
// rmse_increase_tolerance_mm (geometric inlier RMSE between consecutive
// completed evaluations) is Diverged. For point-to-plane this guard is
// CONSERVATIVE: because the geometric RMSE is not the minimised quantity, an
// otherwise legitimate update can increase it, and such an update is rejected
// as Diverged. SPEC §8.5 does not state which RMSE the rule refers to. The
// rule is neither relaxed nor reinterpreted here; SPEC.md is not modified.
//
// Point-to-plane: local observability precheck
// --------------------------------------------
// Pairs k = 1..N (project side) with moved source points p_k (in the target
// frame), target points q_k and unit target normals n_k. With c the centroid of
// the p_k, s = kabsch.coordinate_scale_mm (mm), the dimensionless row
//     a_k = [ ((p_k - c) x n_k) / s ;  n_k ]
// and A = (1/N) sum a_k a_k^T (6 x 6, symmetric positive semi-definite). The
// first three components are the rotation about c measured as a displacement
// in units of s, the last three are the translation; the linearised objective
// is (1/N) sum (r_k + a_k . x)^2 with x = [s * theta ; t] in mm. A is
// dimensionless, so its eigenvalues are comparable across scales. Eigenvalues
// are sorted ascending, lambda_0 <= ... <= lambda_5 (SelfAdjointEigenSolver).
// The system is rejected as not locally observable when
//     lambda_0 <= observability.tau_abs                  (absolute, dimensionless)
//     lambda_0 <= observability.tau_rel * lambda_5       (relative)
// lambda_5 >= 1/6 always (trace A >= 1 for unit normals), so an absolute bound
// on lambda_5 would be vacuous; the absolute criterion applies to lambda_0.
// The result is EstimatorDegenerate and the weakest direction (unit
// eigenvector of lambda_0, components in mm) is reported.
// LIMITATION: this is a LOCAL, first-order statement about the linearised
// system at the current pose on the project-side pairs. It does not prove that
// the global pose is unique (a surface may match itself at several poses), nor
// that the backend solved an equally conditioned system. tau_rel and tau_abs are
// required configuration values with no defaults.
//
// Silent identity update (backend limitation)
// -------------------------------------------
// Open3D's point-to-plane solver returns an identity update when its linear
// solve fails, without reporting it; a legitimately stationary solution
// returns the same matrix. The two can be discriminated only by comparing with
// the project's own prediction. The project forms its own Gauss-Newton step
// x = -A^{-1} g, g = (1/N) sum a_k r_k, from its pairs, and bounds the
// rounding uncertainty of that step with a first-order model:
//     gamma    = (N + 16) * eps                       (eps = DBL_EPSILON)
//     eps_g    = gamma * (1/N) sum |a_k| (|p_k| + |q_k|)      [mm]
//     eps_A    = gamma * (1/N) sum |a_k|^2                    [dimensionless]
//     floor    = eps_g / (lambda_0 - eps_A)                   [mm]
// (|r_k| <= |p_k| + |q_k| bounds the residual terms; the factor 16 covers the
// fixed number of operations per term, as in kUnitNormTolerance). The
// step is "established non-zero" when lambda_0 > eps_A and |x| > floor. The
// inconsistency is raised (InternalFailure) only when the backend returned a
// bit-exact identity Delta, an established non-zero step exists, and the
// backend's correspondence count equals the project's accepted count. A nearly
// stationary solution has |g| at rounding level, hence |x| below the floor, and
// is never flagged; exactly zero residuals (g == 0) are never flagged.
// LIMITATIONS: it is one-sided (it can detect a silent identity update only; it
// cannot detect other wrong updates); it relies on equal pair COUNTS, which does
// not prove equal pair sets, and it is skipped (and recorded) when the counts
// differ; its model bounds the project's arithmetic, not the backend's. It is
// not a guarantee of failure detection. The point-to-point estimator has no
// comparable silent path: the backend update is a closed-form SVD, and an empty
// pair set is excluded by the project's minimum-correspondence check.
//
// Backend parameterisation: the backend solves J^T J x_b = -J^T r with
// rows [p x n ; n] (rotation about the ORIGIN, radians) and applies
// Rz(x_b2) Ry(x_b1) Rx(x_b0) with translation x_b[3..5] (finite rotation).
// The project's first-order step is related by theta = x[0..2]/s and
// t_b = t - theta x c; the finite rotation differs at second order in theta.
//
// Output contract
// ---------------
// `out` is modified only on IcpOutcome::Success. `diagnostics` is fully reset at
// the start of every call and populated on every outcome. No intermediate
// transform is ever returned as a result.
//
// SPEC §8.5 mapping (documented, not asserted as authoritative)
//   as icp_eigen.hpp for Success, NonFinite, NotConverged, QualityFailed,
//   Diverged. UNRESOLVED:
//   * IcpOutcome::EstimatorDegenerate for a failed point-to-plane observability
//     precheck: it is rank deficiency of a different estimator; SPEC §8.3
//     defines the criteria for the Kabsch estimator only.
//   * IcpOutcome::InvalidInput for invalid target normals: an input error
//     (SPEC §17); §8.5 has no status for it.
//   * IcpOutcome::InternalFailure for a backend inconsistency or an invalid
//     backend update: not a §8.5 status.
//   * InsufficientCorrespondences: unresolved, as in icp_eigen.hpp.

#include <cstddef>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"

namespace scan_to_cad::registration {

enum class IcpEstimationMethod { PointToPoint, PointToPlane };

// Required local-observability thresholds (point-to-plane only; ignored and not
// validated for point-to-point). No defaults. Both dimensionless (see header).
struct PointToPlaneObservability {
    double tau_rel;  // finite, in [0, 1)
    double tau_abs;  // finite, >= 0
};

struct Open3dIcpParameters {
    // All fields as for the Eigen ICP; kabsch.coordinate_scale_mm is also the
    // scale s of the point-to-plane system.
    IcpParameters icp;
    IcpEstimationMethod method;
    PointToPlaneObservability observability;
};

// Linearised point-to-plane system of one correspondence set (see header).
struct PointToPlaneSystem {
    std::size_t pair_count = 0;
    double coordinate_scale_mm = 0.0;
    Eigen::Vector3d centroid_mm = Eigen::Vector3d::Zero();
    // Ascending eigenvalues of A (dimensionless).
    Eigen::Matrix<double, 6, 1> eigenvalues_ascending =
        Eigen::Matrix<double, 6, 1>::Zero();
    // Unit eigenvector of eigenvalues_ascending[0]; [s*theta (mm); t (mm)].
    Eigen::Matrix<double, 6, 1> weakest_direction =
        Eigen::Matrix<double, 6, 1>::Zero();
    // Plane RMS and geometric RMS over THESE pairs (mm); plane <= geometric.
    double plane_rms_mm = 0.0;
    double geometric_rms_mm = 0.0;
    // g and the Gauss-Newton step x = -A^{-1} g, both [rotation(mm); trans(mm)].
    Eigen::Matrix<double, 6, 1> gradient_mm = Eigen::Matrix<double, 6, 1>::Zero();
    Eigen::Matrix<double, 6, 1> predicted_step_mm =
        Eigen::Matrix<double, 6, 1>::Zero();
    // Rounding-uncertainty floor of the predicted step (mm); +infinity when
    // lambda_0 <= eps_A (the step cannot be established).
    double step_noise_floor_mm = 0.0;
    // |predicted step| > floor.
    bool step_established_nonzero = false;
};

// Builds the system from accepted correspondences (pairs.source_mm are the
// source points already in the target frame; pairs.pairs[k].target_index
// selects the normal). Errors: empty set, normals shorter than a referenced
// index, non-finite values, scale not finite and > 0, eigen-solver failure.
// `out` is modified only on success. Does not decide observability.
[[nodiscard]] Status analyze_point_to_plane_system(
    const CorrespondenceSet& pairs,
    const std::vector<Eigen::Vector3d>& target_normals,
    double coordinate_scale_mm, PointToPlaneSystem& out);

// True when `delta` is a bit-exact identity AND the system establishes a
// non-zero Gauss-Newton step (see "Silent identity update").
[[nodiscard]] bool backend_identity_contradicts_system(
    const PointToPlaneSystem& system, const Eigen::Matrix4d& delta);

// Per-iteration extras beyond IcpIterationRecord.
struct Open3dIterationDetail {
    std::size_t iteration = 0;  // 1-based; present even without a record
    // Point-to-plane system of the pre-update pairs (project side).
    std::optional<PointToPlaneSystem> system;
    bool backend_ran = false;
    // Backend metrics AFTER the update (diagnostic only; not the project's
    // evaluation).
    std::size_t backend_correspondence_count = 0;
    double backend_fitness = 0.0;
    double backend_inlier_rmse_mm = 0.0;
    // Backend post-update count equals the project's PRE-update accepted count.
    // Meaningful for the stationarity check only (identity update).
    bool pair_count_matches = false;
    bool stationarity_check_applied = false;
    // Diagnostic only (does not influence the run): the validated backend
    // update Delta_k (4x4, mm) and the number of identity changes of the
    // project-side accepted pairs relative to the previous update's pre-update
    // pairs (symmetric difference of (source_index, target_index); empty for
    // the first update).
    bool delta_recorded = false;
    Eigen::Matrix4d backend_delta = Eigen::Matrix4d::Identity();
    std::optional<std::size_t> pair_identity_changes;
};

struct Open3dIcpDiagnostics {
    // Eigen-ICP diagnostics type reused: outcome, evaluations, per-update
    // records, failure_iteration, last evaluated transform, last Kabsch and
    // correspondence diagnostics. Reset on every call.
    IcpDiagnostics icp;
    std::vector<Open3dIterationDetail> details;
    // First target normal that failed validation (InvalidInput).
    std::optional<std::size_t> invalid_normal_index;
    // Point-to-plane system of the final pair set (set when convergence was
    // reached; plane RMS versus the final geometric RMSE).
    std::optional<PointToPlaneSystem> final_system;
};

// Runs the local ICP. Returns an error Status for every outcome other than
// Success; diagnostics.icp.outcome gives the typed classification and callers
// must not parse messages. `out` is modified only on Success.
[[nodiscard]] Status run_icp_open3d(
    const PointCloud& source_scan_mm, const PointCloud& target_cad_mm,
    const std::vector<Eigen::Vector3d>& target_normals,
    const RigidTransform& initial_T_scan_to_cad,
    const Open3dIcpParameters& params, IcpResult& out,
    Open3dIcpDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_ICP_OPEN3D_HPP
