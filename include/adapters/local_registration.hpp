#ifndef SCAN_TO_CAD_ADAPTERS_LOCAL_REGISTRATION_HPP
#define SCAN_TO_CAD_ADAPTERS_LOCAL_REGISTRATION_HPP

// Open3D-backed single ICP update (SPEC §6.10, §8.1 step 5, §8.4). This header
// exposes no Open3D types; only the implementation file includes Open3D
// headers (SPEC §3.2). Eigen types, std::vector and plain scalars cross the
// boundary.
//
// Contract
// --------
// run_icp_single_step performs exactly ONE backend ICP update. The caller
// supplies the source already expressed in the target (CAD) frame, so the
// backend is invoked with an identity initial transformation and the matrix it
// returns is the incremental transform Delta (source-in-target-frame ->
// target), not a cumulative pose. The caller owns the loop, the composition
// T_k = Delta_k . T_{k-1}, the transformation-increment stopping rule and every
// quality decision.
//
//   RegistrationICP(source, target, max_correspondence_distance, Identity,
//                   estimation, ICPConvergenceCriteria(0.0, 0.0, 1))
//
//   * PointToPoint: TransformationEstimationPointToPoint(with_scaling=false);
//     scaling is never estimated.
//   * PointToPlane: TransformationEstimationPointToPlane with its default L2
//     loss (no robust kernel, no trimming).
//   * The relative-fitness / relative-RMSE criteria are NOT used for stopping.
//     They are set to zero and max_iteration to one only so that the backend
//     performs a single update per call (verified with Open3D 0.19.0: ten
//     single-update calls agreed with one ten-iteration call to about 1e-14).
//     Open3D's criteria concern the change of fitness and RMSE, not the size of
//     the transformation update, and are not equivalent to SPEC §8.2.
//
// Correspondences inside the backend
// ----------------------------------
// The backend builds its own nearest-neighbour correspondences (hybrid search,
// one neighbour, within the maximum distance). They are NOT guaranteed to be
// identical to the correspondences built by the project (registration/
// correspondences.hpp): equidistant targets are resolved by the backend
// arbitrarily, and the boundary convention at a distance exactly equal to the
// maximum may differ. backend_correspondence_count lets a caller detect a
// difference in the SIZE of the pair set; equal sizes do not prove equal sets.
//
// Validation (before any Open3D call; nothing is repaired)
// --------------------------------------------------------
//   * source and target non-empty, at most INT_MAX points, every coordinate
//     finite;
//   * max_correspondence_distance_mm finite, > 0, with a finite, > 0 square
//     (Open3D throws for <= 0 and accepts NaN silently);
//   * point-to-plane: target_normals.size() == target_mm.size() and every
//     component finite (unit length is the caller's responsibility; Open3D
//     neither checks nor normalises, and returns a silent identity update for
//     all-zero normals and a non-finite transform for NaN normals);
//   * point-to-point: target_normals must be empty.
// The backend returned matrix must be finite; its rotation is NOT validated
// here (the registration module validates it without repair). Backend
// exceptions are caught and reported as BackendFailure.
//
// Output contract: `report` is fully reset on every call; `delta_out` is
// assigned only on Success. On every outcome other than Success the report is
// diagnostic only and no update is available.

#include <cstddef>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

enum class LocalEstimationKind { PointToPoint, PointToPlane };

enum class LocalBackendOutcome {
    Success,
    // Invalid scalar argument, empty or oversized input, wrong normal count,
    // normals supplied for point-to-point, or missing normals for
    // point-to-plane.
    InvalidInput,
    // A non-finite coordinate or normal, or a non-finite backend result.
    NonFinite,
    // The backend threw or returned an inconsistent result.
    BackendFailure
};

struct LocalStepReport {
    // Reset on every call.
    bool backend_ran = false;
    // Number of correspondences the backend used in its final evaluation, and
    // its fitness (inliers / source count) and inlier RMSE (Euclidean
    // nearest-neighbour distance, mm) AFTER the update. Diagnostic only; they
    // are not the project's geometric evaluation.
    std::size_t backend_correspondence_count = 0;
    double backend_fitness = 0.0;
    double backend_inlier_rmse_mm = 0.0;
    // utility::EstimateMaxThreads() at call time: a configured upper limit,
    // not a measurement of the threads that executed work.
    int configured_max_threads = 0;
};

// The backend's configured upper limit on worker threads
// (utility::EstimateMaxThreads(), which follows OMP_NUM_THREADS). It is a
// configured limit, not a measurement of the threads that executed work.
[[nodiscard]] int configured_backend_max_threads();

// Performs one backend update. `delta_out` is the 4x4 incremental transform
// (mm), assigned only on Success.
[[nodiscard]] Status run_icp_single_step(
    const std::vector<Eigen::Vector3d>& source_in_target_frame_mm,
    const std::vector<Eigen::Vector3d>& target_mm,
    const std::vector<Eigen::Vector3d>& target_normals,
    LocalEstimationKind kind, double max_correspondence_distance_mm,
    Eigen::Matrix4d& delta_out, LocalStepReport& report,
    LocalBackendOutcome& outcome);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_LOCAL_REGISTRATION_HPP
