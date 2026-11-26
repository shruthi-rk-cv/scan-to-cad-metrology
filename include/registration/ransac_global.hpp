#ifndef SCAN_TO_CAD_REGISTRATION_RANSAC_GLOBAL_HPP
#define SCAN_TO_CAD_REGISTRATION_RANSAC_GLOBAL_HPP

// FPFH-based RANSAC global (coarse) registration (SPEC §8.1 step 4, §8.5,
// §13, §14). The source is the prepared scan cloud and the target is the
// prepared CAD cloud; the result is the coarse T_scan_to_cad, p_cad =
// T_scan_to_cad p_scan (SPEC §2). The inputs are the existing preprocessing
// outputs (RegistrationCloud: downsampled points and 33-dimensional FPFH
// descriptors, column i belonging to point i); nothing is recomputed, and
// neither the original scan nor the original CAD cloud is passed or modified.
// No simulator header, simulation file or ground-truth transform is
// accepted (SPEC §10.4). Open3D is reached only through the adapter header
// (SPEC §3.2). Open3D ICP is not used and no ICP refinement happens here.
//
// Algorithm
// ---------
//   1. Validate parameters; resolve the two distances (below).
//   2. Validate the clouds: non-empty; points.size() == fpfh.cols(); every
//      point finite; every descriptor finite, >= 0, no all-zero column. No
//      point or descriptor is removed or repaired (first offender reported).
//   3. Explicit mutual nearest-neighbour feature matching (adapter). The
//      one-way and mutual counts are reported separately. The backend's
//      silent fall-back to one-way matching is never used: if the mutual
//      count is below min_mutual_correspondences, the call fails.
//   4. Geometry check on the matched subsets (below).
//   5. RANSAC (adapter) over the mutual correspondences.
//   6. Validate the backend transformation with RigidTransform::
//      from_homogeneous at kabsch.rotation_tolerance (finiteness, exact
//      bottom row [0 0 0 1], orthonormality, det = +1). No repair, no
//      re-orthonormalisation.
//   7. Independent geometric evaluation (below), then the quality checks.
//
// Distances (mm) and the voxel size
// ---------------------------------
//   ransac_distance_mm     = override_mm if set, else factor * voxel_size_mm.
//                            Used for the RANSAC distance checker and the
//                            backend consensus test.
//   evaluation_distance_mm = override_mm if set, else factor * voxel_size_mm.
//                            Used only for the independent geometric
//                            evaluation (step 7) and its quality checks.
// The two distances are independent. Each factor is validated even when an
// override is set. Each resolved distance must be finite, > 0 and have a
// finite, > 0 square. voxel_size_mm is supplied by the caller. RegistrationCloud
// carries no voxel metadata, so this module CANNOT verify that
// voxel_size_mm equals the voxel size used by preprocessing; keeping them
// consistent is the caller's responsibility and no such verification is
// claimed.
//
// Geometry check on the matched subsets (step 4)
// ----------------------------------------------
// For the set of distinct source points and the set of distinct target
// points taking part in the mutual correspondences, with N points p_i,
// centroid c and scatter matrix S = (1/N) sum (p_i - c)(p_i - c)^T (mm^2),
// eigenvalues l1 >= l2 >= l3 >= 0 (negatives from rounding clamped to 0),
// the same convention as the Kabsch estimator (SPEC §8.3, kabsch.hpp) is
// applied to each subset:
//     coincident : l1 <= tau_abs * s^2
//     collinear  : l2 <= tau_rel * l1
// with tau_rel, tau_abs and s = coordinate_scale_mm from `kabsch`. A subset
// failing either test (or having fewer than 3 distinct points) yields
// DegenerateGeometry. l3 is never used: planar subsets have rank 2 and are
// accepted. LIMITATION: this is a global rank check on the whole matched
// subset. It does not guarantee that every randomly sampled RANSAC subset
// (sample_size correspondences) is non-degenerate; degenerate samples are
// left to the backend's checkers and to the independent evaluation. Observed
// with Open3D 0.19.0: on data with no rigid solution (target = 2 x source)
// the backend still returned a small "consensus" with a pure-translation
// transformation, consistent with samples that draw the same correspondence
// more than once (zero-length edges pass the edge-length checker). A
// backend consensus therefore never establishes a registration by itself;
// the independent geometric evaluation and its quality bounds decide.
//
// Metrics: backend versus independent evaluation
// ----------------------------------------------
//   backend_*   : returned by Open3D at ransac_distance_mm (diagnostic only).
//   geometric_* : computed here, independently of the backend, with
//     build_correspondences and the adapter KD-tree: the downsampled scan is
//     transformed by the validated coarse transformation and every point is
//     matched to its nearest point in the downsampled CAD cloud;
//     a match is accepted when its distance is <= evaluation_distance_mm.
//       geometric fitness = accepted / downsampled scan point count
//       geometric RMSE    = sqrt(sum d^2 / accepted)  [mm]
//   Neither is a count of feature correspondences: feature (mutual) counts
//   say how many descriptors matched, not how well the clouds overlap.
//
// Quality checks and coarse success
// ---------------------------------
// Coarse success requires, in order: a valid backend consensus; a valid rigid
// transformation; a completed evaluation with at least
// min_geometric_correspondences (>= 3) and at least one accepted
// correspondence (a zero-inlier result is never accepted, even with
// min_fitness == 0); finite metrics; geometric fitness >= min_fitness;
// geometric RMSE <= max_inlier_rmse_mm. These bounds are configuration; no
// numerical acceptance threshold is hard-coded here. Coarse success is NOT
// the SPEC §8.5 status SUCCESS, which additionally requires ICP refinement.
//
// Reproducibility
// ---------------
// `seed` is passed to Open3D's global generator (adapter header). A fixed
// seed fixes the configuration; it does not guarantee deterministic
// execution. Same-build, single-thread repeated runs were observed to be
// bitwise identical; multi-threaded runs were not. See the adapter header
// for process-global RNG side effects and concurrency limitations.
//
// Output contract
// ---------------
// `out` is modified only on GlobalRegistrationOutcome::Success.
// `diagnostics` is fully reset at the start of every call and populated with
// whatever was determined before the outcome. A backend transformation that
// is rejected appears only in diagnostics, labelled as not a result.
//
// SPEC §8.5 mapping
//   InsufficientFeatureCorrespondences  NO_FEATURE_CORRESPONDENCES
//   NoConsensus                         NO_RANSAC_CONSENSUS
//   FitnessBelowFloor                   NO_RANSAC_CONSENSUS ("fitness is below
//                                       the configured floor")
//   InsufficientGeometricCorrespondences  NO_RANSAC_CONSENSUS by analogy
//                                       (no valid consensus); SPEC wording
//                                       does not cover this case explicitly
//   NonFinite                           NON_FINITE
//   DegenerateGeometry                  UNRESOLVED. Resembles
//                                       ESTIMATOR_DEGENERATE, which SPEC
//                                       §8.3 ties to the Kabsch estimator; not
//                                       mapped.
//   RmseAboveBound                      UNRESOLVED (§8.5 defines no coarse
//                                       RMSE status; ICP_QUALITY_FAILED is
//                                       ICP-specific)
//   InvalidTransformation               UNRESOLVED (internal/numerical error,
//                                       SPEC §17, not a §8.5 status)
//   InvalidParameters, InvalidInput, BackendFailure
//                                       input/configuration or internal error
//                                       (SPEC §17), not a §8.5 status
//   Success                             coarse stage only; never SUCCESS.

#include <cstddef>
#include <cstdint>
#include <optional>

#include <Eigen/Core>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/kabsch.hpp"
#include "registration/preprocessing.hpp"

namespace scan_to_cad::registration {

// Every field is supplied by the caller; there are no defaults (SPEC §8.5).
struct GlobalRegistrationParameters {
    // v (mm), finite, > 0. Must equal the preprocessing voxel size; not
    // verifiable here (see header).
    double voxel_size_mm;

    // Distances: factor is dimensionless (multiple of v), finite, > 0; an
    // override (mm, finite, > 0) replaces factor * v.
    double ransac_distance_factor;
    double evaluation_distance_factor;
    std::optional<double> ransac_distance_override_mm;
    std::optional<double> evaluation_distance_override_mm;

    // Edge-length checker ratio, dimensionless, in (0, 1].
    double edge_length_similarity;
    // RANSAC sample size, in [3, INT_MAX].
    std::size_t sample_size;
    // Maximum RANSAC iterations, in [1, INT_MAX].
    std::size_t max_iterations;
    // Confidence in (0, 1].
    double confidence;
    // Open3D global seed, in [0, INT_MAX].
    std::uint32_t seed;

    // Mutual correspondence floor: >= sample_size.
    std::size_t min_mutual_correspondences;

    // Matched-subset geometry check (tau_rel in [0, 1), tau_abs >= 0,
    // coordinate_scale_mm > 0, same rules as the Kabsch estimator) and
    // rotation_tolerance (dimensionless) for validating the returned
    // transformation. Validated with the Kabsch parameter rules.
    KabschParameters kabsch;

    // Quality checks of the independent geometric evaluation.
    std::size_t min_geometric_correspondences;  // >= 3
    double min_fitness;                          // finite, in [0, 1]
    double max_inlier_rmse_mm;                   // finite, >= 0
};

enum class GlobalRegistrationOutcome {
    // Coarse registration accepted. Not SPEC §8.5 SUCCESS.
    Success,
    InvalidParameters,
    // Empty or default cloud, point/descriptor count mismatch, negative or
    // all-zero descriptor column.
    InvalidInput,
    // Non-finite point, descriptor or transformation/metric value.
    NonFinite,
    // Mutual correspondences fewer than min_mutual_correspondences.
    InsufficientFeatureCorrespondences,
    // Matched source or target subset is coincident or collinear.
    DegenerateGeometry,
    // The backend found no consensus.
    NoConsensus,
    // The backend transformation failed RigidTransform validation.
    InvalidTransformation,
    // Evaluation completed with zero accepted correspondences or fewer than
    // min_geometric_correspondences.
    InsufficientGeometricCorrespondences,
    FitnessBelowFloor,
    RmseAboveBound,
    // Backend exception or inconsistent backend result, or a failure of the
    // nearest-neighbour components during evaluation.
    BackendFailure
};

// Independent geometric evaluation of the coarse transformation.
struct GlobalGeometricEvaluation {
    double distance_mm = 0.0;            // evaluation distance used
    std::size_t source_count = 0;        // downsampled scan points
    std::size_t accepted_count = 0;
    double fitness = 0.0;                // accepted / source_count
    double inlier_rmse_mm = 0.0;         // over accepted
};

struct GlobalRegistrationResult {
    // T_scan_to_cad (coarse).
    RigidTransform T_scan_to_cad_coarse;
    GlobalGeometricEvaluation evaluation;
};

struct GlobalRegistrationDiagnostics {
    // Reset on every call. Initial outcome is InvalidParameters.
    GlobalRegistrationOutcome outcome =
        GlobalRegistrationOutcome::InvalidParameters;

    // Resolved parameters (mm), set once parameters validate.
    double ransac_distance_mm = 0.0;
    double evaluation_distance_mm = 0.0;

    std::size_t source_point_count = 0;
    std::size_t target_point_count = 0;
    // First offending index for InvalidInput / NonFinite on a cloud.
    std::optional<std::size_t> failure_index;

    // Feature matching. one_way_count is the number of source descriptors
    // with a nearest target descriptor; mutual_count those confirmed by the
    // reverse search. mutual_enforced is true whenever RANSAC was attempted:
    // there is no fall-back to one-way matching.
    std::size_t one_way_count = 0;
    std::size_t mutual_count = 0;
    bool mutual_enforced = false;

    // Matched-subset geometry check (valid when geometry_checked).
    bool geometry_checked = false;
    std::size_t source_subset_distinct_points = 0;
    std::size_t target_subset_distinct_points = 0;
    Eigen::Vector3d source_subset_eigenvalues_mm2 = Eigen::Vector3d::Zero();  // descending
    Eigen::Vector3d target_subset_eigenvalues_mm2 = Eigen::Vector3d::Zero();  // descending

    // Backend (valid when backend_ran). NOT a registration result; metrics at
    // ransac_distance_mm.
    bool backend_ran = false;
    Eigen::Matrix4d backend_transformation = Eigen::Matrix4d::Identity();
    double backend_fitness = 0.0;
    double backend_inlier_rmse_mm = 0.0;
    std::size_t backend_inlier_count = 0;
    // Configured limit reported by the backend, not observed execution.
    int backend_configured_max_threads = 0;
    bool rng_state_restored = false;
    std::uint32_t seed = 0;

    bool transformation_valid = false;

    // Independent evaluation (set when the evaluation completed, also when a
    // later quality check rejects it).
    std::optional<GlobalGeometricEvaluation> evaluation;
};

// Runs coarse registration. Returns an error Status for every outcome other
// than Success; diagnostics.outcome gives the typed classification and
// callers must not parse messages. `out` is modified only on Success.
[[nodiscard]] Status run_ransac_global(
    const RegistrationCloud& scan, const RegistrationCloud& cad,
    const GlobalRegistrationParameters& params, GlobalRegistrationResult& out,
    GlobalRegistrationDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_RANSAC_GLOBAL_HPP
