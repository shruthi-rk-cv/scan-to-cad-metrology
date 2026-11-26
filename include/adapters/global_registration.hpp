#ifndef SCAN_TO_CAD_ADAPTERS_GLOBAL_REGISTRATION_HPP
#define SCAN_TO_CAD_ADAPTERS_GLOBAL_REGISTRATION_HPP

// Open3D-backed feature matching and RANSAC on explicit correspondences
// (SPEC §6.10, §8.1 step 4). This header exposes no Open3D types; only the
// implementation file includes Open3D headers (SPEC §3.2). Eigen types,
// std::vector and plain scalars cross the boundary.
//
// Two stateless functions are exposed. Neither modifies its inputs.
//
//   match_features_mutual(...)
//     Explicit mutual nearest-neighbour matching of FPFH descriptor columns
//     with the Open3D KD-tree. Source column i is paired with target column
//     j when j is the nearest target descriptor of i AND i is the nearest
//     source descriptor of j. The backend's own mutual filter is NOT used,
//     because it silently falls back to one-way matching when few mutual
//     matches remain (observed in Open3D 0.19.0). No fallback exists here:
//     the mutual set is returned exactly, however small. Point-to-descriptor
//     index alignment is the caller's contract (point i <-> column i); the
//     returned indices are column indices of the supplied matrices.
//
//   run_ransac_on_correspondences(...)
//     Calls RegistrationRANSACBasedOnCorrespondence with point-to-point
//     estimation WITHOUT scaling, an edge-length checker and a distance
//     checker, and RANSACConvergenceCriteria(max_iterations, confidence).
//
// Validation (before any Open3D call; no input is removed or repaired)
// --------------------------------------------------------------------
//   * descriptor matrices: at least one column, at most INT_MAX columns;
//     every value finite and >= 0; no all-zero column. The row count is the
//     compile-time constant kFpfhDimension (33), so a wrong dimension cannot
//     be expressed; the column count is validated against the point count by
//     the caller and again where both are supplied.
//   * points: non-empty, at most INT_MAX, every coordinate finite.
//   * correspondences: every index in range of its cloud; count >=
//     sample_size.
//   * scalar parameters: finite and in range as documented below; every
//     value converted to the backend's int is checked against INT_MAX
//     before conversion (no silent truncation or clamping; Open3D itself
//     clamps confidence silently and returns the identity for several
//     invalid arguments, and none of that is relied upon).
//
// Nearest-neighbour ties
// ----------------------
// When several descriptors are equidistant from a query, which one the
// backend returns is unspecified. The result is deterministic for a given
// build and data, but is not guaranteed across Open3D versions. The mutual
// set can therefore differ between builds when exact descriptor ties occur.
// Tests that assert exact counts must use tie-free descriptors.
//
// Randomness, process-global state and concurrency
// ------------------------------------------------
// RANSAC draws from Open3D's process-global std::mt19937
// (utility::random::Seed / GetEngine / GetMutex). run_ransac_on_correspondences
//   1. takes an adapter-private mutex for the whole call (serialises calls
//      through THIS adapter only; it cannot protect against unrelated code
//      that uses Open3D random functions concurrently);
//   2. copies the global engine under Open3D's RNG mutex, then releases it;
//   3. calls utility::random::Seed(seed) (which acquires that mutex itself,
//      so it is never called while the mutex is held here);
//   4. runs RANSAC, holding no Open3D RNG mutex;
//   5. restores the saved engine under Open3D's RNG mutex, including when
//      the backend throws (RAII guard).
// The restore removes the side effect on later Open3D random draws made
// after this call returns; it does not make the global engine private
// during the call.
//
// Repeatability. With one backend thread, identical inputs, parameters, seed
// and build gave bitwise-identical transformations in the experiments that
// accompany this change (an observed same-build property, not a guarantee).
// With several threads, repeated same-seed runs differed. Open3D exposes no
// per-call thread control; thread count follows the OpenMP environment
// (e.g. OMP_NUM_THREADS). This adapter does not change thread settings.
// `configured_max_threads` is utility::EstimateMaxThreads() at call time: a
// configured upper limit, NOT a measurement of how many threads actually
// executed work.
//
// Metrics
// -------
// backend_fitness and backend_inlier_rmse_mm are the values Open3D returns
// for the best transformation. In Open3D 0.19.0 they matched
// EvaluateRegistration(source, target, ransac distance, T) exactly in the
// experiments: fitness = (source points whose nearest target point lies
// within the RANSAC distance) / (source point count); RMSE over those
// inliers (mm). They are reported for diagnosis only; they are not the
// project's geometric evaluation and carry no acceptance meaning.
//
// Failure and output contract
// ---------------------------
// Every failure returns an error Status and assigns the typed outcome
// (callers must not parse messages). The outcome argument is always
// assigned. The report argument is fully reset at the start of every call
// and populated with whatever was determined before the outcome; it is
// diagnostic and is NOT a registration result on any outcome other than
// Success.

#include <cstddef>
#include <cstdint>
#include <vector>

#include <Eigen/Core>

#include "adapters/point_cloud_features.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

using FpfhMatrix = Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic>;

enum class GlobalBackendOutcome {
    Success,
    // Invalid scalar argument, empty or oversized input, size mismatch,
    // negative or all-zero descriptor column, out-of-range index, or too few
    // correspondences for the sample size.
    InvalidInput,
    // A non-finite coordinate or descriptor value, or a non-finite value
    // produced by the backend.
    NonFinite,
    // The backend ran and found no consensus (no sample passed the checkers;
    // zero inliers).
    NoConsensus,
    // The backend threw, reported failure, or returned an inconsistent
    // result.
    BackendFailure
};

// One feature correspondence: source column/point index and target
// column/point index.
struct FeatureCorrespondence {
    std::size_t source_index = 0;
    std::size_t target_index = 0;
};

struct FeatureMatchingReport {
    // Reset on every call.
    std::size_t source_count = 0;
    std::size_t target_count = 0;
    // Number of source descriptors that obtained a nearest target descriptor
    // (one-way matches). Equals source_count after a successful search.
    std::size_t one_way_count = 0;
    // Number of one-way matches confirmed by the reverse search.
    std::size_t mutual_count = 0;
};

// Mutual nearest-neighbour matching. `mutual_out` is assigned only on
// Success, in ascending source_index order. `report` is always reset and
// filled as far as the search got.
[[nodiscard]] Status match_features_mutual(
    const FpfhMatrix& source_fpfh, const FpfhMatrix& target_fpfh,
    std::vector<FeatureCorrespondence>& mutual_out,
    FeatureMatchingReport& report, GlobalBackendOutcome& outcome);

struct RansacBackendParameters {
    // RANSAC correspondence distance (mm): threshold of the distance checker
    // and of the backend consensus test. Finite, > 0, with a finite, > 0
    // square.
    double max_correspondence_distance_mm;
    // Edge-length checker ratio, dimensionless, in (0, 1]: for every sampled
    // edge, |e_src| > r |e_tgt| and |e_tgt| > r |e_src|.
    double edge_length_similarity;
    // Correspondences per sample, in [3, INT_MAX].
    std::size_t sample_size;
    // Maximum RANSAC iterations, in [1, INT_MAX].
    std::size_t max_iterations;
    // Confidence in (0, 1]. Not clamped. Open3D's early-termination estimate
    // is k = log(1 - confidence) / log(1 - fitness^sample_size); at 1.0 the
    // estimate was infinite in the experiments (no early stop by that rule).
    double confidence;
    // Open3D global seed, in [0, INT_MAX].
    std::uint32_t seed;
};

struct RansacBackendReport {
    // Reset on every call.
    // True when the backend call completed (whatever it returned).
    bool backend_ran = false;
    // Raw backend transformation (source -> target, i.e. scan -> CAD).
    // Unvalidated, not repaired. Meaningful only when backend_ran.
    Eigen::Matrix4d backend_transformation = Eigen::Matrix4d::Identity();
    // Backend metrics at max_correspondence_distance_mm (see "Metrics").
    double backend_fitness = 0.0;
    double backend_inlier_rmse_mm = 0.0;
    std::size_t backend_inlier_count = 0;
    double backend_distance_mm = 0.0;
    // Configured upper limit, not observed execution (see above).
    int configured_max_threads = 0;
    // True when the global engine was copied before and restored after the
    // backend call.
    bool rng_state_restored = false;
};

// Runs RANSAC over the given (mutual) correspondences. Success means the
// backend returned a consensus (fitness > 0, at least one inlier, finite
// values); it does not mean the transformation is a valid rigid transform
// or an acceptable registration.
[[nodiscard]] Status run_ransac_on_correspondences(
    const std::vector<Eigen::Vector3d>& source_points_mm,
    const std::vector<Eigen::Vector3d>& target_points_mm,
    const std::vector<FeatureCorrespondence>& correspondences,
    const RansacBackendParameters& params, RansacBackendReport& report,
    GlobalBackendOutcome& outcome);

// Descriptor validation used by both functions; exposed for the registration
// module so a RegistrationCloud is rejected before any matching.
// first_bad_column (when non-null) receives the first offending column.
[[nodiscard]] Status validate_descriptors(const FpfhMatrix& fpfh,
                                          GlobalBackendOutcome& outcome,
                                          std::size_t* first_bad_column);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_GLOBAL_REGISTRATION_HPP
