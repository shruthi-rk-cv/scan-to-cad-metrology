#ifndef SCAN_TO_CAD_REGISTRATION_PREPROCESSING_HPP
#define SCAN_TO_CAD_REGISTRATION_PREPROCESSING_HPP

// Registration point-cloud preprocessing: voxel downsampling, normal
// estimation and FPFH features (SPEC §8.1 steps 1-3, §13, §14, §17).
//
// The input cloud is read-only and is never replaced: the output is a
// registration representation of it, in the same coordinate frame and in
// millimetres. Downsampled points are voxel means, not input points, and no
// index map to the original cloud exists. The original scan remains the
// cloud used by later inspection stages. Each cloud (scan, CAD) is processed
// independently in its own frame with the same parameters (SPEC §8.1 has a
// single v); no transform, ground truth or simulator data is accepted
// (SPEC §10.4). Depends on core and the adapter header only (SPEC §3.2).
//
// Algorithm
// ---------
//   1. Validate parameters, then the input (non-empty, every point finite).
//   2. Resolve radii: radius = override_mm if set, else factor * voxel_size_mm.
//      Each resolved radius must be finite, > 0, and have a finite, > 0
//      square (the adapter searches with squared distances).
//   3. Voxel downsample (adapter), then sort lexicographically by (x, y, z)
//      so downstream order does not depend on backend hash order (SPEC §14).
//      Fewer than min_downsampled_points points is InsufficientGeometry.
//   4. Estimate normals and per-point neighbourhood support (adapter).
//      Every point must have (a) at least 3 neighbours, and (b) a
//      neighbourhood covariance of numerical rank >= 2 under the criterion
//      below. Any failing point fails the whole call (first index reported);
//      no point is removed and no fallback normal is accepted. Optional
//      exclusion of unsupported points: see "Unsupported-point exclusion".
//   5. Validate each normal: finite and non-zero norm; normalise; verify
//      | ||n|| - 1 | <= kUnitNormTolerance (documented below).
//   6. Orient normals away from the centroid c of the downsampled points
//      (baseline heuristic, see Limitations); record ambiguity, never fail
//      for it.
//   7. Compute FPFH (adapter). Verify the dimension and column count, that
//      every value is finite and >= 0, and that no column is all zero.
//      No histogram-sum property is assumed.
//
// Neighbourhood rank criterion (step 4b)
// --------------------------------------
// With lambda_1 <= lambda_2 <= lambda_3 the covariance eigenvalues (mm^2) of
// the neighbour set, sigma_i = sqrt(lambda_i) (mm), and r_n the resolved
// normal radius (mm):
//     coincident   : sigma_3 <= rank_absolute_tolerance * r_n
//     collinear    : sigma_2 <= rank_relative_tolerance * sigma_3
// Units: the eigenvalues are covariance quantities in mm^2; the test compares
// their square roots sigma_i (mm) with rank_absolute_tolerance * r_n (mm),
// where rank_absolute_tolerance is dimensionless. The relative test compares
// two quantities in mm. No mm^2 value is compared with an mm value.
// Either condition rejects the point. The absolute test is scale-aware
// through r_n; the relative test is scale-free. Both tolerances are required
// configuration values (SPEC §8.3, §8.5: thresholds are not constants in
// code). They follow the convention of KabschParameters (tau_rel, tau_abs).
// Passing the check means the neighbourhood is numerically at least rank 2.
// It does NOT guarantee a uniquely identifiable normal: a nearly isotropic
// neighbourhood (sigma_1 close to sigma_2) passes yet has no well-defined
// normal, and the check says nothing about noise or outliers.
//
// Unit-norm criterion (step 5)
// ----------------------------
// kUnitNormTolerance = 16 * epsilon (double), a numerical-domain constant
// that bounds rounding error of a normalised vector. It is independent of
// every test tolerance and of every manufacturing tolerance (SPEC §12).
//
// Normal orientation and limitations (step 6)
// -------------------------------------------
// Each normal n at point p is flipped, if necessary, so that n . (p - c) >= 0,
// where c is the mean of the downsampled points of the same cloud. This is
// covariant under rigid motion, needs no extra input, and is a heuristic
// baseline only; it does not guarantee an outward direction. Known
// limitations: concave regions (e.g. the inner faces of an L-shaped part) can
// receive inward normals; for planar or nearly planar clouds the dot
// product is close to zero and the sign carries no information; partial
// scans and independently sampled surfaces have different centroids, so
// source and target orientations can disagree near the centroid; FPFH depends
// on the normal sign, so disagreement degrades descriptor similarity.
// A point is "orientation ambiguous" when |p - c| == 0 or
// |n . (p - c)| <= orientation_ambiguity_abs_cos * |p - c|. Its valid
// estimated normal is retained with the backend sign; the point is counted
// and listed in the diagnostics. Ambiguity is not a failure.
//
// Repeatability and invariance
// ----------------------------
// Voxel grids are anchored at the bounding-box minimum, so the partition
// follows a translation but not a rotation, and the result for points lying
// near a voxel boundary can change under a translation or an accumulation-
// order change at rounding level. Equidistant neighbours truncated by max_nn
// make per-point features order-dependent. No exact rigid-motion or
// permutation invariance is claimed beyond what tests document for their
// own controlled fixtures.
//
// Failure policy
// --------------
// Any point with insufficient geometric support or any unusable descriptor
// fails the call (strict policy, the default; the optional exclusion below
// relaxes it for unsupported points only). `out` is modified only on Success. The
// diagnostics are fully reset at the start of every call and populated with
// whatever was determined before the outcome.
//
// SPEC §8.5 mapping: UNRESOLVED. §8.5 defines no status for a preprocessing
// failure (NO_FEATURE_CORRESPONDENCES applies to the matching stage after
// features exist). Outcomes below are input/configuration or internal errors
// in the sense of SPEC §17 and are not mapped to a registration status.

#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "adapters/point_cloud_features.hpp"
#include "core/point_cloud.hpp"
#include "core/status.hpp"

namespace scan_to_cad::registration {

// 16 * epsilon; see "Unit-norm criterion".
inline constexpr double kUnitNormTolerance =
    16.0 * std::numeric_limits<double>::epsilon();

// Every field is supplied by the caller; there are no defaults (SPEC §8.5).
struct PreprocessingParameters {
    double voxel_size_mm;              // v, finite, > 0
    double normal_radius_factor;       // dimensionless multiple of v, finite, > 0
    std::size_t normal_max_nn;         // in [3, INT_MAX]
    double fpfh_radius_factor;         // dimensionless multiple of v, finite, > 0
    std::size_t fpfh_max_nn;           // in [3, INT_MAX]
    // When set, replaces factor * v for that radius (mm, finite, > 0). The
    // corresponding factor is still validated.
    std::optional<double> normal_radius_override_mm;
    std::optional<double> fpfh_radius_override_mm;
    // Minimum number of downsampled points, >= 3 (SPEC §8.3).
    std::size_t min_downsampled_points;
    // Neighbourhood rank criterion (see above): dimensionless, finite.
    double rank_relative_tolerance;    // in [0, 1)
    double rank_absolute_tolerance;    // >= 0, multiple of the normal radius
    // Orientation ambiguity threshold on |cos| of the angle between the
    // normal and (p - c): finite, in [0, 1).
    double orientation_ambiguity_abs_cos;
    // Optional registration-only exclusion of unsupported downsampled points
    // (see "Unsupported-point exclusion"). Empty means the strict policy: any
    // unsupported point fails the cloud. When set: finite, in [0, 1).
    std::optional<double> max_unsupported_exclusion_fraction = std::nullopt;
};

// Registration representation of one cloud. points_mm[i], normals[i] and
// fpfh.col(i) refer to the same downsampled point.
struct RegistrationCloud {
    PointCloud points_mm;                  // downsampled, sorted, same frame
    std::vector<Eigen::Vector3d> normals;  // unit length, oriented (heuristic)
    Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic> fpfh;  // 33 x N
};

enum class PreprocessingOutcome {
    Success,
    // Invalid parameters, empty or default input cloud, or too many points
    // for the backend.
    InvalidParameters,
    InvalidInput,
    // Non-finite input coordinate, or non-finite backend/intermediate value.
    NonFinite,
    // Too few downsampled points, a voxel grid exceeding the backend index
    // range, or a point whose neighbourhood has fewer than 3 neighbours or
    // numerical rank below 2.
    InsufficientGeometry,
    // Non-finite or zero-norm normal, or a normal failing the unit-norm check.
    InvalidNormals,
    // Wrong descriptor dimension or count, non-finite or negative value, or
    // an all-zero column.
    InvalidDescriptors,
    // The backend threw, reported failure, or returned an inconsistent result.
    BackendFailure
};

struct PreprocessingDiagnostics {
    // Reset on every call. Initial outcome is InvalidParameters.
    PreprocessingOutcome outcome = PreprocessingOutcome::InvalidParameters;
    std::size_t input_point_count = 0;
    std::size_t downsampled_point_count = 0;
    // Effective values (mm), set once parameters validate.
    double voxel_size_mm = 0.0;
    double normal_radius_mm = 0.0;
    double fpfh_radius_mm = 0.0;
    // True when the resolved FPFH radius is smaller than the normal radius.
    // Diagnosed only; not an error.
    bool fpfh_radius_smaller_than_normal_radius = false;
    // Smallest and largest neighbour count (including the point itself) over
    // the downsampled points; valid when normals were estimated.
    std::size_t min_neighbor_count = 0;
    std::size_t max_neighbor_count = 0;
    // First downsampled-point index that caused a failure, where applicable.
    std::optional<std::size_t> failure_point_index;
    // Orientation (valid after step 6).
    Eigen::Vector3d orientation_centroid_mm = Eigen::Vector3d::Zero();
    std::vector<std::size_t> orientation_ambiguous_indices;  // ascending
    // Smallest |cos| over points with |p - c| > 0; empty if none.
    std::optional<double> min_abs_orientation_cos;
    // Unsupported-point exclusion (all zero under the strict policy).
    // downsampled_point_count is the count BEFORE exclusion;
    // downsampled = retained + excluded when exclusion is enabled.
    std::size_t excluded_unsupported_count = 0;
    std::size_t retained_point_count = 0;
    double unsupported_exclusion_fraction = 0.0;  // excluded / downsampled
    std::size_t exclusion_passes = 0;             // passes that removed points
};

// Prepares one cloud. Returns an error Status for every outcome other than
// Success; diagnostics.outcome gives the typed classification. `out` is
// modified only on Success. `input_mm` is never modified.
[[nodiscard]] Status prepare_registration_cloud(
    const PointCloud& input_mm, const PreprocessingParameters& params,
    RegistrationCloud& out, PreprocessingDiagnostics& diagnostics);

// Unsupported-point exclusion (optional, registration working cloud only)
//
// When PreprocessingParameters::max_unsupported_exclusion_fraction is set, the
// downsampled cloud is processed in passes after step 3. In each pass the
// neighbourhood support of step 4 is computed for ALL points of the current
// retained cloud, and every point that has fewer than 3 neighbours or a
// neighbourhood of numerical rank below 2 (the criteria of step 4, unchanged)
// is removed simultaneously; support is then recomputed on the retained cloud.
// Removal can therefore cascade. A pass that removes no point ends the loop;
// each earlier pass removes at least one point, so there are at most as many
// passes as downsampled points. A non-finite eigenvalue is never an exclusion
// reason; it fails the cloud in the strict check.
//
// Cap: excluded / downsampled_point_count (the count after voxel downsampling
// and before any exclusion; not a raw-scan outlier percentage) must not exceed
// the configured value. Equality is permitted. The comparison is on the
// double quotient, so a ratio that equals the decimal value of the cap passes.
// Exceeding the cap, or retaining fewer than min_downsampled_points, is
// InsufficientGeometry. The retained cloud then goes through the unchanged
// strict check (step 4 onwards), so every retained point has the support and
// valid normal required of the strict policy. Excluded points are voxel means
// of the registration working cloud: they are not inspection points and do not
// enter the SPEC §11.2 ledger. The input cloud is never modified.
//
// Normals-only estimation on an unmodified cloud (additive; used by the
// point-to-plane target of the global-to-local pipeline, SPEC §8.1 step 5).
//
// Unlike prepare_registration_cloud, no voxel downsampling and no FPFH are
// performed: normals_out has exactly one unit normal per input point, in the
// input order, and the input coordinates and count are never altered. The
// per-point support check (>= 3 neighbours, non-coincident, non-collinear
// under the same criteria and messages as the registration preprocessing) and
// the finite / non-zero / unit-norm validation are shared with
// prepare_registration_cloud; any failing point fails the whole call (first
// index reported) and nothing is repaired or substituted. Normals are NOT
// oriented: the sign is the backend's arbitrary sign, which does not affect
// the point-to-plane objective (icp_open3d.hpp). All parameters are explicit
// configuration values with no defaults. `normals_out` is modified only on
// Success; diagnostics are fully reset on every call. The outcome type is
// PreprocessingOutcome (InvalidDescriptors is never produced). SPEC §8.5
// mapping: not mapped (input/configuration or internal error, SPEC §17).
struct NormalEstimationParameters {
    double radius_mm;                  // finite, > 0, finite > 0 square
    std::size_t max_nn;                // in [3, INT_MAX]
    double rank_relative_tolerance;    // in [0, 1), as PreprocessingParameters
    double rank_absolute_tolerance;    // >= 0, multiple of radius_mm
};

struct NormalEstimationDiagnostics {
    PreprocessingOutcome outcome = PreprocessingOutcome::InvalidParameters;
    std::size_t input_point_count = 0;
    double radius_mm = 0.0;
    std::size_t min_neighbor_count = 0;
    std::size_t max_neighbor_count = 0;
    std::optional<std::size_t> failure_point_index;
};

[[nodiscard]] Status estimate_cloud_normals(
    const PointCloud& input_mm, const NormalEstimationParameters& params,
    std::vector<Eigen::Vector3d>& normals_out,
    NormalEstimationDiagnostics& diagnostics);


}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_PREPROCESSING_HPP
