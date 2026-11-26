#ifndef SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_FEATURES_HPP
#define SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_FEATURES_HPP

// Open3D-backed voxel downsampling, normal estimation and FPFH computation
// (SPEC §6.10, §8.1 steps 1-3). This header exposes no Open3D types; only the
// implementation file includes Open3D headers (SPEC §3.2). Eigen types and
// std::vector cross the boundary.
//
// All functions are stateless, take coordinates in millimetres in whatever
// frame the caller uses, and never modify their inputs. On any failure the
// output arguments are left unchanged and the typed outcome is assigned
// (callers must not parse messages). The outcome argument is always assigned.
//
// Validation performed here (before any Open3D call)
// --------------------------------------------------
//   * every input coordinate is finite (NonFinite, first offending index in
//     the message); an empty input or a size above INT_MAX is InvalidInput;
//   * the scalar arguments are finite and in range (InvalidInput);
//   * squared radii are finite and > 0 (InvalidInput).
// Open3D itself silently substitutes a placeholder normal ((0,0,1) in the
// fast mode, (1,0,0) observed in the stable mode used here) for a point with
// fewer than 3 neighbours, passes NaN through voxel downsampling and throws for missing
// normals; none of these behaviours is relied upon.
//
// Determinism
// -----------
// voxel_downsample returns points in the backend's own (unspecified) order;
// the caller is responsible for sorting. Per-point results of
// estimate_normals_with_support and compute_fpfh depend only on the point set
// and the parameters, not on the point order, except where equidistant
// neighbours are truncated by max_nn (Open3D tie behaviour is unspecified).

#include <cstddef>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

// Descriptor dimension of Open3D 0.19 FPFH (3 x 11 bins). Checked at run time
// against the backend's reported dimension.
inline constexpr int kFpfhDimension = 33;

enum class FeatureBackendOutcome {
    Success,
    // Empty input, invalid scalar argument, size mismatch, or an input too
    // large for the backend index range.
    InvalidInput,
    // A non-finite input coordinate or normal, or a non-finite value produced
    // by the backend or by the adapter's own arithmetic.
    NonFinite,
    // voxel_downsample only: the bounding-box extent divided by the voxel size
    // would exceed the backend's voxel index range (or is not finite).
    VoxelIndexRange,
    // The backend threw, reported failure, or returned an inconsistent result
    // (wrong count or dimension).
    BackendFailure
};

// Per-point support of the neighbourhood used for normal estimation: the
// hybrid (radius, max_nn) search of Open3D, which includes the query point
// itself. The covariance is the population covariance of the neighbour
// coordinates about their mean, evaluated in double. Eigenvalues are sorted
// ascending (lambda[0] <= lambda[1] <= lambda[2], mm^2, each >= 0 after
// clamping of rounding-level negatives to 0).
struct NormalNeighborhood {
    std::size_t neighbor_count = 0;
    Eigen::Vector3d covariance_eigenvalues_mm2 = Eigen::Vector3d::Zero();
};

// Voxel downsampling at voxel_size_mm (> 0, finite). Each output point is the
// mean of the input points in one voxel; output points are therefore not input
// points and carry no index map. The grid is anchored at the bounding-box
// minimum, so it follows a translation of the cloud but not a rotation.
// Additionally fails with VoxelIndexRange when (max - min) / voxel_size on any
// axis is not finite or exceeds the backend index range, and with NonFinite
// if any output coordinate is non-finite. The output order is unspecified.
[[nodiscard]] Status voxel_downsample(
    const std::vector<Eigen::Vector3d>& points_mm, double voxel_size_mm,
    std::vector<Eigen::Vector3d>& out_points_mm, FeatureBackendOutcome& outcome);

// Estimates one normal per point with the Open3D hybrid search
// (radius_mm, max_nn) and reports, for the same search, the neighbour count
// and covariance eigenvalues of every point. normals_out[i] and
// support_out[i] belong to points_mm[i]. Normals are returned exactly as the
// backend produced them: sign arbitrary, and a mode-dependent backend placeholder for a point with
// fewer than 3 neighbours. The caller must check support_out before using a normal
// (SPEC §13: no silent acceptance). max_nn must be in [3, INT_MAX].
[[nodiscard]] Status estimate_normals_with_support(
    const std::vector<Eigen::Vector3d>& points_mm, double radius_mm, int max_nn,
    std::vector<Eigen::Vector3d>& normals_out,
    std::vector<NormalNeighborhood>& support_out,
    FeatureBackendOutcome& outcome);

// FPFH descriptors (Open3D hybrid search radius_mm, max_nn) for points with
// the supplied normals (finite; the backend uses them as given, so the caller
// must have oriented them). descriptors_out is kFpfhDimension x N and column
// i belongs to points_mm[i]; sizes and the backend dimension are verified.
// No finiteness, sign or histogram-sum property of the descriptor is enforced
// here beyond the dimension and count; the caller validates the values.
[[nodiscard]] Status compute_fpfh(
    const std::vector<Eigen::Vector3d>& points_mm,
    const std::vector<Eigen::Vector3d>& normals, double radius_mm, int max_nn,
    Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic>& descriptors_out,
    FeatureBackendOutcome& outcome);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_FEATURES_HPP
