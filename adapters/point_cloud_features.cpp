// Open3D-backed voxel downsampling, normal estimation and FPFH computation
// (SPEC §6.10, §8.1 steps 1-3). This is the only translation unit of the
// feature adapter that includes Open3D headers (SPEC §3.2).

#include "adapters/point_cloud_features.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Eigenvalues>

#include <open3d/geometry/KDTreeFlann.h>
#include <open3d/geometry/PointCloud.h>
#include <open3d/pipelines/registration/Feature.h>

namespace scan_to_cad {

namespace {

Status fail(FeatureBackendOutcome& outcome, FeatureBackendOutcome value,
            const std::string& message) {
    outcome = value;
    return Status::error(message);
}

// True when v is finite, > 0 and its square is finite and > 0 (the backend
// works with squared distances).
bool valid_positive_scalar_with_square(double v) {
    if (!std::isfinite(v) || !(v > 0.0)) return false;
    const double sq = v * v;
    return std::isfinite(sq) && sq > 0.0;
}

// Returns the index of the first non-finite point, or points.size() if none.
std::size_t first_non_finite(const std::vector<Eigen::Vector3d>& points) {
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!points[i].allFinite()) return i;
    }
    return points.size();
}

// Common checks on a point set: non-empty, within the backend index range,
// finite coordinates. Returns true when valid; otherwise assigns the outcome
// and the error.
bool check_points(const std::vector<Eigen::Vector3d>& points,
                  const char* context, FeatureBackendOutcome& outcome,
                  Status& error) {
    if (points.empty()) {
        error = fail(outcome, FeatureBackendOutcome::InvalidInput,
                     std::string(context) + ": input point set is empty");
        return false;
    }
    if (points.size() > static_cast<std::size_t>(INT_MAX)) {
        error = fail(outcome, FeatureBackendOutcome::InvalidInput,
                     std::string(context) +
                         ": input point set exceeds the backend index range");
        return false;
    }
    const std::size_t bad = first_non_finite(points);
    if (bad != points.size()) {
        error = fail(outcome, FeatureBackendOutcome::NonFinite,
                     std::string(context) +
                         ": non-finite input coordinate at index " +
                         std::to_string(bad));
        return false;
    }
    return true;
}

}  // namespace

Status voxel_downsample(const std::vector<Eigen::Vector3d>& points_mm,
                        double voxel_size_mm,
                        std::vector<Eigen::Vector3d>& out_points_mm,
                        FeatureBackendOutcome& outcome) {
    constexpr const char* kCtx = "voxel downsampling";
    Status error;
    if (!check_points(points_mm, kCtx, outcome, error)) return error;
    if (!valid_positive_scalar_with_square(voxel_size_mm)) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "voxel downsampling: voxel size must be finite and > 0 with a "
                    "finite, > 0 square");
    }

    // Bounding box and index range in double. A subtraction that overflows
    // yields Inf and is rejected by the finiteness test.
    Eigen::Vector3d lo = points_mm.front();
    Eigen::Vector3d hi = points_mm.front();
    for (const Eigen::Vector3d& p : points_mm) {
        lo = lo.cwiseMin(p);
        hi = hi.cwiseMax(p);
    }
    // The backend anchors its grid half a voxel below the minimum.
    const double half_voxel = 0.5 * voxel_size_mm;
    const Eigen::Vector3d grid_lo = lo.array() - half_voxel;
    const Eigen::Vector3d grid_hi = hi.array() + half_voxel;
    if (!grid_lo.allFinite() || !grid_hi.allFinite()) {
        return fail(outcome, FeatureBackendOutcome::VoxelIndexRange,
                    "voxel downsampling: voxel grid bounds are not finite");
    }
    const Eigen::Vector3d extent = hi - lo;
    if (!extent.allFinite()) {
        return fail(outcome, FeatureBackendOutcome::VoxelIndexRange,
                    "voxel downsampling: bounding-box extent is not finite");
    }
    const double index_limit = static_cast<double>(INT_MAX);
    for (int axis = 0; axis < 3; ++axis) {
        const double cells = extent[axis] / voxel_size_mm;
        // One cell of margin covers the half-voxel grid offset and rounding.
        if (!std::isfinite(cells) || cells + 1.0 >= index_limit) {
            return fail(outcome, FeatureBackendOutcome::VoxelIndexRange,
                        "voxel downsampling: extent / voxel size exceeds the "
                        "backend voxel index range on axis " +
                            std::to_string(axis));
        }
    }

    try {
        open3d::geometry::PointCloud cloud;
        cloud.points_ = points_mm;
        const std::shared_ptr<open3d::geometry::PointCloud> down =
            cloud.VoxelDownSample(voxel_size_mm);
        if (!down) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "voxel downsampling: backend returned no result");
        }
        if (down->points_.empty() || down->points_.size() > points_mm.size()) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "voxel downsampling: backend returned an inconsistent "
                        "point count");
        }
        if (first_non_finite(down->points_) != down->points_.size()) {
            return fail(outcome, FeatureBackendOutcome::NonFinite,
                        "voxel downsampling: non-finite output coordinate");
        }
        out_points_mm = std::move(down->points_);
    } catch (const std::exception& e) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    std::string("voxel downsampling: backend exception: ") +
                        e.what());
    } catch (...) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    "voxel downsampling: unknown backend exception");
    }

    outcome = FeatureBackendOutcome::Success;
    return Status::ok();
}

Status estimate_normals_with_support(
    const std::vector<Eigen::Vector3d>& points_mm, double radius_mm, int max_nn,
    std::vector<Eigen::Vector3d>& normals_out,
    std::vector<NormalNeighborhood>& support_out,
    FeatureBackendOutcome& outcome) {
    constexpr const char* kCtx = "normal estimation";
    Status error;
    if (!check_points(points_mm, kCtx, outcome, error)) return error;
    if (!valid_positive_scalar_with_square(radius_mm)) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "normal estimation: radius must be finite and > 0 with a "
                    "finite, > 0 square");
    }
    if (max_nn < 3) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "normal estimation: max_nn must be at least 3");
    }

    try {
        open3d::geometry::PointCloud cloud;
        cloud.points_ = points_mm;
        const open3d::geometry::KDTreeSearchParamHybrid param(radius_mm, max_nn);
        // fast_normal_computation=false selects the numerically more stable
        // eigenvector extraction (SPEC §13).
        cloud.EstimateNormals(param, false);

        const std::size_t n = points_mm.size();
        if (cloud.normals_.size() != n) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "normal estimation: backend returned a wrong normal count");
        }
        for (const Eigen::Vector3d& nrm : cloud.normals_) {
            if (!nrm.allFinite()) {
                return fail(outcome, FeatureBackendOutcome::NonFinite,
                            "normal estimation: non-finite backend normal");
            }
        }

        // Neighbourhood support from the same hybrid search (the same radius
        // and max_nn), which includes the query point itself.
        open3d::geometry::KDTreeFlann tree;
        if (!tree.SetGeometry(cloud)) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "normal estimation: backend failed to build the search tree");
        }
        std::vector<NormalNeighborhood> support(n);
        std::vector<int> indices;
        std::vector<double> distance2;
        for (std::size_t i = 0; i < n; ++i) {
            indices.clear();
            distance2.clear();
            const int found = tree.SearchHybrid(points_mm[i], radius_mm, max_nn,
                                                indices, distance2);
            if (found < 1 || static_cast<std::size_t>(found) != indices.size() ||
                indices.size() != distance2.size() || found > max_nn) {
                return fail(outcome, FeatureBackendOutcome::BackendFailure,
                            "normal estimation: backend returned an inconsistent "
                            "neighbour result at index " +
                                std::to_string(i));
            }
            Eigen::Vector3d mean = Eigen::Vector3d::Zero();
            for (const int idx : indices) {
                if (idx < 0 || static_cast<std::size_t>(idx) >= n) {
                    return fail(outcome, FeatureBackendOutcome::BackendFailure,
                                "normal estimation: backend returned an "
                                "out-of-range neighbour index");
                }
                mean += points_mm[static_cast<std::size_t>(idx)];
            }
            const double k = static_cast<double>(indices.size());
            mean /= k;
            Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
            for (const int idx : indices) {
                const Eigen::Vector3d d =
                    points_mm[static_cast<std::size_t>(idx)] - mean;
                cov += d * d.transpose();
            }
            cov /= k;
            if (!mean.allFinite() || !cov.allFinite()) {
                return fail(outcome, FeatureBackendOutcome::NonFinite,
                            "normal estimation: non-finite neighbourhood "
                            "covariance at index " +
                                std::to_string(i));
            }
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(
                cov, Eigen::EigenvaluesOnly);
            if (solver.info() != Eigen::Success) {
                return fail(outcome, FeatureBackendOutcome::BackendFailure,
                            "normal estimation: eigenvalue decomposition failed at "
                            "index " +
                                std::to_string(i));
            }
            Eigen::Vector3d lambda = solver.eigenvalues();  // ascending
            std::sort(lambda.data(), lambda.data() + 3);
            lambda = lambda.cwiseMax(0.0);
            if (!lambda.allFinite()) {
                return fail(outcome, FeatureBackendOutcome::NonFinite,
                            "normal estimation: non-finite covariance eigenvalue "
                            "at index " +
                                std::to_string(i));
            }
            support[i].neighbor_count = indices.size();
            support[i].covariance_eigenvalues_mm2 = lambda;
        }

        normals_out = std::move(cloud.normals_);
        support_out = std::move(support);
    } catch (const std::exception& e) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    std::string("normal estimation: backend exception: ") +
                        e.what());
    } catch (...) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    "normal estimation: unknown backend exception");
    }

    outcome = FeatureBackendOutcome::Success;
    return Status::ok();
}

Status compute_fpfh(
    const std::vector<Eigen::Vector3d>& points_mm,
    const std::vector<Eigen::Vector3d>& normals, double radius_mm, int max_nn,
    Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic>& descriptors_out,
    FeatureBackendOutcome& outcome) {
    constexpr const char* kCtx = "FPFH";
    Status error;
    if (!check_points(points_mm, kCtx, outcome, error)) return error;
    if (normals.size() != points_mm.size()) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "FPFH: normal count differs from point count");
    }
    for (std::size_t i = 0; i < normals.size(); ++i) {
        if (!normals[i].allFinite()) {
            return fail(outcome, FeatureBackendOutcome::NonFinite,
                        "FPFH: non-finite normal at index " + std::to_string(i));
        }
    }
    if (!valid_positive_scalar_with_square(radius_mm)) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "FPFH: radius must be finite and > 0 with a finite, > 0 square");
    }
    if (max_nn < 3) {
        return fail(outcome, FeatureBackendOutcome::InvalidInput,
                    "FPFH: max_nn must be at least 3");
    }

    try {
        open3d::geometry::PointCloud cloud;
        cloud.points_ = points_mm;
        cloud.normals_ = normals;
        const std::shared_ptr<open3d::pipelines::registration::Feature> feature =
            open3d::pipelines::registration::ComputeFPFHFeature(
                cloud, open3d::geometry::KDTreeSearchParamHybrid(radius_mm, max_nn));
        if (!feature) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "FPFH: backend returned no result");
        }
        if (feature->Dimension() != static_cast<std::size_t>(kFpfhDimension)) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "FPFH: backend descriptor dimension is not " +
                            std::to_string(kFpfhDimension));
        }
        if (feature->Num() != points_mm.size()) {
            return fail(outcome, FeatureBackendOutcome::BackendFailure,
                        "FPFH: backend descriptor count differs from point count");
        }
        descriptors_out = feature->data_;
    } catch (const std::exception& e) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    std::string("FPFH: backend exception: ") + e.what());
    } catch (...) {
        return fail(outcome, FeatureBackendOutcome::BackendFailure,
                    "FPFH: unknown backend exception");
    }

    outcome = FeatureBackendOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad
