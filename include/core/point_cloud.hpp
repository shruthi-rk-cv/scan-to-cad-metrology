#ifndef SCAN_TO_CAD_CORE_POINT_CLOUD_HPP
#define SCAN_TO_CAD_CORE_POINT_CLOUD_HPP

// Ordered point storage in millimetres (SPEC §2, §4.2, §13). Header-only; no
// file I/O and no dependency on other project modules (SPEC §3.2).
//
// Every input point is retained in input order, including points with
// non-finite coordinates. A point's index is its zero-based position; no
// point is filtered, reordered or repaired here. Disposition of non-finite
// points is a later concern (SPEC §11).

#include <cstddef>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

class PointCloud {
public:
    // Empty object; only a successful from_points() yields a non-empty cloud.
    PointCloud() = default;

    // Takes ownership of points_mm (millimetres). An empty input is an error
    // (SPEC §17). On failure `out` is left unchanged.
    [[nodiscard]] static Status from_points(
        std::vector<Eigen::Vector3d> points_mm, PointCloud& out) {
        if (points_mm.empty()) {
            return Status::error("point cloud is empty");
        }
        out.points_mm_ = std::move(points_mm);
        return Status::ok();
    }

    [[nodiscard]] std::size_t size() const { return points_mm_.size(); }

    // Point at zero-based index i; i must be < size().
    [[nodiscard]] const Eigen::Vector3d& point_mm(std::size_t i) const {
        return points_mm_[i];
    }

    // True when all three coordinates of point i are finite (not NaN/Inf).
    [[nodiscard]] bool is_finite(std::size_t i) const {
        return points_mm_[i].allFinite();
    }

private:
    std::vector<Eigen::Vector3d> points_mm_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CORE_POINT_CLOUD_HPP
