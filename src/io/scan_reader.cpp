#include "io/scan_reader.hpp"

#include <utility>
#include <vector>

#include <Eigen/Core>

#include "adapters/point_cloud_reader.hpp"

namespace scan_to_cad {

Status load_scan(const std::string& path, LengthUnit declared_unit, PointCloud& out) {
    std::vector<Eigen::Vector3d> points;
    Status s = read_point_cloud_arrays(path, points);
    if (!s.is_ok()) return s;
    s = convert_points_to_mm(points, declared_unit);
    if (!s.is_ok()) return Status::error("cannot read point cloud " + path + ": " + s.message());
    PointCloud cloud;
    s = PointCloud::from_points(std::move(points), cloud);
    if (!s.is_ok()) return Status::error("cannot read point cloud " + path + ": " + s.message());
    out = std::move(cloud);
    return Status::ok();
}

}  // namespace scan_to_cad
