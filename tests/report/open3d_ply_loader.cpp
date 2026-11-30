#include "open3d_ply_loader.hpp"

#include <open3d/geometry/PointCloud.h>
#include <open3d/io/PointCloudIO.h>

namespace report_test {

bool load_ply_with_open3d(const std::string& path,
                          std::vector<Eigen::Vector3d>& points,
                          std::vector<Eigen::Vector3d>& colors) {
    open3d::geometry::PointCloud cloud;
    if (!open3d::io::ReadPointCloud(path, cloud)) {
        return false;
    }
    if (!cloud.HasColors() || cloud.colors_.size() != cloud.points_.size()) {
        return false;
    }
    points = cloud.points_;
    colors = cloud.colors_;
    return true;
}

}  // namespace report_test
