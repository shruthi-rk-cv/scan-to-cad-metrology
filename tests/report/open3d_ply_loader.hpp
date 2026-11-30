#ifndef SCAN_TO_CAD_TESTS_REPORT_OPEN3D_PLY_LOADER_HPP
#define SCAN_TO_CAD_TESTS_REPORT_OPEN3D_PLY_LOADER_HPP

// Test-only helper: loads a PLY with the installed Open3D and returns plain
// Eigen data. It exists solely to confirm that the colored heatmap PLY loads
// in Open3D (SPEC §22 item 11). It is test code, is not linked into any
// production library, and the production report module does not use Open3D.

#include <string>
#include <vector>

#include <Eigen/Core>

namespace report_test {

// Returns false when Open3D cannot read the file or the cloud has no colors.
// Colors are returned as Open3D stores them, in [0, 1].
[[nodiscard]] bool load_ply_with_open3d(const std::string& path,
                                        std::vector<Eigen::Vector3d>& points,
                                        std::vector<Eigen::Vector3d>& colors);

}  // namespace report_test

#endif  // SCAN_TO_CAD_TESTS_REPORT_OPEN3D_PLY_LOADER_HPP
