// The only translation unit in the mesh path that includes Open3D headers
// (SPEC §3.2, §6.10).

#include "adapters/mesh_reader.hpp"

#include <open3d/geometry/TriangleMesh.h>
#include <open3d/io/TriangleMeshIO.h>

namespace scan_to_cad {

Status read_triangle_mesh_arrays(const std::string& path,
                                 std::vector<Eigen::Vector3d>& vertices,
                                 std::vector<std::array<int, 3>>& triangles) {
    open3d::geometry::TriangleMesh mesh;
    open3d::io::ReadTriangleMeshOptions options;
    options.enable_post_processing = false;
    options.print_progress = false;
    if (!open3d::io::ReadTriangleMesh(path, mesh, options)) {
        return Status::error("Open3D could not read triangle mesh: " + path);
    }

    std::vector<Eigen::Vector3d> v(mesh.vertices_.begin(),
                                   mesh.vertices_.end());
    std::vector<std::array<int, 3>> t;
    t.reserve(mesh.triangles_.size());
    for (const Eigen::Vector3i& tri : mesh.triangles_) {
        t.push_back({tri[0], tri[1], tri[2]});
    }
    vertices = std::move(v);
    triangles = std::move(t);
    return Status::ok();
}

}  // namespace scan_to_cad
