// Includes Open3D headers (SPEC §3.2, §6.10).

#include "adapters/mesh_topology.hpp"

#include <exception>

#include <open3d/geometry/TriangleMesh.h>

namespace scan_to_cad {

Status run_open3d_mesh_checks(const std::vector<Eigen::Vector3d>& vertices_mm,
                              const std::vector<std::array<int, 3>>& triangles,
                              Open3dMeshChecks& out) {
    try {
        open3d::geometry::TriangleMesh mesh;
        mesh.vertices_.assign(vertices_mm.begin(), vertices_mm.end());
        mesh.triangles_.reserve(triangles.size());
        for (const auto& t : triangles) {
            mesh.triangles_.emplace_back(t[0], t[1], t[2]);
        }
        Open3dMeshChecks r;
        r.vertex_manifold = mesh.IsVertexManifold();
        r.self_intersecting = mesh.IsSelfIntersecting();
        out = r;
        return Status::ok();
    } catch (const std::exception& e) {
        return Status::error(std::string("Open3D mesh check failed: ") +
                             e.what());
    }
}

}  // namespace scan_to_cad
