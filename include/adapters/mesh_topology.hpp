#ifndef SCAN_TO_CAD_ADAPTERS_MESH_TOPOLOGY_HPP
#define SCAN_TO_CAD_ADAPTERS_MESH_TOPOLOGY_HPP

// Open3D mesh checks (SPEC §6.10, §7). This header exposes no Open3D types;
// only the implementation file includes Open3D headers (SPEC §3.2).

#include <array>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

struct Open3dMeshChecks {
    // Open3D TriangleMesh::IsVertexManifold(): every vertex star is
    // edge-manifold and edge-connected.
    bool vertex_manifold = false;
    // Open3D TriangleMesh::IsSelfIntersecting(): pairwise triangle test.
    // Cost is quadratic in the triangle count.
    bool self_intersecting = false;
};

// Runs the Open3D checks on the given indexed mesh. Indices must be in range.
// An Open3D failure (exception) is reported as an error and `out` is left
// unchanged; the caller must then treat both checks as not evaluated.
[[nodiscard]] Status run_open3d_mesh_checks(
    const std::vector<Eigen::Vector3d>& vertices_mm,
    const std::vector<std::array<int, 3>>& triangles, Open3dMeshChecks& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_MESH_TOPOLOGY_HPP
