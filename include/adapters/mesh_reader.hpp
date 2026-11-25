#ifndef SCAN_TO_CAD_ADAPTERS_MESH_READER_HPP
#define SCAN_TO_CAD_ADAPTERS_MESH_READER_HPP

// Mesh reader adapter (SPEC §6.10). This header exposes no Open3D types;
// only the implementation file includes Open3D headers (SPEC §3.2).

#include <array>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

// Reads a triangle mesh through Open3D. The reader is chosen by the file
// extension. Vertices are returned as stored in the file (no unit
// conversion) and triangles as vertex-index triples. Coincident vertices are
// joined only when their facet normals also agree (observed behaviour), so
// the vertex count depends on the file and shared vertex indices are not
// guaranteed. On failure the outputs are left unchanged. Open3D reports
// failure as a boolean only, so no byte offset or line is available.
[[nodiscard]] Status read_triangle_mesh_arrays(
    const std::string& path, std::vector<Eigen::Vector3d>& vertices,
    std::vector<std::array<int, 3>>& triangles);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_MESH_READER_HPP
