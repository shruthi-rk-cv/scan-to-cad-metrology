#include "io/stl_loader.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <filesystem>
#include <system_error>
#include <vector>

#include "adapters/mesh_reader.hpp"
#include "cad/mesh_welding.hpp"

namespace scan_to_cad {

namespace {

bool has_stl_extension(const std::filesystem::path& p) {
    std::string ext = p.extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return ext == ".stl";
}

Status with_path(const Status& s, const std::string& path) {
    return Status::error(s.message() + " (" + path + ")");
}

}  // namespace

Status load_stl(const std::string& path, LengthUnit declared_unit,
                TriangleMesh& out) {
    double factor = 0.0;
    const Status unit_status = length_unit_to_mm_factor(declared_unit, factor);
    if (!unit_status.is_ok()) {
        return with_path(unit_status, path);
    }

    const std::filesystem::path fs_path(path);
    std::error_code ec;
    if (!std::filesystem::is_regular_file(fs_path, ec)) {
        return Status::error("STL file is missing or not a regular file: " +
                             path);
    }
    if (!has_stl_extension(fs_path)) {
        return Status::error("file does not have a .stl extension: " + path);
    }
    const auto size = std::filesystem::file_size(fs_path, ec);
    if (ec) {
        return Status::error("cannot determine STL file size: " + path);
    }
    if (size == 0) {
        return Status::error("STL file is empty: " + path);
    }

    std::vector<Eigen::Vector3d> vertices;
    std::vector<std::array<int, 3>> triangles;
    Status s = read_triangle_mesh_arrays(path, vertices, triangles);
    if (!s.is_ok()) {
        return s;
    }

    s = convert_points_to_mm(vertices, declared_unit);
    if (!s.is_ok()) {
        return with_path(s, path);
    }

    TriangleMesh mesh;
    s = TriangleMesh::from_arrays(std::move(vertices), std::move(triangles),
                                  mesh);
    if (!s.is_ok()) {
        return with_path(s, path);
    }
    // Open3D keeps coincident vertices apart when their facet normals differ;
    // weld them by exact coordinate (SPEC §4.1, §7).
    TriangleMesh welded;
    s = weld_vertices_exact(mesh, welded);
    if (!s.is_ok()) {
        return with_path(s, path);
    }
    out = std::move(welded);
    return Status::ok();
}

}  // namespace scan_to_cad
