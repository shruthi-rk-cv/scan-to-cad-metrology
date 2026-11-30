#ifndef SCAN_TO_CAD_CAD_TRIANGLE_MESH_HPP
#define SCAN_TO_CAD_CAD_TRIANGLE_MESH_HPP

// Indexed triangle mesh in millimetres (SPEC §2, §4.1, §6.3, §13). Header-only;
// no file I/O.
//
// The mesh stores vertices and vertex-index triples exactly as given. The
// triangle order and the vertex order of the input are preserved, so the
// winding of each triangle is unchanged. Only structural validity is checked
// at construction: non-empty, finite coordinates, indices in range. Mesh
// validation (SPEC §7) is a separate concern and is not performed here.

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

class TriangleMesh {
public:
    using Triangle = std::array<int, 3>;

    // Empty object; only a successful from_arrays() yields a non-empty mesh.
    TriangleMesh() = default;

    // Takes ownership of the arrays; vertices are in millimetres. An empty
    // vertex or triangle array (SPEC §17), a non-finite coordinate, or a
    // triangle index outside [0, vertex_count) is an error. On failure `out`
    // is left unchanged.
    [[nodiscard]] static Status from_arrays(
        std::vector<Eigen::Vector3d> vertices_mm,
        std::vector<Triangle> triangles, TriangleMesh& out) {
        if (vertices_mm.empty()) {
            return Status::error("triangle mesh has no vertices");
        }
        if (triangles.empty()) {
            return Status::error("triangle mesh has no triangles");
        }
        for (std::size_t i = 0; i < vertices_mm.size(); ++i) {
            if (!vertices_mm[i].allFinite()) {
                return Status::error("vertex " + std::to_string(i) +
                                     " has a non-finite coordinate");
            }
        }
        const long long n = static_cast<long long>(vertices_mm.size());
        for (std::size_t t = 0; t < triangles.size(); ++t) {
            for (int k = 0; k < 3; ++k) {
                const long long idx = triangles[t][static_cast<std::size_t>(k)];
                if (idx < 0 || idx >= n) {
                    return Status::error("triangle " + std::to_string(t) +
                                         " has a vertex index out of range");
                }
            }
        }
        out.vertices_mm_ = std::move(vertices_mm);
        out.triangles_ = std::move(triangles);
        return Status::ok();
    }

    [[nodiscard]] std::size_t vertex_count() const {
        return vertices_mm_.size();
    }
    [[nodiscard]] std::size_t triangle_count() const {
        return triangles_.size();
    }

    [[nodiscard]] const std::vector<Eigen::Vector3d>& vertices_mm() const {
        return vertices_mm_;
    }
    [[nodiscard]] const std::vector<Triangle>& triangles() const {
        return triangles_;
    }

    // Vertex at zero-based index i; i must be < vertex_count().
    [[nodiscard]] const Eigen::Vector3d& vertex_mm(std::size_t i) const {
        return vertices_mm_[i];
    }

    // Vertex indices of triangle i; i must be < triangle_count().
    [[nodiscard]] const Triangle& triangle(std::size_t i) const {
        return triangles_[i];
    }

private:
    std::vector<Eigen::Vector3d> vertices_mm_;
    std::vector<Triangle> triangles_;
};

// Identity of a mesh: a 64-bit FNV-1a fingerprint of the vertex count,
// triangle count, vertex coordinate bit patterns and triangle indices, in
// order. Derived data (distance index, pseudonormal cache, deviation results)
// records it so that use with different geometry is detected, including a
// mesh with the same triangle count. Cost is linear in the mesh size. A
// collision between different meshes is possible in principle but not
// expected for non-adversarial data.
[[nodiscard]] inline std::uint64_t mesh_fingerprint(const TriangleMesh& mesh) {
    std::uint64_t h = 1469598103934665603ull;
    const auto mix = [&h](const void* data, std::size_t n) {
        const unsigned char* b = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < n; ++i) {
            h ^= b[i];
            h *= 1099511628211ull;
        }
    };
    const std::uint64_t nv = mesh.vertex_count();
    const std::uint64_t nt = mesh.triangle_count();
    mix(&nv, sizeof nv);
    mix(&nt, sizeof nt);
    for (const Eigen::Vector3d& v : mesh.vertices_mm()) {
        for (int k = 0; k < 3; ++k) {
            const double x = v[k];
            mix(&x, sizeof x);
        }
    }
    for (const TriangleMesh::Triangle& t : mesh.triangles()) {
        for (std::size_t k = 0; k < 3; ++k) {
            const int x = t[k];
            mix(&x, sizeof x);
        }
    }
    return h;
}

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_TRIANGLE_MESH_HPP
