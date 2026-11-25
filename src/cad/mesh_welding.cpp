#include "cad/mesh_welding.hpp"

#include <algorithm>
#include <array>
#include <numeric>
#include <vector>

namespace scan_to_cad {

namespace {

// Coordinates are finite (TriangleMesh invariant), so lexicographic double
// comparison is a strict weak order. -0.0 is mapped to +0.0 so that equal
// values share one key.
std::array<double, 3> key_of(const Eigen::Vector3d& v) {
    return {v.x() == 0.0 ? 0.0 : v.x(), v.y() == 0.0 ? 0.0 : v.y(),
            v.z() == 0.0 ? 0.0 : v.z()};
}

}  // namespace

Status weld_vertices_exact(const TriangleMesh& in, TriangleMesh& out,
                           WeldSummary* summary) {
    const std::vector<Eigen::Vector3d>& verts = in.vertices_mm();
    const std::size_t n = verts.size();
    if (n == 0) {
        return Status::error("cannot weld an empty vertex array");
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        const auto ka = key_of(verts[a]);
        const auto kb = key_of(verts[b]);
        if (ka != kb) {
            return ka < kb;
        }
        return a < b;  // lowest input index leads each group
    });

    // representative[i] is the lowest input index with the same coordinates.
    std::vector<std::size_t> representative(n);
    for (std::size_t g = 0; g < n;) {
        std::size_t e = g + 1;
        const auto kg = key_of(verts[order[g]]);
        while (e < n && key_of(verts[order[e]]) == kg) {
            ++e;
        }
        for (std::size_t k = g; k < e; ++k) {
            representative[order[k]] = order[g];
        }
        g = e;
    }

    // New ids in order of first occurrence (the representative is the first).
    std::vector<int> new_id(n, -1);
    std::vector<Eigen::Vector3d> out_vertices;
    for (std::size_t i = 0; i < n; ++i) {
        if (representative[i] == i) {
            new_id[i] = static_cast<int>(out_vertices.size());
            out_vertices.push_back(verts[i]);
        }
    }

    std::vector<TriangleMesh::Triangle> out_triangles;
    out_triangles.reserve(in.triangle_count());
    for (const TriangleMesh::Triangle& t : in.triangles()) {
        TriangleMesh::Triangle w{};
        for (std::size_t k = 0; k < 3; ++k) {
            w[k] = new_id[representative[static_cast<std::size_t>(t[k])]];
        }
        out_triangles.push_back(w);
    }

    const std::size_t out_count = out_vertices.size();
    TriangleMesh welded;
    const Status s = TriangleMesh::from_arrays(std::move(out_vertices),
                                               std::move(out_triangles), welded);
    if (!s.is_ok()) {
        return s;
    }
    out = std::move(welded);
    if (summary != nullptr) {
        summary->input_vertices = n;
        summary->output_vertices = out_count;
    }
    return Status::ok();
}

}  // namespace scan_to_cad
