#include "cad/mesh_validation.hpp"

#include <algorithm>
#include <array>
#include <tuple>

#include "adapters/mesh_topology.hpp"

namespace scan_to_cad {

namespace {

struct EdgeRecord {
    int lo;
    int hi;
    std::size_t triangle;
    bool forward;  // traversed lo -> hi
};

bool edge_less(const EdgeRecord& a, const EdgeRecord& b) {
    return std::tie(a.lo, a.hi, a.triangle, a.forward) <
           std::tie(b.lo, b.hi, b.triangle, b.forward);
}

struct EdgeGroup {
    std::size_t begin;
    std::size_t end;
};

class DisjointSets {
public:
    explicit DisjointSets(std::size_t n) : parent_(n) {
        for (std::size_t i = 0; i < n; ++i) {
            parent_[i] = i;
        }
    }
    std::size_t find(std::size_t x) {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }
    void unite(std::size_t a, std::size_t b) {
        a = find(a);
        b = find(b);
        if (a != b) {
            parent_[std::max(a, b)] = std::min(a, b);
        }
    }

private:
    std::vector<std::size_t> parent_;
};

CheckResult to_result(bool ok) { return ok ? CheckResult::Pass : CheckResult::Fail; }

}  // namespace

Status validate_mesh(const TriangleMesh& mesh, MeshValidationReport& report) {
    MeshValidationReport r;
    r.vertex_count = mesh.vertex_count();
    r.triangle_count = mesh.triangle_count();
    r.mesh_fingerprint = scan_to_cad::mesh_fingerprint(mesh);
    const std::size_t nt = mesh.triangle_count();

    // Structural degeneracies.
    std::vector<bool> repeated(nt, false);
    for (std::size_t i = 0; i < nt; ++i) {
        const TriangleMesh::Triangle& t = mesh.triangle(i);
        repeated[i] = t[0] == t[1] || t[1] == t[2] || t[0] == t[2];
        bool degenerate = false;
        Status s = is_degenerate_triangle(mesh, i, degenerate);
        if (!s.is_ok()) {
            return s;
        }
        r.repeated_index_triangle_count += repeated[i] ? 1 : 0;
        r.zero_area_triangle_count += degenerate ? 1 : 0;
    }

    // Geometry of the whole mesh.
    Status s = total_area_mm2(mesh, r.total_area_mm2);
    if (!s.is_ok()) {
        return s;
    }
    s = signed_volume_mm3(mesh, r.signed_volume_mm3);
    if (!s.is_ok()) {
        return s;
    }
    s = mesh_bounds(mesh, r.bounds);
    if (!s.is_ok()) {
        return s;
    }

    // Undirected edges, sorted so that the result does not depend on any
    // container iteration order.
    std::vector<EdgeRecord> edges;
    edges.reserve(3 * nt);
    for (std::size_t i = 0; i < nt; ++i) {
        if (repeated[i]) {
            continue;
        }
        const TriangleMesh::Triangle& t = mesh.triangle(i);
        for (std::size_t k = 0; k < 3; ++k) {
            const int a = t[k];
            const int b = t[(k + 1) % 3];
            edges.push_back({std::min(a, b), std::max(a, b), i, a < b});
        }
    }
    std::sort(edges.begin(), edges.end(), edge_less);

    std::vector<EdgeGroup> groups;
    DisjointSets sets(nt);
    for (std::size_t g = 0; g < edges.size();) {
        std::size_t e = g + 1;
        while (e < edges.size() && edges[e].lo == edges[g].lo &&
               edges[e].hi == edges[g].hi) {
            ++e;
        }
        const std::size_t n = e - g;
        groups.push_back({g, e});
        if (n == 1) {
            ++r.boundary_edge_count;
        } else if (n == 2) {
            if (edges[g].forward == edges[g + 1].forward) {
                ++r.inconsistent_edge_count;
            }
        } else {
            ++r.non_manifold_edge_count;
        }
        for (std::size_t k = g + 1; k < e; ++k) {
            sets.unite(edges[g].triangle, edges[k].triangle);
        }
        g = e;
    }

    // Edge-connected components of the triangles that have edges.
    std::vector<std::size_t> shell_of(nt, nt);  // root -> shell index
    std::vector<std::vector<std::size_t>> shell_triangles;
    for (std::size_t i = 0; i < nt; ++i) {
        if (repeated[i]) {
            continue;
        }
        const std::size_t root = sets.find(i);
        if (shell_of[root] == nt) {
            shell_of[root] = shell_triangles.size();
            shell_triangles.emplace_back();
        }
        shell_triangles[shell_of[root]].push_back(i);
    }
    r.shells.resize(shell_triangles.size());
    for (std::size_t k = 0; k < shell_triangles.size(); ++k) {
        r.shells[k].triangle_count = shell_triangles[k].size();
        r.shells[k].closed = true;
    }
    for (const EdgeGroup& g : groups) {
        if (g.end - g.begin != 2) {
            r.shells[shell_of[sets.find(edges[g.begin].triangle)]].closed = false;
        }
    }
    for (std::size_t k = 0; k < r.shells.size(); ++k) {
        s = signed_volume_mm3(mesh, shell_triangles[k],
                              r.shells[k].signed_volume_mm3);
        if (!s.is_ok()) {
            return s;
        }
    }
    r.component_count = r.shells.size();

    // Checks delegated to Open3D. They describe the complete mesh only, so
    // they are skipped (NotEvaluated) when any degenerate triangle is
    // present; a subset result is never reported for the whole mesh.
    if (r.zero_area_triangle_count > 0) {
        r.warnings.push_back(
            "Open3D vertex-manifold and self-intersection checks skipped: "
            "mesh contains degenerate triangles");
    } else {
        Open3dMeshChecks o3d;
        const Status ds =
            run_open3d_mesh_checks(mesh.vertices_mm(), mesh.triangles(), o3d);
        if (ds.is_ok()) {
            r.vertex_manifold = to_result(o3d.vertex_manifold);
            r.self_intersection = to_result(!o3d.self_intersecting);
        } else {
            r.warnings.push_back(ds.message());
        }
    }

    r.watertight = r.boundary_edge_count == 0 &&
                   r.non_manifold_edge_count == 0 &&
                   r.vertex_manifold == CheckResult::Pass &&
                   r.self_intersection == CheckResult::Pass;
    r.orientation_consistent =
        r.inconsistent_edge_count == 0 && r.non_manifold_edge_count == 0;
    r.outward_oriented = r.watertight && r.orientation_consistent &&
                         !r.shells.empty() &&
                         std::all_of(r.shells.begin(), r.shells.end(),
                                     [](const ShellInfo& sh) {
                                         return sh.closed &&
                                                sh.signed_volume_mm3 > 0.0;
                                     });
    r.topology_prerequisites_met =
        r.component_count == 1 && r.watertight && r.orientation_consistent &&
        r.outward_oriented && r.zero_area_triangle_count == 0;
    r.signed_distance_eligible = r.topology_prerequisites_met &&
                                 r.shell_nesting == CheckResult::Pass &&
                                 r.sign_verification == CheckResult::Pass;

    auto warn = [&](bool failed, const std::string& text) {
        if (failed) {
            r.warnings.push_back(text);
        }
    };
    warn(r.zero_area_triangle_count > 0, "zero-area triangles present");
    warn(r.boundary_edge_count > 0, "boundary edges present");
    warn(r.non_manifold_edge_count > 0, "non-manifold edges present");
    warn(r.inconsistent_edge_count > 0, "inconsistent orientation");
    warn(r.vertex_manifold == CheckResult::Fail, "non-manifold vertices present");
    warn(r.self_intersection == CheckResult::Fail, "mesh is self-intersecting");
    warn(r.component_count != 1, "mesh is not a single shell");
    warn(!r.outward_oriented, "outward orientation is not established");
    warn(true, "shell nesting not evaluated");
    warn(true, "signed-distance sign verification not evaluated");

    report = std::move(r);
    return Status::ok();
}

}  // namespace scan_to_cad
