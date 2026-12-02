#include "cad/mesh_pseudonormals.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <tuple>

#include <Eigen/Geometry>  // Vector3d::cross (defined in the Geometry module)

namespace scan_to_cad {

namespace {

struct EdgeRecord {
    std::size_t lo = 0;       // smaller vertex index of the undirected edge
    std::size_t hi = 0;       // larger vertex index
    std::size_t face = 0;
    std::size_t k = 0;        // edge k of the face (vertices k, (k + 1) % 3)
    bool forward = false;     // the face traverses the edge lo -> hi
};

bool edge_less(const EdgeRecord& a, const EdgeRecord& b) {
    return std::tie(a.lo, a.hi, a.face, a.k) < std::tie(b.lo, b.hi, b.face, b.k);
}

// v / |v| if v is finite and has non-zero norm, std::nullopt otherwise.
std::optional<Eigen::Vector3d> normalized_or_undefined(const Eigen::Vector3d& v) {
    if (!v.allFinite()) {
        return std::nullopt;
    }
    const double n = v.stableNorm();
    if (!std::isfinite(n) || n <= 0.0) {
        return std::nullopt;
    }
    const Eigen::Vector3d u = v / n;
    if (!u.allFinite()) {
        return std::nullopt;
    }
    return u;
}

}  // namespace

Status MeshPseudonormals::build(const TriangleMesh& mesh,
                                const MeshValidationReport& report,
                                MeshPseudonormals& out) {
    if (!report.outward_oriented) {
        return Status::error(
            "pseudonormals: outward orientation is not established by validation");
    }
    if (report.mesh_fingerprint != mesh_fingerprint(mesh)) {
        return Status::error(
            "pseudonormals: validation report was not generated for this mesh");
    }
    const std::size_t nt = mesh.triangle_count();
    const std::size_t nv = mesh.vertex_count();

    std::vector<Eigen::Vector3d> face(nt);
    for (std::size_t f = 0; f < nt; ++f) {
        std::optional<Eigen::Vector3d> n;
        const Status s = triangle_unit_normal(mesh, f, n);
        if (!s.is_ok()) {
            return s;
        }
        if (!n.has_value()) {
            return Status::error("pseudonormals: triangle " + std::to_string(f) +
                                 " is degenerate");
        }
        face[f] = *n;
    }

    // Edge pairing: sorted records, so the result does not depend on any
    // container iteration order.
    std::vector<EdgeRecord> edges;
    edges.reserve(3 * nt);
    for (std::size_t f = 0; f < nt; ++f) {
        const TriangleMesh::Triangle& t = mesh.triangle(f);
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = static_cast<std::size_t>(t[k]);
            const std::size_t b = static_cast<std::size_t>(t[(k + 1) % 3]);
            if (a == b) {
                return Status::error("pseudonormals: triangle " +
                                     std::to_string(f) + " repeats a vertex");
            }
            edges.push_back({std::min(a, b), std::max(a, b), f, k, a < b});
        }
    }
    std::sort(edges.begin(), edges.end(), edge_less);

    std::vector<std::array<std::optional<Eigen::Vector3d>, 3>> edge_normal(nt);
    for (std::size_t i = 0; i < edges.size();) {
        std::size_t j = i;
        while (j < edges.size() && edges[j].lo == edges[i].lo &&
               edges[j].hi == edges[i].hi) {
            ++j;
        }
        if (j - i != 2) {
            return Status::error(
                "pseudonormals: an edge does not belong to exactly two triangles");
        }
        const EdgeRecord& e1 = edges[i];
        const EdgeRecord& e2 = edges[i + 1];
        if (e1.forward == e2.forward) {
            return Status::error(
                "pseudonormals: adjacent triangles are not consistently wound");
        }
        const std::optional<Eigen::Vector3d> n =
            normalized_or_undefined(face[e1.face] + face[e2.face]);
        edge_normal[e1.face][e1.k] = n;
        edge_normal[e2.face][e2.k] = n;
        i = j;
    }

    // Angle-weighted vertex sums, accumulated in triangle order.
    std::vector<Eigen::Vector3d> acc(nv, Eigen::Vector3d::Zero());
    for (std::size_t f = 0; f < nt; ++f) {
        const TriangleMesh::Triangle& t = mesh.triangle(f);
        for (std::size_t j = 0; j < 3; ++j) {
            const std::size_t v = static_cast<std::size_t>(t[j]);
            const Eigen::Vector3d& pv = mesh.vertex_mm(v);
            const Eigen::Vector3d e1 =
                mesh.vertex_mm(static_cast<std::size_t>(t[(j + 1) % 3])) - pv;
            const Eigen::Vector3d e2 =
                mesh.vertex_mm(static_cast<std::size_t>(t[(j + 2) % 3])) - pv;
            const double angle = std::atan2(e1.cross(e2).stableNorm(), e1.dot(e2));
            if (!std::isfinite(angle)) {
                return Status::error("pseudonormals: corner angle of triangle " +
                                     std::to_string(f) + " is not finite");
            }
            acc[v] += angle * face[f];
        }
    }
    std::vector<std::optional<Eigen::Vector3d>> vertex_normal(nv);
    for (std::size_t v = 0; v < nv; ++v) {
        vertex_normal[v] = normalized_or_undefined(acc[v]);
    }

    out.face_ = std::move(face);
    out.edge_ = std::move(edge_normal);
    out.vertex_ = std::move(vertex_normal);
    out.fingerprint_ = mesh_fingerprint(mesh);
    out.built_ = true;
    return Status::ok();
}

Status MeshPseudonormals::normal_for(const TriangleMesh& mesh, std::size_t face,
                                     TriangleRegion region,
                                     Eigen::Vector3d& unit_normal,
                                     NormalSource& source) const {
    if (!built_) {
        return Status::error("pseudonormals: cache is not built");
    }
    if (face >= face_.size() || mesh.triangle_count() != face_.size()) {
        return Status::error("pseudonormals: face index is out of range");
    }
    std::optional<Eigen::Vector3d> n;
    NormalSource src = NormalSource::Face;
    switch (region) {
        case TriangleRegion::Interior:
            n = face_[face];
            src = NormalSource::Face;
            break;
        case TriangleRegion::Edge01:
            n = edge_[face][0];
            src = NormalSource::Edge;
            break;
        case TriangleRegion::Edge12:
            n = edge_[face][1];
            src = NormalSource::Edge;
            break;
        case TriangleRegion::Edge20:
            n = edge_[face][2];
            src = NormalSource::Edge;
            break;
        case TriangleRegion::Vertex0:
        case TriangleRegion::Vertex1:
        case TriangleRegion::Vertex2: {
            const std::size_t corner =
                region == TriangleRegion::Vertex0
                    ? 0
                    : (region == TriangleRegion::Vertex1 ? 1 : 2);
            const std::size_t v =
                static_cast<std::size_t>(mesh.triangle(face)[corner]);
            if (v >= vertex_.size()) {
                return Status::error("pseudonormals: vertex index is out of range");
            }
            n = vertex_[v];
            src = NormalSource::Vertex;
            break;
        }
    }
    if (!n.has_value()) {
        return Status::error("pseudonormals: reference normal is undefined");
    }
    unit_normal = *n;
    source = src;
    return Status::ok();
}

}  // namespace scan_to_cad
