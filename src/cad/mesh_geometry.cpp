#include "cad/mesh_geometry.hpp"

#include <cmath>
#include <string>

#include <Eigen/Geometry>

namespace scan_to_cad {

namespace {

Status non_finite(const char* what, std::size_t i) {
    return Status::error(std::string(what) + " is not finite for triangle " +
                         std::to_string(i));
}

Status check_index(const TriangleMesh& mesh, std::size_t i) {
    if (i >= mesh.triangle_count()) {
        return Status::error("triangle index " + std::to_string(i) +
                             " is out of range");
    }
    return Status::ok();
}

bool has_repeated_index(const TriangleMesh::Triangle& t) {
    return t[0] == t[1] || t[1] == t[2] || t[0] == t[2];
}

// Edge-vector cross product in mm^2; error if any intermediate overflows.
Status cross_of(const TriangleMesh& mesh, std::size_t i,
                Eigen::Vector3d& cross) {
    Status s = check_index(mesh, i);
    if (!s.is_ok()) {
        return s;
    }
    const TriangleMesh::Triangle& t = mesh.triangle(i);
    const Eigen::Vector3d& v0 = mesh.vertex_mm(static_cast<std::size_t>(t[0]));
    const Eigen::Vector3d e1 = mesh.vertex_mm(static_cast<std::size_t>(t[1])) - v0;
    const Eigen::Vector3d e2 = mesh.vertex_mm(static_cast<std::size_t>(t[2])) - v0;
    if (!e1.allFinite() || !e2.allFinite()) {
        return non_finite("edge vector", i);
    }
    const Eigen::Vector3d c = e1.cross(e2);
    if (!c.allFinite()) {
        return non_finite("edge cross product", i);
    }
    cross = c;
    return Status::ok();
}

bool is_zero(const Eigen::Vector3d& c) {
    return c.x() == 0.0 && c.y() == 0.0 && c.z() == 0.0;
}

}  // namespace

Status is_degenerate_triangle(const TriangleMesh& mesh, std::size_t i,
                              bool& degenerate) {
    Eigen::Vector3d c;
    const Status s = cross_of(mesh, i, c);
    if (!s.is_ok()) {
        return s;
    }
    degenerate = has_repeated_index(mesh.triangle(i)) || is_zero(c);
    return Status::ok();
}

Status triangle_area_mm2(const TriangleMesh& mesh, std::size_t i,
                         double& area_mm2) {
    Eigen::Vector3d c;
    Status s = cross_of(mesh, i, c);
    if (!s.is_ok()) {
        return s;
    }
    // stableNorm rescales internally, so it does not overflow when the
    // squared components would.
    const double a = 0.5 * c.stableNorm();
    if (!std::isfinite(a)) {
        return non_finite("area", i);
    }
    area_mm2 = a;
    return Status::ok();
}

Status triangle_unit_normal(const TriangleMesh& mesh, std::size_t i,
                            std::optional<Eigen::Vector3d>& normal) {
    Eigen::Vector3d c;
    const Status s = cross_of(mesh, i, c);
    if (!s.is_ok()) {
        return s;
    }
    if (has_repeated_index(mesh.triangle(i)) || is_zero(c)) {
        normal = std::nullopt;
        return Status::ok();
    }
    const Eigen::Vector3d n = c / c.stableNorm();
    if (!n.allFinite()) {
        return non_finite("unit normal", i);
    }
    normal = n;
    return Status::ok();
}

Status total_area_mm2(const TriangleMesh& mesh, double& area_mm2) {
    double sum = 0.0;
    for (std::size_t i = 0; i < mesh.triangle_count(); ++i) {
        double a = 0.0;
        const Status s = triangle_area_mm2(mesh, i, a);
        if (!s.is_ok()) {
            return s;
        }
        sum += a;
    }
    if (!std::isfinite(sum)) {
        return Status::error("total surface area is not finite");
    }
    area_mm2 = sum;
    return Status::ok();
}

Status signed_volume_mm3(const TriangleMesh& mesh,
                         const std::vector<std::size_t>& triangle_indices,
                         double& volume_mm3) {
    double sum = 0.0;
    for (const std::size_t i : triangle_indices) {
        const Status s = check_index(mesh, i);
        if (!s.is_ok()) {
            return s;
        }
        const TriangleMesh::Triangle& t = mesh.triangle(i);
        const Eigen::Vector3d& a = mesh.vertex_mm(static_cast<std::size_t>(t[0]));
        const Eigen::Vector3d& b = mesh.vertex_mm(static_cast<std::size_t>(t[1]));
        const Eigen::Vector3d& c = mesh.vertex_mm(static_cast<std::size_t>(t[2]));
        sum += a.dot(b.cross(c));
        if (!std::isfinite(sum)) {
            return Status::error("signed volume is not finite (triangle " +
                                 std::to_string(i) + ")");
        }
    }
    volume_mm3 = sum / 6.0;
    return Status::ok();
}

Status signed_volume_mm3(const TriangleMesh& mesh, double& volume_mm3) {
    std::vector<std::size_t> all(mesh.triangle_count());
    for (std::size_t i = 0; i < all.size(); ++i) {
        all[i] = i;
    }
    return signed_volume_mm3(mesh, all, volume_mm3);
}

Status mesh_bounds(const TriangleMesh& mesh, MeshBounds& bounds) {
    if (mesh.vertex_count() == 0) {
        return Status::error("mesh has no vertices");
    }
    Eigen::Vector3d lo = mesh.vertex_mm(0);
    Eigen::Vector3d hi = lo;
    for (std::size_t i = 1; i < mesh.vertex_count(); ++i) {
        lo = lo.cwiseMin(mesh.vertex_mm(i));
        hi = hi.cwiseMax(mesh.vertex_mm(i));
    }
    const Eigen::Vector3d ext = hi - lo;
    if (!lo.allFinite() || !hi.allFinite() || !ext.allFinite()) {
        return Status::error("mesh bounds are not finite");
    }
    bounds.min_mm = lo;
    bounds.max_mm = hi;
    bounds.extent_mm = ext;
    return Status::ok();
}

}  // namespace scan_to_cad
