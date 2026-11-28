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

Status closest_point_on_triangle(const TriangleMesh& mesh, std::size_t i,
                                 const Eigen::Vector3d& p_mm,
                                 Eigen::Vector3d& closest_mm,
                                 TriangleRegion& region) {
    Eigen::Vector3d cross;
    Status s = cross_of(mesh, i, cross);
    if (!s.is_ok()) {
        return s;
    }
    if (!p_mm.allFinite()) {
        return Status::error("query point is not finite");
    }
    const TriangleMesh::Triangle& t = mesh.triangle(i);
    if (has_repeated_index(t) || is_zero(cross)) {
        return Status::error("triangle " + std::to_string(i) +
                             " is degenerate; closest point is not defined");
    }

    // Region classification by the Voronoi regions of the triangle features
    // (Ericson, Real-Time Collision Detection, 5.1.5), evaluated in double.
    const Eigen::Vector3d& a = mesh.vertex_mm(static_cast<std::size_t>(t[0]));
    const Eigen::Vector3d& b = mesh.vertex_mm(static_cast<std::size_t>(t[1]));
    const Eigen::Vector3d& c = mesh.vertex_mm(static_cast<std::size_t>(t[2]));
    const Eigen::Vector3d ab = b - a;
    const Eigen::Vector3d ac = c - a;

    Eigen::Vector3d q;
    TriangleRegion r;

    const Eigen::Vector3d ap = p_mm - a;
    const double d1 = ab.dot(ap);
    const double d2 = ac.dot(ap);
    const Eigen::Vector3d bp = p_mm - b;
    const double d3 = ab.dot(bp);
    const double d4 = ac.dot(bp);
    const Eigen::Vector3d cp = p_mm - c;
    const double d5 = ab.dot(cp);
    const double d6 = ac.dot(cp);
    const double vc = d1 * d4 - d3 * d2;
    const double vb = d5 * d2 - d1 * d6;
    const double va = d3 * d6 - d5 * d4;

    if (d1 <= 0.0 && d2 <= 0.0) {
        q = a;
        r = TriangleRegion::Vertex0;
    } else if (d3 >= 0.0 && d4 <= d3) {
        q = b;
        r = TriangleRegion::Vertex1;
    } else if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        q = a + ab * (d1 / (d1 - d3));
        r = TriangleRegion::Edge01;
    } else if (d6 >= 0.0 && d5 <= d6) {
        q = c;
        r = TriangleRegion::Vertex2;
    } else if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        q = a + ac * (d2 / (d2 - d6));
        r = TriangleRegion::Edge20;
    } else if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        q = b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
        r = TriangleRegion::Edge12;
    } else {
        // The query projects into the interior: orthogonal projection onto
        // the triangle plane, q = p - n (n . (p - a)) / |n|^2, n = ab x ac.
        // This equals a + v ab + w ac with v = vb / (va + vb + vc) and
        // w = vc / (va + vb + vc), since va + vb + vc = |ab|^2 |ac|^2 -
        // (ab . ac)^2 = |n|^2 (Lagrange identity). The projection form is
        // used because that sum is a difference of fourth-power products
        // and loses its significant digits on thin slivers, whereas |n|^2
        // follows from the cross product.
        const double n2 = cross.squaredNorm();
        if (!std::isfinite(n2) || n2 <= 0.0) {
            return non_finite("triangle normal norm", i);
        }
        q = p_mm - cross * (cross.dot(ap) / n2);
        r = TriangleRegion::Interior;
    }
    if (!q.allFinite()) {
        return non_finite("closest point", i);
    }
    closest_mm = q;
    region = r;
    return Status::ok();
}

}  // namespace scan_to_cad
