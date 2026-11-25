#include "sim/defect_injection.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <new>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "cad/mesh_geometry.hpp"
#include "cad/mesh_validation.hpp"

namespace scan_to_cad {

namespace {

constexpr double kPi = 3.14159265358979323846;

struct EdgeRef {
    int a = 0;  // a < b
    int b = 0;
    std::size_t tri = 0;
};

bool edge_less(const EdgeRef& x, const EdgeRef& y) {
    if (x.a != y.a) return x.a < y.a;
    if (x.b != y.b) return x.b < y.b;
    return x.tri < y.tri;
}

// Undirected edges of triangles without a repeated vertex index, sorted.
std::vector<EdgeRef> build_edges(const TriangleMesh& mesh) {
    std::vector<EdgeRef> edges;
    edges.reserve(mesh.triangle_count() * 3);
    for (std::size_t t = 0; t < mesh.triangle_count(); ++t) {
        const auto& tri = mesh.triangle(t);
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2]) {
            continue;
        }
        for (std::size_t e = 0; e < 3; ++e) {
            const int p = tri[e];
            const int q = tri[(e + 1) % 3];
            edges.push_back({std::min(p, q), std::max(p, q), t});
        }
    }
    std::sort(edges.begin(), edges.end(), edge_less);
    return edges;
}

// Patch membership of the defect `spec` (one flag per triangle).
Status build_patch(const TriangleMesh& mesh, const std::vector<EdgeRef>& edges,
                   const DefectSpec& spec, const Eigen::Vector3d& n_c,
                   std::vector<char>& member) {
    const std::size_t tri_count = mesh.triangle_count();
    member.assign(tri_count, 0);
    std::vector<char> rejected(tri_count, 0);
    const Eigen::Vector3d v0_c = mesh.vertex_mm(
        static_cast<std::size_t>(mesh.triangle(spec.centre_face)[0]));

    std::vector<std::size_t> queue;
    queue.push_back(spec.centre_face);
    member[spec.centre_face] = 1;
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const std::size_t t = queue[head];
        const auto& tri = mesh.triangle(t);
        for (std::size_t e = 0; e < 3; ++e) {
            const int p = tri[e];
            const int q = tri[(e + 1) % 3];
            if (p == q) continue;
            const EdgeRef key{std::min(p, q), std::max(p, q), 0};
            auto it = std::lower_bound(edges.begin(), edges.end(), key,
                                       edge_less);
            for (; it != edges.end() && it->a == key.a && it->b == key.b;
                 ++it) {
                const std::size_t c = it->tri;
                if (member[c] || rejected[c]) continue;

                std::optional<Eigen::Vector3d> n;
                const Status ns = triangle_unit_normal(mesh, c, n);
                if (!ns.is_ok()) return ns;
                bool accept = n.has_value();
                if (accept) {
                    const double cross_norm = n->cross(n_c).stableNorm();
                    const double angle = std::atan2(cross_norm, n->dot(n_c));
                    accept = std::isfinite(angle) &&
                             angle <= spec.coplanarity_angle_tolerance_rad;
                }
                if (accept) {
                    for (const int vi : mesh.triangle(c)) {
                        const Eigen::Vector3d d =
                            mesh.vertex_mm(static_cast<std::size_t>(vi)) - v0_c;
                        const double dist = std::abs(n_c.dot(d));
                        if (!d.allFinite() || !std::isfinite(dist) ||
                            dist > spec.coplanarity_distance_tolerance_mm) {
                            accept = false;
                            break;
                        }
                    }
                }
                if (accept) {
                    member[c] = 1;
                    queue.push_back(c);
                } else {
                    rejected[c] = 1;
                }
            }
        }
    }
    return Status::ok();
}

// Shifted and renormalised Gaussian profile, phi(0) = 1, phi(R) = 0, for
// 0 <= r <= R:
//   phi = (exp(-a) - exp(-b)) / (1 - exp(-b)),  a = r^2/(2 sigma^2),
//                                               b = R^2/(2 sigma^2).
// The numerator is evaluated as exp(-a) * (-expm1(-(b - a))), with
// b - a = 0.5 (R/sigma - r/sigma)(R/sigma + r/sigma). Unlike a difference of
// two expm1 values, which rounds to zero once both terms equal -1, this keeps
// every representable tail value. At r = 0 the numerator and denominator are
// the same expression, so phi = 1 exactly; at r = R, b - a = 0 and phi = +0.
//
// Extremes: if b overflows, exp(-b) = 0 and phi = exp(-a). If 1 - exp(-b) is
// below the smallest normal double (b subnormal or zero) the ratio is no
// longer accurate, and the analytic limit phi = 1 - (r/R)^2 is used.
//
// The accepted range [-4 eps, 1 + 4 eps] is a floating-point roundoff guard
// only (the same rounding bound as point_from_barycentric), not a physical
// range. Accepted values are clamped to [0, 1]; anything else is an error.
Status gaussian_phi(double r, double R, double sigma, double& phi) {
    const double ratio_r = r / sigma;
    const double ratio_R = R / sigma;
    const double a = 0.5 * ratio_r * ratio_r;  // may be +inf
    const double b = 0.5 * ratio_R * ratio_R;  // may be +inf
    double value;
    if (!std::isfinite(b)) {
        value = std::exp(-a);
    } else {
        const double denom = -std::expm1(-b);
        if (!(denom >= DBL_MIN)) {
            const double t = r / R;
            value = 1.0 - t * t;
        } else {
            const double b_minus_a =
                0.5 * (ratio_R - ratio_r) * (ratio_R + ratio_r);
            value = std::exp(-a) * (-std::expm1(-b_minus_a)) / denom;
        }
    }
    if (!std::isfinite(value) || value < -4.0 * DBL_EPSILON ||
        value > 1.0 + 4.0 * DBL_EPSILON) {
        return Status::error("defect profile value is not finite or outside "
                             "[0, 1]");
    }
    phi = std::min(1.0, std::max(0.0, value));
    return Status::ok();
}

Status validate_spec(const TriangleMesh& mesh, const DefectSpec& d,
                     const std::string& label) {
    if (d.profile != DefectProfile::GAUSSIAN &&
        d.profile != DefectProfile::FLAT_POCKET) {
        return Status::error(label + ": invalid profile");
    }
    if (d.centre_face >= mesh.triangle_count()) {
        return Status::error(label + ": centre face out of range");
    }
    if (!std::isfinite(d.amplitude_mm)) {
        return Status::error(label + ": amplitude is not finite");
    }
    if (d.profile == DefectProfile::GAUSSIAN) {
        if (d.amplitude_mm == 0.0) {
            return Status::error(label + ": amplitude must be non-zero");
        }
        if (!std::isfinite(d.sigma_mm) || !(d.sigma_mm > 0.0)) {
            return Status::error(label + ": sigma must be finite and > 0");
        }
    } else if (!(d.amplitude_mm < 0.0)) {
        return Status::error(label +
                             ": FLAT_POCKET amplitude must be negative");
    }
    if (!std::isfinite(d.support_radius_mm) || !(d.support_radius_mm > 0.0)) {
        return Status::error(label +
                             ": support radius must be finite and > 0");
    }
    if (!std::isfinite(d.coplanarity_angle_tolerance_rad) ||
        d.coplanarity_angle_tolerance_rad < 0.0 ||
        !(d.coplanarity_angle_tolerance_rad < 0.5 * kPi)) {
        return Status::error(label +
                             ": coplanarity angle tolerance must be finite "
                             "in [0, pi/2)");
    }
    if (!std::isfinite(d.coplanarity_distance_tolerance_mm) ||
        d.coplanarity_distance_tolerance_mm < 0.0) {
        return Status::error(label +
                             ": coplanarity distance tolerance must be "
                             "finite and >= 0");
    }
    return Status::ok();
}

}  // namespace

Status inject_defects(const TriangleMesh& mesh, const SurfaceSamples& nominal,
                      const std::vector<DefectSpec>& defects,
                      DefectedSurface& out) {
    const std::size_t n = nominal.points.size();
    if (nominal.face_index.size() != n || nominal.barycentric.size() != n) {
        return Status::error("nominal sample arrays have inconsistent sizes");
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (nominal.face_index[i] >= mesh.triangle_count()) {
            return Status::error("sample " + std::to_string(i) +
                                 " has a face index out of range");
        }
    }

    try {
        DefectedSurface result;
        result.defected_cad_mm.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            result.defected_cad_mm.push_back(nominal.points.point_mm(i));
        }
        result.displacement_mm.assign(n, 0.0);
        result.defect_id.assign(n, std::string());

        if (defects.empty()) {
            out = std::move(result);
            return Status::ok();
        }

        MeshValidationReport report;
        const Status vs = validate_mesh(mesh, report);
        if (!vs.is_ok()) return vs;
        if (!report.outward_oriented) {
            return Status::error(
                "defect injection requires an outward-oriented mesh");
        }

        const std::size_t count = defects.size();
        std::set<std::string> ids;
        std::vector<Eigen::Vector3d> centres(count);
        std::vector<Eigen::Vector3d> centre_normals(count);
        for (std::size_t k = 0; k < count; ++k) {
            const DefectSpec& d = defects[k];
            const std::string label = "defect " + std::to_string(k);
            if (d.id.empty()) {
                return Status::error(label + ": id is empty");
            }
            if (!ids.insert(d.id).second) {
                return Status::error(label + ": duplicate id '" + d.id + "'");
            }
            Status s = validate_spec(mesh, d, label);
            if (!s.is_ok()) return s;
            s = point_from_barycentric(mesh, d.centre_face,
                                       d.centre_barycentric, centres[k]);
            if (!s.is_ok()) {
                return Status::error(label + ": centre: " + s.message());
            }
            std::optional<Eigen::Vector3d> nc;
            s = triangle_unit_normal(mesh, d.centre_face, nc);
            if (!s.is_ok()) return s;
            if (!nc.has_value()) {
                return Status::error(label +
                                     ": centre triangle is degenerate");
            }
            centre_normals[k] = *nc;
        }

        const std::vector<EdgeRef> edges = build_edges(mesh);
        std::vector<std::vector<char>> patches(count);
        for (std::size_t k = 0; k < count; ++k) {
            const Status s = build_patch(mesh, edges, defects[k],
                                         centre_normals[k], patches[k]);
            if (!s.is_ok()) return s;
        }

        // Overlap rejection between defects whose patches share a triangle.
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t j = i + 1; j < count; ++j) {
                bool shared = false;
                for (std::size_t t = 0; t < mesh.triangle_count(); ++t) {
                    if (patches[i][t] && patches[j][t]) {
                        shared = true;
                        break;
                    }
                }
                if (!shared) continue;
                const Eigen::Vector3d diff = centres[i] - centres[j];
                const double dist = diff.allFinite() ? diff.stableNorm()
                                                     : HUGE_VAL;
                const double radii = defects[i].support_radius_mm +
                                     defects[j].support_radius_mm;
                if (!std::isfinite(dist) || !std::isfinite(radii) ||
                    dist <= radii) {
                    return Status::error("defects '" + defects[i].id +
                                         "' and '" + defects[j].id +
                                         "' overlap");
                }
            }
        }

        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t face = nominal.face_index[i];
            const Eigen::Vector3d& p = nominal.points.point_mm(i);
            for (std::size_t k = 0; k < count; ++k) {
                if (!patches[k][face]) continue;
                const DefectSpec& d = defects[k];
                const Eigen::Vector3d diff = p - centres[k];
                if (!diff.allFinite()) {
                    return Status::error("sample " + std::to_string(i) +
                                         ": distance to defect centre is not "
                                         "finite");
                }
                const double r = diff.stableNorm();
                if (!std::isfinite(r)) {
                    return Status::error("sample " + std::to_string(i) +
                                         ": distance to defect centre is not "
                                         "finite");
                }
                if (r > d.support_radius_mm) continue;
                if (!result.defect_id[i].empty() ||
                    result.displacement_mm[i] != 0.0) {
                    return Status::error("sample " + std::to_string(i) +
                                         " is covered by more than one "
                                         "defect");
                }

                double phi = 1.0;
                if (d.profile == DefectProfile::GAUSSIAN) {
                    const Status s = gaussian_phi(r, d.support_radius_mm,
                                                  d.sigma_mm, phi);
                    if (!s.is_ok()) return s;
                }
                const double delta = d.amplitude_mm * phi;
                if (!std::isfinite(delta)) {
                    return Status::error("sample " + std::to_string(i) +
                                         ": displacement is not finite");
                }
                if (delta == 0.0) continue;

                std::optional<Eigen::Vector3d> normal;
                const Status s = triangle_unit_normal(mesh, face, normal);
                if (!s.is_ok()) return s;
                if (!normal.has_value()) {
                    return Status::error("sample " + std::to_string(i) +
                                         ": source triangle is degenerate");
                }
                const Eigen::Vector3d displaced = p + delta * (*normal);
                if (!displaced.allFinite()) {
                    return Status::error("sample " + std::to_string(i) +
                                         ": displaced point is not finite");
                }
                result.defected_cad_mm[i] = displaced;
                result.displacement_mm[i] = delta;
                result.defect_id[i] = d.id;
            }
        }

        out = std::move(result);
        return Status::ok();
    } catch (const std::bad_alloc&) {
        return Status::error("out of memory while injecting defects");
    }
}

}  // namespace scan_to_cad
