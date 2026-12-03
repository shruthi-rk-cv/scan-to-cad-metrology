#include "cad/surface_sampling.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <string>

#include "cad/mesh_geometry.hpp"
#include "core/rng.hpp"

namespace scan_to_cad {

namespace {

// Floating-point safeguard: rounding bound for the barycentric sum (SPEC §13),
// not a geometric or manufacturing tolerance; derivation in the header.
constexpr double kSumBound = 4.0 * std::numeric_limits<double>::epsilon();

Eigen::Vector3d combine(const TriangleMesh& mesh, std::size_t face,
                        const Barycentric& b) {
    const TriangleMesh::Triangle& t = mesh.triangle(face);
    return b.w * mesh.vertex_mm(static_cast<std::size_t>(t[0])) +
           b.u * mesh.vertex_mm(static_cast<std::size_t>(t[1])) +
           b.v * mesh.vertex_mm(static_cast<std::size_t>(t[2]));
}

// Cumulative areas; cumulative[i] = area of triangles 0..i. Also reports the
// last triangle with positive area and the number of zero-area triangles.
Status build_cumulative_areas(const TriangleMesh& mesh,
                              std::vector<double>& cumulative,
                              std::size_t& last_positive,
                              std::size_t& zero_count) {
    cumulative.assign(mesh.triangle_count(), 0.0);
    double sum = 0.0;
    zero_count = 0;
    bool any_positive = false;
    for (std::size_t i = 0; i < mesh.triangle_count(); ++i) {
        double a = 0.0;
        const Status s = triangle_area_mm2(mesh, i, a);
        if (!s.is_ok()) {
            return s;
        }
        if (a == 0.0) {
            ++zero_count;
        } else {
            const double next = sum + a;
            if (!std::isfinite(next)) {
                return Status::error(
                    "cumulative surface area is not finite at triangle " +
                    std::to_string(i));
            }
            if (!(next > sum)) {
                return Status::error(
                    "triangle " + std::to_string(i) +
                    " has positive area but does not increase the "
                    "cumulative area in double precision; it would receive "
                    "zero selection probability");
            }
            sum = next;
            last_positive = i;
            any_positive = true;
        }
        cumulative[i] = sum;
    }
    if (!any_positive) {
        return Status::error("total surface area is zero");
    }
    return Status::ok();
}

}  // namespace

Status point_from_barycentric(const TriangleMesh& mesh, std::size_t face,
                              const Barycentric& b, Eigen::Vector3d& point_mm) {
    if (face >= mesh.triangle_count()) {
        return Status::error("triangle index " + std::to_string(face) +
                             " is out of range");
    }
    if (!std::isfinite(b.u) || !std::isfinite(b.v) || !std::isfinite(b.w)) {
        return Status::error("barycentric coordinates are not finite");
    }
    if (b.u < 0.0 || b.v < 0.0 || b.w < 0.0) {
        return Status::error("barycentric coordinates must be nonnegative");
    }
    if (std::abs(b.u + b.v + b.w - 1.0) > kSumBound) {
        return Status::error("barycentric coordinates do not sum to one");
    }
    const Eigen::Vector3d p = combine(mesh, face, b);
    if (!p.allFinite()) {
        return Status::error("barycentric point is not finite");
    }
    point_mm = p;
    return Status::ok();
}

Status sample_surface(const TriangleMesh& mesh, std::size_t sample_count,
                      std::uint64_t seed, SurfaceSamples& out) {
    if (sample_count == 0) {
        return Status::error("sample count must be positive");
    }
    if (mesh.triangle_count() == 0) {
        return Status::error("triangle mesh is empty");
    }

    try {
        std::vector<double> cumulative;
        std::size_t last_positive = 0;
        std::size_t zero_count = 0;
        const Status s =
            build_cumulative_areas(mesh, cumulative, last_positive, zero_count);
        if (!s.is_ok()) {
            return s;
        }
        const double total = cumulative.back();

        std::vector<Eigen::Vector3d> points;
        std::vector<std::size_t> faces;
        std::vector<Barycentric> coords;
        if (sample_count > points.max_size() ||
            sample_count > faces.max_size() ||
            sample_count > coords.max_size()) {
            return Status::error("sample count is too large to store");
        }
        points.reserve(sample_count);
        faces.reserve(sample_count);
        coords.reserve(sample_count);

        SeededRng rng(seed);
        for (std::size_t k = 0; k < sample_count; ++k) {
            const double target = rng.uniform_01() * total;
            const auto it =
                std::upper_bound(cumulative.begin(), cumulative.end(), target);
            // Rounding of target may reach total; use the last positive-area
            // triangle then. A zero-area triangle is never selected.
            const std::size_t face =
                it == cumulative.end()
                    ? last_positive
                    : static_cast<std::size_t>(it - cumulative.begin());

            const double r1 = rng.uniform_01();
            const double r2 = rng.uniform_01();
            const double root = std::sqrt(r1);
            Barycentric b;
            b.u = root * (1.0 - r2);
            b.v = root - b.u;
            b.w = 1.0 - root;

            const Eigen::Vector3d p = combine(mesh, face, b);
            if (!p.allFinite()) {
                return Status::error("sampled point " + std::to_string(k) +
                                     " is not finite");
            }
            points.push_back(p);
            faces.push_back(face);
            coords.push_back(b);
        }

        PointCloud cloud;
        const Status ps = PointCloud::from_points(std::move(points), cloud);
        if (!ps.is_ok()) {
            return ps;
        }
        out.points = std::move(cloud);
        out.face_index = std::move(faces);
        out.barycentric = std::move(coords);
        out.seed = seed;
        out.zero_area_triangle_count = zero_count;
        out.total_area_mm2 = total;
        return Status::ok();
    } catch (const std::bad_alloc&) {
        return Status::error("out of memory while sampling the surface");
    }
}

}  // namespace scan_to_cad
