// Area-weighted CAD surface sampling (SPEC §6.3, §7 step 6, §14, §15.1)
// through the production functions of cad/surface_sampling.hpp. All seeds
// are fixed literals; std::random_device is not used.
//
// Deterministic bounds (SPEC §15.1): c = 100, eps = DBL_EPSILON, s = maximum
// coordinate magnitude of the fixture in mm (40 mm for the box fixture).
//
// Statistical fixtures. The bound on each count or mean is 5 standard errors
// of the ideal distribution; the safety factor is bound / observed residual.
// Observed residuals are recorded by the tests as XML properties
// (--gtest_output=xml) and were copied here from the project toolchain.
//
//   fixture                                  statistic            bound     observed  factor
//   box 40x25x10, seed 101, N = 100000       worst face count     1 (its    0.428     2.3
//     (per-face bound 5*sqrt(N p (1-p)))     residual / bound     own bound)
//   triangle 10-10-10 right, seed 202, N = 100000
//     4 equal-area sub-regions               max |count - N/4|    684.7     139       4.9
//     mean of u, v, w (SE sqrt(1/18/N))      max |mean - 1/3|     3.727e-3  9.943e-4  3.7
//   box, seed 101, N = 20000 (deterministic bounds, c = 100, s = 40 mm)
//     |u+v+w-1|                              max                  2.2e-14   1.110e-16 200
//     distance to face plane                 max, mm              8.9e-13   7.105e-15 125
//
// These are numerical-test bounds only and unrelated to any manufacturing
// tolerance (SPEC §12).

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "cad/mesh_geometry.hpp"
#include "cad/surface_sampling.hpp"
#include "test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::Barycentric;
using scan_to_cad::Status;
using scan_to_cad::SurfaceSamples;
using scan_to_cad::point_from_barycentric;
using scan_to_cad::sample_surface;

constexpr std::uint64_t kSeedBox = 101;
constexpr std::uint64_t kSeedTriangle = 202;
constexpr std::size_t kStatN = 100000;

// 40 x 25 x 10 mm box from the unit-cube fixture topology.
TriangleMesh box_40_25_10() {
    std::vector<Vector3d> v = cube_vertices();
    for (Vector3d& p : v) {
        p = Vector3d(p.x() * 40.0, p.y() * 25.0, p.z() * 10.0);
    }
    return make_mesh(std::move(v), cube_triangles());
}

TriangleMesh single_triangle() {
    return make_mesh({Vector3d(0, 0, 0), Vector3d(10, 0, 0), Vector3d(0, 10, 0)},
                     {{0, 1, 2}});
}

SurfaceSamples sample_ok(const TriangleMesh& m, std::size_t n,
                         std::uint64_t seed) {
    SurfaceSamples s;
    const Status st = sample_surface(m, n, seed, s);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return s;
}

std::string sci(double x) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.3e", x);
    return buf;
}

bool same_samples(const SurfaceSamples& a, const SurfaceSamples& b) {
    if (a.points.size() != b.points.size() || a.face_index != b.face_index) {
        return false;
    }
    for (std::size_t i = 0; i < a.points.size(); ++i) {
        if (a.points.point_mm(i) != b.points.point_mm(i) ||
            a.barycentric[i].u != b.barycentric[i].u ||
            a.barycentric[i].v != b.barycentric[i].v ||
            a.barycentric[i].w != b.barycentric[i].w) {
            return false;
        }
    }
    return true;
}

// ---- requested count -------------------------------------------------------

TEST(SurfaceSampling, ReturnsRequestedCountInEveryArray) {
    const TriangleMesh m = box_40_25_10();
    for (const std::size_t n : {std::size_t{1}, std::size_t{7}, std::size_t{1000}}) {
        const SurfaceSamples s = sample_ok(m, n, kSeedBox);
        EXPECT_EQ(s.points.size(), n);
        EXPECT_EQ(s.face_index.size(), n);
        EXPECT_EQ(s.barycentric.size(), n);
        EXPECT_EQ(s.seed, kSeedBox);
        EXPECT_EQ(s.zero_area_triangle_count, 0u);
        EXPECT_NEAR(s.total_area_mm2, 2.0 * (1000.0 + 400.0 + 250.0),
                    area_bound_mm2(40.0));
    }
}

// ---- reproducibility -------------------------------------------------------

TEST(SurfaceSampling, SameSeedGivesIdenticalSamples) {
    const TriangleMesh m = box_40_25_10();
    EXPECT_TRUE(same_samples(sample_ok(m, 500, 7), sample_ok(m, 500, 7)));
}

TEST(SurfaceSampling, DifferentSeedGivesDifferentSamples) {
    const TriangleMesh m = box_40_25_10();
    EXPECT_FALSE(same_samples(sample_ok(m, 500, 7), sample_ok(m, 500, 8)));
}

TEST(SurfaceSampling, ShorterRunIsPrefixOfLongerRun) {
    const TriangleMesh m = box_40_25_10();
    const SurfaceSamples a = sample_ok(m, 200, 9);
    const SurfaceSamples b = sample_ok(m, 50, 9);
    ASSERT_EQ(b.points.size(), 50u);
    for (std::size_t i = 0; i < 50; ++i) {
        EXPECT_EQ(a.face_index[i], b.face_index[i]);
        EXPECT_EQ(a.points.point_mm(i), b.points.point_mm(i));
        EXPECT_EQ(a.barycentric[i].u, b.barycentric[i].u);
    }
}

// ---- barycentric validity and surface membership ---------------------------

TEST(SurfaceSampling, BarycentricCoordinatesAreValid) {
    const TriangleMesh m = box_40_25_10();
    const SurfaceSamples s = sample_ok(m, 20000, kSeedBox);
    double worst = 0.0;
    for (std::size_t i = 0; i < s.points.size(); ++i) {
        const Barycentric& b = s.barycentric[i];
        EXPECT_LT(s.face_index[i], m.triangle_count());
        EXPECT_GE(b.u, 0.0);
        EXPECT_GE(b.v, 0.0);
        EXPECT_GE(b.w, 0.0);
        EXPECT_LE(b.u, 1.0);
        EXPECT_LE(b.v, 1.0);
        EXPECT_LE(b.w, 1.0);
        worst = std::max(worst, std::abs(b.u + b.v + b.w - 1.0));
    }
    RecordProperty("max_barycentric_sum_error", sci(worst));
    EXPECT_LE(worst, dimensionless_bound());
}

TEST(SurfaceSampling, PointsLieOnTheirRecordedTriangle) {
    const TriangleMesh m = box_40_25_10();
    const std::vector<Vector3d> normals = cube_outward_normals();
    const SurfaceSamples s = sample_ok(m, 20000, kSeedBox);
    double worst_plane = 0.0;
    for (std::size_t i = 0; i < s.points.size(); ++i) {
        const std::size_t f = s.face_index[i];
        Vector3d p;
        ASSERT_TRUE(point_from_barycentric(m, f, s.barycentric[i], p).is_ok());
        EXPECT_EQ(p, s.points.point_mm(i));
        // Distance to the (axis-aligned) face plane, and containment in the
        // triangle's axis-aligned bounds, both within the §15.1 length bound.
        const Vector3d v0 = m.vertex_mm(static_cast<std::size_t>(m.triangle(f)[0]));
        worst_plane = std::max(worst_plane, std::abs(normals[f].dot(p - v0)));
        Vector3d lo = v0;
        Vector3d hi = v0;
        for (int k = 1; k < 3; ++k) {
            const Vector3d& q =
                m.vertex_mm(static_cast<std::size_t>(m.triangle(f)[static_cast<std::size_t>(k)]));
            lo = lo.cwiseMin(q);
            hi = hi.cwiseMax(q);
        }
        const double tol = length_bound_mm(40.0);
        EXPECT_TRUE(((p.array() >= lo.array() - tol) && (p.array() <= hi.array() + tol)).all());
    }
    RecordProperty("max_plane_distance_mm", sci(worst_plane));
    EXPECT_LE(worst_plane, length_bound_mm(40.0));
}

// ---- area-proportional selection ------------------------------------------

TEST(SurfaceSampling, FaceSelectionIsProportionalToArea) {
    const TriangleMesh m = box_40_25_10();
    const SurfaceSamples s = sample_ok(m, kStatN, kSeedBox);
    std::vector<double> count(m.triangle_count(), 0.0);
    for (const std::size_t f : s.face_index) {
        count[f] += 1.0;
    }
    double worst_ratio = 0.0;  // |count - expected| in units of the bound
    for (std::size_t f = 0; f < m.triangle_count(); ++f) {
        double a = 0.0;
        ASSERT_TRUE(scan_to_cad::triangle_area_mm2(m, f, a).is_ok());
        const double p = a / s.total_area_mm2;
        const double expected = static_cast<double>(kStatN) * p;
        const double bound = 5.0 * std::sqrt(static_cast<double>(kStatN) * p * (1.0 - p));
        EXPECT_LE(std::abs(count[f] - expected), bound) << "triangle " << f;
        worst_ratio = std::max(worst_ratio, std::abs(count[f] - expected) / bound);
    }
    RecordProperty("worst_face_count_residual_over_bound", sci(worst_ratio));
}

// ---- uniformity within a triangle -----------------------------------------

TEST(SurfaceSampling, PointsAreUniformWithinATriangle) {
    const TriangleMesh m = single_triangle();
    const SurfaceSamples s = sample_ok(m, kStatN, kSeedTriangle);
    const double n = static_cast<double>(kStatN);
    // Midpoint subdivision: three corner triangles (one weight > 1/2) and the
    // medial triangle, each of area 1/4.
    double corner_w = 0.0, corner_u = 0.0, corner_v = 0.0, middle = 0.0;
    double mean_u = 0.0, mean_v = 0.0, mean_w = 0.0;
    for (const Barycentric& b : s.barycentric) {
        if (b.w > 0.5) {
            corner_w += 1.0;
        } else if (b.u > 0.5) {
            corner_u += 1.0;
        } else if (b.v > 0.5) {
            corner_v += 1.0;
        } else {
            middle += 1.0;
        }
        mean_u += b.u / n;
        mean_v += b.v / n;
        mean_w += b.w / n;
    }
    const double region_bound = 5.0 * std::sqrt(n * 0.25 * 0.75);
    double worst_region = 0.0;
    for (const double c : {corner_w, corner_u, corner_v, middle}) {
        EXPECT_LE(std::abs(c - 0.25 * n), region_bound);
        worst_region = std::max(worst_region, std::abs(c - 0.25 * n));
    }
    // Barycentric coordinate variance on a uniform triangle is 1/18.
    const double mean_bound = 5.0 * std::sqrt(1.0 / 18.0 / n);
    double worst_mean = 0.0;
    for (const double mu : {mean_u, mean_v, mean_w}) {
        EXPECT_LE(std::abs(mu - 1.0 / 3.0), mean_bound);
        worst_mean = std::max(worst_mean, std::abs(mu - 1.0 / 3.0));
    }
    RecordProperty("region_bound", sci(region_bound));
    RecordProperty("region_observed", sci(worst_region));
    RecordProperty("mean_bound", sci(mean_bound));
    RecordProperty("mean_observed", sci(worst_mean));
    for (const std::size_t f : s.face_index) {
        EXPECT_EQ(f, 0u);
    }
}

// ---- zero-area triangles ---------------------------------------------------

TEST(SurfaceSampling, ZeroAreaTrianglesAreNeverSelectedAndAreCounted) {
    std::vector<Vector3d> v = cube_vertices();
    v.push_back(Vector3d(2, 0, 0));  // vertex 8, collinear with 0 and 1
    std::vector<Tri> t;
    t.push_back({0, 1, 8});  // zero cross product, first
    t.push_back({3, 3, 4});  // repeated index
    const std::vector<Tri> cube = cube_triangles();
    t.insert(t.end(), cube.begin(), cube.end());
    t.push_back({0, 1, 8});  // zero area, last
    const TriangleMesh m = make_mesh(std::move(v), std::move(t));

    const SurfaceSamples s = sample_ok(m, 20000, 303);
    EXPECT_EQ(s.zero_area_triangle_count, 3u);
    EXPECT_NEAR(s.total_area_mm2, 6.0, area_bound_mm2(1.0));
    for (const std::size_t f : s.face_index) {
        EXPECT_GE(f, 2u);
        EXPECT_LT(f, m.triangle_count() - 1);
    }
}

// ---- invalid inputs --------------------------------------------------------

TEST(SurfaceSampling, InvalidInputsFailAndLeaveOutputUnchanged) {
    const TriangleMesh m = box_40_25_10();
    const SurfaceSamples before = sample_ok(m, 5, 11);
    SurfaceSamples out = before;

    EXPECT_FALSE(sample_surface(m, 0, 1, out).is_ok());
    EXPECT_FALSE(sample_surface(TriangleMesh(), 10, 1, out).is_ok());
    EXPECT_FALSE(sample_surface(m, std::numeric_limits<std::size_t>::max(), 1, out).is_ok());

    // Zero total surface area: every triangle degenerate.
    const TriangleMesh flat = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(2, 0, 0)}, {{0, 1, 2}, {0, 0, 1}});
    const Status zero_area = sample_surface(flat, 10, 1, out);
    EXPECT_FALSE(zero_area.is_ok());
    EXPECT_NE(zero_area.message().find("zero"), std::string::npos);

    EXPECT_TRUE(same_samples(out, before));
    EXPECT_EQ(out.seed, before.seed);
    EXPECT_EQ(out.total_area_mm2, before.total_area_mm2);
}

TEST(SurfaceSampling, AreaOverflowIsAnError) {
    // Edge cross product overflows.
    const TriangleMesh huge = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1e155, 0, 0), Vector3d(0, 1e155, 0)}, {{0, 1, 2}});
    SurfaceSamples out;
    EXPECT_FALSE(sample_surface(huge, 10, 1, out).is_ok());
    EXPECT_EQ(out.points.size(), 0u);

    // Each area (5e307) is finite; the cumulative sum overflows.
    const std::vector<Vector3d> v = {Vector3d(0, 0, 0), Vector3d(1e154, 0, 0),
                                     Vector3d(0, 1e154, 0)};
    const TriangleMesh sum = make_mesh(v, {{0, 1, 2}, {0, 1, 2}, {0, 1, 2}, {0, 1, 2}});
    const Status st = sample_surface(sum, 10, 1, out);
    EXPECT_FALSE(st.is_ok());
    EXPECT_NE(st.message().find("cumulative"), std::string::npos);
}

TEST(SurfaceSampling, PositiveAreaLostInCumulativeSumIsAnError) {
    // Areas 2e16 mm^2 and 0.5 mm^2. The spacing of doubles near 2e16 is 4, so
    // adding 0.5 leaves the cumulative sum unchanged.
    const TriangleMesh m = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(2e8, 0, 0), Vector3d(0, 2e8, 0),
         Vector3d(1, 0, 0), Vector3d(0, 1, 0)},
        {{0, 1, 2}, {0, 3, 4}});
    SurfaceSamples out;
    const Status st = sample_surface(m, 10, 1, out);
    ASSERT_FALSE(st.is_ok());
    EXPECT_NE(st.message().find("does not increase the cumulative area"),
              std::string::npos);
    EXPECT_NE(st.message().find("triangle 1"), std::string::npos);
    EXPECT_EQ(out.points.size(), 0u);

    // Same triangles with the small one first: the sum still increases.
    const TriangleMesh reordered = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(2e8, 0, 0), Vector3d(0, 2e8, 0),
         Vector3d(1, 0, 0), Vector3d(0, 1, 0)},
        {{0, 3, 4}, {0, 1, 2}});
    EXPECT_TRUE(sample_surface(reordered, 10, 1, out).is_ok());
}

// ---- point_from_barycentric ------------------------------------------------

TEST(PointFromBarycentric, EvaluatesConventionP_wV0_uV1_vV2) {
    const TriangleMesh m = single_triangle();
    Vector3d p;
    ASSERT_TRUE(point_from_barycentric(m, 0, {1.0, 0.0, 0.0}, p).is_ok());
    EXPECT_EQ(p, Vector3d(10, 0, 0));  // u weights V1
    ASSERT_TRUE(point_from_barycentric(m, 0, {0.0, 1.0, 0.0}, p).is_ok());
    EXPECT_EQ(p, Vector3d(0, 10, 0));  // v weights V2
    ASSERT_TRUE(point_from_barycentric(m, 0, {0.0, 0.0, 1.0}, p).is_ok());
    EXPECT_EQ(p, Vector3d(0, 0, 0));   // w weights V0
    ASSERT_TRUE(point_from_barycentric(m, 0, {0.25, 0.5, 0.25}, p).is_ok());
    EXPECT_EQ(p, Vector3d(2.5, 5.0, 0));
}

TEST(PointFromBarycentric, RejectsInvalidCoordinates) {
    const TriangleMesh m = single_triangle();
    const Vector3d sentinel(-7, -7, -7);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<Barycentric> bad = {
        {-0.1, 0.6, 0.5},       // negative u
        {0.6, -0.1, 0.5},       // negative v
        {0.5, 0.6, -0.1},       // negative w
        {0.5, 0.5, 0.5},        // sum 1.5
        {0.2, 0.2, 0.2},        // sum 0.6
        {0.3, 0.3, 0.4 + 1e-9}, // sum off by 1e-9
        {nan, 0.5, 0.5},
        {0.5, inf, 0.5},
        {0.5, 0.5, nan}};
    for (const Barycentric& b : bad) {
        Vector3d p = sentinel;
        EXPECT_FALSE(point_from_barycentric(m, 0, b, p).is_ok())
            << b.u << " " << b.v << " " << b.w;
        EXPECT_EQ(p, sentinel);
    }
    Vector3d p = sentinel;
    EXPECT_FALSE(point_from_barycentric(m, 1, {0.2, 0.3, 0.5}, p).is_ok());
    EXPECT_EQ(p, sentinel);
}

TEST(PointFromBarycentric, AcceptsRoundingLevelSumError) {
    const TriangleMesh m = single_triangle();
    Vector3d p;
    const double u = 0.1, v = 0.2;
    EXPECT_TRUE(point_from_barycentric(m, 0, {u, v, 1.0 - u - v}, p).is_ok());
    EXPECT_TRUE(point_from_barycentric(m, 0, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, p).is_ok());
    // A few ulp off the exact sum, within the documented rounding bound.
    EXPECT_TRUE(point_from_barycentric(m, 0, {0.5, 0.25, 0.25 + 2.0 * DBL_EPSILON}, p).is_ok());
    // Exactly at the boundary region but with weights summing 16 eps over.
    EXPECT_FALSE(point_from_barycentric(m, 0, {0.5, 0.25, 0.25 + 16.0 * DBL_EPSILON}, p).is_ok());
}

}  // namespace
