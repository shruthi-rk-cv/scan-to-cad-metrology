// Unit tests for scan_to_cad::closest_point_on_triangle (SPEC §6.3, §13, §15.1).
//
// Numerical bound (SPEC §15.1): c * eps * s with c = 100, eps = 2.2e-16 and
// s the maximum coordinate magnitude (mm) over the fixture and its queries.
// The first fixture (right triangle with vertices on the axes, coordinates
// multiples of 1 mm, query coordinates dyadic) is evaluated exactly in double
// except for one square root, so the bound is far above the observed residual
// (0 to 1 ulp); the safety factor is therefore several orders of magnitude.
// The oblique fixture is compared with an independent closed form (plane
// projection), whose own rounding is a few eps times s.

#include <cmath>
#include <vector>

#include <Eigen/Geometry>  // Vector3d::cross

#include <gtest/gtest.h>

#include "cad/mesh_geometry.hpp"
#include "test_fixtures.hpp"

namespace {

using cad_test::length_bound_mm;
using cad_test::make_mesh;
using cad_test::Tri;
using cad_test::Vector3d;
using scan_to_cad::TriangleMesh;
using scan_to_cad::TriangleRegion;
using scan_to_cad::closest_point_on_triangle;

// Right triangle in the plane z = 0: a = (0,0,0), b = (4,0,0), c = (0,4,0).
TriangleMesh right_triangle() {
    return make_mesh({Vector3d(0, 0, 0), Vector3d(4, 0, 0), Vector3d(0, 4, 0)},
                     {Tri{0, 1, 2}});
}

struct Case {
    Vector3d p;
    Vector3d expected;
    TriangleRegion region;
};

TEST(ClosestPointOnTriangle, InteriorEdgesAndVertices) {
    const TriangleMesh mesh = right_triangle();
    const std::vector<Case> cases = {
        {{1, 1, 3}, {1, 1, 0}, TriangleRegion::Interior},
        {{1, 1, 0}, {1, 1, 0}, TriangleRegion::Interior},   // on the triangle
        {{2, -3, 1}, {2, 0, 0}, TriangleRegion::Edge01},
        {{-2, 2, 0}, {0, 2, 0}, TriangleRegion::Edge20},
        {{3, 3, 1}, {2, 2, 0}, TriangleRegion::Edge12},
        {{-1, -1, 2}, {0, 0, 0}, TriangleRegion::Vertex0},
        {{6, -1, 0}, {4, 0, 0}, TriangleRegion::Vertex1},
        {{-1, 6, 0}, {0, 4, 0}, TriangleRegion::Vertex2},
        {{4, 0, 5}, {4, 0, 0}, TriangleRegion::Vertex1},    // above a vertex
    };
    const double bound = length_bound_mm(6.0);
    for (const Case& c : cases) {
        Vector3d q;
        TriangleRegion r;
        ASSERT_TRUE(closest_point_on_triangle(mesh, 0, c.p, q, r).is_ok());
        EXPECT_NEAR((q - c.expected).norm(), 0.0, bound)
            << "p = " << c.p.transpose();
        EXPECT_EQ(r, c.region) << "p = " << c.p.transpose();
    }
}

TEST(ClosestPointOnTriangle, KnownDistances) {
    const TriangleMesh mesh = right_triangle();
    const double bound = length_bound_mm(6.0);
    Vector3d q;
    TriangleRegion r;
    ASSERT_TRUE(closest_point_on_triangle(mesh, 0, {1, 1, 3}, q, r).is_ok());
    EXPECT_NEAR((Vector3d(1, 1, 3) - q).norm(), 3.0, bound);
    ASSERT_TRUE(closest_point_on_triangle(mesh, 0, {3, 3, 0}, q, r).is_ok());
    EXPECT_NEAR((Vector3d(3, 3, 0) - q).norm(), std::sqrt(2.0), bound);
    ASSERT_TRUE(closest_point_on_triangle(mesh, 0, {-1, -2, -2}, q, r).is_ok());
    EXPECT_NEAR((Vector3d(-1, -2, -2) - q).norm(), 3.0, bound);
}

TEST(ClosestPointOnTriangle, ObliqueTriangleInteriorMatchesPlaneProjection) {
    const Vector3d a(10, -5, 3), b(14, -1, 9), c(8, 6, 4);
    const TriangleMesh mesh = make_mesh({a, b, c}, {Tri{0, 1, 2}});
    const Vector3d n = (b - a).cross(c - a).normalized();
    const Vector3d centroid = (a + b + c) / 3.0;
    const Vector3d p = centroid + 2.5 * n;  // projects into the interior
    Vector3d q;
    TriangleRegion r;
    ASSERT_TRUE(closest_point_on_triangle(mesh, 0, p, q, r).is_ok());
    EXPECT_EQ(r, TriangleRegion::Interior);
    const double bound = length_bound_mm(20.0);
    EXPECT_NEAR((q - centroid).norm(), 0.0, bound);
    EXPECT_NEAR((p - q).norm(), 2.5, bound);
}

// Regression fixture: a sliver with a 10 m base and 1e-3 mm height (aspect
// ratio 1e7). The interior projection must not depend on differences of
// fourth-power quantities, which lose all significant digits here. The query
// projects to the interior point (3001.3, 1e-4, 0); the expected distance is
// 2 mm. Bound c * eps * s with s = 1e4 mm (SPEC §15.1); the plane-projection
// residual is of order eps * s, so the safety factor is about c.
TEST(ClosestPointOnTriangle, SliverInteriorProjectionIsAccurate) {
    const TriangleMesh mesh =
        make_mesh({Vector3d(0, 0, 0), Vector3d(10000, 0, 0), Vector3d(5000, 1e-3, 0)},
                  {Tri{0, 1, 2}});
    const Vector3d p(3001.3, 1e-4, 2);
    Vector3d q;
    TriangleRegion r;
    ASSERT_TRUE(closest_point_on_triangle(mesh, 0, p, q, r).is_ok());
    EXPECT_EQ(r, TriangleRegion::Interior);
    const double bound = length_bound_mm(1e4);
    EXPECT_NEAR((q - Vector3d(3001.3, 1e-4, 0)).norm(), 0.0, bound);
    EXPECT_NEAR((p - q).norm(), 2.0, bound);
}

TEST(ClosestPointOnTriangle, ErrorsLeaveOutputsUnchanged) {
    const TriangleMesh mesh = right_triangle();
    const Vector3d sentinel(7, 8, 9);
    Vector3d q = sentinel;
    TriangleRegion r = TriangleRegion::Vertex2;

    EXPECT_FALSE(closest_point_on_triangle(mesh, 1, {0, 0, 0}, q, r).is_ok());
    const double nan = std::nan("");
    EXPECT_FALSE(closest_point_on_triangle(mesh, 0, {nan, 0, 0}, q, r).is_ok());
    EXPECT_FALSE(closest_point_on_triangle(mesh, 0, {1e308 * 10, 0, 0}, q, r).is_ok());

    const TriangleMesh collinear =
        make_mesh({Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(2, 0, 0)},
                  {Tri{0, 1, 2}});
    EXPECT_FALSE(closest_point_on_triangle(collinear, 0, {0, 1, 0}, q, r).is_ok());
    const TriangleMesh repeated =
        make_mesh({Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0)},
                  {Tri{0, 1, 1}});
    EXPECT_FALSE(closest_point_on_triangle(repeated, 0, {0, 1, 0}, q, r).is_ok());

    EXPECT_EQ(q, sentinel);
    EXPECT_EQ(r, TriangleRegion::Vertex2);
}

}  // namespace
