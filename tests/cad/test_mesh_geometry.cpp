// Triangle and mesh geometry (SPEC §2, §7, §13, §15.1) through the
// production functions of cad/mesh_geometry.hpp.
//
// Tolerances (SPEC §15.1): c = 100, bounds c*eps*s^k with s the maximum
// coordinate magnitude of the fixture in mm. Fixtures with integer
// coordinates have exactly representable inputs; only sqrt and division
// round, so the residual is expected to be a few ulp, far below the bounds.
// Rigid-motion fixtures use s = 40 mm.
// Provenance: no residual of the production functions has been recorded
// here. Residuals of 1.3e-15..4.4e-15 mm^2 (area), 1.9e-15 (normal) and
// 1.8e-13 mm^3 (volume) were measured once on the same fixtures with local
// helper code of the since-deleted tests/core/test_triangle_geometry.cpp, not
// with these functions; they are context only. Evidence for the production
// functions is that every assertion below holds within its bound.

#include <cmath>
#include <optional>

#include <gtest/gtest.h>

#include "cad/mesh_geometry.hpp"
#include "test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::MeshBounds;
using scan_to_cad::Status;
using scan_to_cad::mesh_bounds;
using scan_to_cad::signed_volume_mm3;
using scan_to_cad::total_area_mm2;
using scan_to_cad::triangle_area_mm2;
using scan_to_cad::triangle_unit_normal;

double area(const TriangleMesh& m, std::size_t i) {
    double a = -1.0;
    EXPECT_TRUE(triangle_area_mm2(m, i, a).is_ok());
    return a;
}

Vector3d normal(const TriangleMesh& m, std::size_t i) {
    std::optional<Vector3d> n;
    EXPECT_TRUE(triangle_unit_normal(m, i, n).is_ok());
    EXPECT_TRUE(n.has_value());
    return n.value_or(Vector3d::Zero());
}

double max_abs_diff(const Vector3d& a, const Vector3d& b) {
    return (a - b).cwiseAbs().maxCoeff();
}

TEST(TriangleGeometry, RightTriangleAreaAndNormalFollowWinding) {
    const std::vector<Vector3d> v = {Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                                     Vector3d(0, 1, 0)};
    const TriangleMesh ccw = make_mesh(v, {{0, 1, 2}});
    const TriangleMesh cw = make_mesh(v, {{0, 2, 1}});
    EXPECT_NEAR(area(ccw, 0), 0.5, area_bound_mm2(1.0));
    EXPECT_NEAR(area(cw, 0), 0.5, area_bound_mm2(1.0));
    EXPECT_LE(max_abs_diff(normal(ccw, 0), Vector3d(0, 0, 1)),
              dimensionless_bound());
    EXPECT_LE(max_abs_diff(normal(cw, 0), Vector3d(0, 0, -1)),
              dimensionless_bound());
}

TEST(TriangleGeometry, ThreeFourFiveTriangleArea) {
    // Legs 3 and 4 mm: area = 6 mm^2, s = 4 mm.
    const TriangleMesh m = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(4, 0, 0), Vector3d(0, 3, 0)}, {{0, 1, 2}});
    EXPECT_NEAR(area(m, 0), 6.0, area_bound_mm2(4.0));
    EXPECT_LE(max_abs_diff(normal(m, 0), Vector3d(0, 0, 1)),
              dimensionless_bound());
}

TEST(TriangleGeometry, DegenerateTrianglesHaveZeroAreaAndNoNormal) {
    const std::vector<Vector3d> v = {Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                                     Vector3d(2, 0, 0)};
    for (const Tri& t : {Tri{0, 1, 2}, Tri{0, 0, 1}, Tri{0, 1, 1}}) {
        const TriangleMesh m = make_mesh(v, {t});
        bool degenerate = false;
        ASSERT_TRUE(scan_to_cad::is_degenerate_triangle(m, 0, degenerate).is_ok());
        EXPECT_TRUE(degenerate);
        EXPECT_EQ(area(m, 0), 0.0);
        std::optional<Vector3d> n = Vector3d::Zero();
        ASSERT_TRUE(triangle_unit_normal(m, 0, n).is_ok());
        EXPECT_FALSE(n.has_value());
    }
}

TEST(TriangleGeometry, NearCollinearButNonzeroTriangleKeepsItsNormal) {
    // Apex 1e-9 mm off the line: cross product is nonzero, so no threshold
    // classifies it as degenerate.
    const TriangleMesh m = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(2, 1e-9, 0)},
        {{0, 1, 2}});
    EXPECT_GT(area(m, 0), 0.0);
    EXPECT_LE(max_abs_diff(normal(m, 0), Vector3d(0, 0, 1)),
              dimensionless_bound());
}

TEST(TriangleGeometry, OutOfRangeIndexIsAnError) {
    const TriangleMesh m = unit_cube();
    double a = 7.0;
    EXPECT_FALSE(triangle_area_mm2(m, m.triangle_count(), a).is_ok());
    EXPECT_EQ(a, 7.0);
}

TEST(NumericalSafety, OverflowIsAnErrorAndLeavesOutputsUnchanged) {
    // Edge vectors of 1e200 mm: the cross product (1e400) overflows.
    const TriangleMesh m = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1e200, 0, 0), Vector3d(0, 1e200, 0)},
        {{0, 1, 2}});
    double a = 7.0;
    EXPECT_FALSE(triangle_area_mm2(m, 0, a).is_ok());
    EXPECT_EQ(a, 7.0);
    std::optional<Vector3d> n = Vector3d(9, 9, 9);
    EXPECT_FALSE(triangle_unit_normal(m, 0, n).is_ok());
    EXPECT_EQ(*n, Vector3d(9, 9, 9));
    double total = 7.0;
    EXPECT_FALSE(total_area_mm2(m, total).is_ok());
    EXPECT_EQ(total, 7.0);
    double vol = 7.0;
    EXPECT_FALSE(signed_volume_mm3(m, vol).is_ok());
    EXPECT_EQ(vol, 7.0);
}

TEST(NumericalSafety, BoundsExtentOverflowIsAnError) {
    const TriangleMesh m = make_mesh(
        {Vector3d(-1.5e308, 0, 0), Vector3d(1.5e308, 0, 0), Vector3d(0, 1, 0)},
        {{0, 1, 2}});
    MeshBounds b;
    b.min_mm = Vector3d(7, 7, 7);
    EXPECT_FALSE(mesh_bounds(m, b).is_ok());
    EXPECT_EQ(b.min_mm, Vector3d(7, 7, 7));
}

TEST(MeshGeometry, CubeAnalyticValues) {
    const TriangleMesh m = unit_cube();
    double a = 0.0, v = 0.0;
    ASSERT_TRUE(total_area_mm2(m, a).is_ok());
    ASSERT_TRUE(signed_volume_mm3(m, v).is_ok());
    EXPECT_NEAR(a, 6.0, area_bound_mm2(1.0));
    EXPECT_NEAR(v, 1.0, volume_bound_mm3(1.0));
    const auto expected = cube_outward_normals();
    for (std::size_t i = 0; i < m.triangle_count(); ++i) {
        EXPECT_NEAR(area(m, i), 0.5, area_bound_mm2(1.0));
        EXPECT_LE(max_abs_diff(normal(m, i), expected[i]), dimensionless_bound());
    }
    MeshBounds b;
    ASSERT_TRUE(mesh_bounds(m, b).is_ok());
    EXPECT_EQ(b.min_mm, Vector3d(0, 0, 0));
    EXPECT_EQ(b.max_mm, Vector3d(1, 1, 1));
    EXPECT_EQ(b.extent_mm, Vector3d(1, 1, 1));
}

TEST(MeshGeometry, ReversedWindingNegatesVolumeAndNormals) {
    const TriangleMesh m = reversed_winding(unit_cube());
    double v = 0.0;
    ASSERT_TRUE(signed_volume_mm3(m, v).is_ok());
    EXPECT_NEAR(v, -1.0, volume_bound_mm3(1.0));
    const auto expected = cube_outward_normals();
    for (std::size_t i = 0; i < m.triangle_count(); ++i) {
        EXPECT_LE(max_abs_diff(normal(m, i), -expected[i]), dimensionless_bound());
    }
}

TEST(MeshGeometry, TetrahedronAnalyticValues) {
    const TriangleMesh m = corner_tetrahedron();
    double a = 0.0, v = 0.0;
    ASSERT_TRUE(total_area_mm2(m, a).is_ok());
    ASSERT_TRUE(signed_volume_mm3(m, v).is_ok());
    EXPECT_NEAR(a, 1.5 + std::sqrt(3.0) / 2.0, area_bound_mm2(1.0));
    EXPECT_NEAR(v, 1.0 / 6.0, volume_bound_mm3(1.0));
    const auto expected = corner_tetrahedron_outward_normals();
    for (std::size_t i = 0; i < m.triangle_count(); ++i) {
        EXPECT_LE(max_abs_diff(normal(m, i), expected[i]), dimensionless_bound());
    }
}

TEST(MeshGeometry, VolumeOfTriangleSubset) {
    // Triangles of the right face only: V is not a volume for an open
    // patch, but the function sums exactly the listed triangles.
    const TriangleMesh m = unit_cube();
    double all = 0.0, part_a = 0.0, part_b = 0.0;
    ASSERT_TRUE(signed_volume_mm3(m, all).is_ok());
    ASSERT_TRUE(signed_volume_mm3(m, {0, 1, 2, 3, 4, 5}, part_a).is_ok());
    ASSERT_TRUE(signed_volume_mm3(m, {6, 7, 8, 9, 10, 11}, part_b).is_ok());
    EXPECT_NEAR(part_a + part_b, all, volume_bound_mm3(1.0));
}

// Rigid motion p' = R p + t with det R = +1 (SPEC §2): areas and volume are
// invariant and normals map by R. s = 40 mm covers the moved coordinates.
void expect_rigid_motion(const TriangleMesh& ref,
                         const std::vector<Vector3d>& ref_normals,
                         double ref_area, double ref_volume) {
    const Matrix3d R = motion_rotation();
    ASSERT_LE((R.transpose() * R - Matrix3d::Identity()).cwiseAbs().maxCoeff(),
              dimensionless_bound());
    ASSERT_LE(std::abs(R.determinant() - 1.0), dimensionless_bound());
    const TriangleMesh moved = transformed(ref, R, motion_translation_mm());
    const double s = 40.0;
    for (std::size_t i = 0; i < ref.triangle_count(); ++i) {
        EXPECT_NEAR(area(moved, i), area(ref, i), area_bound_mm2(s));
        EXPECT_LE(max_abs_diff(normal(moved, i), R * ref_normals[i]),
                  dimensionless_bound() * s / 1.0);  // s / l_min, l_min = 1 mm
    }
    double a = 0.0, v = 0.0;
    ASSERT_TRUE(total_area_mm2(moved, a).is_ok());
    ASSERT_TRUE(signed_volume_mm3(moved, v).is_ok());
    EXPECT_NEAR(a, ref_area, area_bound_mm2(s));
    EXPECT_NEAR(v, ref_volume, volume_bound_mm3(s));
}

TEST(MeshGeometry, CubeIsRigidMotionInvariant) {
    expect_rigid_motion(unit_cube(), cube_outward_normals(), 6.0, 1.0);
}

TEST(MeshGeometry, TetrahedronIsRigidMotionInvariant) {
    expect_rigid_motion(corner_tetrahedron(), corner_tetrahedron_outward_normals(),
                        1.5 + std::sqrt(3.0) / 2.0, 1.0 / 6.0);
}

TEST(MeshGeometry, ReflectionInvertsVolumeSignAndNormals) {
    // det M = -1: the computed volume is -1 and every computed normal is the
    // negative of the reflected outward normal (why SPEC §2 needs det R = +1).
    const Matrix3d M = Eigen::DiagonalMatrix<double, 3>(1.0, 1.0, -1.0);
    const TriangleMesh m = transformed(unit_cube(), M, Vector3d::Zero());
    double v = 0.0;
    ASSERT_TRUE(signed_volume_mm3(m, v).is_ok());
    EXPECT_NEAR(v, -1.0, volume_bound_mm3(1.0));
    const auto outward = cube_outward_normals();
    for (std::size_t i = 0; i < m.triangle_count(); ++i) {
        EXPECT_LE(max_abs_diff(normal(m, i), -(M * outward[i])),
                  dimensionless_bound());
    }
}

}  // namespace
