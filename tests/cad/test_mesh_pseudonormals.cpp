// Unit tests for scan_to_cad::MeshPseudonormals (SPEC §2, §7, §9.1, §15.1).
//
// Numerical bound: the normals are unit vectors built from dot and cross
// products of small-integer coordinates, a normalisation and, at vertices,
// atan2; each carries a few eps of rounding. Bound c * eps with c = 100
// (SPEC §15.1, default), dimensionless. Observed residuals are at or below a
// few eps, so the safety factor is of order c / 4.
//
// Fixtures: the unit cube (outward normals analytic) and the corner
// tetrahedron, whose vertex at (1,0,0) has corner angles pi/3, pi/4 and pi/4
// on faces with distinct normals, so the angle weighting is observable.

#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "cad/mesh_pseudonormals.hpp"
#include "cad/mesh_validation.hpp"
#include "test_fixtures.hpp"

namespace {

using cad_test::dimensionless_bound;
using cad_test::Vector3d;
using scan_to_cad::MeshPseudonormals;
using scan_to_cad::MeshValidationReport;
using scan_to_cad::NormalSource;
using scan_to_cad::TriangleMesh;
using scan_to_cad::TriangleRegion;

MeshValidationReport validated(const TriangleMesh& m) {
    MeshValidationReport r;
    const auto s = scan_to_cad::validate_mesh(m, r);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return r;
}

TEST(MeshPseudonormals, CubeFaceEdgeAndVertexNormals) {
    const TriangleMesh mesh = cad_test::unit_cube();
    MeshPseudonormals pn;
    ASSERT_TRUE(MeshPseudonormals::build(mesh, validated(mesh), pn).is_ok());
    ASSERT_TRUE(pn.matches(mesh));
    const double bound = 10.0 * dimensionless_bound();

    const std::vector<Vector3d> face_normals = cad_test::cube_outward_normals();
    for (std::size_t f = 0; f < mesh.triangle_count(); ++f) {
        Vector3d n;
        NormalSource src;
        ASSERT_TRUE(pn.normal_for(mesh, f, TriangleRegion::Interior, n, src).is_ok());
        EXPECT_EQ(src, NormalSource::Face);
        EXPECT_NEAR((n - face_normals[f]).norm(), 0.0, bound) << f;
    }

    // Edge between vertices 0 and 4 (x = 0, y = 0): triangle 5 {0,5,4} sees
    // it as edge 4 -> 0 (Edge20), triangle 8 {0,4,7} as edge 0 -> 4 (Edge01).
    const Vector3d edge_expected = Vector3d(-1, -1, 0) / std::sqrt(2.0);
    Vector3d n;
    NormalSource src;
    ASSERT_TRUE(pn.normal_for(mesh, 5, TriangleRegion::Edge20, n, src).is_ok());
    EXPECT_EQ(src, NormalSource::Edge);
    EXPECT_NEAR((n - edge_expected).norm(), 0.0, bound);
    ASSERT_TRUE(pn.normal_for(mesh, 8, TriangleRegion::Edge01, n, src).is_ok());
    EXPECT_NEAR((n - edge_expected).norm(), 0.0, bound);

    // Vertex 0 (origin): corner angles pi/2 per face plane -> (-1,-1,-1)/sqrt 3,
    // from any incident triangle.
    const Vector3d vertex_expected = Vector3d(-1, -1, -1) / std::sqrt(3.0);
    ASSERT_TRUE(pn.normal_for(mesh, 0, TriangleRegion::Vertex0, n, src).is_ok());
    EXPECT_EQ(src, NormalSource::Vertex);
    EXPECT_NEAR((n - vertex_expected).norm(), 0.0, bound);
    ASSERT_TRUE(pn.normal_for(mesh, 8, TriangleRegion::Vertex0, n, src).is_ok());
    EXPECT_NEAR((n - vertex_expected).norm(), 0.0, bound);
}

TEST(MeshPseudonormals, VertexNormalIsAngleWeighted) {
    const TriangleMesh mesh = cad_test::corner_tetrahedron();
    MeshPseudonormals pn;
    ASSERT_TRUE(MeshPseudonormals::build(mesh, validated(mesh), pn).is_ok());
    const double pi = std::acos(-1.0);
    // Vertex 1 = (1,0,0): faces {1,2,3} (normal (1,1,1)/sqrt 3, angle pi/3),
    // {0,2,1} (normal (0,0,-1), pi/4), {0,1,3} (normal (0,-1,0), pi/4).
    Vector3d expected = (pi / 3.0) * Vector3d(1, 1, 1) / std::sqrt(3.0) +
                        (pi / 4.0) * Vector3d(0, 0, -1) +
                        (pi / 4.0) * Vector3d(0, -1, 0);
    expected.normalize();
    Vector3d n;
    NormalSource src;
    // Triangle 0 = {1,2,3}: vertex 1 is its corner 0.
    ASSERT_TRUE(pn.normal_for(mesh, 0, TriangleRegion::Vertex0, n, src).is_ok());
    EXPECT_NEAR((n - expected).norm(), 0.0, 10.0 * dimensionless_bound());
    // An unweighted mean of the three face normals would differ clearly.
    Vector3d unweighted = (Vector3d(1, 1, 1) / std::sqrt(3.0) + Vector3d(0, 0, -1) +
                           Vector3d(0, -1, 0));
    unweighted.normalize();
    EXPECT_GT((n - unweighted).norm(), 1e-3);
}

TEST(MeshPseudonormals, BuildRequiresClosedOutwardOrientedMesh) {
    const TriangleMesh cube = cad_test::unit_cube();
    const MeshValidationReport good = validated(cube);
    MeshPseudonormals pn;

    const TriangleMesh open = cad_test::without_triangle(cube, 0);
    EXPECT_FALSE(MeshPseudonormals::build(open, validated(open), pn).is_ok());
    const TriangleMesh reversed = cad_test::reversed_winding(cube);
    EXPECT_FALSE(MeshPseudonormals::build(reversed, validated(reversed), pn).is_ok());
    // Report of another mesh (counts differ).
    EXPECT_FALSE(MeshPseudonormals::build(open, good, pn).is_ok());
    // Forged evidence on an open mesh: the edge structure is re-checked.
    MeshValidationReport forged = validated(open);
    forged.outward_oriented = true;
    EXPECT_FALSE(MeshPseudonormals::build(open, forged, pn).is_ok());
    EXPECT_FALSE(pn.is_built());

    Vector3d n;
    NormalSource src;
    EXPECT_FALSE(pn.normal_for(cube, 0, TriangleRegion::Interior, n, src).is_ok());
}

TEST(MeshPseudonormals, MatchesDetectsDifferentGeometryWithSameCounts) {
    const TriangleMesh cube = cad_test::unit_cube();
    MeshPseudonormals pn;
    ASSERT_TRUE(MeshPseudonormals::build(cube, validated(cube), pn).is_ok());
    const TriangleMesh shifted = cad_test::make_mesh(
        cad_test::cube_vertices(Vector3d(1, 0, 0)), cad_test::cube_triangles());
    EXPECT_EQ(shifted.triangle_count(), cube.triangle_count());
    EXPECT_TRUE(pn.matches(cube));
    EXPECT_FALSE(pn.matches(shifted));
}

}  // namespace
