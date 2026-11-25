// Mesh validation (SPEC §4.1, §7, §17) through cad/mesh_validation.hpp.
// All fixtures are literals; the checks are exact integer counts and
// exactly representable volumes (integer coordinates), so no numerical
// tolerance beyond SPEC §15.1 volume bounds is involved.

#include <gtest/gtest.h>

#include "cad/mesh_validation.hpp"
#include "cad/mesh_welding.hpp"
#include "test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::CheckResult;
using scan_to_cad::MeshValidationReport;
using scan_to_cad::validate_mesh;

MeshValidationReport validate(const TriangleMesh& m) {
    MeshValidationReport r;
    const auto s = validate_mesh(m, r);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return r;
}

TriangleMesh welded(const TriangleMesh& m) {
    TriangleMesh out;
    EXPECT_TRUE(scan_to_cad::weld_vertices_exact(m, out).is_ok());
    return out;
}

void expect_clean_edges(const MeshValidationReport& r) {
    EXPECT_EQ(r.boundary_edge_count, 0u);
    EXPECT_EQ(r.non_manifold_edge_count, 0u);
    EXPECT_EQ(r.inconsistent_edge_count, 0u);
}

TEST(MeshValidation, UnitCubeSatisfiesEveryEvaluatedCheck) {
    const MeshValidationReport r = validate(unit_cube());
    EXPECT_EQ(r.vertex_count, 8u);
    EXPECT_EQ(r.triangle_count, 12u);
    EXPECT_EQ(r.zero_area_triangle_count, 0u);
    expect_clean_edges(r);
    EXPECT_EQ(r.vertex_manifold, CheckResult::Pass);
    EXPECT_EQ(r.self_intersection, CheckResult::Pass);
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.orientation_consistent);
    ASSERT_EQ(r.component_count, 1u);
    EXPECT_TRUE(r.shells[0].closed);
    EXPECT_NEAR(r.shells[0].signed_volume_mm3, 1.0, volume_bound_mm3(1.0));
    EXPECT_TRUE(r.outward_oriented);
    EXPECT_TRUE(r.topology_prerequisites_met);
}

TEST(MeshValidation, DeferredChecksStayNotEvaluatedAndBlockEligibility) {
    const MeshValidationReport r = validate(unit_cube());
    EXPECT_EQ(r.shell_nesting, CheckResult::NotEvaluated);
    EXPECT_EQ(r.sign_verification, CheckResult::NotEvaluated);
    EXPECT_TRUE(r.topology_prerequisites_met);
    EXPECT_FALSE(r.signed_distance_eligible);
    EXPECT_FALSE(r.warnings.empty());
}

TEST(MeshValidation, TetrahedronIsValid) {
    const MeshValidationReport r = validate(corner_tetrahedron());
    expect_clean_edges(r);
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.outward_oriented);
    EXPECT_EQ(r.component_count, 1u);
}

TEST(MeshValidation, ReversedCubeIsConsistentButNotOutward) {
    const MeshValidationReport r = validate(reversed_winding(unit_cube()));
    expect_clean_edges(r);
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.orientation_consistent);
    EXPECT_NEAR(r.signed_volume_mm3, -1.0, volume_bound_mm3(1.0));
    EXPECT_FALSE(r.outward_oriented);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, FlippedFaceHasPositiveVolumeButIsNotOutward) {
    // Flipping right-face triangle 10 changes V from 1 to 2/3 (still > 0)
    // and makes its three edges inconsistent: a positive volume alone does
    // not establish outward orientation.
    const MeshValidationReport r =
        validate(with_flipped_triangle(unit_cube(), 10));
    EXPECT_GT(r.signed_volume_mm3, 0.0);
    EXPECT_NEAR(r.signed_volume_mm3, 2.0 / 3.0, volume_bound_mm3(1.0));
    EXPECT_EQ(r.inconsistent_edge_count, 3u);
    EXPECT_EQ(r.boundary_edge_count, 0u);
    EXPECT_FALSE(r.orientation_consistent);
    EXPECT_FALSE(r.outward_oriented);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, OpenCubeHasBoundaryEdgesAndPositiveVolume) {
    // Removing top triangle 2 leaves three boundary edges and V = 5/6 > 0.
    const MeshValidationReport r = validate(without_triangle(unit_cube(), 2));
    EXPECT_EQ(r.boundary_edge_count, 3u);
    EXPECT_EQ(r.non_manifold_edge_count, 0u);
    EXPECT_FALSE(r.watertight);
    EXPECT_GT(r.signed_volume_mm3, 0.0);
    EXPECT_FALSE(r.shells[0].closed);
    EXPECT_FALSE(r.outward_oriented);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, ThreeFacesOnOneEdgeIsNonManifold) {
    const MeshValidationReport r = validate(make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0),
         Vector3d(0, -1, 0), Vector3d(0, 0, 1)},
        {{0, 1, 2}, {0, 3, 1}, {0, 1, 4}}));
    EXPECT_EQ(r.non_manifold_edge_count, 1u);
    EXPECT_EQ(r.boundary_edge_count, 6u);
    EXPECT_FALSE(r.orientation_consistent);
    EXPECT_FALSE(r.watertight);
    EXPECT_EQ(r.component_count, 1u);
}

TEST(MeshValidation, DegenerateTrianglesAreCountedNotRemoved) {
    const std::vector<Vector3d> v = {Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                                     Vector3d(2, 0, 0)};
    const MeshValidationReport collinear = validate(make_mesh(v, {{0, 1, 2}}));
    EXPECT_EQ(collinear.triangle_count, 1u);
    EXPECT_EQ(collinear.zero_area_triangle_count, 1u);
    EXPECT_EQ(collinear.repeated_index_triangle_count, 0u);
    EXPECT_EQ(collinear.boundary_edge_count, 3u);
    EXPECT_EQ(collinear.vertex_manifold, CheckResult::NotEvaluated);
    EXPECT_EQ(collinear.self_intersection, CheckResult::NotEvaluated);
    EXPECT_FALSE(collinear.watertight);
    EXPECT_FALSE(collinear.outward_oriented);
    EXPECT_FALSE(collinear.topology_prerequisites_met);

    const MeshValidationReport repeated = validate(make_mesh(v, {{0, 0, 1}}));
    EXPECT_EQ(repeated.zero_area_triangle_count, 1u);
    EXPECT_EQ(repeated.repeated_index_triangle_count, 1u);
    EXPECT_EQ(repeated.component_count, 0u);
    EXPECT_EQ(repeated.vertex_manifold, CheckResult::NotEvaluated);
    EXPECT_EQ(repeated.self_intersection, CheckResult::NotEvaluated);
    EXPECT_FALSE(repeated.watertight);
    EXPECT_FALSE(repeated.outward_oriented);
    EXPECT_FALSE(repeated.topology_prerequisites_met);
}

TEST(MeshValidation, DegenerateTriangleInClosedMeshBlocksPrerequisites) {
    // A unit cube with one extra repeated-index triangle: edge topology of
    // the cube is unchanged, but the degeneracy is counted and blocks.
    std::vector<Tri> t = cube_triangles();
    t.push_back({0, 0, 1});
    const MeshValidationReport r = validate(make_mesh(cube_vertices(), t));
    EXPECT_EQ(r.triangle_count, 13u);
    EXPECT_EQ(r.zero_area_triangle_count, 1u);
    EXPECT_EQ(r.repeated_index_triangle_count, 1u);
    expect_clean_edges(r);
    // The complete mesh has a degenerate triangle, so the delegated checks
    // are skipped rather than reported for the cube subset.
    EXPECT_EQ(r.vertex_manifold, CheckResult::NotEvaluated);
    EXPECT_EQ(r.self_intersection, CheckResult::NotEvaluated);
    EXPECT_FALSE(r.watertight);
    EXPECT_FALSE(r.outward_oriented);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, DisjointCubesAreTwoShells) {
    const MeshValidationReport r = validate(two_cubes(Vector3d(5, 0, 0)));
    expect_clean_edges(r);
    EXPECT_EQ(r.component_count, 2u);
    ASSERT_EQ(r.shells.size(), 2u);
    EXPECT_EQ(r.shells[0].triangle_count, 12u);
    EXPECT_TRUE(r.shells[1].closed);
    EXPECT_NEAR(r.shells[1].signed_volume_mm3, 1.0, volume_bound_mm3(6.0));
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, VertexOnlyTouchingCubesAreTwoEdgeConnectedShells) {
    // Cube B = cube A + (1,1,1) shares exactly the vertex (1,1,1) after
    // exact welding. Edge connectivity gives two shells; the shared vertex is
    // non-manifold.
    const TriangleMesh m = welded(two_cubes(Vector3d(1, 1, 1)));
    EXPECT_EQ(m.vertex_count(), 15u);
    const MeshValidationReport r = validate(m);
    expect_clean_edges(r);
    EXPECT_EQ(r.component_count, 2u);
    EXPECT_EQ(r.vertex_manifold, CheckResult::Fail);
    EXPECT_FALSE(r.watertight);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, InterpenetratingCubesAreSelfIntersecting) {
    // Open3D IsSelfIntersecting on cubes overlapping in [0.5, 1]^3.
    const MeshValidationReport r = validate(two_cubes(Vector3d(0.5, 0.5, 0.5)));
    expect_clean_edges(r);
    EXPECT_EQ(r.self_intersection, CheckResult::Fail);
    EXPECT_FALSE(r.watertight);
    EXPECT_FALSE(r.topology_prerequisites_met);
}

TEST(MeshValidation, NonFiniteGeometryIsAnErrorAndLeavesReportUnchanged) {
    const TriangleMesh m = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1e200, 0, 0), Vector3d(0, 1e200, 0)},
        {{0, 1, 2}});
    MeshValidationReport r;
    r.triangle_count = 42;
    EXPECT_FALSE(validate_mesh(m, r).is_ok());
    EXPECT_EQ(r.triangle_count, 42u);
}

TEST(MeshValidation, RigidMotionPreservesTopologyVerdict) {
    const TriangleMesh m =
        transformed(unit_cube(), motion_rotation(), motion_translation_mm());
    const MeshValidationReport r = validate(m);
    expect_clean_edges(r);
    EXPECT_TRUE(r.topology_prerequisites_met);
    EXPECT_NEAR(r.signed_volume_mm3, 1.0, volume_bound_mm3(40.0));
}

}  // namespace
