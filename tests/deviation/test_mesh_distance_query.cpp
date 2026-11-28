// Unit tests for scan_to_cad::MeshDistanceIndex (SPEC §6.10).
//
// The adapter returns Float32 candidates. Fixtures use an 8 mm cube with
// integer vertex coordinates and integer or dyadic query coordinates, which
// are exactly representable in Float32; the backend's closest point is then
// compared with an analytic point using a Float32-scale allowance
//     B = 16 * FLT_EPSILON * s,    s = maximum coordinate magnitude (mm).
// This allowance is a test-only numerical bound (SPEC §12); it is not shared
// with, or derived from, any manufacturing tolerance. It is not a guarantee
// about the backend: it is the a-priori allowance used by the production
// consistency check, and the observed residual for these fixtures is printed
// as a "[residual]" line for review.
//
// Reproducibility: a thread count of 1 is passed explicitly; the test also
// runs with OMP_NUM_THREADS=1 (CMake).

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <optional>
#include <vector>

#include <gtest/gtest.h>

#include "adapters/mesh_distance_query.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using cad_test::make_mesh;
using cad_test::Tri;
using cad_test::Vector3d;
using scan_to_cad::ClosestFaceCandidate;
using scan_to_cad::MeshDistanceIndex;
using scan_to_cad::MeshDistanceOutcome;
using scan_to_cad::TriangleMesh;

TriangleMesh cube8() {
    return make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 8.0),
                     cad_test::cube_triangles());
}

MeshDistanceIndex build_index(const TriangleMesh& mesh) {
    MeshDistanceIndex idx;
    MeshDistanceOutcome o = MeshDistanceOutcome::BackendFailure;
    const auto s = MeshDistanceIndex::build(mesh, 1, idx, o);
    EXPECT_TRUE(s.is_ok()) << s.message();
    EXPECT_EQ(o, MeshDistanceOutcome::Success);
    return idx;
}

TEST(MeshDistanceIndex, ClosestFacesKnownQueriesKeepOrderAndCount) {
    const TriangleMesh mesh = cube8();
    const MeshDistanceIndex idx = build_index(mesh);
    EXPECT_TRUE(idx.is_built());
    EXPECT_EQ(idx.triangle_count(), 12u);

    const std::vector<Vector3d> q = {Vector3d(2, 3, 20),   // above top face
                                     Vector3d(-5, 3, 2),   // left of x = 0
                                     Vector3d(3, 2, 2)};   // inside; ties, face not asserted
    const std::vector<Vector3d> expected = {Vector3d(2, 3, 8),
                                            Vector3d(0, 3, 2)};
    std::vector<std::optional<ClosestFaceCandidate>> out;
    MeshDistanceOutcome o = MeshDistanceOutcome::BackendFailure;
    ASSERT_TRUE(idx.closest_faces(q, out, o).is_ok());
    ASSERT_EQ(out.size(), q.size());
    const double bound = 16.0 * FLT_EPSILON * 20.0;
    double worst = 0.0;
    for (std::size_t i = 0; i + 1 < q.size(); ++i) {
        ASSERT_TRUE(out[i].has_value());
        worst = std::max(worst, (out[i]->closest_point_mm - expected[i]).norm());
        EXPECT_LT(out[i]->face, 12u);
    }
    EXPECT_LE(worst, bound);
    // Top face triangles are indices 2 and 3; left face (x = 0) are 8 and 9.
    EXPECT_TRUE(out[0]->face == 2u || out[0]->face == 3u);
    EXPECT_TRUE(out[1]->face == 8u || out[1]->face == 9u);
    ASSERT_TRUE(out[2].has_value());
    std::cout << "[residual] max closest-point error = " << worst << " mm\n";
}

TEST(MeshDistanceIndex, UnanswerableQueriesAreNulloptNotFailure) {
    const MeshDistanceIndex idx = build_index(cube8());
    const std::vector<Vector3d> q = {Vector3d(2, 3, 20),
                                     Vector3d(std::nan(""), 0, 0),
                                     Vector3d(1e300, 0, 0),  // beyond Float32
                                     Vector3d(-5, 3, 2)};
    std::vector<std::optional<ClosestFaceCandidate>> out;
    MeshDistanceOutcome o = MeshDistanceOutcome::BackendFailure;
    ASSERT_TRUE(idx.closest_faces(q, out, o).is_ok());
    EXPECT_EQ(o, MeshDistanceOutcome::Success);
    ASSERT_EQ(out.size(), 4u);
    EXPECT_TRUE(out[0].has_value());
    EXPECT_FALSE(out[1].has_value());
    EXPECT_FALSE(out[2].has_value());
    EXPECT_TRUE(out[3].has_value());
}

TEST(MeshDistanceIndex, SingleThreadedRepeatedQueriesAreIdentical) {
    const MeshDistanceIndex idx = build_index(cube8());
    std::vector<Vector3d> q;
    for (int i = 0; i < 200; ++i) {
        q.emplace_back(0.37 * i - 10.0, 0.21 * i - 3.0, 0.11 * i - 1.0);
    }
    std::vector<std::optional<ClosestFaceCandidate>> a, b;
    MeshDistanceOutcome o;
    ASSERT_TRUE(idx.closest_faces(q, a, o).is_ok());
    ASSERT_TRUE(idx.closest_faces(q, b, o).is_ok());
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        ASSERT_TRUE(a[i].has_value() && b[i].has_value());
        EXPECT_EQ(a[i]->face, b[i]->face);
        EXPECT_EQ(a[i]->closest_point_mm, b[i]->closest_point_mm);
    }
}

TEST(MeshDistanceIndex, InvalidInputAndFailureLeavesOutputUnchanged) {
    MeshDistanceIndex unbuilt;
    std::vector<std::optional<ClosestFaceCandidate>> out(3);
    MeshDistanceOutcome o = MeshDistanceOutcome::Success;
    EXPECT_FALSE(unbuilt.closest_faces({Vector3d(0, 0, 0)}, out, o).is_ok());
    EXPECT_EQ(o, MeshDistanceOutcome::InvalidInput);
    EXPECT_EQ(out.size(), 3u);

    MeshDistanceIndex idx;
    EXPECT_FALSE(MeshDistanceIndex::build(cube8(), -1, idx, o).is_ok());
    EXPECT_EQ(o, MeshDistanceOutcome::InvalidInput);
    EXPECT_FALSE(idx.is_built());
}

TEST(MeshDistanceIndex, Float32ConversionSafeguards) {
    MeshDistanceIndex idx;
    MeshDistanceOutcome o = MeshDistanceOutcome::Success;

    // A finite double vertex beyond the Float32 range.
    const TriangleMesh huge =
        make_mesh({Vector3d(0, 0, 0), Vector3d(1e39, 0, 0), Vector3d(0, 1, 0)},
                  {Tri{0, 1, 2}});
    EXPECT_FALSE(MeshDistanceIndex::build(huge, 1, idx, o).is_ok());
    EXPECT_EQ(o, MeshDistanceOutcome::Float32Conversion);
    EXPECT_FALSE(idx.is_built());

    // Non-degenerate in double (area 5e-10 mm^2), but vertices 0 and 1 are
    // equal after conversion to Float32 (spacing near 1000 is 6.1e-5 mm).
    const TriangleMesh collapsed = make_mesh(
        {Vector3d(1000, 1000, 1000), Vector3d(1000 + 1e-9, 1000, 1000),
         Vector3d(1000, 1001, 1000)},
        {Tri{0, 1, 2}});
    EXPECT_FALSE(MeshDistanceIndex::build(collapsed, 1, idx, o).is_ok());
    EXPECT_EQ(o, MeshDistanceOutcome::Float32Conversion);
    EXPECT_FALSE(idx.is_built());

    // A triangle already degenerate in double is accepted (mesh validation
    // reports it, SPEC §7).
    const TriangleMesh with_degenerate = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0),
         Vector3d(2, 0, 0)},
        {Tri{0, 1, 2}, Tri{0, 1, 3}});
    EXPECT_TRUE(MeshDistanceIndex::build(with_degenerate, 1, idx, o).is_ok());
    EXPECT_TRUE(idx.is_built());
}

}  // namespace
