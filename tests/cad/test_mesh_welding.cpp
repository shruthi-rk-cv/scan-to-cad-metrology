// Exact-coordinate vertex welding (SPEC §4.1). Fixtures are literals; no RNG.

#include <cmath>

#include <gtest/gtest.h>

#include "cad/mesh_welding.hpp"
#include "test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::Status;
using scan_to_cad::WeldSummary;
using scan_to_cad::weld_vertices_exact;

// Unit cube with every triangle owning its three vertices (36 vertices).
TriangleMesh unshared_cube() {
    const TriangleMesh c = unit_cube();
    std::vector<Vector3d> v;
    std::vector<Tri> t;
    for (const Tri& tri : c.triangles()) {
        const int base = static_cast<int>(v.size());
        for (int k : tri) {
            v.push_back(c.vertex_mm(static_cast<std::size_t>(k)));
        }
        t.push_back({base, base + 1, base + 2});
    }
    return make_mesh(std::move(v), std::move(t));
}

TEST(Welding, UnsharedCubeBecomesEightVerticesWithWindingPreserved) {
    const TriangleMesh in = unshared_cube();
    ASSERT_EQ(in.vertex_count(), 36u);
    TriangleMesh out;
    WeldSummary summary;
    ASSERT_TRUE(weld_vertices_exact(in, out, &summary).is_ok());
    EXPECT_EQ(summary.input_vertices, 36u);
    EXPECT_EQ(summary.output_vertices, 8u);
    EXPECT_EQ(out.vertex_count(), 8u);
    ASSERT_EQ(out.triangle_count(), in.triangle_count());
    // Same triangle order, same vertex order within each triangle, same
    // coordinates (exact equality).
    for (std::size_t i = 0; i < in.triangle_count(); ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            EXPECT_EQ(out.vertex_mm(static_cast<std::size_t>(out.triangle(i)[k])),
                      in.vertex_mm(static_cast<std::size_t>(in.triangle(i)[k])));
        }
    }
}

TEST(Welding, VertexIdsFollowFirstOccurrence) {
    const TriangleMesh in = make_mesh(
        {Vector3d(5, 0, 0), Vector3d(1, 0, 0), Vector3d(5, 0, 0),
         Vector3d(0, 1, 0)},
        {{0, 1, 3}, {2, 3, 1}});
    TriangleMesh out;
    ASSERT_TRUE(weld_vertices_exact(in, out).is_ok());
    ASSERT_EQ(out.vertex_count(), 3u);
    EXPECT_EQ(out.vertex_mm(0), Vector3d(5, 0, 0));
    EXPECT_EQ(out.vertex_mm(1), Vector3d(1, 0, 0));
    EXPECT_EQ(out.vertex_mm(2), Vector3d(0, 1, 0));
    EXPECT_EQ(out.triangle(0), (Tri{0, 1, 2}));
    EXPECT_EQ(out.triangle(1), (Tri{0, 2, 1}));
}

TEST(Welding, NegativeAndPositiveZeroAreEqual) {
    const TriangleMesh in = make_mesh(
        {Vector3d(-0.0, 0, 0), Vector3d(0.0, -0.0, 0), Vector3d(1, 0, 0),
         Vector3d(0, 1, 0)},
        {{0, 2, 3}, {1, 3, 2}});
    TriangleMesh out;
    ASSERT_TRUE(weld_vertices_exact(in, out).is_ok());
    EXPECT_EQ(out.vertex_count(), 3u);
}

TEST(Welding, AdjacentDoublesAreNotMerged) {
    const double next = std::nextafter(1.0, 2.0);
    const TriangleMesh in = make_mesh(
        {Vector3d(1, 0, 0), Vector3d(next, 0, 0), Vector3d(0, 1, 0)},
        {{0, 1, 2}});
    TriangleMesh out;
    ASSERT_TRUE(weld_vertices_exact(in, out).is_ok());
    EXPECT_EQ(out.vertex_count(), 3u);
}

TEST(Welding, CollapsedTriangleIsKeptNotRemoved) {
    const TriangleMesh in = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(0, 0, 0), Vector3d(1, 0, 0)}, {{0, 1, 2}});
    TriangleMesh out;
    ASSERT_TRUE(weld_vertices_exact(in, out).is_ok());
    ASSERT_EQ(out.triangle_count(), 1u);
    EXPECT_EQ(out.vertex_count(), 2u);
    EXPECT_EQ(out.triangle(0), (Tri{0, 0, 1}));
}

TEST(Welding, IsIdempotentAndDeterministic) {
    const TriangleMesh in = unshared_cube();
    TriangleMesh a, b, c;
    ASSERT_TRUE(weld_vertices_exact(in, a).is_ok());
    ASSERT_TRUE(weld_vertices_exact(in, b).is_ok());
    ASSERT_TRUE(weld_vertices_exact(a, c).is_ok());
    EXPECT_EQ(a.vertices_mm(), b.vertices_mm());
    EXPECT_EQ(a.triangles(), b.triangles());
    EXPECT_EQ(a.vertices_mm(), c.vertices_mm());
    EXPECT_EQ(a.triangles(), c.triangles());
}

}  // namespace
