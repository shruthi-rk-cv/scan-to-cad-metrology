// Unit tests for scan_to_cad::compute_unsigned_deviation (SPEC §2, §9.1, §11,
// §13, §15.1).
//
// Numerical bounds
// ----------------
// Exact fixtures: a 40 x 25 x 10 mm box with integer vertices and query
// points with integer or dyadic coordinates, so that the Float32 backend
// input is exact and the refined distances are exact in double up to one
// square root. Bound: c * eps * s (SPEC §15.1, c = 100, eps = 2.2e-16,
// s = maximum coordinate magnitude of fixture and queries, mm).
//
// Backend precision test: the box is translated by 1000 mm so that Float32
// rounding is visible; the double reference is the minimum over all
// triangles of closest_point_on_triangle. Bound B = 16 * FLT_EPSILON * s,
// chosen before measurement as the allowance used by the production
// consistency check (backend_consistency_tolerance_mm); it is a test bound
// for this fixture, not a general accuracy specification. The observed
// maximum residual is printed as "[residual]". Fixed seed (std::mt19937_64,
// seed 20240601), no std::random_device.
//
// Manufacturing tolerances are not used anywhere in this file (SPEC §12).

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>

#include <gtest/gtest.h>

#include "cad/mesh_geometry.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using cad_test::length_bound_mm;
using cad_test::make_mesh;
using cad_test::Tri;
using cad_test::Vector3d;
using namespace scan_to_cad;

TriangleMesh box(const Vector3d& size, const Vector3d& offset = Vector3d::Zero()) {
    std::vector<Vector3d> v = cad_test::cube_vertices();
    for (Vector3d& x : v) {
        x = x.cwiseProduct(size) + offset;
    }
    return make_mesh(std::move(v), cad_test::cube_triangles());
}

PointCloud cloud(std::vector<Vector3d> pts) {
    PointCloud c;
    const Status s = PointCloud::from_points(std::move(pts), c);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return c;
}

MeshDistanceIndex index_for(const TriangleMesh& mesh) {
    MeshDistanceIndex idx;
    MeshDistanceOutcome o;
    const Status s = MeshDistanceIndex::build(mesh, 1, idx, o);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return idx;
}

UnsignedDeviationResult run(const PointCloud& scan, const RigidTransform& T,
                            const TriangleMesh& mesh) {
    const MeshDistanceIndex idx = index_for(mesh);
    UnsignedDeviationResult r;
    DeviationOutcome o = DeviationOutcome::InvalidInput;
    const Status s = compute_unsigned_deviation(scan, T, mesh, idx, r, o);
    EXPECT_TRUE(s.is_ok()) << s.message();
    EXPECT_EQ(o, DeviationOutcome::Success);
    return r;
}

void expect_identity(const DeviationCounts& c) {
    EXPECT_EQ(c.input_points, c.excluded_non_finite + c.query_failed + c.measured);
}

TEST(PointToMeshDeviation, KnownDistancesToBox) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    const std::vector<Vector3d> pts = {
        Vector3d(15, 7, 13),     // above the top face: 3
        Vector3d(-5, 7, 5),      // left of the x = 0 face: 5
        Vector3d(-3, -4, 5),     // beyond the x = 0, y = 0 edge: 5
        Vector3d(-1, -2, -2),    // beyond the corner at the origin: 3
        Vector3d(15, 7, 7),      // inside, nearest the top face: 3
        Vector3d(15, 0, 5)};     // on the y = 0 face: genuine zero deviation
    const std::vector<double> expected = {3, 5, 5, 3, 3, 0};
    const UnsignedDeviationResult r = run(cloud(pts), RigidTransform(), mesh);
    ASSERT_EQ(r.points.size(), pts.size());
    const double bound = length_bound_mm(40.0);
    for (std::size_t i = 0; i < pts.size(); ++i) {
        ASSERT_TRUE(r.points[i].is_valid()) << i;
        EXPECT_NEAR(r.points[i].measurement->distance_mm, expected[i], bound) << i;
        EXPECT_LT(r.points[i].measurement->face, mesh.triangle_count());
    }
    // The zero deviation is a valid measurement, distinguishable from an
    // invalid record, which has no measurement at all.
    EXPECT_TRUE(r.points[5].measurement.has_value());
    EXPECT_EQ(r.counts.measured, pts.size());
    expect_identity(r.counts);
}

TEST(PointToMeshDeviation, TransformDirectionIsScanToCad) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    Eigen::Matrix3d R;
    R << 0, -1, 0, 1, 0, 0, 0, 0, 1;  // +90 degrees about z, exact entries
    RigidTransform T;
    ASSERT_TRUE(
        RigidTransform::from_rotation_translation(R, Vector3d(10, -7, 2), 1e-12, T)
            .is_ok());
    const Vector3d p_cad_target(15, 7, 13);  // 3 mm above the top face
    const Vector3d p_scan = T.inverse().apply(p_cad_target);

    const UnsignedDeviationResult r = run(cloud({p_scan}), T, mesh);
    ASSERT_TRUE(r.points[0].is_valid());
    const double bound = length_bound_mm(40.0);
    EXPECT_NEAR(r.points[0].measurement->distance_mm, 3.0, bound);
    EXPECT_NEAR((r.points[0].measurement->point_cad_mm - p_cad_target).norm(), 0.0,
                bound);

    // The reverse direction maps the point somewhere else entirely.
    const UnsignedDeviationResult wrong = run(cloud({p_scan}), T.inverse(), mesh);
    ASSERT_TRUE(wrong.points[0].is_valid());
    EXPECT_GT((wrong.points[0].measurement->point_cad_mm - p_cad_target).norm(),
              10.0);
}

TEST(PointToMeshDeviation, OrderIdentityAndAccountingWithInvalidPoints) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    const double nan = std::nan("");
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<Vector3d> pts = {
        Vector3d(15, 7, 13),      // 0 valid, 3
        Vector3d(nan, 0, 0),      // 1 non-finite
        Vector3d(1e39, 0, 0),     // 2 finite, not representable in Float32
        Vector3d(-5, 7, 5),       // 3 valid, 5
        Vector3d(0, inf, 0),      // 4 non-finite
        Vector3d(15, 0, 5)};      // 5 valid, 0
    const UnsignedDeviationResult r = run(cloud(pts), RigidTransform(), mesh);
    ASSERT_EQ(r.points.size(), pts.size());
    const DeviationValidity expect_v[] = {
        DeviationValidity::Valid,          DeviationValidity::NonFinitePoint,
        DeviationValidity::QueryFailed,    DeviationValidity::Valid,
        DeviationValidity::NonFinitePoint, DeviationValidity::Valid};
    for (std::size_t i = 0; i < pts.size(); ++i) {
        EXPECT_EQ(r.points[i].index, i);
        EXPECT_EQ(r.points[i].validity, expect_v[i]) << i;
        EXPECT_EQ(r.points[i].measurement.has_value(), r.points[i].is_valid()) << i;
    }
    EXPECT_EQ(r.counts.input_points, 6u);
    EXPECT_EQ(r.counts.excluded_non_finite, 2u);
    EXPECT_EQ(r.counts.query_failed, 1u);
    EXPECT_EQ(r.counts.measured, 3u);
    expect_identity(r.counts);

    // Reversing the input reverses the records; values are unchanged.
    std::vector<Vector3d> rev(pts.rbegin(), pts.rend());
    const UnsignedDeviationResult rr = run(cloud(rev), RigidTransform(), mesh);
    ASSERT_EQ(rr.points.size(), pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const PointDeviation& a = r.points[pts.size() - 1 - i];
        const PointDeviation& b = rr.points[i];
        EXPECT_EQ(b.index, i);
        EXPECT_EQ(a.validity, b.validity);
        if (a.is_valid()) {
            EXPECT_EQ(a.measurement->distance_mm, b.measurement->distance_mm);
        }
    }
    EXPECT_EQ(rr.counts.measured, r.counts.measured);
}

TEST(PointToMeshDeviation, TransformedPointOutsideFloat32IsQueryFailed) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    RigidTransform T;
    ASSERT_TRUE(RigidTransform::from_rotation_translation(
                    Eigen::Matrix3d::Identity(), Vector3d(1e39, 0, 0), 1e-12, T)
                    .is_ok());
    const UnsignedDeviationResult r = run(cloud({Vector3d(1, 2, 3)}), T, mesh);
    ASSERT_EQ(r.points.size(), 1u);
    EXPECT_EQ(r.points[0].validity, DeviationValidity::QueryFailed);
    EXPECT_FALSE(r.points[0].measurement.has_value());
    EXPECT_EQ(r.counts.query_failed, 1u);
    EXPECT_EQ(r.counts.measured, 0u);
    expect_identity(r.counts);
}

TEST(PointToMeshDeviation, WholeCallFailuresLeaveOutputUnchanged) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    const MeshDistanceIndex idx = index_for(mesh);
    const PointCloud scan = cloud({Vector3d(15, 7, 13)});

    UnsignedDeviationResult sentinel;
    sentinel.counts.input_points = 99;
    sentinel.points.resize(2);
    UnsignedDeviationResult r = sentinel;
    DeviationOutcome o = DeviationOutcome::Success;

    // Empty cloud.
    EXPECT_FALSE(compute_unsigned_deviation(PointCloud(), RigidTransform(), mesh,
                                            idx, r, o).is_ok());
    EXPECT_EQ(o, DeviationOutcome::InvalidInput);
    // Unbuilt index.
    EXPECT_FALSE(compute_unsigned_deviation(scan, RigidTransform(), mesh,
                                            MeshDistanceIndex(), r, o).is_ok());
    EXPECT_EQ(o, DeviationOutcome::InvalidInput);
    // Index built from a different mesh.
    const TriangleMesh other = make_mesh({Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                                          Vector3d(0, 1, 0)}, {Tri{0, 1, 2}});
    EXPECT_FALSE(compute_unsigned_deviation(scan, RigidTransform(), other, idx, r,
                                            o).is_ok());
    EXPECT_EQ(o, DeviationOutcome::InvalidInput);
    // Index built from a different mesh with the same triangle count.
    const TriangleMesh shifted = box(Vector3d(40, 25, 10), Vector3d(1, 0, 0));
    ASSERT_EQ(shifted.triangle_count(), mesh.triangle_count());
    EXPECT_FALSE(compute_unsigned_deviation(scan, RigidTransform(), shifted, idx,
                                            r, o).is_ok());
    EXPECT_EQ(o, DeviationOutcome::InvalidInput);
    // Non-finite transform (composition overflows to infinity).
    RigidTransform big;
    ASSERT_TRUE(RigidTransform::from_rotation_translation(
                    Eigen::Matrix3d::Identity(), Vector3d(1e308, 0, 0), 1e-12, big)
                    .is_ok());
    EXPECT_FALSE(compute_unsigned_deviation(scan, big.compose(big), mesh, idx, r,
                                            o).is_ok());
    EXPECT_EQ(o, DeviationOutcome::InvalidInput);

    EXPECT_EQ(r.counts.input_points, 99u);
    EXPECT_EQ(r.points.size(), 2u);
}

TEST(PointToMeshDeviation, RefineCandidateConsistencyCheck) {
    const TriangleMesh mesh = box(Vector3d(40, 25, 10));
    const double scale = 40.0;
    const Vector3d p(15, 7, 13);  // projects to (15, 7, 10) on the top face
    // Triangle 2 or 3 contains the projection; find the one that does.
    ClosestFaceCandidate cand;
    cand.closest_point_mm = Vector3d(15, 7, 10);
    SurfaceMeasurement m;
    std::size_t good = 99;
    for (std::size_t f : {2u, 3u}) {
        cand.face = f;
        if (refine_candidate(mesh, p, cand, scale, m).is_ok()) {
            good = f;
        }
    }
    ASSERT_NE(good, 99u);
    cand.face = good;
    ASSERT_TRUE(refine_candidate(mesh, p, cand, scale, m).is_ok());
    EXPECT_NEAR(m.distance_mm, 3.0, length_bound_mm(40.0));
    EXPECT_EQ(m.face, good);

    const double tol = backend_consistency_tolerance_mm(scale, p);
    EXPECT_NEAR(tol, 16.0 * FLT_EPSILON * 40.0, 1e-12);

    // A backend point displaced by half the tolerance is accepted; by twice
    // the tolerance it is rejected.
    ClosestFaceCandidate near_c = cand;
    near_c.closest_point_mm += Vector3d(0.5 * tol, 0, 0);
    EXPECT_TRUE(refine_candidate(mesh, p, near_c, scale, m).is_ok());
    ClosestFaceCandidate far_c = cand;
    far_c.closest_point_mm += Vector3d(2.0 * tol, 0, 0);
    const SurfaceMeasurement before = m;
    EXPECT_FALSE(refine_candidate(mesh, p, far_c, scale, m).is_ok());
    EXPECT_EQ(m.distance_mm, before.distance_mm);  // unchanged on error

    // Near tie: a point equidistant from the top and right faces (x = 40,
    // z = 10) may be assigned to either; both are accepted and give the same
    // distance, because the check is against the selected triangle only.
    const Vector3d tie(41, 7, 11);
    double d_prev = -1.0;
    int accepted = 0;
    for (std::size_t f = 0; f < mesh.triangle_count(); ++f) {
        Vector3d c;
        TriangleRegion region;
        if (!closest_point_on_triangle(mesh, f, tie, c, region).is_ok() ||
            (tie - c).norm() > std::sqrt(2.0) + 1e-9) {
            continue;
        }
        ClosestFaceCandidate t;
        t.face = f;
        t.closest_point_mm = c;
        SurfaceMeasurement mm;
        ASSERT_TRUE(refine_candidate(mesh, tie, t, scale, mm).is_ok());
        if (d_prev >= 0.0) {
            EXPECT_NEAR(mm.distance_mm, d_prev, length_bound_mm(41.0));
        }
        d_prev = mm.distance_mm;
        ++accepted;
    }
    EXPECT_GE(accepted, 2);

    // Structural rejections.
    ClosestFaceCandidate bad = cand;
    bad.face = mesh.triangle_count();
    EXPECT_FALSE(refine_candidate(mesh, p, bad, scale, m).is_ok());
    const TriangleMesh deg =
        make_mesh({Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(2, 0, 0)},
                  {Tri{0, 1, 2}});
    ClosestFaceCandidate dc;
    dc.face = 0;
    EXPECT_FALSE(refine_candidate(deg, Vector3d(0, 1, 0), dc, 2.0, m).is_ok());
}

TEST(PointToMeshDeviation, BackendPrecisionAtLargeCoordinatesIsEmpirical) {
    const Vector3d offset(1000, 1000, 1000);
    const TriangleMesh mesh = box(Vector3d(40, 25, 10), offset);
    std::mt19937_64 rng(20240601);
    std::uniform_real_distribution<double> ux(-5, 45), uy(-5, 30), uz(-5, 15);
    std::vector<Vector3d> pts;
    for (int i = 0; i < 2000; ++i) {
        pts.push_back(Vector3d(ux(rng), uy(rng), uz(rng)) + offset);
    }
    const UnsignedDeviationResult r = run(cloud(pts), RigidTransform(), mesh);
    EXPECT_EQ(r.counts.measured, pts.size());  // none rejected by the check
    expect_identity(r.counts);

    const double s = 1045.0;
    const double bound = 16.0 * FLT_EPSILON * s;
    double worst = 0.0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        double best = 1e300;
        for (std::size_t f = 0; f < mesh.triangle_count(); ++f) {
            Vector3d c;
            TriangleRegion region;
            ASSERT_TRUE(closest_point_on_triangle(mesh, f, pts[i], c, region).is_ok());
            best = std::min(best, (pts[i] - c).norm());
        }
        ASSERT_TRUE(r.points[i].is_valid());
        const double d = r.points[i].measurement->distance_mm;
        EXPECT_GE(d, best - length_bound_mm(s));  // never below the true minimum
        worst = std::max(worst, d - best);
    }
    EXPECT_LE(worst, bound);
    std::cout << "[residual] max (selected-triangle distance - exact minimum) = "
              << worst << " mm at s = " << s << " mm (empirical, not a guarantee)\n";
}

}  // namespace
