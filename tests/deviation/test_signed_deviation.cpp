// Unit tests for the signed and normal-projected deviation
// (deviation/signed_deviation.hpp; SPEC §2, §7, §9.1, §11, §15.1).
//
// Fixtures: an 8 mm cube with integer vertices, query points with integer or
// dyadic coordinates (exact in Float32), so analytic distances are exact in
// double up to one square root. Bound c * eps * s (SPEC §15.1, c = 100,
// s = 40 mm, the largest coordinate magnitude of fixture and queries rounded
// up); the normal-projected values add a division by sqrt 2 or sqrt 3 and use
// the same bound. The ambiguity-band tests use displacements chosen by the
// band formula 16 * FLT_EPSILON * s (an allowance reused from SPEC §6.10, not
// a manufacturing tolerance). Single-thread index (thread count 1).

#include <cfloat>
#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "deviation/signed_deviation.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using cad_test::length_bound_mm;
using cad_test::Vector3d;
using namespace scan_to_cad;

constexpr double kS = 40.0;

TriangleMesh cube8() {
    return cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 8.0),
                               cad_test::cube_triangles());
}

struct Fixture {
    TriangleMesh mesh;
    MeshValidationReport report;
    MeshDistanceIndex index;
    MeshPseudonormals pn;
    DeviationModeDecision decision;
};

MeshValidationReport validated_report_for(const TriangleMesh& m) {
    MeshValidationReport r;
    EXPECT_TRUE(validate_mesh(m, r).is_ok());
    return r;
}

Fixture make_fixture(const TriangleMesh& m) {
    Fixture f;
    f.mesh = m;
    EXPECT_TRUE(validate_mesh(f.mesh, f.report).is_ok());
    MeshDistanceOutcome o;
    EXPECT_TRUE(MeshDistanceIndex::build(f.mesh, 1, f.index, o).is_ok());
    (void)MeshPseudonormals::build(f.mesh, f.report, f.pn);  // may be ineligible
    EXPECT_TRUE(select_deviation_mode(f.report, f.mesh, f.index, f.pn, f.decision)
                    .is_ok());
    return f;
}

UnsignedDeviationResult measure(const Fixture& f, std::vector<Vector3d> pts) {
    PointCloud cloud;
    EXPECT_TRUE(PointCloud::from_points(std::move(pts), cloud).is_ok());
    UnsignedDeviationResult r;
    DeviationOutcome o;
    EXPECT_TRUE(compute_unsigned_deviation(cloud, RigidTransform(), f.mesh, f.index,
                                           r, o).is_ok());
    return r;
}

SignedDeviationResult sign(const Fixture& f, const UnsignedDeviationResult& u) {
    SignedDeviationResult s;
    SignedOutcome o;
    const Status st = compute_signed_deviation(u, f.mesh, f.pn, f.decision, s, o);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return s;
}

void expect_ledger(const SignCounts& c) {
    EXPECT_EQ(c.input_points, c.no_unsigned_measurement + c.not_attempted +
                                  c.determined + c.ambiguous);
    EXPECT_EQ(c.unsigned_valid, c.not_attempted + c.determined + c.ambiguous);
}

TEST(DeviationMode, ClosedOutwardCubeIsSignedAfterVerification) {
    const Fixture f = make_fixture(cube8());
    EXPECT_EQ(f.decision.mode, DeviationMode::Signed);
    EXPECT_TRUE(f.decision.reasons.empty());
    EXPECT_TRUE(f.decision.topology_prerequisites_met);
    EXPECT_TRUE(f.decision.shell_nesting_inapplicable);
    EXPECT_EQ(f.decision.sign_verification, CheckResult::Pass);
    EXPECT_EQ(f.decision.mesh_fingerprint, mesh_fingerprint(f.mesh));
    // Validation-stage evidence is not a final claim and stays unchanged.
    EXPECT_FALSE(f.report.signed_distance_eligible);
}

TEST(DeviationMode, IneligibleMeshesFallBackWithReasons) {
    const TriangleMesh cube = cube8();
    const std::vector<TriangleMesh> bad = {
        cad_test::reversed_winding(cube),      // inward orientation
        cad_test::without_triangle(cube, 0),   // open
        cad_test::two_cubes(Vector3d(20, 0, 0))};  // two shells
    for (const TriangleMesh& m : bad) {
        const Fixture f = make_fixture(m);
        EXPECT_EQ(f.decision.mode, DeviationMode::UnsignedFallback);
        EXPECT_FALSE(f.decision.reasons.empty());
        EXPECT_EQ(f.decision.sign_verification, CheckResult::NotEvaluated);
        EXPECT_FALSE(f.decision.topology_prerequisites_met);
    }
}

TEST(DeviationMode, ThinSolidFailsSignVerificationConservatively) {
    // Thickness 2e-5 mm: the half-clearance probes lie inside the Float32
    // ambiguity band, so verification cannot conclude and the mode falls back.
    std::vector<Vector3d> v = cad_test::cube_vertices();
    for (Vector3d& x : v) {
        x = x.cwiseProduct(Vector3d(40, 25, 2e-5));
    }
    const Fixture f = make_fixture(cad_test::make_mesh(v, cad_test::cube_triangles()));
    ASSERT_TRUE(f.decision.topology_prerequisites_met);
    EXPECT_EQ(f.decision.mode, DeviationMode::UnsignedFallback);
    EXPECT_EQ(f.decision.sign_verification, CheckResult::Fail);
    ASSERT_FALSE(f.decision.reasons.empty());
}

TEST(DeviationMode, RejectsEvidenceFromDifferentGeometry) {
    const Fixture f = make_fixture(cube8());
    const TriangleMesh open = cad_test::without_triangle(cube8(), 0);
    const TriangleMesh shifted = cad_test::make_mesh(
        cad_test::cube_vertices(Vector3d(1, 0, 0), 8.0), cad_test::cube_triangles());
    DeviationModeDecision d;
    // Report with different counts.
    EXPECT_FALSE(select_deviation_mode(validated_report_for(open), f.mesh, f.index,
                                       f.pn, d).is_ok());
    // Index and cache of another mesh with the same counts.
    EXPECT_FALSE(select_deviation_mode(f.report, shifted, f.index, f.pn, d).is_ok());
}

TEST(DeviationMode, ReportOfDifferentGeometryWithSameCountsAuthorizesNothing) {
    const Fixture f = make_fixture(cube8());
    const TriangleMesh shifted = cad_test::make_mesh(
        cad_test::cube_vertices(Vector3d(1, 0, 0), 8.0), cad_test::cube_triangles());
    // A genuine report, from validate_mesh, of a different mesh with the same
    // vertex and triangle counts and the same (eligible) topology.
    const MeshValidationReport other = validated_report_for(shifted);
    ASSERT_EQ(other.vertex_count, f.report.vertex_count);
    ASSERT_EQ(other.triangle_count, f.report.triangle_count);
    ASSERT_TRUE(other.topology_prerequisites_met);
    ASSERT_TRUE(other.outward_oriented);
    EXPECT_EQ(f.report.mesh_fingerprint, mesh_fingerprint(f.mesh));
    EXPECT_NE(other.mesh_fingerprint, f.report.mesh_fingerprint);

    MeshPseudonormals pn;
    EXPECT_FALSE(MeshPseudonormals::build(f.mesh, other, pn).is_ok());
    EXPECT_FALSE(pn.is_built());

    DeviationModeDecision d;
    d.reasons.push_back("sentinel");
    EXPECT_FALSE(select_deviation_mode(other, f.mesh, f.index, f.pn, d).is_ok());
    EXPECT_EQ(d.reasons.size(), 1u);  // unchanged: no mode was authorized

    // A report that did not come from validate_mesh carries no fingerprint.
    MeshValidationReport missing = f.report;
    missing.mesh_fingerprint = 0;
    EXPECT_FALSE(MeshPseudonormals::build(f.mesh, missing, pn).is_ok());
    EXPECT_FALSE(select_deviation_mode(missing, f.mesh, f.index, f.pn, d).is_ok());
}

TEST(SignedDeviation, KnownPointsAndMagnitudeEqualsUnsigned) {
    const Fixture f = make_fixture(cube8());
    const std::vector<Vector3d> pts = {
        Vector3d(4, 4, 13),    // above the top face: +5
        Vector3d(4, 4, 5),     // inside, nearest the top face: -3
        Vector3d(-3, -4, 4),   // beyond the vertical edge x = 0, y = 0: +5
        Vector3d(-1, -2, -2),  // beyond the corner at the origin: +3
        Vector3d(1, 1, 4),     // inside, tie between two faces: -1
        Vector3d(4, 0, 4)};    // exactly on the y = 0 face
    const double expected[] = {5, -3, 5, 3, -1, 0};
    const SideOfSurface side[] = {SideOfSurface::Outside, SideOfSurface::Inside,
                                  SideOfSurface::Outside, SideOfSurface::Outside,
                                  SideOfSurface::Inside, SideOfSurface::OnSurface};
    const UnsignedDeviationResult u = measure(f, pts);
    const SignedDeviationResult s = sign(f, u);
    ASSERT_EQ(s.points.size(), pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        ASSERT_EQ(s.points[i].sign_state, SignState::Determined) << i;
        ASSERT_TRUE(s.points[i].signed_measurement.has_value());
        EXPECT_NEAR(s.points[i].signed_measurement->signed_distance_mm, expected[i],
                    length_bound_mm(kS)) << i;
        EXPECT_EQ(s.points[i].signed_measurement->side, side[i]) << i;
        // The magnitude is exactly the existing double-refined distance.
        EXPECT_EQ(std::abs(s.points[i].signed_measurement->signed_distance_mm),
                  u.points[i].measurement->distance_mm) << i;
    }
    EXPECT_EQ(s.counts.determined, pts.size());
    EXPECT_EQ(s.counts.ambiguous, 0u);
    EXPECT_EQ(s.counts.not_attempted, 0u);
    expect_ledger(s.counts);
}

TEST(SignedDeviation, InwardOutwardDisplacementsAndNearSurfaceAmbiguity) {
    const Fixture f = make_fixture(cube8());
    const double band = 16.0 * FLT_EPSILON * 8.0;  // scale 8 mm at these points
    const double tiny = 1e-9;                      // far below the band
    ASSERT_LT(tiny, band);
    // Surface point (4, 0, 4) on the y = 0 face, outward normal (0,-1,0).
    const UnsignedDeviationResult u =
        measure(f, {Vector3d(4, -0.5, 4), Vector3d(4, 0.5, 4), Vector3d(4, -tiny, 4)});
    const SignedDeviationResult s = sign(f, u);
    ASSERT_EQ(s.points[0].sign_state, SignState::Determined);
    EXPECT_NEAR(s.points[0].signed_measurement->signed_distance_mm, 0.5,
                length_bound_mm(kS));
    ASSERT_EQ(s.points[1].sign_state, SignState::Determined);
    EXPECT_NEAR(s.points[1].signed_measurement->signed_distance_mm, -0.5,
                length_bound_mm(kS));
    // Within the band: ambiguous, unsigned kept, never converted to zero.
    EXPECT_EQ(s.points[2].sign_state, SignState::Ambiguous);
    EXPECT_EQ(s.points[2].ambiguity, SignAmbiguity::WithinFloat32Band);
    EXPECT_FALSE(s.points[2].signed_measurement.has_value());
    ASSERT_TRUE(u.points[2].is_valid());
    EXPECT_NEAR(u.points[2].measurement->distance_mm, tiny, 1e-15);
    EXPECT_GT(u.points[2].measurement->distance_mm, 0.0);
    EXPECT_EQ(s.counts.ambiguous, 1u);
    expect_ledger(s.counts);
}

TEST(SignedDeviation, AccountingInSignedMode) {
    const Fixture f = make_fixture(cube8());
    const double nan = std::nan("");
    const UnsignedDeviationResult u = measure(
        f, {Vector3d(4, 4, 13),     // 0 determined, outside
            Vector3d(nan, 0, 0),    // 1 non-finite: no unsigned measurement
            Vector3d(4, 4, 5),      // 2 determined, inside
            Vector3d(1e39, 0, 0),   // 3 not representable in Float32: query failed
            Vector3d(4, -1e-9, 4),  // 4 ambiguous
            Vector3d(4, 0, 4)});    // 5 on surface
    const SignedDeviationResult s = sign(f, u);
    ASSERT_EQ(s.points.size(), 6u);
    const SignState expect[] = {SignState::Determined, SignState::NoUnsignedMeasurement,
                                SignState::Determined, SignState::NoUnsignedMeasurement,
                                SignState::Ambiguous, SignState::Determined};
    for (std::size_t i = 0; i < 6; ++i) {
        EXPECT_EQ(s.points[i].index, i);
        EXPECT_EQ(s.points[i].sign_state, expect[i]) << i;
        EXPECT_EQ(s.points[i].signed_measurement.has_value(),
                  expect[i] == SignState::Determined) << i;
    }
    EXPECT_EQ(s.counts.input_points, 6u);
    EXPECT_EQ(s.counts.unsigned_valid, 4u);
    EXPECT_EQ(s.counts.no_unsigned_measurement, 2u);
    EXPECT_EQ(s.counts.not_attempted, 0u);
    EXPECT_EQ(s.counts.determined, 3u);
    EXPECT_EQ(s.counts.ambiguous, 1u);
    expect_ledger(s.counts);
}

TEST(SignedDeviation, FallbackKeepsUnsignedAndAccountsNotAttempted) {
    const double nan = std::nan("");
    const std::vector<Vector3d> pts = {Vector3d(4, 4, 13), Vector3d(nan, 0, 0),
                                       Vector3d(4, 4, 5)};
    // Reversed winding: pseudonormals unavailable, normal-projected absent.
    {
        const Fixture f = make_fixture(cad_test::reversed_winding(cube8()));
        ASSERT_EQ(f.decision.mode, DeviationMode::UnsignedFallback);
        const UnsignedDeviationResult u = measure(f, pts);
        const SignedDeviationResult s = sign(f, u);
        EXPECT_EQ(s.points[0].sign_state, SignState::NotAttempted);
        EXPECT_EQ(s.points[1].sign_state, SignState::NoUnsignedMeasurement);
        EXPECT_EQ(s.points[2].sign_state, SignState::NotAttempted);
        for (const PointSignedDeviation& p : s.points) {
            EXPECT_FALSE(p.signed_measurement.has_value());
            EXPECT_FALSE(p.normal_projected.has_value());
        }
        EXPECT_EQ(s.counts.not_attempted, 2u);
        EXPECT_EQ(s.counts.determined + s.counts.ambiguous, 0u);
        expect_ledger(s.counts);
        EXPECT_TRUE(u.points[0].is_valid());  // unsigned measurement preserved
    }
    // Two shells: fallback, but the oriented cache exists, so normal-projected
    // values are still published.
    {
        const Fixture f = make_fixture(cad_test::two_cubes(Vector3d(20, 0, 0)));
        ASSERT_EQ(f.decision.mode, DeviationMode::UnsignedFallback);
        ASSERT_TRUE(f.pn.is_built());
        const UnsignedDeviationResult u = measure(f, {Vector3d(0.5, 0.5, 3)});
        const SignedDeviationResult s = sign(f, u);
        EXPECT_EQ(s.points[0].sign_state, SignState::NotAttempted);
        EXPECT_FALSE(s.points[0].signed_measurement.has_value());
        ASSERT_TRUE(s.points[0].normal_projected.has_value());
        EXPECT_NEAR(s.points[0].normal_projected->value_mm, 2.0, length_bound_mm(kS));
        expect_ledger(s.counts);
    }
}

TEST(NormalProjected, AnalyticValuesAreApproximateAndDistinctFromDistance) {
    const Fixture f = make_fixture(cube8());
    // (2, 5, 13) projects into the interior of one top triangle; (4, 4, 13)
    // would lie above the shared diagonal, an edge of both.
    const UnsignedDeviationResult u = measure(
        f, {Vector3d(2, 5, 13), Vector3d(-3, -4, 4), Vector3d(-1, -2, -2)});
    const SignedDeviationResult s = sign(f, u);
    const double bound = length_bound_mm(kS);
    struct Expect { double dn; double dist; NormalSource src; };
    const Expect e[] = {{5.0, 5.0, NormalSource::Face},
                        {7.0 / std::sqrt(2.0), 5.0, NormalSource::Edge},
                        {5.0 / std::sqrt(3.0), 3.0, NormalSource::Vertex}};
    for (std::size_t i = 0; i < 3; ++i) {
        ASSERT_TRUE(s.points[i].normal_projected.has_value()) << i;
        EXPECT_NEAR(s.points[i].normal_projected->value_mm, e[i].dn, bound) << i;
        EXPECT_EQ(s.points[i].normal_projected->source, e[i].src) << i;
        EXPECT_NEAR(s.points[i].normal_projected->reference_normal.norm(), 1.0, bound);
        EXPECT_NEAR(u.points[i].measurement->distance_mm, e[i].dist, bound) << i;
    }
    // Edge and vertex values are not the exact distance.
    EXPECT_GT(std::abs(s.points[1].normal_projected->value_mm - 5.0), 1e-2);
    EXPECT_GT(std::abs(s.points[2].normal_projected->value_mm - 3.0), 1e-2);
}

TEST(SignedDeviation, UnsignedResultIsPreservedAndCarriesRegionAndIdentity) {
    const Fixture f = make_fixture(cube8());
    const UnsignedDeviationResult u = measure(f, {Vector3d(2, 5, 13), Vector3d(-1, -2, -2)});
    const UnsignedDeviationResult before = u;
    (void)sign(f, u);
    EXPECT_EQ(u.mesh_fingerprint, mesh_fingerprint(f.mesh));
    ASSERT_EQ(u.points.size(), before.points.size());
    for (std::size_t i = 0; i < u.points.size(); ++i) {
        EXPECT_EQ(u.points[i].measurement->distance_mm,
                  before.points[i].measurement->distance_mm);
        EXPECT_EQ(u.points[i].measurement->face, before.points[i].measurement->face);
    }
    EXPECT_EQ(u.points[0].measurement->region, TriangleRegion::Interior);
}

TEST(SignedDeviation, WholeCallFailuresOnGeometryMismatchAndContradictions) {
    const Fixture f = make_fixture(cube8());
    const UnsignedDeviationResult u = measure(f, {Vector3d(4, 4, 13)});
    // Another mesh with the same vertex and triangle counts.
    const Fixture g = make_fixture(cad_test::make_mesh(
        cad_test::cube_vertices(Vector3d(1, 0, 0), 8.0), cad_test::cube_triangles()));
    ASSERT_EQ(g.mesh.triangle_count(), f.mesh.triangle_count());

    SignedDeviationResult sentinel;
    sentinel.counts.input_points = 99;
    SignedDeviationResult out = sentinel;
    SignedOutcome o = SignedOutcome::Success;

    // Mesh differs from the one the unsigned result and decision refer to.
    EXPECT_FALSE(compute_signed_deviation(u, g.mesh, f.pn, f.decision, out, o).is_ok());
    EXPECT_EQ(o, SignedOutcome::InvalidInput);
    // Pseudonormal cache of another mesh.
    EXPECT_FALSE(compute_signed_deviation(u, f.mesh, g.pn, f.decision, out, o).is_ok());
    EXPECT_EQ(o, SignedOutcome::InvalidInput);
    // Decision of another mesh.
    EXPECT_FALSE(compute_signed_deviation(u, f.mesh, f.pn, g.decision, out, o).is_ok());
    EXPECT_EQ(o, SignedOutcome::InvalidInput);
    // Unsigned result of another mesh.
    const UnsignedDeviationResult ug = measure(g, {Vector3d(5, 4, 13)});
    EXPECT_FALSE(compute_signed_deviation(ug, f.mesh, f.pn, f.decision, out, o).is_ok());
    EXPECT_EQ(o, SignedOutcome::InvalidInput);
    // Contradictory decisions.
    DeviationModeDecision bad = f.decision;
    bad.sign_verification = CheckResult::NotEvaluated;
    EXPECT_FALSE(compute_signed_deviation(u, f.mesh, f.pn, bad, out, o).is_ok());
    DeviationModeDecision bad2 = f.decision;
    bad2.mode = DeviationMode::UnsignedFallback;  // fallback without reasons
    EXPECT_FALSE(compute_signed_deviation(u, f.mesh, f.pn, bad2, out, o).is_ok());
    // Signed mode without a built cache.
    EXPECT_FALSE(compute_signed_deviation(u, f.mesh, MeshPseudonormals(), f.decision,
                                          out, o).is_ok());

    EXPECT_EQ(out.counts.input_points, 99u);
    EXPECT_TRUE(out.points.empty());
}

}  // namespace
