// Unit tests for deviation/deviation_statistics.hpp (SPEC §2 Statistics, §6.6,
// §9.1, §11, §13, §15.1).
//
// Numerical bounds. Hand-built records use integer or exactly representable
// values, so the expected statistics are analytic. Bound c * eps * s (SPEC
// §15.1, c = 100) with s the largest value magnitude of the fixture rounded up
// (at least 1 mm); the observed residuals are at the level of one or two
// rounding errors of the final square root, well inside the bound. The
// pipeline test uses the 8 mm cube with integer or dyadic query points
// (distances exact up to one square root), s = 12 mm. Permutation invariance
// is exact (bitwise equality): the statistics are computed from the sorted
// multiset. Fixed seeds (std::mt19937_64), no std::random_device.
//
// Manufacturing tolerances are not used anywhere in this file (SPEC §12).

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include <gtest/gtest.h>

#include "deviation/deviation_statistics.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using cad_test::Vector3d;
using namespace scan_to_cad;

double bound(double s) { return cad_test::length_bound_mm(std::max(1.0, s)); }

TriangleMesh cube8() {
    return cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 8.0),
                               cad_test::cube_triangles());
}

enum class Kind { NonFinite, Failed, Det, Amb, NotAttempted };

struct Spec {
    Kind kind;
    double signed_mm = 0.0;           // Det: signed value; others: magnitude
    bool with_np = false;
    double np_mm = 0.0;
};

struct Records {
    UnsignedDeviationResult u;
    SignedDeviationResult g;
    DeviationModeDecision decision;
    TriangleMesh mesh = cube8();
};

Records build(const std::vector<Spec>& specs, bool signed_mode) {
    Records r;
    r.u.mesh_fingerprint = mesh_fingerprint(r.mesh);
    r.decision.mesh_fingerprint = r.u.mesh_fingerprint;
    r.decision.mode = signed_mode ? DeviationMode::Signed : DeviationMode::UnsignedFallback;
    if (signed_mode) {
        r.decision.topology_prerequisites_met = true;
        r.decision.sign_verification = CheckResult::Pass;
    } else {
        r.decision.reasons = {"fixture fallback"};
    }
    DeviationCounts& uc = r.u.counts;
    SignCounts& sc = r.g.counts;
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const Spec& s = specs[i];
        PointDeviation pu;
        PointSignedDeviation pg;
        pu.index = pg.index = i;
        if (s.kind == Kind::NonFinite || s.kind == Kind::Failed) {
            pu.validity = s.kind == Kind::NonFinite ? DeviationValidity::NonFinitePoint
                                                    : DeviationValidity::QueryFailed;
            ++(s.kind == Kind::NonFinite ? uc.excluded_non_finite : uc.query_failed);
            pg.sign_state = SignState::NoUnsignedMeasurement;
            ++sc.no_unsigned_measurement;
        } else {
            pu.validity = DeviationValidity::Valid;
            SurfaceMeasurement m;
            m.distance_mm = std::fabs(s.signed_mm);
            m.face = 0;
            pu.measurement = m;
            ++uc.measured;
            ++sc.unsigned_valid;
            if (s.kind == Kind::Det) {
                pg.sign_state = SignState::Determined;
                const SideOfSurface side = s.signed_mm > 0   ? SideOfSurface::Outside
                                           : s.signed_mm < 0 ? SideOfSurface::Inside
                                                             : SideOfSurface::OnSurface;
                pg.signed_measurement = SignedMeasurement{s.signed_mm, side};
                ++sc.determined;
            } else if (s.kind == Kind::Amb) {
                pg.sign_state = SignState::Ambiguous;
                pg.ambiguity = SignAmbiguity::WithinFloat32Band;
                ++sc.ambiguous;
            } else {
                pg.sign_state = SignState::NotAttempted;
                ++sc.not_attempted;
            }
            if (s.with_np) {
                pg.normal_projected = NormalProjectedDeviation{
                    s.np_mm, NormalSource::Face, Vector3d(0, 0, 1)};
            }
        }
        r.u.points.push_back(pu);
        r.g.points.push_back(pg);
    }
    uc.input_points = sc.input_points = specs.size();
    return r;
}

Status summarize(const Records& r, DeviationStatisticsSummary& out) {
    return summarize_deviation_statistics(r.u, r.g, r.mesh, r.decision, out);
}

std::vector<Spec> determined(const std::vector<double>& values) {
    std::vector<Spec> v;
    for (const double x : values) {
        v.push_back({Kind::Det, x, true, x});
    }
    return v;
}

TEST(DeviationStatistics, KnownSignedPopulation) {
    // {-2,-1,0,1,2}: mean 0, mean |x| 1.2, sum x^2 = 10 -> std = rms = sqrt 2,
    // max 2, nearest rank k = 5 - 0 = 5 -> p95 = 2.
    const Records r = build(determined({2, -1, 0, 1, -2}), true);
    DeviationStatisticsSummary s;
    ASSERT_TRUE(summarize(r, s).is_ok());
    ASSERT_TRUE(s.signed_determined.has_value());
    const DeviationStatistics& d = *s.signed_determined;
    EXPECT_EQ(d.count, 5u);
    EXPECT_NEAR(*d.mean_signed_mm, 0.0, bound(2));
    EXPECT_NEAR(*d.mean_abs_mm, 1.2, bound(2));
    EXPECT_NEAR(*d.std_dev_mm, std::sqrt(2.0), bound(2));
    EXPECT_NEAR(*d.rms_mm, std::sqrt(2.0), bound(2));
    EXPECT_EQ(*d.max_abs_mm, 2.0);
    EXPECT_EQ(*d.p95_abs_mm, 2.0);
    // The magnitude population has the same values and no signed mean.
    EXPECT_EQ(s.unsigned_magnitude.count, 5u);
    EXPECT_FALSE(s.unsigned_magnitude.mean_signed_mm.has_value());
    EXPECT_NEAR(*s.unsigned_magnitude.mean_abs_mm, 1.2, bound(2));
    EXPECT_NEAR(*s.unsigned_magnitude.std_dev_mm, std::sqrt(0.56), bound(2));  // magnitudes {0,1,1,2,2}
}

TEST(DeviationStatistics, NearestRankPercentile) {
    const struct { std::size_t n; double p95; } cases[] = {
        {1, 1.0}, {5, 5.0}, {19, 19.0}, {20, 19.0}, {21, 20.0}, {100, 95.0}, {101, 96.0}};
    for (const auto& c : cases) {
        std::vector<Spec> v;
        for (std::size_t i = 1; i <= c.n; ++i) {
            v.push_back({Kind::NotAttempted, static_cast<double>(i)});
        }
        const Records r = build(v, false);
        DeviationStatisticsSummary s;
        ASSERT_TRUE(summarize(r, s).is_ok());
        EXPECT_EQ(*s.unsigned_magnitude.p95_abs_mm, c.p95) << "N=" << c.n;
        EXPECT_EQ(*s.unsigned_magnitude.max_abs_mm, static_cast<double>(c.n));
    }
}

TEST(DeviationStatistics, EmptyPopulationsAreAbsentNotZeroOrNaN) {
    // Only unmeasured records: every population is empty.
    for (const bool signed_mode : {true, false}) {
        const Records r = build({{Kind::NonFinite}, {Kind::Failed}}, signed_mode);
        DeviationStatisticsSummary s;
        ASSERT_TRUE(summarize(r, s).is_ok());
        for (const DeviationStatistics* d :
             {&s.unsigned_magnitude, &s.normal_projected_magnitude,
              &s.normal_projected_directional}) {
            EXPECT_EQ(d->count, 0u);
            EXPECT_FALSE(d->mean_signed_mm || d->mean_abs_mm || d->std_dev_mm ||
                         d->rms_mm || d->max_abs_mm || d->p95_abs_mm);
        }
        EXPECT_EQ(s.signed_determined.has_value(), signed_mode);
        if (signed_mode) {
            EXPECT_EQ(s.signed_determined->count, 0u);
            EXPECT_FALSE(s.signed_determined->mean_signed_mm.has_value());
        }
        EXPECT_EQ(s.ledger.excluded_non_finite, 1u);
        EXPECT_EQ(s.ledger.query_failed, 1u);
    }
}

TEST(DeviationStatistics, MixedValidityPopulationsAndDenominators) {
    // 2 non-finite, 1 failed, 3 determined (+2, -4, +6), 2 ambiguous within the
    // band (magnitudes 1e-5, 2e-5, normal-projected values present).
    std::vector<Spec> v = {{Kind::NonFinite}, {Kind::Det, 2.0, true, 2.0},
                           {Kind::Failed},    {Kind::Amb, 1e-5, true, 1e-5},
                           {Kind::Det, -4.0, true, -4.0}, {Kind::NonFinite},
                           {Kind::Amb, 2e-5, true, -2e-5}, {Kind::Det, 6.0, true, 6.0}};
    const Records r = build(v, true);
    DeviationStatisticsSummary s;
    ASSERT_TRUE(summarize(r, s).is_ok());
    EXPECT_EQ(s.ledger.input_points, 8u);
    EXPECT_EQ(s.ledger.measured, 5u);
    EXPECT_EQ(s.ledger.determined, 3u);
    EXPECT_EQ(s.ledger.ambiguous, 2u);
    // Magnitude population: all five valid records (ambiguous ones included).
    EXPECT_EQ(s.unsigned_magnitude.count, 5u);
    EXPECT_EQ(*s.unsigned_magnitude.max_abs_mm, 6.0);
    EXPECT_NEAR(*s.unsigned_magnitude.mean_abs_mm, (2.0 + 1e-5 + 4.0 + 2e-5 + 6.0) / 5.0,
                bound(6));
    // Signed population: exactly the three Determined records.
    ASSERT_TRUE(s.signed_determined.has_value());
    EXPECT_EQ(s.signed_determined->count, 3u);
    EXPECT_NEAR(*s.signed_determined->mean_signed_mm, 4.0 / 3.0, bound(6));
    EXPECT_NEAR(*s.signed_determined->mean_abs_mm, 4.0, bound(6));
    // Normal-projected membership and exclusion reasons.
    EXPECT_EQ(s.np_present, 5u);
    EXPECT_EQ(s.np_directional, 3u);
    EXPECT_EQ(s.np_excluded_ambiguous, 2u);
    EXPECT_EQ(s.np_excluded_mode_not_signed, 0u);
    EXPECT_EQ(s.np_absent, 0u);
    EXPECT_EQ(s.normal_projected_directional.count, 3u);
    EXPECT_EQ(s.normal_projected_magnitude.count, 5u);
    EXPECT_EQ(*s.normal_projected_directional.max_abs_mm, 6.0);
}

TEST(DeviationStatistics, FallbackModeKeepsPopulationsSeparate) {
    const Records r = build({{Kind::NotAttempted, 1.0, true, 1.0},
                             {Kind::NotAttempted, 3.0, true, -3.0},
                             {Kind::NotAttempted, 5.0}, {Kind::Failed}},
                            false);
    DeviationStatisticsSummary s;
    ASSERT_TRUE(summarize(r, s).is_ok());
    EXPECT_EQ(s.mode, DeviationMode::UnsignedFallback);
    EXPECT_FALSE(s.signed_determined.has_value());
    EXPECT_EQ(s.unsigned_magnitude.count, 3u);
    EXPECT_NEAR(*s.unsigned_magnitude.mean_abs_mm, 3.0, bound(5));
    EXPECT_EQ(s.np_present, 2u);
    EXPECT_EQ(s.np_excluded_mode_not_signed, 2u);
    EXPECT_EQ(s.np_directional, 0u);
    EXPECT_EQ(s.np_absent, 1u);
    EXPECT_EQ(s.normal_projected_directional.count, 0u);
    EXPECT_FALSE(s.normal_projected_directional.mean_signed_mm.has_value());
    EXPECT_EQ(s.normal_projected_magnitude.count, 2u);
    EXPECT_NEAR(*s.normal_projected_magnitude.mean_abs_mm, 2.0, bound(5));
}

TEST(DeviationStatistics, LargeOffsetVarianceIsAccurate) {
    // Magnitudes 1e8 + {0,1,2}: variance 2/3 exactly; a one-pass sum of
    // squares would lose all digits. Observed error below the bound.
    const Records r = build({{Kind::NotAttempted, 1e8}, {Kind::NotAttempted, 1e8 + 1},
                             {Kind::NotAttempted, 1e8 + 2}},
                            false);
    DeviationStatisticsSummary s;
    ASSERT_TRUE(summarize(r, s).is_ok());
    EXPECT_NEAR(*s.unsigned_magnitude.std_dev_mm, std::sqrt(2.0 / 3.0), 1e-9);
    EXPECT_NEAR(*s.unsigned_magnitude.mean_abs_mm, 1e8 + 1.0, 1e-7);
}

TEST(DeviationStatistics, BitwiseInvariantUnderPermutation) {
    std::mt19937_64 rng(20240601);
    std::uniform_real_distribution<double> dist(-5.0, 5.0);
    std::vector<double> values(1000);
    for (double& x : values) {
        x = dist(rng);
    }
    const auto stats_of = [&](const std::vector<double>& vals) {
        std::vector<Spec> v;
        for (const double x : vals) {
            v.push_back({Kind::Det, x, true, x});
        }
        const Records r = build(v, true);
        DeviationStatisticsSummary s;
        EXPECT_TRUE(summarize(r, s).is_ok());
        return s;
    };
    const DeviationStatisticsSummary a = stats_of(values);
    std::shuffle(values.begin(), values.end(), rng);
    const DeviationStatisticsSummary b = stats_of(values);
    const DeviationStatistics& x = *a.signed_determined;
    const DeviationStatistics& y = *b.signed_determined;
    EXPECT_EQ(*x.mean_signed_mm, *y.mean_signed_mm);
    EXPECT_EQ(*x.mean_abs_mm, *y.mean_abs_mm);
    EXPECT_EQ(*x.std_dev_mm, *y.std_dev_mm);
    EXPECT_EQ(*x.rms_mm, *y.rms_mm);
    EXPECT_EQ(*x.max_abs_mm, *y.max_abs_mm);
    EXPECT_EQ(*x.p95_abs_mm, *y.p95_abs_mm);
    EXPECT_EQ(*a.unsigned_magnitude.std_dev_mm, *b.unsigned_magnitude.std_dev_mm);
    EXPECT_EQ(*a.normal_projected_directional.mean_signed_mm,
              *b.normal_projected_directional.mean_signed_mm);
    // All statistics are finite.
    for (const double v : {*x.mean_signed_mm, *x.mean_abs_mm, *x.std_dev_mm, *x.rms_mm}) {
        EXPECT_TRUE(std::isfinite(v));
    }
}

TEST(DeviationStatistics, RejectsInconsistentRecordsAndLeavesOutputUnchanged) {
    const std::vector<Spec> base = determined({1, -2, 3});
    DeviationStatisticsSummary sentinel;
    sentinel.np_present = 77;
    const auto expect_rejected = [&](Records r, const char* why) {
        DeviationStatisticsSummary s = sentinel;
        EXPECT_FALSE(summarize(r, s).is_ok()) << why;
        EXPECT_EQ(s.np_present, 77u) << why;
    };
    {
        Records r = build(base, true);
        r.u.counts.measured += 1;
        expect_rejected(r, "stored unsigned count");
    }
    {
        Records r = build(base, true);
        r.g.counts.determined -= 1;
        expect_rejected(r, "stored sign count");
    }
    {
        Records r = build(base, true);
        r.g.points[1].index = 7;
        expect_rejected(r, "record index");
    }
    {
        Records r = build(base, true);
        r.u.points.pop_back();
        expect_rejected(r, "size");
    }
    {
        Records r = build(base, true);
        r.u.points[0].measurement->distance_mm = 2.5;  // != |signed|
        expect_rejected(r, "magnitude");
    }
    {
        Records r = build(base, true);
        r.g.points[0].signed_measurement->side = SideOfSurface::Inside;  // value is +1
        expect_rejected(r, "side");
    }
    {
        Records r = build(base, true);
        r.g.points[0].normal_projected->value_mm = -1.0;  // opposite sign
        expect_rejected(r, "normal-projected sign");
    }
    {
        Records r = build(base, true);
        r.u.points[2].measurement->distance_mm = std::nan("");
        expect_rejected(r, "non-finite distance");
    }
    {
        Records r = build(base, true);
        r.g.points[0].sign_state = SignState::NotAttempted;  // illegal in Signed mode
        expect_rejected(r, "NotAttempted in Signed mode");
    }
    {
        Records r = build({{Kind::NotAttempted, 1.0}}, false);
        r.g.points[0].sign_state = SignState::Determined;
        expect_rejected(r, "sign state in fallback mode");
    }
    {
        Records r = build(base, true);
        r.decision.mesh_fingerprint ^= 1u;
        expect_rejected(r, "decision mesh");
    }
    {
        Records r = build(base, true);
        r.mesh = cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 9.0),
                                     cad_test::cube_triangles());
        expect_rejected(r, "different mesh with equal triangle count");
    }
}

// Real measurement chain on the 8 mm cube: distances 2, 3 (outside faces) and
// 4, 2 (inside), plus one non-finite point. All closest points are interior
// to a face, so the normal-projected value equals the signed distance.
TEST(DeviationStatistics, PipelineOnCube) {
    const TriangleMesh mesh = cube8();
    MeshValidationReport report;
    ASSERT_TRUE(validate_mesh(mesh, report).is_ok());
    MeshDistanceIndex index;
    MeshDistanceOutcome mo;
    ASSERT_TRUE(MeshDistanceIndex::build(mesh, 1, index, mo).is_ok());
    MeshPseudonormals pn;
    ASSERT_TRUE(MeshPseudonormals::build(mesh, report, pn).is_ok());
    DeviationModeDecision decision;
    ASSERT_TRUE(select_deviation_mode(report, mesh, index, pn, decision).is_ok());
    ASSERT_EQ(decision.mode, DeviationMode::Signed);

    PointCloud cloud;
    ASSERT_TRUE(PointCloud::from_points(
                    {Vector3d(4, 4, 10), Vector3d(4, 4, -3), Vector3d(4, 4, 4),
                     Vector3d(std::nan(""), 0, 0), Vector3d(1, 4, 6)},
                    cloud)
                    .is_ok());
    UnsignedDeviationResult u;
    DeviationOutcome uo;
    ASSERT_TRUE(compute_unsigned_deviation(cloud, RigidTransform(), mesh, index, u, uo).is_ok());
    SignedDeviationResult g;
    SignedOutcome so;
    ASSERT_TRUE(compute_signed_deviation(u, mesh, pn, decision, g, so).is_ok());
    DeviationStatisticsSummary s;
    ASSERT_TRUE(summarize_deviation_statistics(u, g, mesh, decision, s).is_ok());

    EXPECT_EQ(s.ledger.input_points, 5u);
    EXPECT_EQ(s.ledger.excluded_non_finite, 1u);
    EXPECT_EQ(s.unsigned_magnitude.count, 4u);
    const double b = bound(12);
    // signed {+2, -3? } see below: (4,4,10): +2; (4,4,-3): +3; (4,4,4): -4 (tie
    // between faces, distance 4); (1,4,6): inside, nearest face x=0 at 1 and
    // z=8 at 2, so -1.
    ASSERT_TRUE(s.signed_determined.has_value());
    const DeviationStatistics& d = *s.signed_determined;
    ASSERT_EQ(d.count, 4u);
    // sum = 2 + 3 - 4 - 1 = 0; squares 4 + 9 + 16 + 1 = 30.
    EXPECT_NEAR(*d.mean_signed_mm, 0.0, b);
    EXPECT_NEAR(*d.mean_abs_mm, 2.5, b);
    EXPECT_NEAR(*d.std_dev_mm, std::sqrt(7.5), b);
    EXPECT_NEAR(*d.rms_mm, std::sqrt(7.5), b);
    EXPECT_EQ(*d.max_abs_mm, 4.0);
    EXPECT_EQ(*d.p95_abs_mm, 4.0);  // N = 4, k = 4
    EXPECT_EQ(s.np_directional, 4u);
    EXPECT_NEAR(*s.normal_projected_directional.mean_abs_mm, 2.5, b);
    EXPECT_EQ(s.np_excluded_ambiguous, 0u);
}

}  // namespace
