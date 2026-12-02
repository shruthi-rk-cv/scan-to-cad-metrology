// Tests for inspection/outlier_diagnostics.hpp (SPEC §11.5, §11.1, INS-4).
// Exact fixtures on the 8 mm cube (dyadic query points, observed residual 0, no
// safety factor applies): an 81-point grid on the top face (distance 0), a
// two-point region 2 mm above the face, one isolated point 1.5 mm above, a
// point exactly 1 mm above (the strict-comparison case) and a non-finite point.
// Manufacturing band: 1 mm (a test fixture, SPEC §12). The diagnostic radius is
// a separate parameter. No RNG.

#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "inspection/outlier_diagnostics.hpp"
#include "inspection_fixture.hpp"

namespace {

using namespace inspection_test;
using report_test::cube8;

std::vector<Vector3d> scene() {
    std::vector<Vector3d> p = top_grid(8.0);
    p.emplace_back(4.0, 4.0, 10.0);   // region member, distance 2
    p.emplace_back(4.5, 4.0, 10.0);   // region member, distance 2
    p.emplace_back(0.0, 0.0, 9.5);    // isolated exceedance, distance 1.5
    p.emplace_back(7.0, 7.0, 9.0);    // distance exactly 1: not beyond radius 1, in tolerance
    p.emplace_back(std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0);  // non-finite
    return p;
}

struct Scene {
    Pipeline pipeline;
    InspectionResult result;
    explicit Scene(std::vector<Vector3d> pts) : pipeline(cube8(), std::move(pts), band(1.0, 1.0)) {
        const InspectionInputs in = pipeline.inputs(grouping(0.75, 2), generous_coverage());
        EXPECT_TRUE(run_inspection(RegistrationGate::Succeeded, &in, result).is_ok());
    }
};

TEST(OutlierDiagnosticsTest, CountsDistributionAndCrossTabulation) {
    Scene r(scene());
    OutlierDiagnostics d;
    ASSERT_TRUE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls, r.result.population,
                                            r.result.defects, 1.0, d).is_ok());
    EXPECT_EQ(d.evaluated_points, 85u);      // 81 + 2 + 1 + 1 finite points
    EXPECT_EQ(d.evaluated_valid, 85u);
    EXPECT_EQ(d.query_failed, 0u);
    EXPECT_EQ(d.beyond_count, 3u);           // distances 2, 2, 1.5; the point at exactly 1 is not beyond
    ASSERT_TRUE(d.beyond_fraction.has_value());
    EXPECT_EQ(*d.beyond_fraction, 3.0 / 85.0);
    // Nearest rank: sorted {1.5, 2, 2}; median k = 3 - 1 = 2, p95 k = 3 - 0 = 3.
    EXPECT_EQ(*d.min_mm, 1.5);
    EXPECT_EQ(*d.median_mm, 2.0);
    EXPECT_EQ(*d.p95_mm, 2.0);
    EXPECT_EQ(*d.max_mm, 2.0);
    EXPECT_EQ(d.beyond_out_of_tolerance, 3u);
    EXPECT_EQ(d.beyond_in_tolerance, 0u);
    EXPECT_EQ(d.beyond_indeterminate, 0u);
    EXPECT_EQ(d.beyond_in_accepted_regions, 2u);
    EXPECT_EQ(d.beyond_in_unsupported_exceedances, 1u);
    EXPECT_EQ(d.beyond_in_no_region, 0u);
    // Each beyond point is in exactly one tolerance state and one membership class.
    EXPECT_EQ(d.beyond_in_tolerance + d.beyond_out_of_tolerance + d.beyond_indeterminate,
              d.beyond_count);
    EXPECT_EQ(d.beyond_in_accepted_regions + d.beyond_in_unsupported_exceedances +
                  d.beyond_in_no_region,
              d.beyond_count);
}

TEST(OutlierDiagnosticsTest, RadiusBelowTheToleranceCountsInToleranceBeyondPointsWithoutReclassifying) {
    Scene r(scene());
    OutlierDiagnostics d;
    ASSERT_TRUE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls, r.result.population,
                                            r.result.defects, 0.5, d).is_ok());
    EXPECT_EQ(d.beyond_count, 4u);       // 2, 2, 1.5 and the point at distance 1
    EXPECT_EQ(d.beyond_in_tolerance, 1u);
    EXPECT_EQ(d.beyond_out_of_tolerance, 3u);
    EXPECT_EQ(d.beyond_in_no_region, 1u);
}

TEST(OutlierDiagnosticsTest, EmptyPopulationsGiveAbsentValuesNeverZeroOrNaN) {
    {
        // Nothing beyond: count 0, fraction defined, statistics absent.
        Scene r(top_grid(8.0));
        OutlierDiagnostics d;
        ASSERT_TRUE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls, r.result.population,
                                                r.result.defects, 100.0, d).is_ok());
        EXPECT_EQ(d.beyond_count, 0u);
        ASSERT_TRUE(d.beyond_fraction.has_value());
        EXPECT_EQ(*d.beyond_fraction, 0.0);
        EXPECT_FALSE(d.min_mm || d.median_mm || d.p95_mm || d.max_mm);
    }
    {
        // No evaluated point: the denominator is zero and the fraction is absent.
        Scene r({Vector3d(std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0)});
        OutlierDiagnostics d;
        ASSERT_TRUE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls, r.result.population,
                                                r.result.defects, 1.0, d).is_ok());
        EXPECT_EQ(d.evaluated_valid, 0u);
        EXPECT_FALSE(d.beyond_fraction.has_value());
    }
}

TEST(OutlierDiagnosticsTest, InvalidRadiusIsAnErrorAndLeavesTheOutputUnchanged) {
    Scene r(scene());
    OutlierDiagnostics d;
    d.beyond_count = 77;
    for (const double bad : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity()}) {
        EXPECT_FALSE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls,
                                                 r.result.population, r.result.defects, bad, d)
                         .is_ok());
        EXPECT_EQ(d.beyond_count, 77u);
    }
}

TEST(OutlierDiagnosticsTest, DoesNotChangeTheInspectionResult) {
    // INS-4: the diagnostics read the verified results by const reference; the
    // inspection recomputed afterwards is identical in ledger, defects, coverage and verdict.
    Scene r(scene());
    OutlierDiagnostics d;
    ASSERT_TRUE(compute_outlier_diagnostics(r.pipeline.m.u, r.pipeline.cls, r.result.population,
                                            r.result.defects, 1.0, d).is_ok());
    InspectionResult again;
    const InspectionInputs in = r.pipeline.inputs(grouping(0.75, 2), generous_coverage());
    ASSERT_TRUE(run_inspection(RegistrationGate::Succeeded, &in, again).is_ok());
    const InspectionLedger& a = r.result.population.ledger;
    const InspectionLedger& b = again.population.ledger;
    EXPECT_EQ(a.input_points, b.input_points);
    EXPECT_EQ(a.evaluated, b.evaluated);
    EXPECT_EQ(a.out_of_tolerance, b.out_of_tolerance);
    EXPECT_EQ(r.result.defects.regions.size(), again.defects.regions.size());
    EXPECT_EQ(r.result.defects.unsupported_points(), again.defects.unsupported_points());
    EXPECT_EQ(r.result.coverage.coverage_fraction, again.coverage.coverage_fraction);
    EXPECT_EQ(r.result.decision.verdict, again.decision.verdict);
    EXPECT_EQ(*r.result.decision.verdict, Verdict::Fail);
}

}  // namespace
