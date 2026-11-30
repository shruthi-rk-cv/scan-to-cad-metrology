// Tests for inspection/inspection_verdict.hpp (SPEC §8.5, §9.2, §9.4, §9.5,
// §11.1). Exact fixtures on the 8 mm cube (see test_defect_regions.cpp); the
// coverage fixtures use a support radius larger than the cube diagonal, so a
// single valid measurement supports every reference sample, or a radius of
// 1 mm with few points, so that coverage is clearly below the minimum.
// Observed residual 0; no safety factor applies. No RNG beyond the seeded
// reference sampler.

#include <cmath>

#include <gtest/gtest.h>

#include "inspection_fixture.hpp"

namespace {

using namespace inspection_test;
using report_test::cube8;

const double kAmbiguous = 8.0 + std::ldexp(1.0, -20);  // inside the Float32 band

InspectionResult run_ok(const Pipeline& run, const DefectGroupingParameters& g,
                        const CoverageParameters& c,
                        std::optional<InspectionRegion> roi = std::nullopt) {
    InspectionResult r;
    const InspectionInputs in = run.inputs(g, c, roi);
    const Status st = run_inspection(RegistrationGate::Succeeded, &in, r);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return r;
}

std::vector<Vector3d> with(std::vector<Vector3d> a, const std::vector<Vector3d>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

TEST(VerdictTest, PassWhenCoverageSufficientAndEverythingResolvedInTolerance) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    ASSERT_TRUE(r.decision.verdict.has_value());
    EXPECT_EQ(*r.decision.verdict, Verdict::Pass);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::AllResolvedInTolerance));
    EXPECT_EQ(r.decision.reasons.size(), 1u);
    // Ledger identities and preserved counts.
    const InspectionLedger& l = r.population.ledger;
    EXPECT_EQ(l.input_points, 81u);
    EXPECT_EQ(l.evaluated, 81u);
    EXPECT_EQ(l.in_tolerance, 81u);
    EXPECT_EQ(l.input_points, l.excluded_non_finite + l.excluded_outside_roi + l.evaluated);
}

TEST(VerdictTest, FailOnConfirmedDefectRegion) {
    Pipeline run(cube8(), with(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
            band(1.0, 1.0));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::Fail);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::ConfirmedDefectRegion));
    ASSERT_EQ(r.defects.regions.size(), 1u);
    EXPECT_EQ(r.defects.regions[0].point_count, 2u);
    const InspectionLedger& l = r.population.ledger;
    EXPECT_EQ(l.out_of_tolerance, r.defects.points_in_regions + r.defects.unsupported_points());
}

TEST(VerdictTest, IsolatedExceedancePreventsPassAndIsInconclusive) {
    Pipeline run(cube8(), with(top_grid(8.0), {Vector3d(4, 4, 10)}), band(1.0, 1.0));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::Inconclusive);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::UnsupportedExceedances));
    EXPECT_EQ(r.defects.isolated_point_indices.size(), 1u);
    EXPECT_EQ(r.population.ledger.out_of_tolerance, 1u);  // classification kept
}

TEST(VerdictTest, RaisingMinimumSupportNeverTurnsAnExceedanceIntoPass) {
    Pipeline run(cube8(), with(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
            band(1.0, 1.0));
    const Verdict expected_by_min[] = {Verdict::Fail, Verdict::Fail, Verdict::Inconclusive,
                                       Verdict::Inconclusive};
    for (std::size_t min = 1; min <= 4; ++min) {
        const InspectionResult r = run_ok(run, grouping(0.5, min), generous_coverage());
        EXPECT_EQ(*r.decision.verdict, expected_by_min[min - 1]) << min;
        EXPECT_NE(*r.decision.verdict, Verdict::Pass);
    }
}

TEST(VerdictTest, QueryFailureBlocksPassAndIsNeverCompliant) {
    Pipeline run(cube8(), with(top_grid(8.0), {Vector3d(1e39, 0, 0)}), band(1.0, 1.0));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::Inconclusive);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::QueryFailures));
    EXPECT_EQ(r.population.ledger.query_failed, 1u);
}

TEST(VerdictTest, IndeterminateClassificationBlocksPass) {
    // Asymmetric band [0, 1]: an ambiguous sign with 0 < a <= 1 is Indeterminate.
    Pipeline run(cube8(), with(top_grid(8.0), {Vector3d(4, 4, kAmbiguous)}), band(0.0, 1.0));
    ASSERT_EQ(run.m.decision.mode, DeviationMode::Signed);
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::Inconclusive);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::IndeterminateClassifications));
    EXPECT_EQ(r.population.ledger.indeterminate, 1u);
}

TEST(VerdictTest, InsufficientCoverageOutranksFailAndKeepsTheDefectReason) {
    // Only three points: a qualifying defect region, but 1 mm support leaves
    // most of the cube unobserved.
    Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10), Vector3d(5, 4, 10)},
            band(1.0, 1.0));
    const InspectionResult r =
        run_ok(run, grouping(0.5, 2), coverage_params(100, 11, 1.0, 1, 0.9));
    EXPECT_EQ(*r.decision.verdict, Verdict::InsufficientCoverage);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::CoverageBelowMinimum));
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::ConfirmedDefectRegion));
    EXPECT_EQ(r.defects.regions.size(), 1u);
}

TEST(VerdictTest, NoValidMeasurementsCannotPass) {
    Pipeline run(cube8(), {Vector3d(1e39, 0, 0), Vector3d(std::nan(""), 0, 0)}, band(1.0, 1.0));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::InsufficientCoverage);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::NoValidMeasurements));
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::QueryFailures));
}

TEST(VerdictTest, EmptyEvaluatedPopulationAndEmptyRequiredSurface) {
    Pipeline run(cube8(), {Vector3d(std::nan(""), 0, 0), Vector3d(4, 4, 8)}, band(1.0, 1.0));
    // ROI that contains no measured correspondence and no reference surface.
    const InspectionRegion far = box(Vector3d(100, 100, 100), Vector3d(101, 101, 101));
    const InspectionResult r = run_ok(run, grouping(0.5, 2), generous_coverage(), far);
    EXPECT_EQ(*r.decision.verdict, Verdict::InsufficientCoverage);
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::EmptyEvaluatedPopulation));
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::EmptyRequiredSurface));
    EXPECT_FALSE(r.coverage.coverage_fraction.has_value());
}

TEST(VerdictTest, RegistrationFailureGivesNoVerdictAndNeedsNoInputs) {
    InspectionResult r;
    r.decision.verdict = Verdict::Pass;  // must be replaced
    ASSERT_TRUE(run_inspection(RegistrationGate::Failed, nullptr, r).is_ok());
    EXPECT_FALSE(r.decision.verdict.has_value());
    EXPECT_TRUE(r.decision.has_reason(VerdictReason::RegistrationFailed));
    EXPECT_EQ(r.population.ledger.input_points, 0u);
    // Even with perfectly good inputs, a failed gate never yields a verdict.
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionInputs in = run.inputs(grouping(0.5, 2), generous_coverage());
    ASSERT_TRUE(run_inspection(RegistrationGate::Failed, &in, r).is_ok());
    EXPECT_FALSE(r.decision.verdict.has_value());
    EXPECT_TRUE(registration_failure_decision().has_reason(VerdictReason::RegistrationFailed));
    // A successful gate without inputs is an error.
    EXPECT_FALSE(run_inspection(RegistrationGate::Succeeded, nullptr, r).is_ok());
}

TEST(VerdictTest, UnsignedFallbackCanPassAndFail) {
    std::vector<Vector3d> grid;
    for (const Vector3d& p : top_grid(8.0)) grid.push_back(p);
    Pipeline pass(open_cube8(), grid, band(1.0, 1.0));
    ASSERT_EQ(pass.m.decision.mode, DeviationMode::UnsignedFallback);
    EXPECT_EQ(*run_ok(pass, grouping(0.5, 2), generous_coverage()).decision.verdict, Verdict::Pass);
    Pipeline fail(open_cube8(), with(grid, {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}), band(1.0, 1.0));
    const InspectionResult r = run_ok(fail, grouping(0.5, 2), generous_coverage());
    EXPECT_EQ(*r.decision.verdict, Verdict::Fail);
    EXPECT_EQ(r.defects.regions[0].direction, RegionDirection::Undetermined);
}

TEST(VerdictTest, StructuralErrorsYieldAnErrorStatusAndLeaveTheResultUnchanged) {
    Pipeline a(cube8(), {Vector3d(4, 4, 10), Vector3d(4, 4, 8), Vector3d(4, 4, 6)}, band(1.0, 1.0));
    Pipeline b(cube8(), {Vector3d(4, 4, 8), Vector3d(4, 4, 10), Vector3d(4, 4, 6)}, band(1.0, 1.0));
    InspectionResult r;
    r.decision.verdict = Verdict::Pass;
    // Classification of other measurements of the same mesh and size.
    const InspectionInputs mixed{b.m.mesh, b.m.u,   b.m.g,        b.m.decision, b.band_,
                                 a.cls,    std::nullopt, grouping(0.5, 1), generous_coverage()};
    EXPECT_FALSE(run_inspection(RegistrationGate::Succeeded, &mixed, r).is_ok());
    // Invalid configuration.
    const InspectionInputs bad_cfg = a.inputs(grouping(0.0, 1), generous_coverage());
    EXPECT_FALSE(run_inspection(RegistrationGate::Succeeded, &bad_cfg, r).is_ok());
    const InspectionInputs bad_cov = a.inputs(grouping(0.5, 1), coverage_params(10, 1, 1.0, 1, 0.0));
    EXPECT_FALSE(run_inspection(RegistrationGate::Succeeded, &bad_cov, r).is_ok());
    ASSERT_TRUE(r.decision.verdict.has_value());
    EXPECT_EQ(*r.decision.verdict, Verdict::Pass);  // unchanged
}

TEST(VerdictTest, DecideVerdictRejectsStageResultsOfDifferentInspections) {
    Pipeline a(cube8(), with(top_grid(8.0), {Vector3d(4, 4, 10)}), band(1.0, 1.0));
    Pipeline b(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionResult ra = run_ok(a, grouping(0.5, 1), generous_coverage());
    const InspectionResult rb = run_ok(b, grouping(0.5, 1), generous_coverage());
    VerdictDecision d;
    EXPECT_TRUE(decide_verdict(ra.population, ra.defects, ra.coverage, d).is_ok());
    EXPECT_FALSE(decide_verdict(rb.population, ra.defects, ra.coverage, d).is_ok());  // defects
    EXPECT_FALSE(decide_verdict(ra.population, rb.defects, ra.coverage, d).is_ok());
    EXPECT_FALSE(decide_verdict(ra.population, ra.defects, rb.coverage, d).is_ok());  // support
    CoverageResult tampered = ra.coverage;
    tampered.status = CoverageStatus::BelowMinimum;  // contradicts its fraction
    EXPECT_FALSE(decide_verdict(ra.population, ra.defects, tampered, d).is_ok());
}

TEST(VerdictTest, VerdictNamesAreStable) {
    EXPECT_STREQ(to_string(Verdict::Pass), "PASS");
    EXPECT_STREQ(to_string(Verdict::Fail), "FAIL");
    EXPECT_STREQ(to_string(Verdict::InsufficientCoverage), "INSUFFICIENT COVERAGE");
    EXPECT_STREQ(to_string(Verdict::Inconclusive), "INCONCLUSIVE");
}

}  // namespace
