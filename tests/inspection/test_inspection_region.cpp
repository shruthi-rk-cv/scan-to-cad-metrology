// Tests for inspection/inspection_region.hpp (SPEC §9.2, §11.1, §11.2).
//
// All expectations are exact: the fixtures use dyadic coordinates on the 8 mm
// cube (observed residual 0; no safety factor applies) and no RNG.
// Manufacturing limits are defined here for the fixtures only (SPEC §12).

#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "inspection_fixture.hpp"

namespace {

using namespace inspection_test;
using report_test::cube8;
using report_test::mixed_points;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

TEST(InspectionRegionTest, RejectsInvalidBoundsAndContainsInclusively) {
    InspectionRegion r = box(Vector3d(0, 0, 0), Vector3d(1, 1, 1));
    const Vector3d bad_lo[] = {Vector3d(kNaN, 0, 0), Vector3d(0, 0, 2)};
    for (const Vector3d& lo : bad_lo) {
        EXPECT_FALSE(InspectionRegion::create(lo, Vector3d(1, 1, 1), r).is_ok());
        EXPECT_EQ(r.max_mm(), Vector3d(1, 1, 1));  // unchanged
    }
    EXPECT_FALSE(InspectionRegion::create(Vector3d(0, 0, 0),
                                          Vector3d(std::numeric_limits<double>::infinity(), 1, 1), r).is_ok());
    EXPECT_TRUE(r.contains(Vector3d(0, 0, 0)));
    EXPECT_TRUE(r.contains(Vector3d(1, 1, 1)));
    EXPECT_FALSE(r.contains(Vector3d(std::nextafter(1.0, 2.0), 0, 0)));
    EXPECT_FALSE(r.contains(Vector3d(0, kNaN, 0)));
    // A degenerate (zero-thickness) box is valid.
    EXPECT_TRUE(InspectionRegion::create(Vector3d(1, 1, 1), Vector3d(1, 1, 1), r).is_ok());
}

TEST(InspectionPopulationTest, NoRoiLedgerIdentitiesOnMixedFixture) {
    Pipeline run(cube8(), mixed_points(), band(1.0, 1.0));
    const InspectionPopulation p = run.population();
    const InspectionLedger& l = p.ledger;
    EXPECT_EQ(l.input_points, 8u);
    EXPECT_EQ(l.excluded_non_finite, 1u);
    EXPECT_EQ(l.excluded_outside_roi, 0u);
    EXPECT_EQ(l.evaluated, 7u);
    EXPECT_EQ(l.query_failed, 1u);
    EXPECT_EQ(l.in_tolerance, 3u);
    EXPECT_EQ(l.out_of_tolerance, 3u);
    EXPECT_EQ(l.indeterminate, 0u);
    EXPECT_EQ(l.input_points, l.excluded_non_finite + l.excluded_outside_roi + l.evaluated);
    EXPECT_EQ(l.evaluated, l.query_failed + l.in_tolerance + l.out_of_tolerance + l.indeterminate);
    EXPECT_EQ(p.dispositions[3], PointDisposition::ExcludedNonFinite);
    EXPECT_EQ(p.dispositions[4], PointDisposition::Evaluated);  // query failed: unresolved
}

TEST(InspectionPopulationTest, RoiUsesClosestCorrespondenceNotAlignedPosition) {
    // Box z in [7, 9]: the top face (z = 8) is inside, the bottom face is not.
    const InspectionRegion roi = box(Vector3d(0, 0, 7), Vector3d(8, 8, 9));
    Pipeline run(cube8(), {Vector3d(4, 4, 12),    // aligned z = 12 is outside the box,
                                             // closest point (4,4,8) is inside
                      Vector3d(4, 4, -3),    // closest (4,4,0): outside the box
                      Vector3d(4, 4, 8)},    // on the surface, inside
            band(1.0, 1.0));
    const InspectionPopulation p = run.population(roi);
    EXPECT_EQ(p.dispositions[0], PointDisposition::Evaluated);
    EXPECT_EQ(p.dispositions[1], PointDisposition::ExcludedOutsideRoi);
    EXPECT_EQ(p.dispositions[2], PointDisposition::Evaluated);
    EXPECT_EQ(p.ledger.excluded_outside_roi, 1u);
    EXPECT_EQ(p.ledger.out_of_tolerance, 1u);          // the displaced defect is kept
    EXPECT_EQ(p.ledger.outside_roi_out_of_tolerance, 1u);
    EXPECT_EQ(p.ledger.in_tolerance, 1u);
    // The pre-ROI classification ledger is the sum of the two parts.
    EXPECT_EQ(run.cls.ledger.out_of_tolerance,
              p.ledger.out_of_tolerance + p.ledger.outside_roi_out_of_tolerance);
}

TEST(InspectionPopulationTest, QueryFailedPointIsRetainedWhenRoiCannotBeEstablished) {
    // The ROI excludes the whole cube; the failed query still counts.
    const InspectionRegion far = box(Vector3d(100, 100, 100), Vector3d(101, 101, 101));
    Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(1e39, 0, 0), Vector3d(kNaN, 0, 0)},
            band(1.0, 1.0));
    const InspectionPopulation p = run.population(far);
    EXPECT_EQ(p.dispositions[0], PointDisposition::ExcludedOutsideRoi);
    EXPECT_EQ(p.dispositions[1], PointDisposition::Evaluated);
    EXPECT_EQ(p.dispositions[2], PointDisposition::ExcludedNonFinite);
    EXPECT_EQ(p.ledger.evaluated, 1u);
    EXPECT_EQ(p.ledger.query_failed, 1u);
    EXPECT_EQ(p.ledger.measured_in_roi(), 0u);
}

TEST(InspectionPopulationTest, ClassificationVerificationAcceptsTheRecomputedResult) {
    Pipeline run(cube8(), mixed_points(), band(1.0, 1.0));
    EXPECT_TRUE(verify_tolerance_classification(run.m.u, run.m.g, run.m.mesh, run.m.decision,
                                                run.band_, run.cls).is_ok());
}

TEST(InspectionPopulationTest, RejectsClassificationOfOtherMeasurementsWithMatchingCounts) {
    // Same mesh, same point count, same state counts per category except the
    // states of individual records: the sizes, fingerprint and ledger of the
    // foreign classification are all plausible.
    Pipeline a(cube8(), {Vector3d(4, 4, 10), Vector3d(4, 4, 8), Vector3d(4, 4, 6)}, band(1.0, 1.0));
    Pipeline b(cube8(), {Vector3d(4, 4, 8), Vector3d(4, 4, 10), Vector3d(4, 4, 6)}, band(1.0, 1.0));
    ASSERT_EQ(a.cls.ledger.out_of_tolerance, b.cls.ledger.out_of_tolerance);
    ASSERT_EQ(a.cls.mesh_fingerprint, b.cls.mesh_fingerprint);
    const Status st = verify_tolerance_classification(b.m.u, b.m.g, b.m.mesh, b.m.decision,
                                                      b.band_, a.cls);
    EXPECT_FALSE(st.is_ok());
    // The cheap structural check accepts it (states are consistent with
    // validity), which is why the entry boundary recomputes.
    EXPECT_TRUE(check_classification_structure(b.m.u, a.cls).is_ok());
}

TEST(InspectionPopulationTest, RejectsMismatchedBandModeStateBasisReasonAndLedger) {
    Pipeline run(cube8(), mixed_points(), band(1.0, 1.0));
    const auto verify = [&](const ToleranceBand& b, const ToleranceClassificationResult& c) {
        return verify_tolerance_classification(run.m.u, run.m.g, run.m.mesh, run.m.decision, b, c);
    };
    EXPECT_FALSE(verify(band(3.0, 3.0), run.cls).is_ok());  // band differs
    ToleranceClassificationResult c = run.cls;
    c.mode = DeviationMode::UnsignedFallback;
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.points[0].state = ToleranceState::InTolerance;  // ledger left as is
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.points[0].basis = ToleranceBasis::UnsignedMagnitude;
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.points[4].reason = ToleranceReason::ExcludedNonFinite;
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.ledger.in_tolerance += 1;
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.mesh_fingerprint ^= 1u;
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    std::swap(c.points[0], c.points[1]);  // ordering
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    c = run.cls;
    c.points.pop_back();
    EXPECT_FALSE(verify(run.band_, c).is_ok());
    EXPECT_TRUE(verify(run.band_, run.cls).is_ok());
}

TEST(InspectionPopulationTest, StructuralInconsistencyLeavesOutputUnchanged) {
    Pipeline run(cube8(), mixed_points(), band(1.0, 1.0));
    ToleranceClassificationResult c = run.cls;
    c.points[4].state = ToleranceState::InTolerance;  // a failed query cannot be classified
    InspectionPopulation p = run.population();
    const std::size_t before = p.ledger.evaluated;
    EXPECT_FALSE(classify_inspection_population(run.m.u, c, std::nullopt, p).is_ok());
    EXPECT_EQ(p.ledger.evaluated, before);
}

}  // namespace
