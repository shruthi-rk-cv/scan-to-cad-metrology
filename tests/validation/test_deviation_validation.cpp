// Tests of the deviation measurement validation harness
// (validation/deviation_validation.hpp; SPEC §10.4, §15.1, §16.1).
//
// The five fixed cases run on data/fixtures/package_box_40x25x10.stl with the
// sampling seed and parameters recorded in the harness. Expectations below
// were fixed from the analytic reference before the first execution:
//  - every point has a valid measurement and the mode is SIGNED;
//  - ideal: every inlier is in the ZERO class and none is a nonzero
//    Determined sign;
//  - outward, inward, transformed, accounting: the inliers expected Determined
//    all receive the sign of the analytic signed distance (sign agreement
//    equals its denominator); every displaced sample of the box fixture is
//    geometrically justified for the injected-displacement comparison;
//  - accounting: observed scan-point accounting matches the realization.
// The numerical bound is the SPEC §15.1 bound B = 100 eps s with the derived
// guard g = 2B, documented in the harness header. It is a bound of these
// controlled fixtures, not a global accuracy guarantee (SPEC §6.10).
// Observed residuals at the first execution (docs/deviation_validation.md):
// largest |measured - analytic| 1.42e-14 mm (transformed case, B = 8.88e-13
// mm, safety factor 62) and 7.1e-15 mm (accounting case, B = 1.10e-12 mm,
// safety factor 155); exactly 0 for the identity-transform cases.
// Single-thread index; no std::random_device.

#include <string>

#include <gtest/gtest.h>

#include "validation/deviation_validation.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::validation;

const std::string kCad = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";

DeviationCaseResult run(const std::string& name) {
    for (const DeviationCaseSpec& spec : deviation_validation_cases()) {
        if (spec.name == name) {
            DeviationCaseRun r;
            const Status s = run_deviation_case(spec, kCad, r);
            EXPECT_TRUE(s.is_ok()) << s.message();
            return r.result;
        }
    }
    ADD_FAILURE() << "unknown case " << name;
    return {};
}

void expect_common(const DeviationCaseResult& r) {
    EXPECT_TRUE(r.passed()) << r.name;
    EXPECT_EQ(r.fail_mode + r.fail_query + r.fail_state + r.fail_sign + r.fail_magnitude +
                  r.fail_signed + r.fail_accounting,
              0u);
    EXPECT_EQ(r.observed_mode, DeviationMode::Signed);
    EXPECT_EQ(r.expected_valid, r.scan_points);
    EXPECT_EQ(r.observed_valid, r.expected_valid);
    EXPECT_EQ(r.ledger.input_points, r.scan_points);
    EXPECT_EQ(r.ledger.excluded_non_finite, 0u);
    EXPECT_EQ(r.ledger.query_failed, 0u);
    EXPECT_EQ(r.csv_rows, r.scan_points);
    EXPECT_EQ(r.heatmap.vertices, r.scan_points);
    EXPECT_EQ(r.sign_agree, r.sign_denominator);
    std::size_t classes = 0;
    for (const std::size_t c : r.expected_class_counts) {
        classes += c;
    }
    EXPECT_EQ(classes, r.inlier_points);
    EXPECT_GT(r.bound_mm, 0.0);
    EXPECT_GT(r.float32_band_min_mm, r.guard_mm);
    if (r.magnitude_vs_analytic.max_abs) {
        EXPECT_LE(*r.magnitude_vs_analytic.max_abs, r.bound_mm);
    }
    if (r.signed_vs_analytic.max_abs) {
        EXPECT_LE(*r.signed_vs_analytic.max_abs, r.bound_mm);
    }
    // Injected-displacement samples are all justified on this convex fixture.
    EXPECT_EQ(r.injected_justified, r.injected_samples);
}

TEST(DeviationValidation, IdealGeometryIsNumericallyZero) {
    const DeviationCaseResult r = run("ideal");
    expect_common(r);
    EXPECT_EQ(r.inlier_points, 20000u);
    EXPECT_EQ(r.expected_class_counts[kZero], 20000u);
    EXPECT_EQ(r.class_by_state[kZero][kDeterminedNonzero], 0u);
    EXPECT_EQ(r.class_by_state[kZero][kNoMeasurement], 0u);
    EXPECT_EQ(r.class_by_state[kZero][kOnSurface] + r.class_by_state[kZero][kAmbiguousBand], 20000u);
    EXPECT_EQ(r.sign_denominator, 0u);
    EXPECT_EQ(r.injected_samples, 0u);
}

TEST(DeviationValidation, OutwardAndInwardDisplacementsHaveTheKnownSign) {
    const DeviationCaseResult out = run("outward");
    expect_common(out);
    EXPECT_GT(out.sign_denominator, 0u);
    EXPECT_GT(out.injected_samples, 0u);
    EXPECT_GT(out.class_by_state[kDetermined][kDeterminedNonzero], 0u);
    ASSERT_TRUE(out.injected_signed.bias.has_value());
    EXPECT_LE(*out.injected_signed.max_abs, 2.0 * out.bound_mm);

    const DeviationCaseResult in = run("inward");
    expect_common(in);
    EXPECT_GT(in.sign_denominator, 0u);
    EXPECT_EQ(in.class_by_state[kDetermined][kDeterminedNonzero], in.sign_denominator);
    // The flat pocket has the constant displacement -0.5 mm, so every
    // displaced sample is expected Determined.
    EXPECT_EQ(in.expected_class_counts[kAmbiguous], 0u);
    EXPECT_EQ(in.expected_class_counts[kBoundary], 0u);
}

TEST(DeviationValidation, KnownRigidTransformationIsRecoveredByTheMeasurement) {
    const DeviationCaseResult r = run("transformed");
    expect_common(r);
    EXPECT_NE(r.transform_description, "identity");
    EXPECT_GT(r.sign_denominator, 0u);
    EXPECT_GT(r.coordinate_scale_mm, 40.0);
}

TEST(DeviationValidation, PartialObservationAndOutliersAreAccountedNotRemoved) {
    const DeviationCaseResult r = run("accounting");
    expect_common(r);
    EXPECT_GT(r.outlier_points, 0u);
    EXPECT_GT(r.removed_by_visibility, 0u);
    EXPECT_EQ(r.inlier_points + r.outlier_points, r.scan_points);
    EXPECT_EQ(r.inlier_points + r.removed_by_visibility, r.sample_count);
    // Outliers stay in the ledger, CSV and heatmap and have no expectation.
    std::size_t outlier_total = 0;
    for (const std::size_t c : r.outlier_states) {
        outlier_total += c;
    }
    EXPECT_EQ(outlier_total, r.outlier_points);
    EXPECT_EQ(r.outlier_states[kNoMeasurement], 0u);
    EXPECT_TRUE(r.nominal_facing_area_fraction.has_value());
}

TEST(DeviationValidation, RepeatedRunsAreIdentical) {
    const DeviationCaseResult a = run("accounting");
    const DeviationCaseResult b = run("accounting");
    EXPECT_EQ(serialize_case_metrics_csv({a}), serialize_case_metrics_csv({b}));
    EXPECT_EQ(serialize_validation_summary({a}, "test"), serialize_validation_summary({b}, "test"));
}

}  // namespace
