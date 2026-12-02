// Tests of the controlled inspection validation (validation/inspection_validation.hpp;
// SPEC §9.5, §9.6, §10.4, §22.3). The six cases run on
// data/fixtures/package_box_40x25x10.stl with a SUPPLIED identity alignment:
// controlled inspection validation, not registration validation. The
// expectations and parameters were fixed from the geometry before the first
// execution (docs/inspection_validation.md section 1) and are not tuned to
// the observed verdicts. The harness joins the simulator ground truth by scan
// index; the production inspection and report code never receives it.
// Single-thread index; no std::random_device.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include <gtest/gtest.h>

#include "report/inspection_publish.hpp"
#include "validation/inspection_validation.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::validation;
namespace fs = std::filesystem;

const std::string kInspectionCad =
    std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";

std::string slurp(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), {});
}

class InspectionValidationTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        runs_ = new std::vector<InspectionCaseRun>();
        for (const InspectionCaseSpec& spec : inspection_validation_cases()) {
            InspectionCaseRun run;
            const Status s = run_inspection_case(spec, kInspectionCad, run);
            ASSERT_TRUE(s.is_ok()) << spec.name << ": " << s.message();
            runs_->push_back(std::move(run));
        }
    }
    static void TearDownTestSuite() {
        delete runs_;
        runs_ = nullptr;
    }
    static const InspectionCaseRun& run(const std::string& name) {
        for (const InspectionCaseRun& r : *runs_) {
            if (r.result.name == name) return r;
        }
        static const InspectionCaseRun none;
        ADD_FAILURE() << "unknown case " << name;
        return none;
    }
    static std::vector<InspectionCaseRun>* runs_;
};
std::vector<InspectionCaseRun>* InspectionValidationTest::runs_ = nullptr;

TEST_F(InspectionValidationTest, TheSixFixedCasesPassTheirChecks) {
    ASSERT_EQ(runs_->size(), 6u);
    for (const InspectionCaseRun& r : *runs_) {
        EXPECT_TRUE(r.result.passed()) << r.result.name;
        for (const std::string& f : r.result.failures) {
            ADD_FAILURE() << r.result.name << ": " << f;
        }
    }
}

TEST_F(InspectionValidationTest, ExpectedVerdictsReasonsAndSharedConfiguration) {
    EXPECT_EQ(run("pass").result.observed_verdict, "PASS");
    EXPECT_EQ(run("fail_outward").result.observed_verdict, "FAIL");
    EXPECT_EQ(run("fail_inward").result.observed_verdict, "FAIL");
    EXPECT_EQ(run("insufficient_coverage").result.observed_verdict, "INSUFFICIENT COVERAGE");
    EXPECT_EQ(run("inconclusive").result.observed_verdict, "INCONCLUSIVE");
    EXPECT_EQ(run("registration_failure").result.observed_verdict, "NONE");
    const InspectionReportModel& m = run("pass").model;
    EXPECT_EQ(m.band.t_minus_mm(), kToleranceMm);
    EXPECT_EQ(m.band.t_plus_mm(), kToleranceMm);
    EXPECT_EQ(m.grouping.cluster_radius_mm, kClusterRadiusMm);
    EXPECT_EQ(m.grouping.min_region_points, kMinRegionPoints);
    EXPECT_EQ(m.coverage.reference_sample_count, kCoverageSamples);
    EXPECT_EQ(m.coverage.sampling_seed, kCoverageSeed);
    EXPECT_EQ(m.registration.source, RegistrationSource::SuppliedAlignment);
    EXPECT_EQ(m.mode_decision.mode, DeviationMode::Signed);
    EXPECT_EQ(run("pass").result.scan_points, kSampleCount);
}

TEST_F(InspectionValidationTest, PassCaseHasNoExceedancesAndSufficientCoverage) {
    const InspectionCaseResult& r = run("pass").result;
    EXPECT_EQ(r.out_of_tolerance, 0u);
    EXPECT_EQ(r.indeterminate, 0u);
    EXPECT_EQ(r.query_failed, 0u);
    EXPECT_EQ(r.in_tolerance, kSampleCount);
    EXPECT_EQ(r.regions, 0u);
    EXPECT_EQ(r.coverage_status, "SUFFICIENT");
    EXPECT_GE(*r.coverage_fraction, kCoverageMinFraction);
    EXPECT_EQ(r.analytic_exceeding, 0u);
    EXPECT_EQ(run("pass").model.result.decision.reasons,
              std::vector<VerdictReason>{VerdictReason::AllResolvedInTolerance});
}

TEST_F(InspectionValidationTest, OutwardAndInwardDefectsAreRegionsOfTheAnalyticExceedanceSet) {
    const InspectionCaseResult& o = run("fail_outward").result;
    const InspectionCaseResult& i = run("fail_inward").result;
    EXPECT_EQ(o.regions, 1u);
    EXPECT_EQ(o.direction, "POSITIVE");
    EXPECT_EQ(i.regions, 1u);
    EXPECT_EQ(i.direction, "NEGATIVE");
    for (const InspectionCaseResult* r : {&o, &i}) {
        EXPECT_GT(r->analytic_exceeding, kMinRegionPoints);
        EXPECT_GE(r->region_point_counts.at(0), r->analytic_exceeding);
        EXPECT_LE(r->region_point_counts.at(0), r->analytic_exceeding + r->analytic_boundary);
        EXPECT_EQ(r->members_missing_from_regions, 0u);
        EXPECT_EQ(r->members_below_limit, 0u);
        EXPECT_EQ(r->isolated + r->undersupported, 0u);
        EXPECT_LE(*r->peak_abs_deviation_mm, 0.5 + r->bound_mm);
        EXPECT_NEAR(*r->peak_abs_deviation_mm, *r->analytic_peak_mm, r->bound_mm);
    }
    // The flat pocket exceeds everywhere: every displaced sample is a member.
    EXPECT_NEAR(*i.peak_abs_deviation_mm, 0.5, i.bound_mm);
    EXPECT_EQ(i.region_point_counts.at(0), i.analytic_exceeding);
    EXPECT_EQ(i.analytic_boundary, 0u);
}

TEST_F(InspectionValidationTest, PartialObservationKeepsTheDefectReasonUnderInsufficientCoverage) {
    const InspectionCaseRun& r = run("insufficient_coverage");
    const InspectionCaseResult& c = r.result;
    EXPECT_EQ(c.coverage_status, "BELOW_MINIMUM");
    EXPECT_LT(*c.coverage_fraction, kCoverageMinFraction);
    ASSERT_TRUE(c.nominal_facing_area_fraction.has_value());
    EXPECT_NEAR(*c.nominal_facing_area_fraction, 1000.0 / 3300.0, 1e-12);
    EXPECT_GT(c.unobserved, 0u);
    EXPECT_EQ(c.unobserved, r.model.result.coverage.unobserved.size());
    EXPECT_TRUE(r.model.result.decision.has_reason(VerdictReason::CoverageBelowMinimum));
    EXPECT_TRUE(r.model.result.decision.has_reason(VerdictReason::ConfirmedDefectRegion));
    EXPECT_EQ(c.regions, 1u);
    EXPECT_FALSE(r.model.result.decision.has_reason(VerdictReason::UnsupportedExceedances));
    // The deviation statistics are flagged as not representative.
    std::string json;
    ASSERT_TRUE(serialize_inspection_json(r.model, json).is_ok());
    EXPECT_NE(json.find("\"representative\": false"), std::string::npos);
}

TEST_F(InspectionValidationTest, UnsupportedExceedancesAreIsolatedAndUndersupportedNotRegions) {
    const InspectionCaseRun& r = run("inconclusive");
    EXPECT_EQ(r.result.regions, 0u);
    EXPECT_EQ(r.result.isolated, 1u);
    EXPECT_EQ(r.result.undersupported, 3u);
    EXPECT_EQ(r.result.out_of_tolerance, 4u);  // every added point exceeds the band
    EXPECT_EQ(r.result.coverage_status, "SUFFICIENT");
    const DefectRegionAnalysis& d = r.model.result.defects;
    EXPECT_EQ(d.candidate_components, 2u);  // one single point and one group of three
    EXPECT_EQ(d.isolated_point_indices, std::vector<std::size_t>{kSampleCount});
    EXPECT_EQ(d.undersupported_point_indices,
              (std::vector<std::size_t>{kSampleCount + 1, kSampleCount + 2, kSampleCount + 3}));
    EXPECT_TRUE(r.model.result.decision.has_reason(VerdictReason::UnsupportedExceedances));
    EXPECT_FALSE(r.model.result.decision.has_reason(VerdictReason::ConfirmedDefectRegion));
}

TEST_F(InspectionValidationTest, RegistrationFailureHasNoVerdictAndOnlyHtmlAndJson) {
    const InspectionCaseRun& r = run("registration_failure");
    EXPECT_FALSE(r.model.has_results);
    EXPECT_FALSE(r.model.result.decision.verdict.has_value());
    EXPECT_EQ(r.model.registration.component_outcome, "HARNESS_SUPPLIED_FAILED_GATE");
    EXPECT_NE(r.model.registration.message.find("no registration algorithm was executed"),
              std::string::npos);
    EXPECT_EQ(r.model.band.t_plus_mm(), kToleranceMm);  // configuration retained
}

TEST_F(InspectionValidationTest, PublishedArtifactsOfEveryCaseAreMutuallyConsistent) {
    const bool python = std::system("python3 -I -c pass >/dev/null 2>&1") == 0;
    const fs::path root = fs::temp_directory_path() / "scan_to_cad_inspection_validation_pub";
    fs::remove_all(root);
    for (const InspectionCaseRun& r : *runs_) {
        const fs::path dir = root / r.result.name;
        fs::create_directories(dir);
        PublicationResult pub;
        ASSERT_TRUE(publish_inspection_artifacts(dir.string(), r.model, pub).is_ok()) << r.result.name;
        EXPECT_TRUE(pub.complete);
        if (r.result.name == "registration_failure") {
            EXPECT_EQ(pub.artifacts.size(), 2u);
            EXPECT_FALSE(fs::exists(dir / "deviations.csv"));
            EXPECT_FALSE(fs::exists(dir / "heatmap.ply"));
        } else {
            EXPECT_EQ(pub.artifacts.size(), 4u);
            // CSV rows equal the input points; the PLY vertex count equals the heatmap summary.
            EXPECT_EQ(r.result.csv_rows, r.result.scan_points);
            EXPECT_EQ(r.result.heatmap_vertices, r.model.heatmap.vertices);
        }
        if (python) {
            const std::string cmd = std::string("python3 -I ") + SCAN_TO_CAD_SOURCE_DIR +
                                    "/scripts/check_inspection_artifacts.py '" + dir.string() + "'";
            EXPECT_EQ(std::system(cmd.c_str()), 0) << r.result.name;
        }
    }
    fs::remove_all(root);
    // Reported as skipped (visible in the CTest log) only after every other check ran.
    if (!python) GTEST_SKIP() << "cross-artifact checker NOT RUN: python3 is not available";
}

TEST_F(InspectionValidationTest, RepeatedRunsGiveIdenticalArtifacts) {
    InspectionCaseSpec spec;
    for (const InspectionCaseSpec& s : inspection_validation_cases()) {
        if (s.name == "inconclusive") spec = s;
    }
    InspectionCaseRun again;
    ASSERT_TRUE(run_inspection_case(spec, kInspectionCad, again).is_ok());
    const InspectionCaseRun& first = run("inconclusive");
    std::string a, b, ha, hb;
    ASSERT_TRUE(serialize_inspection_json(first.model, a).is_ok());
    ASSERT_TRUE(serialize_inspection_json(again.model, b).is_ok());
    ASSERT_TRUE(serialize_inspection_html(first.model, ha).is_ok());
    ASSERT_TRUE(serialize_inspection_html(again.model, hb).is_ok());
    EXPECT_EQ(a, b);
    EXPECT_EQ(ha, hb);
    EXPECT_EQ(first.model.csv_text, again.model.csv_text);
    EXPECT_EQ(serialize_inspection_cases_csv({first.result}),
              serialize_inspection_cases_csv({again.result}));
}

TEST_F(InspectionValidationTest, HarnessDoesNotLeakGroundTruthIntoTheArtifacts) {
    for (const InspectionCaseRun& r : *runs_) {
        std::string json, html;
        ASSERT_TRUE(serialize_inspection_json(r.model, json).is_ok());
        ASSERT_TRUE(serialize_inspection_html(r.model, html).is_ok());
        for (const std::string* t : std::initializer_list<const std::string*>{&json, &html, &r.model.csv_text}) {
            EXPECT_EQ(t->find("T_scan_to_cad_true"), std::string::npos);
            EXPECT_EQ(t->find("ground_truth"), std::string::npos);
            EXPECT_EQ(t->find("defect_id"), std::string::npos);
        }
    }
}

}  // namespace
