// Tests of the inspection report model, JSON and HTML (report/inspection_report.hpp;
// SPEC §5.1, §9.5, §17, §18.1, §18.4, §22 items 11 and 12). Fixtures: the 8 mm
// cube pipeline with dyadic points (exact distances, no RNG beyond the seeded
// reference sampler; observed residual 0). Manufacturing limits, cluster and
// support radii are defined here per test (SPEC §12). Structural JSON checks
// use the Python standard-library checker of scripts/ (strict json parser) on
// published directories; no JSON parser is added to the code base. Those tests
// are skipped when python3 is unavailable.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <regex>
#include <vector>

#include <gtest/gtest.h>

#include "inspection_report_fixture.hpp"
#include "report/inspection_publish.hpp"

namespace {

using namespace report_test;
namespace fs = std::filesystem;

const double kAmbiguous = 8.0 + std::ldexp(1.0, -20);

InspectionReportModel model_of(const InspectionReportInput& in) {
    InspectionReportModel m;
    const Status s = build_inspection_report_model(in, m);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return m;
}

std::string json_of(const InspectionReportModel& m) {
    std::string j;
    EXPECT_TRUE(serialize_inspection_json(m, j).is_ok());
    return j;
}

std::string html_of(const InspectionReportModel& m) {
    std::string h;
    EXPECT_TRUE(serialize_inspection_html(m, h).is_ok());
    return h;
}

bool contains(const std::string& s, const std::string& t) { return s.find(t) != std::string::npos; }

// Scenarios of the four verdicts (the fixtures of test_inspection_verdict.cpp).
struct Pass : Scenario {
    Pass() : Scenario(cube8(), top_grid(8.0), band(1.0, 1.0), grouping(0.5, 2), generous_coverage()) {}
};
struct Fail : Scenario {
    Fail()
        : Scenario(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
                   band(1.0, 1.0), grouping(0.5, 2), generous_coverage()) {}
};
struct Inconclusive : Scenario {
    Inconclusive()
        : Scenario(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10)}), band(1.0, 1.0),
                   grouping(0.5, 2), generous_coverage()) {}
};
struct Insufficient : Scenario {
    Insufficient()
        : Scenario(cube8(), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10), Vector3d(5, 4, 10)},
                   band(1.0, 1.0), grouping(0.5, 2), coverage_params(100, 11, 1.0, 1, 0.9)) {}
};

TEST(InspectionReportTest, AllFourVerdictsAppearInModelJsonAndHtml) {
    Pass a; Fail b; Inconclusive c; Insufficient d;
    const struct { Scenario* s; const char* verdict; } cases[4] = {
        {&a, "PASS"}, {&b, "FAIL"}, {&c, "INCONCLUSIVE"}, {&d, "INSUFFICIENT COVERAGE"}};
    for (const auto& k : cases) {
        const InspectionReportModel m = model_of(k.s->input);
        ASSERT_TRUE(m.result.decision.verdict.has_value());
        EXPECT_STREQ(to_string(*m.result.decision.verdict), k.verdict);
        EXPECT_TRUE(contains(json_of(m), std::string("\"verdict\": \"") + k.verdict + "\""));
        EXPECT_TRUE(contains(html_of(m), std::string("id=\"verdict\">") + k.verdict + "<"));
    }
}

TEST(InspectionReportTest, JsonContentLedgerPopulationsAndNullSemantics) {
    Inconclusive s;
    const InspectionReportModel m = model_of(s.input);
    const std::string j = json_of(m);
    EXPECT_TRUE(contains(j, "\"schema_version\": 1"));
    EXPECT_TRUE(contains(j, "\"spec_status\": null"));
    EXPECT_TRUE(contains(j, "\"source\": \"SUPPLIED_ALIGNMENT\""));
    EXPECT_TRUE(contains(j, "\"outlier_diagnostics\": null"));
    EXPECT_TRUE(contains(j, "\"outlier_diagnostics_status\": \"NOT_CONFIGURED\""));
    EXPECT_TRUE(contains(j, "\"isolated_count\": 1"));
    EXPECT_TRUE(contains(j, "\"isolated_point_indices\": [81]"));
    EXPECT_TRUE(contains(j, "\"undersupported_count\": 0"));
    EXPECT_TRUE(contains(j, "\"input_points\": 82"));
    EXPECT_TRUE(contains(j, "\"population_scope\": \"PRE_ROI"));
    EXPECT_TRUE(contains(j, "\"unobserved_columns\""));
    EXPECT_FALSE(contains(j, "nan"));
    EXPECT_FALSE(contains(j, "Infinity"));
    // An absent ROI is reported as such; an unset fraction is null, not zero.
    EXPECT_TRUE(contains(j, "\"present\": false"));
    Pass p;
    EXPECT_TRUE(contains(json_of(model_of(p.input)), "\"out_of_tolerance_fraction\": 0"));
}

TEST(InspectionReportTest, OutOfToleranceFractionIsNullWhenNothingIsClassified) {
    // Every point fails its query: nothing is classified.
    Scenario t(cube8(), {Vector3d(1e39, 0, 0)}, band(1.0, 1.0), grouping(0.5, 2), generous_coverage());
    const InspectionReportModel m = model_of(t.input);
    EXPECT_TRUE(contains(json_of(m), "\"out_of_tolerance_fraction\": null"));
    EXPECT_TRUE(contains(json_of(m), "\"coverage_fraction\": 0"));
    EXPECT_TRUE(contains(html_of(m), "unavailable"));
}

TEST(InspectionReportTest, RegistrationFailureHasNoVerdictAndKeepsConfiguration) {
    const InspectionReportInput in = failure_input();
    const InspectionReportModel m = model_of(in);
    EXPECT_FALSE(m.has_results);
    ASSERT_FALSE(m.result.decision.verdict.has_value());
    EXPECT_TRUE(m.result.decision.has_reason(VerdictReason::RegistrationFailed));
    EXPECT_TRUE(m.csv_text.empty());
    const std::string j = json_of(m);
    EXPECT_TRUE(contains(j, "\"verdict\": null"));
    EXPECT_TRUE(contains(j, "\"succeeded\": false"));
    EXPECT_TRUE(contains(j, "\"T_scan_to_cad_est\": null"));
    EXPECT_TRUE(contains(j, "\"metrics\": null"));
    EXPECT_TRUE(contains(j, "\"point_accounting\": null"));
    EXPECT_TRUE(contains(j, "\"deviation_statistics\": null"));
    EXPECT_TRUE(contains(j, "\"deviation_mode\": null"));
    EXPECT_TRUE(contains(j, "\"classification\": null"));
    // The configured tolerance and ROI are retained.
    EXPECT_TRUE(contains(j, "\"t_minus_mm\": 0.25"));
    EXPECT_TRUE(contains(j, "\"t_plus_mm\": 0.5"));
    EXPECT_TRUE(contains(j, "\"present\": true"));
    EXPECT_TRUE(contains(j, "\"min_mm\": [0, 0, 4]"));
    EXPECT_TRUE(contains(j, "\"max_mm\": [8, 8, 8]"));
    const std::string h = html_of(m);
    EXPECT_TRUE(contains(h, "id=\"verdict\">NONE<"));
    EXPECT_TRUE(contains(h, "No verdict"));
    EXPECT_TRUE(contains(h, "id=\"tol-t-minus\">0.25<"));
    EXPECT_FALSE(contains(h, "link-csv"));
}

TEST(InspectionReportTest, RegistrationDescriptorMustMatchTheGateAndTheExport) {
    Pass s;
    // Transform differs from the one used by the deviation export.
    {
        InspectionReportInput in = s.input;
        Eigen::Matrix4d M = Eigen::Matrix4d::Identity();
        M(0, 3) = 1.0;
        RigidTransform T;
        ASSERT_TRUE(RigidTransform::from_homogeneous(M, 1e-12, T).is_ok());
        in.registration.T_scan_to_cad_est = T;
        InspectionReportModel m;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    }
    // Success without a transform or without results.
    {
        InspectionReportInput in = s.input;
        in.registration.T_scan_to_cad_est.reset();
        InspectionReportModel m;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
        in = s.input;
        in.result = nullptr;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    }
    // Failure that still carries results, a transform or metrics.
    {
        InspectionReportInput in = s.input;
        in.registration.succeeded = false;
        in.registration.component_outcome = "X";
        in.registration.failed_component = "Y";
        in.registration.T_scan_to_cad_est.reset();
        InspectionReportModel m;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());  // pointers present
        InspectionReportInput f = failure_input();
        f.registration.T_scan_to_cad_est = RigidTransform();
        EXPECT_FALSE(build_inspection_report_model(f, m).is_ok());
        f = failure_input();
        f.registration.final_fitness = 0.9;
        EXPECT_FALSE(build_inspection_report_model(f, m).is_ok());
    }
    // A supplied alignment has no metrics.
    {
        InspectionReportInput in = s.input;
        in.registration.final_fitness = 1.0;
        InspectionReportModel m;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    }
}

TEST(InspectionReportTest, SuppliedResultMustEqualTheRecomputedResult) {
    Fail s;
    InspectionReportModel m;
    // A result computed with other coverage parameters (same records, same mesh).
    Scenario other(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
                   band(1.0, 1.0), grouping(0.5, 2), coverage_params(100, 11, 1.0, 1, 0.9));
    InspectionReportInput in = s.input;
    in.result = &other.result;
    EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    // A tampered verdict.
    InspectionResult tampered = s.result;
    tampered.decision.verdict = Verdict::Pass;
    in = s.input;
    in.result = &tampered;
    EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    // A classification of another band.
    Scenario lax(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
                 band(5.0, 5.0), grouping(0.5, 2), generous_coverage());
    in = s.input;
    in.classification = &lax.pipe.cls;
    EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    // The configuration echo must be in range also after a failure.
    InspectionReportInput f = failure_input();
    f.heatmap.range_mm = 0.0;
    EXPECT_FALSE(build_inspection_report_model(f, m).is_ok());
    f = failure_input();
    f.band = ToleranceBand();
    EXPECT_FALSE(build_inspection_report_model(f, m).is_ok());
}

TEST(InspectionReportTest, ArtifactNamesMustBeSafeAndDistinct) {
    Pass s;
    const char* bad[] = {"", ".", "..", "../x.json", "a/b.json", "a\\b.json", ".hidden.json",
                         "x\n.json", "x y.json", "x:y.json", "<b>.json", "result.txt",
                         "javascript:alert(1).json", "%2e.json", "x\"y.json"};
    for (const char* name : bad) {
        InspectionReportInput in = s.input;
        in.artifacts.json = name;
        InspectionReportModel m;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok()) << name;
        in = s.input;
        in.artifacts.html = name;
        EXPECT_FALSE(build_inspection_report_model(in, m).is_ok()) << name;
    }
    InspectionReportInput in = s.input;
    in.artifacts.csv = "same.csv";
    in.artifacts.ply = "same.ply";
    in.artifacts.html = "same.html";
    in.artifacts.json = "SAME.json";
    InspectionReportModel m;
    EXPECT_TRUE(build_inspection_report_model(in, m).is_ok());  // different extensions
    in.artifacts.html = "report.html";
    in.artifacts.json = "report.json";
    in.artifacts.csv = "report.csv";
    in.artifacts.ply = "Report.ply";
    EXPECT_TRUE(build_inspection_report_model(in, m).is_ok());
    // A name reused for two kinds is rejected (by its extension and by the
    // case-insensitive distinctness check).
    in.artifacts.json = in.artifacts.html;
    EXPECT_FALSE(build_inspection_report_model(in, m).is_ok());
    // After a failure the unused CSV/PLY names are ignored.
    InspectionReportInput f = failure_input();
    f.artifacts.csv = "../bad";
    EXPECT_TRUE(build_inspection_report_model(f, m).is_ok());
    f.artifacts.json = f.artifacts.html;
    EXPECT_FALSE(build_inspection_report_model(f, m).is_ok());
}

TEST(InspectionReportTest, HtmlEscapesExternalTextAndIsSelfContained) {
    Pass s;
    InspectionReportInput in = s.input;
    in.id = {"<script>alert(\"x\")</script>&'", "<img src=x onerror=alert(1)>", "\"><b>"};
    in.registration.component_outcome = "<i>outcome</i>";
    const InspectionReportModel m = model_of(in);
    const std::string h = html_of(m);
    EXPECT_FALSE(contains(h, "<script"));
    EXPECT_FALSE(contains(h, "<img"));
    EXPECT_FALSE(contains(h, "<b>"));
    EXPECT_FALSE(contains(h, "<i>"));
    EXPECT_TRUE(contains(h, "&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;&amp;&#39;"));
    EXPECT_FALSE(std::regex_search(h, std::regex("https?://")));
    EXPECT_FALSE(std::regex_search(h, std::regex("<[^>]*\\ssrc=|<link|@import|url\\(")));
    EXPECT_TRUE(contains(h, "<style>"));
    EXPECT_TRUE(contains(h, "<table"));
    EXPECT_EQ(html_escape("a&b<c>d\"e'f"), "a&amp;b&lt;c&gt;d&quot;e&#39;f");
    // JSON escapes control characters and rejects invalid UTF-8.
    in.id.component_id = "line\nbreak\t\"q\"\\";
    EXPECT_TRUE(contains(json_of(model_of(in)), "line\\nbreak\\t\\\"q\\\"\\\\"));
    in.id.component_id = "bad\xff";
    InspectionReportModel bad = model_of(in);
    std::string j = "unchanged";
    EXPECT_FALSE(serialize_inspection_json(bad, j).is_ok());
    EXPECT_EQ(j, "unchanged");
}

TEST(InspectionReportTest, HtmlContentCoversRequiredSectionsAndLabelsLimitations) {
    Fail s;
    const std::string h = html_of(model_of(s.input));
    for (const char* id : {"verdict", "deviation-mode", "registration", "tolerance", "accounting",
                           "coverage", "statistics", "defects", "region-table", "artifacts",
                           "limitations", "heatmap", "link-csv", "link-ply", "link-json"}) {
        EXPECT_TRUE(contains(h, std::string("id=\"") + id + "\"")) << id;
    }
    EXPECT_TRUE(contains(h, "pre-ROI"));
    EXPECT_TRUE(contains(h, "not verified scanner visibility"));
    EXPECT_TRUE(contains(h, "not the manufacturing tolerance"));
    EXPECT_TRUE(contains(h, "no physical defect area"));
    EXPECT_TRUE(contains(h, "supplied, not estimated"));
    EXPECT_TRUE(contains(h, "NOT_CONFIGURED: no diagnostic radius was configured"));
    EXPECT_TRUE(contains(h, "Peak |deviation| (mm)"));
    EXPECT_FALSE(contains(h, "physically verified"));
}

TEST(InspectionReportTest, UnsignedFallbackIsProminent) {
    Scenario s(cad_test::reversed_winding(cube8()), top_grid(8.0), band(1.0, 1.0), grouping(0.5, 2),
               generous_coverage());
    ASSERT_EQ(s.pipe.m.decision.mode, DeviationMode::UnsignedFallback);
    const InspectionReportModel m = model_of(s.input);
    const std::string h = html_of(m);
    EXPECT_TRUE(contains(h, "id=\"deviation-mode\">UNSIGNED_FALLBACK<"));
    EXPECT_TRUE(contains(h, "UNSIGNED FALLBACK: signed deviation is NOT available"));
    EXPECT_TRUE(contains(json_of(m), "\"mode\": \"UNSIGNED_FALLBACK\""));
    EXPECT_TRUE(contains(json_of(m), "\"signed_determined\": null"));
}

TEST(InspectionReportTest, OutputIsDeterministicForFixedInputs) {
    Fail s;
    const InspectionReportModel a = model_of(s.input), b = model_of(s.input);
    EXPECT_EQ(json_of(a), json_of(b));
    EXPECT_EQ(html_of(a), html_of(b));
    EXPECT_EQ(a.csv_text, b.csv_text);
}

TEST(InspectionReportTest, OutsideRoiPointsAreRetainedButNotInTheVerdictLedger) {
    Scenario s(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, -3)}), band(1.0, 1.0),
               grouping(0.5, 2), generous_coverage(), box(Vector3d(0, 0, 4), Vector3d(8, 8, 8)));
    const InspectionReportModel m = model_of(s.input);
    ASSERT_TRUE(m.result.decision.verdict.has_value());
    EXPECT_EQ(*m.result.decision.verdict, Verdict::Pass);  // the exceedance is outside the ROI
    const InspectionLedger& l = m.result.population.ledger;
    EXPECT_EQ(l.excluded_outside_roi, 1u);
    EXPECT_EQ(l.outside_roi_out_of_tolerance, 1u);
    EXPECT_EQ(l.out_of_tolerance, 0u);
    EXPECT_EQ(m.heatmap.omitted_outside_roi, 1u);
    EXPECT_EQ(m.heatmap.vertices, l.evaluated);
    EXPECT_EQ(m.csv_rows, l.input_points);
    // The pre-ROI classification still counts the point.
    EXPECT_EQ(m.tolerance_ledger.out_of_tolerance, 1u);
    EXPECT_TRUE(contains(json_of(m), "\"omitted_outside_roi\": 1"));
}

// Every point lies on the top face (z = 8), outside the ROI near the bottom: the
// required population is empty, which is a legitimate INSUFFICIENT COVERAGE
// outcome (SPEC §9.4) and must stay reportable without a heatmap vertex.
struct EmptyRequired : Scenario {
    EmptyRequired()
        : Scenario(cube8(), top_grid(8.0), band(1.0, 1.0), grouping(0.5, 2), generous_coverage(),
                   box(Vector3d(0, 0, 0), Vector3d(8, 8, 2))) {}
};

TEST(InspectionReportTest, EmptyRequiredPopulationRemainsReportableWithoutAHeatmap) {
    EmptyRequired s;
    const InspectionReportModel m = model_of(s.input);
    ASSERT_TRUE(m.has_results);
    ASSERT_TRUE(m.result.decision.verdict.has_value());
    EXPECT_EQ(*m.result.decision.verdict, Verdict::InsufficientCoverage);
    EXPECT_TRUE(m.result.decision.has_reason(VerdictReason::EmptyEvaluatedPopulation));
    // Reasons are those of the existing verdict stage: with no evaluated point the coverage
    // status is NO_VALID_MEASUREMENTS (insufficient by definition, SPEC §9.4).
    EXPECT_EQ(m.result.coverage.status, CoverageStatus::NoValidMeasurements);
    EXPECT_FALSE(m.result.coverage.sufficient());
    // Accounting is complete; no vertex or measurement is fabricated.
    const InspectionLedger& l = m.result.population.ledger;
    EXPECT_EQ(l.input_points, 81u);
    EXPECT_EQ(l.evaluated, 0u);
    EXPECT_EQ(l.excluded_outside_roi, 81u);
    EXPECT_FALSE(m.heatmap_available);
    EXPECT_EQ(m.heatmap.vertices, 0u);
    EXPECT_EQ(m.heatmap.omitted_outside_roi, 81u);
    EXPECT_EQ(m.heatmap.input_points, 81u);
    EXPECT_EQ(m.heatmap_vertices.size(), 0u);
    EXPECT_TRUE(m.heatmap_colors.empty());
    EXPECT_EQ(m.csv_rows, 81u);  // every row is retained with its measurement
    const std::string j = json_of(m);
    EXPECT_TRUE(contains(j, "\"verdict\": \"INSUFFICIENT COVERAGE\""));
    EXPECT_TRUE(contains(j, "\"available\": false"));
    EXPECT_TRUE(contains(j, "\"unavailable_reason\": \"NO_ELIGIBLE_HEATMAP_VERTICES\""));
    EXPECT_TRUE(contains(j, "\"publication_order\": [\"csv\", \"html\", \"json\"]"));
    EXPECT_TRUE(contains(j, "\"omitted_outside_roi\": 81"));
    const std::string h = html_of(m);
    EXPECT_TRUE(contains(h, "id=\"verdict\">INSUFFICIENT COVERAGE<"));
    EXPECT_TRUE(contains(h, "id=\"ply-unavailable\""));
    EXPECT_FALSE(contains(h, "id=\"link-ply\""));
    // A genuine heatmap configuration error is still an error.
    InspectionReportInput bad = s.input;
    bad.heatmap.range_mm = -1.0;
    InspectionReportModel x;
    EXPECT_FALSE(build_inspection_report_model(bad, x).is_ok());
    // The deviation-only heatmap keeps its error for an empty vertex set unless asked.
    PointCloud v;
    std::vector<Rgb8> c;
    HeatmapSummary hs;
    DeviationExportInput deviation_only = s.export_in;
    deviation_only.inspection = nullptr;
    // (all points are finite here, so the plain heatmap is not empty; use the context)
    const InspectionExportContext ctx{s.pipe.band_, s.pipe.cls, s.result.population, s.region_};
    DeviationExportInput with = s.export_in;
    with.inspection = &ctx;
    EXPECT_FALSE(build_deviation_heatmap(with, HeatmapConfig{0.5}, v, c, hs).is_ok());
    EXPECT_TRUE(build_deviation_heatmap(with, HeatmapConfig{0.5, true}, v, c, hs).is_ok());
    EXPECT_EQ(hs.vertices, 0u);
    EXPECT_EQ(hs.omitted_outside_roi, 81u);
}

TEST(InspectionReportTest, PublishedArtifactsAgreeAcrossParsedJsonCsvAndHtml) {
    if (!have_python()) GTEST_SKIP() << "cross-artifact checker NOT RUN: python3 is not available";
    TempDir dir("report_agree");
    // Four verdict scenarios plus a ROI scenario, each in its own directory.
    Pass a; Fail b; Inconclusive c; Insufficient d;
    Scenario roi(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, -3), Vector3d(4, 4, 6)}),
                 band(1.0, 1.0), grouping(0.5, 2), generous_coverage(),
                 box(Vector3d(0, 0, 4), Vector3d(8, 8, 8)));
    Scenario* all[5] = {&a, &b, &c, &d, &roi};
    for (int i = 0; i < 5; ++i) {
        const fs::path sub = dir.path() / std::to_string(i);
        fs::create_directories(sub);
        PublicationResult pub;
        ASSERT_TRUE(publish_inspection_artifacts(sub.string(), model_of(all[i]->input), pub).is_ok());
        ASSERT_TRUE(pub.complete);
        EXPECT_EQ(run_artifact_checker(sub), 0) << "scenario " << i;
    }
    // Empty required population: no PLY, complete set without it.
    {
        EmptyRequired e;
        const fs::path d = dir.path() / "empty";
        fs::create_directories(d);
        PublicationResult pub;
        ASSERT_TRUE(publish_inspection_artifacts(d.string(), model_of(e.input), pub).is_ok());
        EXPECT_TRUE(pub.complete);
        ASSERT_EQ(pub.artifacts.size(), 3u);
        EXPECT_FALSE(fs::exists(d / "heatmap.ply"));
        EXPECT_TRUE(fs::exists(d / "deviations.csv"));
        EXPECT_TRUE(fs::exists(d / "result.json"));
        EXPECT_EQ(run_artifact_checker(d), 0);
    }
    // Registration failure.
    const fs::path sub = dir.path() / "failure";
    fs::create_directories(sub);
    PublicationResult pub;
    ASSERT_TRUE(publish_inspection_artifacts(sub.string(), model_of(failure_input()), pub).is_ok());
    EXPECT_EQ(run_artifact_checker(sub), 0);
}

// ---- HTML presentation (display only; the machine-readable text of every id'd element,
// ---- every artifact href and the conditional artifact availability are unchanged).

namespace {

// Every `id="..."` attribute value of the document, in order.
std::vector<std::string> ids_of(const std::string& h) {
    std::vector<std::string> ids;
    const std::regex re("\\sid=\"([^\"]*)\"");
    for (std::sregex_iterator it(h.begin(), h.end(), re), end; it != end; ++it) {
        ids.push_back((*it)[1]);
    }
    return ids;
}

const char* const kNbsp = "\xC2\xA0";

}  // namespace

TEST(InspectionReportTest, HtmlKeepsTheMachineReadableContractForAllFiveOutcomes) {
    Pass pass; Fail fail; Inconclusive inc; Insufficient ins;
    struct Case { const InspectionReportInput* in; const char* verdict; const char* coverage; };
    const Case cases[4] = {{&pass.input, "PASS", "SUFFICIENT"},
                           {&fail.input, "FAIL", "SUFFICIENT"},
                           {&inc.input, "INCONCLUSIVE", "SUFFICIENT"},
                           {&ins.input, "INSUFFICIENT COVERAGE", "BELOW_MINIMUM"}};
    std::vector<std::string> pages;
    for (const Case& c : cases) {
        const InspectionReportModel m = model_of(*c.in);
        const std::string h = html_of(m);
        pages.push_back(h);
        const InspectionLedger& l = m.result.population.ledger;
        // Exact machine tokens and unformatted integers (no thousands separators, no units).
        EXPECT_TRUE(contains(h, std::string("id=\"verdict\">") + c.verdict + "<")) << c.verdict;
        EXPECT_TRUE(contains(h, std::string("id=\"coverage-status\">") + c.coverage + "<"));
        EXPECT_TRUE(contains(h, "id=\"registration-succeeded\">true<"));
        EXPECT_TRUE(contains(h, "id=\"registration-source\">SUPPLIED_ALIGNMENT<"));
        EXPECT_TRUE(contains(h, "id=\"deviation-mode\">SIGNED<"));
        EXPECT_TRUE(contains(h, "id=\"ledger-input\">" + std::to_string(l.input_points) + "<"));
        EXPECT_TRUE(contains(h, "id=\"ledger-evaluated\">" + std::to_string(l.evaluated) + "<"));
        EXPECT_TRUE(contains(h, "id=\"eval-out-of-tolerance\">" +
                                    std::to_string(l.out_of_tolerance) + "<"));
        EXPECT_TRUE(contains(h, "id=\"tol-t-minus\">1<"));
        EXPECT_TRUE(contains(h, "id=\"tol-t-plus\">1<"));
        // Artifact hrefs and conditional availability.
        EXPECT_TRUE(contains(h, "id=\"link-csv\" href=\"deviations.csv\""));
        EXPECT_TRUE(contains(h, "id=\"link-ply\" href=\"heatmap.ply\""));
        EXPECT_TRUE(contains(h, "id=\"link-json\" href=\"result.json\""));
        EXPECT_FALSE(contains(h, "id=\"link-manifest\""));  // no manifest text in the model
        // No duplicate element id.
        std::vector<std::string> ids = ids_of(h);
        std::sort(ids.begin(), ids.end());
        EXPECT_TRUE(std::adjacent_find(ids.begin(), ids.end()) == ids.end()) << c.verdict;
        // Self-contained: no script, external reference or resource.
        EXPECT_FALSE(std::regex_search(h, std::regex("https?://|<script|<link|\\ssrc=|url\\(|@import")));
        EXPECT_TRUE(contains(h, "name=\"viewport\""));
        EXPECT_TRUE(contains(h, "@media print"));
    }
    // Registration failure: no verdict, no CSV or PLY link, explicit omission reasons.
    const std::string f = html_of(model_of(failure_input()));
    EXPECT_TRUE(contains(f, "id=\"verdict\">NONE<"));
    EXPECT_TRUE(contains(f, "id=\"registration-succeeded\">false<"));
    EXPECT_TRUE(contains(f, "id=\"deviation-mode\">UNAVAILABLE<"));
    EXPECT_FALSE(contains(f, "id=\"link-csv\""));
    EXPECT_FALSE(contains(f, "id=\"link-ply\""));
    EXPECT_TRUE(contains(f, "not produced (registration failed)"));
    EXPECT_TRUE(contains(f, "id=\"link-json\" href=\"result.json\""));
    // The presentation of the five situations is distinct.
    EXPECT_TRUE(contains(pages[0], "verdict v-pass"));
    EXPECT_TRUE(contains(pages[1], "verdict v-fail"));
    EXPECT_TRUE(contains(pages[2], "verdict v-inc"));
    EXPECT_TRUE(contains(pages[3], "verdict v-cov"));
    EXPECT_TRUE(contains(f, "verdict v-none"));
}

TEST(InspectionReportTest, HtmlOutcomeWordingSeparatesDecisionsFromNoDecisionAndRegistrationFailure) {
    Pass pass; Fail fail; Inconclusive inc; Insufficient ins;
    const std::string p = html_of(model_of(pass.input)), x = html_of(model_of(fail.input)),
                      i = html_of(model_of(inc.input)), c = html_of(model_of(ins.input)),
                      n = html_of(model_of(failure_input()));
    EXPECT_TRUE(contains(p, "Inspection decision: every evaluated point was resolved as within"));
    EXPECT_TRUE(contains(x, "Inspection decision: at least one defect region"));
    EXPECT_TRUE(contains(c, "neither a PASS nor a FAIL is decided"));
    EXPECT_TRUE(contains(c, "not a registration failure"));
    EXPECT_TRUE(contains(c, "Estimated surface coverage is below the configured minimum."));
    EXPECT_TRUE(contains(i, "Coverage was sufficient, but some points could not be resolved"));
    EXPECT_FALSE(contains(i, "not a registration failure"));
    EXPECT_TRUE(contains(n, "No verdict produced"));
    EXPECT_TRUE(contains(n, "no inspection verdict was produced"));
    EXPECT_TRUE(contains(n, "not an inspection FAIL"));
    // A failed registration is never styled or worded as a FAIL or a PASS decision.
    EXPECT_FALSE(contains(n, "verdict v-fail"));
    EXPECT_FALSE(contains(n, "verdict v-pass"));
    EXPECT_FALSE(contains(n, "Inspection decision"));
    // Only PASS and FAIL are decisions.
    for (const std::string* h : {&i, &c}) {
        EXPECT_FALSE(contains(*h, "Inspection decision"));
    }
    // Readable terminology next to the retained machine tokens.
    EXPECT_TRUE(contains(n, "<span>Harness supplied failed gate</span> <code class=\"tok\" "
                            "id=\"registration-outcome\">HARNESS_SUPPLIED_FAILED_GATE</code>"));
    EXPECT_TRUE(contains(x, "<code class=\"tok\">CONFIRMED_DEFECT_REGION</code>"));
    EXPECT_TRUE(contains(c, "<span>Below the configured minimum</span> <code class=\"tok\" "
                            "id=\"coverage-status\">BELOW_MINIMUM</code>"));
    // Not applicable (supplied alignment) is distinct from unavailable (failed registration).
    EXPECT_TRUE(contains(p, "not applicable"));
    EXPECT_TRUE(contains(n, "id=\"registration-spec-status\"><span class=\"na\">unavailable</span>"));
    // Fallback mode keeps its prominent warning.
    Scenario fb(cad_test::reversed_winding(cube8()), top_grid(8.0), band(1.0, 1.0), grouping(0.5, 2),
                generous_coverage());
    const std::string fh = html_of(model_of(fb.input));
    EXPECT_TRUE(contains(fh, "class=\"mode warn\""));
    EXPECT_TRUE(contains(fh, "UNSIGNED FALLBACK: signed deviation is NOT available"));
}

TEST(InspectionReportTest, HtmlDisplayFormattingKeepsSmallValuesCountsAndDenominators) {
    // Fail: 81 grid points + 2 points 2 mm off the top face; limits 1 mm. Evaluated 83, out 2.
    // 2 / 83 = 2.4096...: four significant digits "2.410" of evaluated points.
    Fail f;
    const std::string h = html_of(model_of(f.input));
    EXPECT_TRUE(contains(h, "2 of 83 evaluated points<small>2.410" + std::string(kNbsp) +
                                "% of evaluated points</small>"));
    EXPECT_TRUE(contains(h, "<dt>Input points</dt><dd>83</dd>"));
    EXPECT_TRUE(contains(h, "id=\"cls-fraction\">"));  // raw fraction text, exact
    EXPECT_TRUE(contains(h, "<span>2.410" + std::string(kNbsp) + "%</span><span hidden "
                                "id=\"cls-fraction\">0.02409638554216"));

    // Thousands separators in display text only; the id'd machine text is unformatted.
    std::vector<Vector3d> many = top_grid(8.0);
    for (int i = 0; i < 1000; ++i) many.emplace_back(4, 4, 8);
    Scenario big(cube8(), many, band(1.0, 1.0), grouping(0.5, 2), generous_coverage());
    const std::string bh = html_of(model_of(big.input));
    EXPECT_TRUE(contains(bh, "<span>1,081</span><span hidden id=\"ledger-input\">1081</span>"));
    EXPECT_TRUE(contains(bh, "id=\"ledger-evaluated\">1081<"));
    EXPECT_FALSE(contains(bh, "id=\"ledger-input\">1,081"));

    // A small nonzero deviation (2^-20 mm) is never displayed as zero.
    std::vector<Vector3d> pts = top_grid(8.0);
    pts.emplace_back(4, 4, kAmbiguous);
    Scenario tiny(cube8(), pts, band(1.0, 1.0), grouping(0.5, 2), generous_coverage());
    const std::string th = html_of(model_of(tiny.input));
    EXPECT_TRUE(contains(th, "9.537e-07"));
    EXPECT_FALSE(contains(th, ">0.000<"));

    // Unavailable is never shown as zero: nothing is classified, and nothing is evaluated.
    Scenario q(cube8(), {Vector3d(1e39, 0, 0)}, band(1.0, 1.0), grouping(0.5, 2), generous_coverage());
    const std::string qh = html_of(model_of(q.input));
    EXPECT_TRUE(contains(qh, "id=\"cls-fraction\"><span class=\"na\">unavailable</span>"));
    EmptyRequired e;
    const std::string eh = html_of(model_of(e.input));
    EXPECT_TRUE(contains(eh, "no point was evaluated"));
    EXPECT_FALSE(contains(eh, "0 of 0"));
    const std::string nh = html_of(model_of(failure_input()));
    EXPECT_TRUE(contains(nh, "<dt>Input points</dt><dd><span class=\"na\">unavailable</span></dd>"));
    EXPECT_TRUE(contains(nh, "<dt>Out of tolerance</dt><dd><span class=\"na\">unavailable</span></dd>"));
    EXPECT_TRUE(contains(nh, "<dt>Estimated surface coverage</dt><dd><span class=\"na\">unavailable"));

    // Configured limits and the seed keep their exact text; the transform is split into the
    // dimensionless rotation and the translation in millimetres.
    EXPECT_TRUE(contains(html_of(model_of(failure_input())), "id=\"tol-t-minus\">0.25<"));
    const std::string ph = html_of(model_of(Pass().input));
    EXPECT_TRUE(contains(ph, "Rotation R (dimensionless)"));
    EXPECT_TRUE(contains(ph, "Translation t (mm)"));
    EXPECT_TRUE(contains(ph, "id=\"transform\""));
}

TEST(InspectionReportTest, HtmlEscapesProvenanceTextExactlyOnce) {
    Pass s;
    InspectionReportInput in = s.input;
    const std::string sha(64, 'a');
    in.inputs = InputProvenance{{"a&b<c>.stl", 1234567, sha}, {"scan.ply", 5, sha}, {"cfg.json", 6, sha}};
    const std::string h = html_of(model_of(in));
    EXPECT_TRUE(contains(h, "a&amp;b&lt;c&gt;.stl"));
    EXPECT_FALSE(contains(h, "&amp;amp;"));
    EXPECT_FALSE(contains(h, "<c>"));
    EXPECT_TRUE(contains(h, "<span>1,234,567</span>"));
}

}  // namespace
