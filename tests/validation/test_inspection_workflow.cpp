// Production inspection workflow and `inspect` command against the existing
// semiconductor demonstration (SPEC §8.1, §11, §17, §18). Test code may depend
// on any module (SPEC §3.2); the production workflow and command it exercises
// link no simulator or validation code (tests/structure).
//
//  * The committed example configuration reproduces the candidate policy of the
//    demonstration, and a configuration emitted from the original policy
//    reproduces that one, field by field with exact double equality.
//  * Finite-subset registration (SPEC §11.2): non-finite scan points are
//    excluded from the registration working cloud only; every input point stays
//    in the ledger and in deviations.csv.
//  * The command is run in-process on files, including registration failure and
//    output collision.
//
// Fixture: the scenario-A scan of the demonstration (36000 points), subsampled
// to every sixth point (6000). Observed with the committed example
// configuration: registration SUCCESS and verdict INSUFFICIENT COVERAGE
// (coverage below the configured minimum at this density). The verdict is not
// asserted, only its consistency across exit code and result.json.

#include <algorithm>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "cad/surface_sampling.hpp"
#include "cli/exit_codes.hpp"
#include "cli/inspect_command.hpp"
#include "cli/inspection_config.hpp"
#include "cli/inspection_workflow.hpp"
#include "io/file_hash.hpp"
#include "report/inspection_publish.hpp"
#include "../cli/inspection_config_fixture.hpp"
#include "../io/scan_test_files.hpp"
#include "validation/package_demo.hpp"

namespace {

using namespace scan_to_cad;
namespace pd = scan_to_cad::validation::package_demo;
namespace fs = std::filesystem;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

const std::string kFixture = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/" + pd::kFixtureName;
const std::string kExample = std::string(SCAN_TO_CAD_SOURCE_DIR) + "/data/configs/package_demo_candidate.json";

std::string slurp(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), {});
}

// Scenario A, every sixth point, with non-finite points inserted at the start,
// in the middle and at the end.
std::vector<testfiles::Row> sliced_scan_rows() {
    TriangleMesh m;
    EXPECT_TRUE(pd::build_package_mesh(m).is_ok());
    pd::ScenarioSpec spec = pd::package_scenarios()[0];
    PointCloud scan;
    pd::ScenarioTruth truth;
    EXPECT_TRUE(pd::generate_scenario_scan(m, spec, scan, truth).is_ok());
    std::vector<testfiles::Row> rows;
    for (std::size_t i = 0; i < scan.size(); i += 6) {
        rows.push_back({scan.point_mm(i).x(), scan.point_mm(i).y(), scan.point_mm(i).z()});
    }
    rows.insert(rows.begin(), {kNaN, 1.0, 2.0});
    rows.insert(rows.begin() + 2000, {1.0, kInf, 2.0});
    rows.push_back({1.0, 2.0, -kInf});
    return rows;
}

void expect_equal_params(const registration::AutoRegistrationParameters& a,
                         const registration::AutoRegistrationParameters& b) {
    const auto& p = a.preprocessing;
    const auto& q = b.preprocessing;
    EXPECT_EQ(p.voxel_size_mm, q.voxel_size_mm);
    EXPECT_EQ(p.normal_radius_factor, q.normal_radius_factor);
    EXPECT_EQ(p.normal_max_nn, q.normal_max_nn);
    EXPECT_EQ(p.fpfh_radius_factor, q.fpfh_radius_factor);
    EXPECT_EQ(p.fpfh_max_nn, q.fpfh_max_nn);
    EXPECT_EQ(p.normal_radius_override_mm, q.normal_radius_override_mm);
    EXPECT_EQ(p.fpfh_radius_override_mm, q.fpfh_radius_override_mm);
    EXPECT_EQ(p.min_downsampled_points, q.min_downsampled_points);
    EXPECT_EQ(p.rank_relative_tolerance, q.rank_relative_tolerance);
    EXPECT_EQ(p.rank_absolute_tolerance, q.rank_absolute_tolerance);
    EXPECT_EQ(p.orientation_ambiguity_abs_cos, q.orientation_ambiguity_abs_cos);
    EXPECT_EQ(p.max_unsupported_exclusion_fraction, q.max_unsupported_exclusion_fraction);
    const auto& g = a.global;
    const auto& h = b.global;
    EXPECT_EQ(g.voxel_size_mm, h.voxel_size_mm);
    EXPECT_EQ(g.ransac_distance_factor, h.ransac_distance_factor);
    EXPECT_EQ(g.evaluation_distance_factor, h.evaluation_distance_factor);
    EXPECT_EQ(g.ransac_distance_override_mm, h.ransac_distance_override_mm);
    EXPECT_EQ(g.evaluation_distance_override_mm, h.evaluation_distance_override_mm);
    EXPECT_EQ(g.edge_length_similarity, h.edge_length_similarity);
    EXPECT_EQ(g.sample_size, h.sample_size);
    EXPECT_EQ(g.max_iterations, h.max_iterations);
    EXPECT_EQ(g.confidence, h.confidence);
    EXPECT_EQ(g.seed, h.seed);
    EXPECT_EQ(g.min_mutual_correspondences, h.min_mutual_correspondences);
    EXPECT_EQ(g.kabsch.tau_rel, h.kabsch.tau_rel);
    EXPECT_EQ(g.kabsch.tau_abs, h.kabsch.tau_abs);
    EXPECT_EQ(g.kabsch.rotation_tolerance, h.kabsch.rotation_tolerance);
    EXPECT_EQ(g.min_geometric_correspondences, h.min_geometric_correspondences);
    EXPECT_EQ(g.min_fitness, h.min_fitness);
    EXPECT_EQ(g.max_inlier_rmse_mm, h.max_inlier_rmse_mm);
    EXPECT_EQ(a.method, b.method);
    const auto& i = a.icp;
    const auto& j = b.icp;
    EXPECT_EQ(i.correspondence.max_distance_mm, j.correspondence.max_distance_mm);
    EXPECT_EQ(i.correspondence.min_correspondences, j.correspondence.min_correspondences);
    EXPECT_EQ(i.kabsch.tau_rel, j.kabsch.tau_rel);
    EXPECT_EQ(i.kabsch.tau_abs, j.kabsch.tau_abs);
    EXPECT_EQ(i.kabsch.rotation_tolerance, j.kabsch.rotation_tolerance);
    EXPECT_EQ(i.max_iterations, j.max_iterations);
    EXPECT_EQ(i.rotation_threshold_rad, j.rotation_threshold_rad);
    EXPECT_EQ(i.translation_threshold_mm, j.translation_threshold_mm);
    EXPECT_EQ(i.min_fitness, j.min_fitness);
    EXPECT_EQ(i.max_inlier_rmse_mm, j.max_inlier_rmse_mm);
    EXPECT_EQ(i.rmse_increase_tolerance_mm, j.rmse_increase_tolerance_mm);
    EXPECT_EQ(i.max_translation_from_initial_mm, j.max_translation_from_initial_mm);
    EXPECT_EQ(i.max_rotation_from_initial_rad, j.max_rotation_from_initial_rad);
    ASSERT_EQ(a.trimmed.has_value(), b.trimmed.has_value());
    if (a.trimmed) {
        EXPECT_EQ(a.trimmed->retained_fraction, b.trimmed->retained_fraction);
        EXPECT_EQ(a.trimmed->min_retained_correspondences, b.trimmed->min_retained_correspondences);
    }
    EXPECT_EQ(a.point_to_plane.has_value(), b.point_to_plane.has_value());
}

TEST(ProductionConfigPreservesDemoPolicies, CommittedExampleEqualsTheCandidatePolicy) {
    InspectionConfig c;
    ASSERT_TRUE(load_inspection_config(kExample, c).is_ok());
    validation::ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    SurfaceSamples s;
    ASSERT_TRUE(sample_surface(cad.mesh, c.cad_sample_count, c.cad_sample_seed, s).is_ok());
    EXPECT_EQ(c.cad_sample_count, pd::kSampleCount);
    EXPECT_EQ(c.cad_sample_seed, pd::kCadSeed);
    const double B = pd::sampling_aware_final_rmse_bound_mm(
        static_cast<double>(s.points.size()), s.total_area_mm2, pd::kNoiseSigmaMm, pd::kToleranceMm);
    expect_equal_params(c.registration,
                        pd::make_candidate_registration_parameters(pd::kRansacSeed, 0.0, B));
    // The remaining inspection configuration of the demonstration.
    pd::OperationalConfig d;
    ASSERT_TRUE(pd::make_operational_config("x", d).is_ok());
    EXPECT_EQ(c.band.t_minus_mm(), d.tolerance_mm);
    EXPECT_EQ(c.band.t_plus_mm(), d.tolerance_mm);
    EXPECT_EQ(c.grouping.cluster_radius_mm, d.grouping.cluster_radius_mm);
    EXPECT_EQ(c.grouping.min_region_points, d.grouping.min_region_points);
    EXPECT_EQ(c.coverage.reference_sample_count, d.coverage.reference_sample_count);
    EXPECT_EQ(c.coverage.sampling_seed, d.coverage.sampling_seed);
    EXPECT_EQ(c.coverage.support_radius_mm, d.coverage.support_radius_mm);
    EXPECT_EQ(c.coverage.min_support_points, d.coverage.min_support_points);
    EXPECT_EQ(c.coverage.min_coverage_fraction, d.coverage.min_coverage_fraction);
    EXPECT_EQ(c.heatmap_range_mm, d.heatmap_range_mm);
    ASSERT_TRUE(c.region.has_value());
    ASSERT_TRUE(d.roi.has_value());
    EXPECT_EQ(c.region->min_mm(), d.roi->min_mm());
    EXPECT_EQ(c.region->max_mm(), d.roi->max_mm());
    EXPECT_EQ(c.scan_source, PointSource::Synthetic);
}

TEST(ProductionConfigPreservesDemoPolicies, OriginalPolicyRoundTripsThroughTheLoader) {
    const auto original = pd::make_package_registration_parameters(pd::kRansacSeed, 0.0);
    testfiles::ConfigText t;
    t.registration = testfiles::registration_json(original);
    InspectionConfig c;
    const Status s = parse_inspection_config(testfiles::config_json(t), c);
    ASSERT_TRUE(s.is_ok()) << s.message();
    expect_equal_params(c.registration, original);
    EXPECT_EQ(c.registration.icp.max_inlier_rmse_mm, original.icp.max_inlier_rmse_mm);
    // The two policies differ only in the two acceptance bounds that the
    // demonstration documents; a configuration cannot confuse them.
    InspectionConfig cand;
    ASSERT_TRUE(load_inspection_config(kExample, cand).is_ok());
    EXPECT_NE(cand.registration.icp.max_inlier_rmse_mm, c.registration.icp.max_inlier_rmse_mm);
    EXPECT_NE(cand.registration.global.max_inlier_rmse_mm, c.registration.global.max_inlier_rmse_mm);
}

TEST(ProductionCadReference, SignedAndFallbackModesAndRetainedValidation) {
    CadReference cad;
    ASSERT_TRUE(load_cad_reference(kFixture, LengthUnit::Millimetre, cad).is_ok());
    EXPECT_EQ(cad.decision.mode, DeviationMode::Signed);
    EXPECT_EQ(cad.validation.vertex_count, pd::kVertexCount);
    EXPECT_EQ(cad.validation.triangle_count, pd::kTriangleCount);
    EXPECT_TRUE(cad.pseudonormals.is_built());

    const fs::path d = testfiles::make_temp_dir("workflow_cad_fallback");
    testfiles::write_bytes(d / "open.stl",
                         "solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 10 0 0\n"
                         "vertex 0 10 0\nendloop\nendfacet\nendsolid t\n");
    CadReference open;
    ASSERT_TRUE(load_cad_reference((d / "open.stl").string(), LengthUnit::Millimetre, open).is_ok());
    EXPECT_EQ(open.decision.mode, DeviationMode::UnsignedFallback);  // never SIGNED
    EXPECT_FALSE(open.decision.reasons.empty());
    EXPECT_FALSE(open.pseudonormals.is_built());
    CadReference cm;  // unit conversion at load: 1 cm = 10 mm
    ASSERT_TRUE(load_cad_reference((d / "open.stl").string(), LengthUnit::Centimetre, cm).is_ok());
    EXPECT_EQ(cm.validation.bounds.max_mm.x(), 100.0);
    EXPECT_FALSE(load_cad_reference((d / "missing.stl").string(), LengthUnit::Millimetre, cm).is_ok());
    fs::remove_all(d);
}

TEST(ProductionWorkflow, NonFinitePointsAreExcludedFromRegistrationOnlyAndStayInTheLedger) {
    const std::vector<testfiles::Row> rows = sliced_scan_rows();
    std::vector<Eigen::Vector3d> pts;
    for (const auto& r : rows) pts.emplace_back(r[0], r[1], r[2]);
    PointCloud scan;
    ASSERT_TRUE(PointCloud::from_points(pts, scan).is_ok());

    InspectionConfig cfg;
    ASSERT_TRUE(load_inspection_config(kExample, cfg).is_ok());
    CadReference cad;
    ASSERT_TRUE(load_cad_reference(kFixture, LengthUnit::Millimetre, cad).is_ok());
    SurfaceSamples samples;
    ASSERT_TRUE(sample_surface(cad.mesh, cfg.cad_sample_count, cfg.cad_sample_seed, samples).is_ok());
    InspectionSettings st;
    st.id = {cfg.component_id, "scan", "cad"};
    st.point_source = cfg.scan_source;
    st.band = cfg.band;
    st.region = cfg.region;
    st.grouping = cfg.grouping;
    st.coverage = cfg.coverage;
    st.heatmap = HeatmapConfig{cfg.heatmap_range_mm, true};
    st.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};

    WorkflowOutcome w;
    ASSERT_TRUE(run_inspection_workflow(view_of(cad), scan, samples.points, cfg.registration, st, w).is_ok());
    EXPECT_EQ(w.scan_point_count, rows.size());
    EXPECT_EQ(w.registration_excluded_non_finite, 3u);
    EXPECT_EQ(w.registration_point_count, rows.size() - 3);
    ASSERT_TRUE(w.registration_accepted) << w.diagnostics.message;
    ASSERT_TRUE(w.model.has_results);
    const InspectionLedger& L = w.model.result.population.ledger;
    EXPECT_EQ(L.input_points, rows.size());  // original point count
    EXPECT_EQ(L.excluded_non_finite, 3u);
    EXPECT_EQ(L.input_points, L.excluded_non_finite + L.excluded_outside_roi + L.evaluated);
    EXPECT_EQ(w.model.csv_rows, rows.size());
    ASSERT_TRUE(w.model.result.decision.verdict.has_value());
    bool warned = false;
    for (const std::string& m : w.model.warnings) {
        if (m.find("3 points with non-finite coordinates were excluded from the registration") !=
            std::string::npos) {
            warned = true;
        }
    }
    EXPECT_TRUE(warned);
    EXPECT_EQ(w.model.point_source, PointSource::Synthetic);  // declared by the configuration
}

TEST(ProductionWorkflow, NoFinitePointYieldsARegistrationFailureNeverASuccess) {
    PointCloud scan;
    ASSERT_TRUE(PointCloud::from_points({{kNaN, 0, 0}, {0, kInf, 0}}, scan).is_ok());
    InspectionConfig cfg;
    ASSERT_TRUE(load_inspection_config(kExample, cfg).is_ok());
    CadReference cad;
    ASSERT_TRUE(load_cad_reference(kFixture, LengthUnit::Millimetre, cad).is_ok());
    SurfaceSamples samples;
    ASSERT_TRUE(sample_surface(cad.mesh, 3000, 1, samples).is_ok());
    InspectionSettings st;
    st.id = {"c", "s", "m"};
    st.band = cfg.band;
    st.grouping = cfg.grouping;
    st.coverage = cfg.coverage;
    st.heatmap = HeatmapConfig{cfg.heatmap_range_mm, true};
    st.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};
    WorkflowOutcome w;
    ASSERT_TRUE(run_inspection_workflow(view_of(cad), scan, samples.points, cfg.registration, st, w).is_ok());
    EXPECT_EQ(w.registration_point_count, 0u);
    EXPECT_EQ(w.registration_excluded_non_finite, 2u);
    EXPECT_FALSE(w.registration_accepted);
    EXPECT_FALSE(w.model.has_results);
    EXPECT_FALSE(w.model.result.decision.verdict.has_value());
}

struct CommandResult {
    int code = -1;
    std::string out, err;
};

CommandResult run_command(const std::vector<std::string>& flags) {
    std::vector<std::string> args = {"scan-to-cad-metrology", "inspect"};
    args.insert(args.end(), flags.begin(), flags.end());
    std::vector<char*> argv;
    for (std::string& a : args) argv.push_back(a.data());
    std::ostringstream out, err;
    std::streambuf* o = std::cout.rdbuf(out.rdbuf());
    std::streambuf* e = std::cerr.rdbuf(err.rdbuf());
    CommandResult r;
    r.code = run_inspect_command(static_cast<int>(argv.size()), argv.data());
    std::cout.rdbuf(o);
    std::cerr.rdbuf(e);
    r.out = out.str();
    r.err = err.str();
    return r;
}

TEST(ProductionCommand, InspectsFilesPublishesTheArtifactsAndKeepsEveryInputPoint) {
    const fs::path d = testfiles::make_temp_dir("workflow_command");
    const std::vector<testfiles::Row> rows = sliced_scan_rows();
    testfiles::write_bytes(d / "scan.ply", testfiles::ply_binary(rows, true, false, rows.size()));
    fs::create_directories(d / "out");
    const std::vector<std::string> flags = {"--cad", kFixture, "--scan", (d / "scan.ply").string(),
                                            "--config", kExample, "--out-dir", (d / "out").string()};
    const CommandResult r = run_command(flags);
    ASSERT_NE(r.code, cli_exit::kInputOrConfigError) << r.err;
    ASSERT_NE(r.code, cli_exit::kInternalError) << r.err;

    const std::string json = slurp(d / "out" / "result.json");
    // Exit code and published verdict agree; registration succeeded (a verdict exists).
    struct V { const char* name; int code; };
    int expected = -1;
    for (const V& v : {V{"\"PASS\"", cli_exit::kPass}, V{"\"FAIL\"", cli_exit::kFail},
                       V{"\"INSUFFICIENT COVERAGE\"", cli_exit::kInsufficientCoverage},
                       V{"\"INCONCLUSIVE\"", cli_exit::kInconclusive}}) {
        if (json.find(std::string("\"verdict\": ") + v.name) != std::string::npos) expected = v.code;
    }
    EXPECT_NE(expected, -1);
    EXPECT_EQ(r.code, expected);
    EXPECT_NE(r.out.find("registration_excluded_non_finite: 3"), std::string::npos) << r.out;
    ASSERT_TRUE(fs::exists(d / "out" / "manifest.json"));
    {
        // Input identities agree across manifest.json and result.json and equal an
        // independent hash of the files (SPEC §18.5).
        FileIdentity scan_id, cad_id;
        ASSERT_TRUE(hash_file((d / "scan.ply").string(), scan_id).is_ok());
        ASSERT_TRUE(hash_file(kFixture, cad_id).is_ok());
        const std::string man = slurp(d / "out" / "manifest.json");
        for (const std::string& t : {json, man}) {
            EXPECT_NE(t.find(scan_id.sha256), std::string::npos);
            EXPECT_NE(t.find(cad_id.sha256), std::string::npos);
        }
        EXPECT_EQ(man.find(d.string()), std::string::npos);  // no absolute path recorded
        EXPECT_NE(json.find("\"publication_order\": [\"csv\", \"ply\", \"html\", \"manifest\", \"json\"]"),
                  std::string::npos);
    }

    // CSV: one row per input point, in input order, with the explicit dispositions.
    const std::string csv = slurp(d / "out" / "deviations.csv");
    std::size_t lines = 0, non_finite = 0;
    std::istringstream is(csv);
    for (std::string line; std::getline(is, line);) {
        ++lines;
        if (line.find(",EXCLUDED_NON_FINITE,") != std::string::npos) ++non_finite;
    }
    EXPECT_EQ(lines, rows.size() + 1);
    EXPECT_EQ(non_finite, 3u);
    EXPECT_TRUE(fs::exists(d / "out" / "heatmap.ply"));
    EXPECT_TRUE(fs::exists(d / "out" / "report.html"));
    EXPECT_NE(csv.find(",SYNTHETIC,"), std::string::npos);  // declared by the configuration

    // A second run into the same directory never overwrites anything.
    const std::string before = slurp(d / "out" / "result.json");
    const CommandResult again = run_command(flags);
    EXPECT_EQ(again.code, cli_exit::kInputOrConfigError);
    EXPECT_NE(again.err.find("already exists"), std::string::npos);
    EXPECT_EQ(slurp(d / "out" / "result.json"), before);
    fs::remove_all(d);
}

// Top-level sections of a result.json (written one key per line at two-space
// indentation) keyed by name, each with its complete text.
std::map<std::string, std::string> top_level_sections(const std::string& json) {
    std::map<std::string, std::string> out;
    std::istringstream is(json);
    std::string line, key;
    while (std::getline(is, line)) {
        if (line.rfind("  \"", 0) == 0) {
            key = line.substr(3, line.find('"', 3) - 3);
            out[key] = "";
        }
        if (!key.empty()) out[key] += line + "\n";
    }
    return out;
}

// Outlier diagnostics are non-authoritative (SPEC §11.5). Registration is run
// once; the inspection chain is then built twice from the SAME estimated
// transform and registration record, with and without a configured radius, so
// that the comparison does not depend on the reproducibility of two separate
// registrations. (Registration with the default thread count is not
// reproducible between runs: observed 2 of 14 command runs on this scan gave a
// different coarse inlier RMSE and transform; with OMP_NUM_THREADS=1, 14 of 14
// were identical. SPEC §15, §22 item 6 therefore require single-thread
// conditions for byte identity of complete runs.)
//
// Scan: the scenario-A fixture of this file (every sixth point) plus twelve
// points displaced by (3, 3, 3) mm in the scan frame, so that some points lie
// beyond the 1.0 mm diagnostic radius. Registration parameters are untouched.
TEST(ProductionWorkflow, OutlierDiagnosticsLeaveEveryOtherResultUnchanged) {
    std::vector<testfiles::Row> rows = sliced_scan_rows();
    for (std::size_t i = 0; i < 12; ++i) {
        const testfiles::Row r = rows[100 + 400 * i];
        rows.push_back({r[0] + 3.0, r[1] + 3.0, r[2] + 3.0});
    }
    std::vector<Eigen::Vector3d> pts;
    for (const auto& r : rows) pts.emplace_back(r[0], r[1], r[2]);
    PointCloud scan;
    ASSERT_TRUE(PointCloud::from_points(pts, scan).is_ok());

    InspectionConfig cfg;
    ASSERT_TRUE(load_inspection_config(kExample, cfg).is_ok());
    CadReference cad;
    ASSERT_TRUE(load_cad_reference(kFixture, LengthUnit::Millimetre, cad).is_ok());
    SurfaceSamples samples;
    ASSERT_TRUE(sample_surface(cad.mesh, cfg.cad_sample_count, cfg.cad_sample_seed, samples).is_ok());
    InspectionSettings st;
    st.id = {cfg.component_id, "scan", "cad"};
    st.point_source = cfg.scan_source;
    st.band = cfg.band;
    st.region = cfg.region;
    st.grouping = cfg.grouping;
    st.coverage = cfg.coverage;
    st.heatmap = HeatmapConfig{cfg.heatmap_range_mm, true};
    st.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};

    WorkflowOutcome w;
    ASSERT_TRUE(run_inspection_workflow(view_of(cad), scan, samples.points, cfg.registration, st, w).is_ok());
    ASSERT_TRUE(w.registration_accepted) << "the fixture must register: " << w.diagnostics.message;
    ASSERT_TRUE(w.model.registration.T_scan_to_cad_est.has_value());
    const RigidTransform T = *w.model.registration.T_scan_to_cad_est;

    InspectionSettings with_radius = st;
    with_radius.outlier_radius_mm = 1.0;
    InspectionReportModel plain, diag;
    ASSERT_TRUE(build_inspection_model(view_of(cad), scan, &T, w.model.registration, st, plain).is_ok());
    ASSERT_TRUE(build_inspection_model(view_of(cad), scan, &T, w.model.registration, with_radius, diag).is_ok());
    ASSERT_TRUE(plain.has_results && diag.has_results);
    EXPECT_EQ(plain.outlier_status, OutlierDiagnosticsStatus::NotConfigured);
    ASSERT_EQ(diag.outlier_status, OutlierDiagnosticsStatus::Computed);

    const fs::path d = testfiles::make_temp_dir("workflow_outlier_invariance");
    fs::create_directories(d / "plain");
    fs::create_directories(d / "diag");
    PublicationResult pr;
    ASSERT_TRUE(publish_inspection_artifacts((d / "plain").string(), plain, pr).is_ok());
    ASSERT_TRUE(publish_inspection_artifacts((d / "diag").string(), diag, pr).is_ok());

    // Measurements, ledger rows and heatmap: byte for byte. One CSV row per
    // input point: the displaced points are kept (SPEC §22 item 7).
    const std::string csv = slurp(d / "plain" / "deviations.csv");
    EXPECT_EQ(csv, slurp(d / "diag" / "deviations.csv"));
    EXPECT_EQ(static_cast<std::size_t>(std::count(csv.begin(), csv.end(), '\n')), rows.size() + 1);
    EXPECT_EQ(slurp(d / "plain" / "heatmap.ply"), slurp(d / "diag" / "heatmap.ply"));

    // Every top-level section of result.json except the diagnostic fields.
    const auto a = top_level_sections(slurp(d / "plain" / "result.json"));
    const auto b = top_level_sections(slurp(d / "diag" / "result.json"));
    const std::set<std::string> may_differ = {"outlier_diagnostics", "outlier_diagnostics_status"};
    ASSERT_EQ(a.size(), b.size());
    for (const auto& [key, text] : a) {
        ASSERT_TRUE(b.count(key)) << key;
        if (may_differ.count(key) == 0) EXPECT_EQ(text, b.at(key)) << "section differs: " << key;
    }
    for (const char* key : {"point_accounting", "deviation_statistics", "tolerance", "defects",
                            "coverage", "verdict", "verdict_reasons", "registration"}) {
        EXPECT_TRUE(a.count(key)) << key;
    }
    EXPECT_NE(a.at("outlier_diagnostics_status").find("NOT_CONFIGURED"), std::string::npos);
    EXPECT_NE(b.at("outlier_diagnostics_status").find("COMPUTED"), std::string::npos);
    const std::string& diagnostics = b.at("outlier_diagnostics");
    EXPECT_NE(diagnostics.find("\"authoritative\": false"), std::string::npos);
    EXPECT_NE(diagnostics.find("\"beyond_radius_count\": 12,"), std::string::npos) << diagnostics;
    fs::remove_all(d);
}

// Unit-mismatch plausibility check through the command (SPEC §17). Five points
// within a unit cube declared in inches span 1.7320508 * 25.4 = 43.99 mm
// against the CAD bounding-box diagonal of 24.74 mm, ratio 1.78 > sqrt(3):
// the check is triggered deterministically. The scan is far too small to
// register, which is irrelevant here: WARN must publish the report with the
// suspicion recorded, ABORT must stop before any artifact is written.
TEST(ProductionCommand, UnitMismatchWarnsByDefaultAndAbortsOnlyWhenConfigured) {
    const fs::path d = testfiles::make_temp_dir("workflow_command_units");
    testfiles::write_bytes(d / "tiny.ply",
                         testfiles::ply_binary({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
                                             true, false, 5));
    const std::string units = "{\"cad\": \"mm\", \"scan\": \"mm\"}";
    std::string base = slurp(kExample);
    ASSERT_NE(base.find(units), std::string::npos);
    auto with_units = [&](const std::string& u) {
        std::string t = base;
        t.replace(t.find(units), units.size(), u);
        return t;
    };
    testfiles::write_bytes(d / "warn.json", with_units("{\"cad\": \"mm\", \"scan\": \"in\"}"));
    testfiles::write_bytes(
        d / "abort.json",
        with_units("{\"cad\": \"mm\", \"scan\": \"in\", \"on_suspected_mismatch\": \"ABORT\"}"));
    testfiles::write_bytes(d / "mm.json", base);

    fs::create_directories(d / "warn");
    const CommandResult w = run_command({"--cad", kFixture, "--scan", (d / "tiny.ply").string(),
                                         "--config", (d / "warn.json").string(), "--out-dir",
                                         (d / "warn").string()});
    EXPECT_EQ(w.code, cli_exit::kRegistrationFailure) << w.err;  // the check did not stop the run
    EXPECT_NE(w.err.find("Suspected unit mismatch"), std::string::npos) << w.err;
    const std::string wj = slurp(d / "warn" / "result.json");
    EXPECT_NE(wj.find("\"suspected_mismatch\": true"), std::string::npos);
    EXPECT_NE(wj.find("\"action\": \"WARN\""), std::string::npos);
    EXPECT_NE(wj.find("Suspected unit mismatch"), std::string::npos);  // report warning
    EXPECT_NE(wj.find("\"extent_ratio\": 1.7"), std::string::npos);
    EXPECT_NE(wj.find("\"verdict\": null"), std::string::npos);

    fs::create_directories(d / "abort");
    const CommandResult a = run_command({"--cad", kFixture, "--scan", (d / "tiny.ply").string(),
                                         "--config", (d / "abort.json").string(), "--out-dir",
                                         (d / "abort").string()});
    EXPECT_EQ(a.code, cli_exit::kInputOrConfigError) << a.err;
    EXPECT_NE(a.err.find("Suspected unit mismatch"), std::string::npos);
    EXPECT_TRUE(fs::is_empty(d / "abort")) << "ABORT must not publish any artifact";

    // The same scan declared in millimetres is not flagged.
    fs::create_directories(d / "mm");
    const CommandResult m = run_command({"--cad", kFixture, "--scan", (d / "tiny.ply").string(),
                                         "--config", (d / "mm.json").string(), "--out-dir",
                                         (d / "mm").string()});
    EXPECT_EQ(m.err.find("Suspected unit mismatch"), std::string::npos);
    EXPECT_NE(slurp(d / "mm" / "result.json").find("\"suspected_mismatch\": false"), std::string::npos);
    fs::remove_all(d);
}

TEST(ProductionCommand, ExistingManifestIsRefusedAndNothingIsOverwritten) {
    const fs::path d = testfiles::make_temp_dir("workflow_command_manifest");
    testfiles::write_bytes(d / "tiny.ply",
                         testfiles::ply_binary({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
                                             true, false, 5));
    fs::create_directories(d / "out");
    testfiles::write_bytes(d / "out" / "manifest.json", "keep");
    const CommandResult r = run_command({"--cad", kFixture, "--scan", (d / "tiny.ply").string(),
                                         "--config", kExample, "--out-dir", (d / "out").string()});
    EXPECT_EQ(r.code, cli_exit::kInputOrConfigError);
    EXPECT_EQ(slurp(d / "out" / "manifest.json"), "keep");
    EXPECT_FALSE(fs::exists(d / "out" / "result.json"));
    EXPECT_FALSE(fs::exists(d / "out" / "report.html"));
    fs::remove_all(d);
}

TEST(ProductionCommand, RegistrationFailurePublishesTheFailureArtifactsWithoutAVerdict) {
    const fs::path d = testfiles::make_temp_dir("workflow_command_failure");
    testfiles::write_bytes(d / "tiny.ply",
                         testfiles::ply_binary({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
                                             true, false, 5));
    fs::create_directories(d / "out");
    const CommandResult r = run_command({"--cad", kFixture, "--scan", (d / "tiny.ply").string(),
                                         "--config", kExample, "--out-dir", (d / "out").string()});
    EXPECT_EQ(r.code, cli_exit::kRegistrationFailure) << r.err;
    EXPECT_NE(r.out.find("no verdict"), std::string::npos);
    EXPECT_TRUE(fs::exists(d / "out" / "report.html"));
    EXPECT_TRUE(fs::exists(d / "out" / "result.json"));
    EXPECT_TRUE(fs::exists(d / "out" / "manifest.json"));
    EXPECT_FALSE(fs::exists(d / "out" / "deviations.csv"));
    EXPECT_FALSE(fs::exists(d / "out" / "heatmap.ply"));
    const std::string json = slurp(d / "out" / "result.json");
    EXPECT_NE(json.find("\"verdict\": null"), std::string::npos);
    EXPECT_NE(json.find("\"cad_validation\": {"), std::string::npos);  // CAD facts survive a failure
    EXPECT_EQ(json.find("\"verdict\": \"PASS\""), std::string::npos);
    EXPECT_EQ(json.find("\"verdict\": \"FAIL\""), std::string::npos);
    fs::remove_all(d);
}

}  // namespace
