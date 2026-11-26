// Integration tests for the registration demonstration harness
// (validation/registration_demo.hpp; SPEC §10.4, §14, §15.1, §17, §18.3).
//
// The default cases are run once into a fresh temporary directory and shared
// by the tests below. The acceptance criteria themselves are the predeclared
// criteria in default_demo_cases() and the harness; these tests check the
// harness contract (artifacts, frames, failure handling, output safety,
// reproducibility, dependency isolation), not the ICP algorithm.
//
// Harness-mechanics tests that need extra runs (failure, repeatability) use
// reduced sample counts; they make no accuracy claim.

#include <atomic>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>

#include "cad/mesh_validation.hpp"
#include "io/stl_loader.hpp"
#include "validation/icp_export.hpp"
#include "validation/registration_demo.hpp"

namespace {

namespace fs = std::filesystem;
using Eigen::Vector3d;
using namespace scan_to_cad;
using namespace scan_to_cad::validation;

const std::string kCad = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/l_prism_40x25x10.stl";

std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
}

// ASCII PLY written by write_ply_point_cloud: header then "x y z" per line.
std::vector<Vector3d> read_ply(const fs::path& p, std::size_t* declared = nullptr) {
    std::ifstream in(p);
    std::string line;
    std::size_t n = 0;
    while (std::getline(in, line) && line != "end_header") {
        if (line.rfind("element vertex ", 0) == 0) n = std::stoul(line.substr(15));
    }
    if (declared) *declared = n;
    std::vector<Vector3d> pts;
    double x, y, z;
    while (in >> x >> y >> z) pts.emplace_back(x, y, z);
    return pts;
}

fs::path fresh_root(const std::string& tag) {
    static std::atomic<int> counter{0};
    return fs::temp_directory_path() /
           ("reg_demo_" + tag + "_" + std::to_string(::getpid()) + "_" +
            std::to_string(counter++));
}

struct TempRoot {
    fs::path path;
    explicit TempRoot(const std::string& tag) : path(fresh_root(tag)) {}
    ~TempRoot() { std::error_code ec; fs::remove_all(path, ec); }
};

// Default cases, run once.
struct DefaultRun {
    TempRoot root{"default"};
    std::vector<DemoCaseResult> results;
    Status status;
    DefaultRun() {
        status = run_registration_demo(kCad, root.path.string(), default_demo_cases(), results);
    }
};
const DefaultRun& default_run() {
    static const DefaultRun run;
    return run;
}
const DemoCaseResult& result_of(const std::string& name) {
    for (const auto& r : default_run().results) if (r.name == name) return r;
    static const DemoCaseResult none;
    ADD_FAILURE() << "missing case " << name;
    return none;
}

bool contains(const std::string& s, const std::string& needle) {
    return s.find(needle) != std::string::npos;
}

std::vector<DemoCaseConfig> reduced(std::size_t n) {
    std::vector<DemoCaseConfig> cs = default_demo_cases();
    cs.resize(1);                      // exact_pairing only
    cs[0].scan_sample_count = n;
    return cs;
}

TEST(RegistrationDemoFixture, LPrismPassesMeshValidation) {
    // 20 triangles, 12 vertices, one closed outward shell. Volume = polygon
    // area 714 mm^2 x 10 mm; area = 2 x 714 + perimeter 130 x 10 = 2728 mm^2.
    TriangleMesh mesh;
    ASSERT_TRUE(load_stl(kCad, LengthUnit::Millimetre, mesh).is_ok());
    EXPECT_EQ(mesh.triangle_count(), 20u);
    EXPECT_EQ(mesh.vertex_count(), 12u);
    MeshValidationReport r;
    ASSERT_TRUE(validate_mesh(mesh, r).is_ok());
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.orientation_consistent);
    EXPECT_TRUE(r.outward_oriented);
    EXPECT_TRUE(r.topology_prerequisites_met);
    EXPECT_EQ(r.component_count, 1u);
    EXPECT_EQ(r.boundary_edge_count, 0u);
    EXPECT_EQ(r.non_manifold_edge_count, 0u);
    EXPECT_EQ(r.zero_area_triangle_count, 0u);
    EXPECT_NEAR(r.signed_volume_mm3, 7140.0, 1e-9);
    EXPECT_NEAR(r.total_area_mm2, 2728.0, 1e-9);
}

TEST(RegistrationDemoDefaults, AllCasesSucceedAndMeetDeclaredCriteria) {
    const DefaultRun& run = default_run();
    ASSERT_TRUE(run.status.is_ok()) << run.status.message();
    ASSERT_EQ(run.results.size(), 3u);
    for (const DemoCaseResult& r : run.results) {
        EXPECT_TRUE(r.icp_success) << r.name;
        EXPECT_TRUE(r.demonstration_passed) << r.name;
        EXPECT_TRUE(contains(r.summary_json, "\"icp_success\": true")) << r.name;
        EXPECT_TRUE(contains(r.summary_json, "\"demonstration_passed\": true")) << r.name;
    }
}

TEST(RegistrationDemoDefaults, MultiUpdateCaseNeedsSeveralUpdatesFromInexactPairing) {
    const DemoCaseResult& b = result_of("exact_multi");
    EXPECT_GE(b.iteration_count, 3u);
    EXPECT_TRUE(contains(b.summary_json,
                         "\"name\": \"initial_pairing_not_exact\""));
    // CSV: header + iteration-0 row + one row per update.
    std::size_t lines = 0;
    for (const char c : b.convergence_csv) lines += (c == '\n');
    EXPECT_EQ(lines, b.iteration_count + 2);
    const DemoCaseResult& a = result_of("exact_pairing");
    EXPECT_TRUE(contains(a.summary_json, "\"name\": \"initial_pairing_exact\""));
}

TEST(RegistrationDemoArtifacts, FramesVertexCountsAndTransformedCoordinates) {
    for (const std::string name : {"exact_pairing", "exact_multi", "independent"}) {
        const fs::path d = default_run().root.path / name;
        std::size_t decl = 0;
        const auto scan = read_ply(d / "scan_original.ply", &decl);
        ASSERT_EQ(decl, scan.size()) << name;
        const auto init = read_ply(d / "scan_initial_in_cad.ply");
        const auto fin = read_ply(d / "scan_final_in_cad.ply");
        const auto cad = read_ply(d / "cad_reference.ply");
        ASSERT_EQ(init.size(), scan.size()) << name;
        ASSERT_EQ(fin.size(), scan.size()) << name;
        ASSERT_FALSE(cad.empty());
        EXPECT_TRUE(fs::exists(d / "convergence.csv"));
        EXPECT_TRUE(fs::exists(d / "registration_summary.json"));
        // The original scan is in the scan frame, not the CAD frame.
        double diff_scan_cad = 0.0;
        if (name != "independent") {
            ASSERT_EQ(cad.size(), scan.size());
            for (std::size_t i = 0; i < scan.size(); ++i) {
                diff_scan_cad = std::max(diff_scan_cad, (scan[i] - cad[i]).norm());
            }
            EXPECT_GT(diff_scan_cad, 1.0) << name;
            // Exact-pairing cases: the final cloud lies on its own CAD
            // counterparts (CAD frame) and the initial cloud does not.
            double fin_max = 0.0, init_max = 0.0;
            for (std::size_t i = 0; i < scan.size(); ++i) {
                fin_max = std::max(fin_max, (fin[i] - cad[i]).norm());
                init_max = std::max(init_max, (init[i] - cad[i]).norm());
            }
            EXPECT_LT(fin_max, 1e-9) << name;
            EXPECT_GT(init_max, 1e-2) << name;
        }
    }
}

TEST(RegistrationDemoFailure, FailedRegistrationPublishesNoAlignedScan) {
    TempRoot root("fail");
    std::vector<DemoCaseConfig> cs = reduced(600);
    cs[0].max_iterations = 1;  // cannot meet the stopping rule
    std::vector<DemoCaseResult> res;
    ASSERT_TRUE(run_registration_demo(kCad, root.path.string(), cs, res).is_ok());
    ASSERT_EQ(res.size(), 1u);
    const fs::path d = root.path / cs[0].name;
    EXPECT_FALSE(res[0].icp_success);
    EXPECT_FALSE(res[0].demonstration_passed);
    EXPECT_EQ(res[0].icp_outcome, registration::IcpOutcome::NotConverged);
    EXPECT_FALSE(fs::exists(d / "scan_final_in_cad.ply"));
    EXPECT_TRUE(fs::exists(d / "scan_initial_in_cad.ply"));
    EXPECT_TRUE(fs::exists(d / "convergence.csv"));
    const std::string json = read_file(d / "registration_summary.json");
    EXPECT_TRUE(contains(json, "\"T_scan_to_cad_est\": null"));
    EXPECT_TRUE(contains(json, "\"icp_success\": false"));
    EXPECT_TRUE(contains(json, "\"demonstration_passed\": false"));
    EXPECT_TRUE(contains(json, "\"pose_errors_available\": false"));
    EXPECT_TRUE(contains(json, "\"final_evaluation\": null"));
    // Exactly five artifacts: three PLY clouds, convergence.csv, summary.
    std::size_t files = 0;
    for (const auto& e : fs::directory_iterator(d)) { (void)e; ++files; }
    EXPECT_EQ(files, 5u);
    // The convergence record still carries the one completed update.
    EXPECT_TRUE(contains(read_file(d / "convergence.csv"), "\n1,"));
}

TEST(RegistrationDemoOutputSafety, ExistingRootAndCaseDirectoriesAreRefused) {
    TempRoot root("exists");
    std::vector<DemoCaseResult> res;
    // Existing output root.
    fs::create_directories(root.path);
    EXPECT_FALSE(run_registration_demo(kCad, root.path.string(), reduced(300), res).is_ok());
    EXPECT_TRUE(fs::is_empty(root.path));
    // Existing case directory: its content is untouched.
    const std::vector<DemoCaseConfig> cs = reduced(300);
    const fs::path case_dir = root.path / cs[0].name;
    fs::create_directories(case_dir);
    { std::ofstream(case_dir / "keep.txt") << "keep"; }
    DemoCaseResult one;
    EXPECT_FALSE(run_registration_demo_case(kCad, root.path.string(), cs[0], one).is_ok());
    EXPECT_EQ(read_file(case_dir / "keep.txt"), "keep");
    std::size_t files = 0;
    for (const auto& e : fs::directory_iterator(case_dir)) { (void)e; ++files; }
    EXPECT_EQ(files, 1u);
    // A missing output root is a harness error for a single case.
    EXPECT_FALSE(run_registration_demo_case(kCad, (root.path / "absent").string(),
                                            cs[0], one).is_ok());
}

TEST(RegistrationDemoReproducibility, SameBuildGivesByteIdenticalArtifacts) {
    TempRoot r1("rep1"), r2("rep2");
    std::vector<DemoCaseResult> a, b;
    ASSERT_TRUE(run_registration_demo(kCad, r1.path.string(), reduced(800), a).is_ok());
    ASSERT_TRUE(run_registration_demo(kCad, r2.path.string(), reduced(800), b).is_ok());
    ASSERT_EQ(a[0].artifact_paths.size(), b[0].artifact_paths.size());
    ASSERT_EQ(a[0].artifact_paths.size(), 6u);
    for (const auto& p : fs::directory_iterator(r1.path / reduced(1)[0].name)) {
        const fs::path q = r2.path / reduced(1)[0].name / p.path().filename();
        EXPECT_EQ(read_file(p.path()), read_file(q)) << p.path().filename();
    }
    EXPECT_EQ(a[0].summary_json, b[0].summary_json);
}

TEST(RegistrationDemoIsolation, EstimatorAndExportSourcesDoNotReferenceSimulation) {
    // SPEC §10.4: registration and the export library must not include sim
    // headers or refer to simulator-owned records.
    const fs::path src(SCAN_TO_CAD_SOURCE_DIR);
    std::size_t scanned = 0;
    for (const char* dir : {"include/registration", "src/registration",
                            "include/validation/icp_export.hpp",
                            "src/validation/icp_export.cpp"}) {
        std::vector<fs::path> files;
        if (fs::is_directory(src / dir)) {
            for (const auto& e : fs::recursive_directory_iterator(src / dir))
                if (e.is_regular_file()) files.push_back(e.path());
        } else {
            files.push_back(src / dir);
        }
        for (const fs::path& f : files) {
            const std::string text = read_file(f);
            ++scanned;
            EXPECT_FALSE(contains(text, "#include \"sim/")) << f;
            EXPECT_FALSE(contains(text, "T_scan_to_cad_true_")) << f;
            EXPECT_FALSE(contains(text, "ground_truth.csv")) << f;
            EXPECT_FALSE(contains(text, "simulation_manifest")) << f;
        }
    }
    EXPECT_GE(scanned, 8u);
}

}  // namespace
