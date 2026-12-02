// Tests for report/inspection_manifest.hpp and its publication (SPEC §5.1,
// §14, §18.5, §17). Exact string and structure checks; no numerical tolerance.

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>

#include "io/json_reader.hpp"
#include "report/inspection_manifest.hpp"
#include "report/inspection_publish.hpp"
#include "inspection_report_fixture.hpp"
#include "io/atomic_file.hpp"

namespace {

using namespace scan_to_cad;
using namespace report_test;

struct Scene : Scenario {
    Scene()
        : Scenario(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
                   band(1.0, 1.0), grouping(0.5, 2), generous_coverage()) {}
};

InspectionReportModel publication_model() {
    Scene s;
    InspectionReportModel m;
    EXPECT_TRUE(build_inspection_report_model(s.input, m).is_ok());
    return m;
}

InspectionManifestInput sample() {
    InspectionManifestInput m;
    const std::string h(64, 'a');
    m.inputs.cad = {"cad.stl", 10, h};
    m.inputs.scan = {"scan.ply", 20, std::string(64, 'b')};
    m.inputs.config = {"config.json", 30, std::string(64, 'c')};
    m.command_line = {"inspect", "--cad", "cad.stl", "--out-dir", "out"};
    m.scan_source_declared = "SYNTHETIC";
    m.seeds = {{"registration.ransac_seed", 7}, {"cad_sampling.seed", 9}};
    m.deviation_mode.mode = DeviationMode::UnsignedFallback;
    m.deviation_mode.reasons = {"mesh is not watertight"};
    m.software = {"scan-to-cad-metrology", "0.19.0", "3.4.0", "GCC test", "", "201703"};
    m.omp_num_threads_env = "1";
    m.inputs_rechecked_before_publication = true;
    return m;
}

TEST(ManifestTest, SerializesDeterministicallyAndValidates) {
    std::string a, b;
    ASSERT_TRUE(serialize_inspection_manifest(sample(), a).is_ok());
    ASSERT_TRUE(serialize_inspection_manifest(sample(), b).is_ok());
    EXPECT_EQ(a, b);
    ASSERT_TRUE(validate_manifest_text(a).is_ok());
    JsonValue v;
    ASSERT_TRUE(parse_json(a, v).is_ok());
    EXPECT_EQ(v.find("command")->find("path_policy")->text, "BASENAME_ONLY");
    EXPECT_EQ(v.find("scan_source")->find("generation_seed")->type, JsonValue::Type::Null);
    EXPECT_EQ(v.find("scan_source")->find("generation_seed_status")->text, "NOT_DECLARED");
    EXPECT_EQ(v.find("seeds")->find("registration.ransac_seed")->text, "7");
    EXPECT_EQ(v.find("software")->find("build_type")->type, JsonValue::Type::Null);
    EXPECT_EQ(v.find("software")->find("build_type_status")->text, "NOT_SPECIFIED_BY_BUILD");
    EXPECT_EQ(v.find("threads")->find("omp_num_threads_environment")->text, "1");
    EXPECT_EQ(v.find("deviation_mode")->find("mode")->text, "UNSIGNED_FALLBACK");
    // No timestamps, absolute paths or host information.
    for (const char* bad : {"timestamp", "hostname", "\"/"}) {
        EXPECT_EQ(a.find(bad), std::string::npos) << bad;
    }
}

TEST(ManifestTest, UnsetThreadVariableIsNullAndBadInputsAreRejected) {
    InspectionManifestInput m = sample();
    m.omp_num_threads_env.reset();
    std::string out;
    ASSERT_TRUE(serialize_inspection_manifest(m, out).is_ok());
    JsonValue v;
    ASSERT_TRUE(parse_json(out, v).is_ok());
    EXPECT_EQ(v.find("threads")->find("omp_num_threads_environment")->type, JsonValue::Type::Null);
    m.inputs.scan.sha256 = "short";
    EXPECT_FALSE(serialize_inspection_manifest(m, out).is_ok());
    m = sample();
    m.scan_source_declared = "UNKNOWN";
    EXPECT_FALSE(serialize_inspection_manifest(m, out).is_ok());
    EXPECT_FALSE(validate_manifest_text("{\"schema_version\": 2}").is_ok());
    EXPECT_FALSE(validate_manifest_text("not json").is_ok());
    EXPECT_FALSE(validate_manifest_text("{\"schema_version\": 1}").is_ok());
}

std::string slurp(const std::filesystem::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

TEST(ManifestPublicationTest, PublishedBeforeResultJsonAndRefusedWhenPresent) {
    namespace fs = std::filesystem;
    InspectionReportModel model = publication_model();
    std::string manifest;
    ASSERT_TRUE(serialize_inspection_manifest(sample(), manifest).is_ok());
    model.manifest_text = manifest;
    const fs::path d = fs::temp_directory_path() / "manifest_publish";
    fs::remove_all(d);
    fs::create_directories(d);
    PublicationResult r;
    ASSERT_TRUE(publish_inspection_artifacts(d.string(), model, r).is_ok());
    ASSERT_TRUE(r.complete);
    std::vector<std::string> kinds;
    for (const auto& a : r.artifacts) kinds.push_back(a.kind);
    ASSERT_GE(kinds.size(), 3u);
    EXPECT_EQ(kinds[kinds.size() - 2], "manifest");
    EXPECT_EQ(kinds.back(), "json");
    EXPECT_EQ(slurp(d / "manifest.json"), manifest);
    EXPECT_NE(slurp(d / "result.json").find("\"manifest\""), std::string::npos);
    // A second publication into the same directory is refused, including the manifest.
    PublicationResult again;
    EXPECT_FALSE(publish_inspection_artifacts(d.string(), model, again).is_ok());
    fs::remove_all(d);
    // A pre-existing manifest.json alone refuses the whole set before any write.
    fs::create_directories(d);
    { std::ofstream(d / "manifest.json") << "x"; }
    PublicationResult refused;
    EXPECT_FALSE(publish_inspection_artifacts(d.string(), model, refused).is_ok());
    EXPECT_FALSE(fs::exists(d / "report.html"));
    EXPECT_EQ(slurp(d / "manifest.json"), "x");
    fs::remove_all(d);
}

TEST(ManifestPublicationTest, InvalidManifestWritesNothing) {
    namespace fs = std::filesystem;
    InspectionReportModel model = publication_model();
    model.manifest_text = std::string("{\"schema_version\": 1}");
    const fs::path d = fs::temp_directory_path() / "manifest_invalid";
    fs::remove_all(d);
    fs::create_directories(d);
    PublicationResult r;
    EXPECT_FALSE(publish_inspection_artifacts(d.string(), model, r).is_ok());
    EXPECT_TRUE(fs::is_empty(d));
    fs::remove_all(d);
}

TEST(ManifestPublicationTest, ManifestWriteFailureRemovesEarlierFilesOfThisAttempt) {
    namespace fs = std::filesystem;
    InspectionReportModel model = publication_model();
    std::string manifest;
    ASSERT_TRUE(serialize_inspection_manifest(sample(), manifest).is_ok());
    model.manifest_text = manifest;
    const fs::path d = fs::temp_directory_path() / "manifest_fail";
    fs::remove_all(d);
    fs::create_directories(d);
    { std::ofstream(d / "unrelated.txt") << "keep"; }
    // Fail exactly the manifest write; every other text artifact is written normally.
    const AtomicWriteFn writer = [&](const std::string& path, const std::string& label,
                                     const std::string& ext,
                                     const std::function<bool(std::string&)>& next) {
        if (fs::path(path).filename() == "manifest.json") return Status::error("injected failure");
        return write_file_atomic(path, label, ext, next);
    };
    PublicationResult r;
    EXPECT_FALSE(publish_inspection_artifacts(d.string(), model, r, writer).is_ok());
    EXPECT_FALSE(r.complete);
    EXPECT_FALSE(fs::exists(d / "result.json"));
    EXPECT_FALSE(fs::exists(d / "report.html"));
    EXPECT_FALSE(fs::exists(d / "deviations.csv"));
    EXPECT_FALSE(fs::exists(d / "heatmap.ply"));
    EXPECT_FALSE(fs::exists(d / "manifest.json"));
    EXPECT_EQ(slurp(d / "unrelated.txt"), "keep");
    for (const auto& a : r.artifacts) {
        if (a.kind == "manifest") EXPECT_EQ(a.state, ArtifactState::Failed);
        else if (a.kind != "json") EXPECT_EQ(a.state, ArtifactState::Removed) << a.kind;
        else EXPECT_EQ(a.state, ArtifactState::NotAttempted);
    }
    fs::remove_all(d);
}

}  // namespace
