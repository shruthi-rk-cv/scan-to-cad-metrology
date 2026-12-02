// `inspect` command (SPEC §6.9): argument handling, help, exit-code mapping and
// the failure paths that need no registration. The successful and the
// registration-failure runs through the command are in
// tests/validation/test_inspection_workflow.cpp.

#include <cstdio>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "cli/exit_codes.hpp"
#include "cli/inspect_command.hpp"
#include "../io/scan_test_files.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::testfiles;
namespace fs = std::filesystem;

const std::string kSource = SCAN_TO_CAD_SOURCE_DIR;
const std::string kConfig = kSource + "/data/configs/package_demo_candidate.json";
const std::string kCad = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_plcc_like_20x14x4.stl";

struct CommandResult {
    int code = -1;
    std::string out, err;
};

CommandResult run(std::vector<std::string> args) {
    args.insert(args.begin(), "inspect");
    args.insert(args.begin(), "scan-to-cad-metrology");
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

TEST(InspectArgs, ParsesTheFourRequiredFlagsInAnyOrder) {
    InspectArgs a;
    ASSERT_TRUE(parse_inspect_args({"--out-dir", "o", "--scan", "s.ply", "--config", "c.json", "--cad", "m.stl"}, a).is_ok());
    EXPECT_EQ(a.cad_path, "m.stl");
    EXPECT_EQ(a.scan_path, "s.ply");
    EXPECT_EQ(a.config_path, "c.json");
    EXPECT_EQ(a.out_dir, "o");
}

TEST(InspectArgs, RejectsMissingRepeatedUnknownAndEmptyArguments) {
    InspectArgs a;
    const std::vector<std::string> full = {"--cad", "m.stl", "--scan", "s.ply", "--config", "c.json", "--out-dir", "o"};
    for (std::size_t drop = 0; drop < full.size(); drop += 2) {
        std::vector<std::string> v = full;
        v.erase(v.begin() + drop, v.begin() + drop + 2);
        const Status s = parse_inspect_args(v, a);
        ASSERT_FALSE(s.is_ok()) << full[drop];
        EXPECT_NE(s.message().find(full[drop]), std::string::npos) << s.message();
    }
    std::vector<std::string> v = full;
    v.insert(v.end(), {"--cad", "other.stl"});
    EXPECT_NE(parse_inspect_args(v, a).message().find("repeated"), std::string::npos);
    v = full;
    v.push_back("--unit");
    v.push_back("mm");
    EXPECT_NE(parse_inspect_args(v, a).message().find("unknown"), std::string::npos);
    v = full;
    v.pop_back();  // value of --out-dir missing
    EXPECT_NE(parse_inspect_args(v, a).message().find("missing value"), std::string::npos);
    v = full;
    v[1] = "";
    EXPECT_FALSE(parse_inspect_args(v, a).is_ok());
    EXPECT_FALSE(parse_inspect_args({}, a).is_ok());
}

TEST(InspectCommand, HelpPrintsTheSyntaxAndExitsZero) {
    for (const char* flag : {"--help", "-h"}) {
        const CommandResult r = run({flag});
        EXPECT_EQ(r.code, cli_exit::kPass);
        for (const char* needle : {"--cad", "--scan", "--config", "--out-dir", "exit codes"}) {
            EXPECT_NE(r.out.find(needle), std::string::npos) << needle;
        }
        EXPECT_TRUE(r.err.empty());
    }
    // Help is honoured even next to other arguments.
    EXPECT_EQ(run({"--cad", "x", "--help"}).code, cli_exit::kPass);
}

TEST(InspectCommand, UsageErrorsExitWithTheInputErrorCode) {
    CommandResult r = run({});
    EXPECT_EQ(r.code, cli_exit::kInputOrConfigError);
    EXPECT_NE(r.err.find("missing required argument"), std::string::npos);
    r = run({"--cad", "a", "--scan", "b", "--config", "c", "--out-dir", "/nonexistent_dir_for_test"});
    EXPECT_EQ(r.code, cli_exit::kInputOrConfigError);
    EXPECT_NE(r.err.find("output directory does not exist"), std::string::npos);
}

TEST(InspectCommand, ExistingArtifactNamesAreNeverOverwritten) {
    const fs::path d = make_temp_dir("inspect_cmd_collision");
    for (const char* name : {"deviations.csv", "heatmap.ply", "report.html", "result.json"}) {
        fs::remove_all(d);
        fs::create_directories(d);
        write_bytes(d / name, "keep");
        const CommandResult r = run({"--cad", kCad, "--scan", "unused.ply", "--config", kConfig, "--out-dir", d.string()});
        EXPECT_EQ(r.code, cli_exit::kInputOrConfigError) << name;
        EXPECT_NE(r.err.find("already exists"), std::string::npos) << r.err;
        std::ifstream f(d / name);
        std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
        EXPECT_EQ(content, "keep");
        std::size_t files = 0;
        for (const auto& e : fs::directory_iterator(d)) { (void)e; ++files; }
        EXPECT_EQ(files, 1u);  // nothing else was written
    }
    fs::remove_all(d);
}

TEST(InspectCommand, ConfigurationCadAndScanErrorsAreInputErrorsWithoutArtifacts) {
    const fs::path d = make_temp_dir("inspect_cmd_inputs");
    auto files_in = [&] {
        std::size_t n = 0;
        for (const auto& e : fs::directory_iterator(d)) { (void)e; ++n; }
        return n;
    };
    write_bytes(d / "bad.json", "{\"schema_version\": 1}");
    write_bytes(d / "tiny.ply", ply_binary({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, true, false, 3));
    const fs::path out = d / "out";
    fs::create_directories(out);
    struct Case { std::vector<std::string> a; const char* expect; };
    const std::vector<Case> cases = {
        {{"--cad", kCad, "--scan", (d / "tiny.ply").string(), "--config", (d / "bad.json").string()}, "configuration field"},
        {{"--cad", kCad, "--scan", (d / "tiny.ply").string(), "--config", (d / "nope.json").string()}, "nope.json"},
        {{"--cad", (d / "nope.stl").string(), "--scan", (d / "tiny.ply").string(), "--config", kConfig}, "nope.stl"},
        {{"--cad", kCad, "--scan", (d / "nope.ply").string(), "--config", kConfig}, "nope.ply"},
        {{"--cad", kCad, "--scan", (d / "bad.json").string(), "--config", kConfig}, "unsupported file extension"},
    };
    for (const Case& c : cases) {
        std::vector<std::string> a = c.a;
        a.push_back("--out-dir");
        a.push_back(out.string());
        const CommandResult r = run(a);
        EXPECT_EQ(r.code, cli_exit::kInputOrConfigError) << c.expect << ": " << r.err;
        EXPECT_NE(r.err.find(c.expect), std::string::npos) << r.err;
        std::size_t n = 0;
        for (const auto& e : fs::directory_iterator(out)) { (void)e; ++n; }
        EXPECT_EQ(n, 0u);
    }
    (void)files_in;
    fs::remove_all(d);
}

TEST(InspectCommand, AsymmetricToleranceWithAnIneligibleCadIsAConfigurationError) {
    const fs::path d = make_temp_dir("inspect_cmd_asym");
    // One triangle: an open surface, so the CAD is not eligible for SIGNED mode.
    write_bytes(d / "open.stl",
                "solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 10 0 0\n"
                "vertex 0 10 0\nendloop\nendfacet\nendsolid t\n");
    write_bytes(d / "s.ply", ply_binary({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, true, false, 3));
    std::ifstream f(kConfig);
    std::string cfg((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    const std::string sym = "\"t_plus_mm\": 0.1";
    ASSERT_NE(cfg.find(sym), std::string::npos);
    cfg.replace(cfg.find(sym), sym.size(), "\"t_plus_mm\": 0.2");
    write_bytes(d / "asym.json", cfg);
    fs::create_directories(d / "out");
    const CommandResult r = run({"--cad", (d / "open.stl").string(), "--scan", (d / "s.ply").string(),
                       "--config", (d / "asym.json").string(), "--out-dir", (d / "out").string()});
    EXPECT_EQ(r.code, cli_exit::kInputOrConfigError);
    EXPECT_NE(r.err.find("UNSIGNED_FALLBACK"), std::string::npos) << r.err;
    fs::remove_all(d);
}

TEST(InspectCommand, ExitCodesFollowTheVerdictAndNeverMapAFailureToPassOrFail) {
    InspectionReportModel m;
    EXPECT_EQ(inspect_exit_code(m), cli_exit::kRegistrationFailure);  // no verdict
    struct C { Verdict v; int code; };
    for (const C& c : {C{Verdict::Pass, cli_exit::kPass}, C{Verdict::Fail, cli_exit::kFail},
                       C{Verdict::InsufficientCoverage, cli_exit::kInsufficientCoverage},
                       C{Verdict::Inconclusive, cli_exit::kInconclusive}}) {
        m.result.decision.verdict = c.v;
        EXPECT_EQ(inspect_exit_code(m), c.code);
    }
    // Exit class of every registration classification category (SPEC §6.9, §17).
    using registration::FailureCategory;
    using registration::RegistrationClassification;
    const auto code = [](FailureCategory c) {
        RegistrationClassification k;
        k.category = c;
        return registration_classification_exit_code(k);
    };
    EXPECT_EQ(code(FailureCategory::ConfigError), cli_exit::kInputOrConfigError);
    EXPECT_EQ(code(FailureCategory::InternalError), cli_exit::kInternalError);
    EXPECT_EQ(code(FailureCategory::SpecStatus), cli_exit::kRegistrationFailure);
    EXPECT_EQ(code(FailureCategory::UnmappedFailure), cli_exit::kRegistrationFailure);
    EXPECT_EQ(code(FailureCategory::Success), cli_exit::kPass);  // the verdict decides
    // Real classifications: the unmapped preprocessing failure and an internal failure.
    registration::AutoRegistrationDiagnostics d;
    d.outcome = registration::AutoRegistrationOutcome::ScanPreprocessingFailed;
    d.scan_preprocessing.outcome = registration::PreprocessingOutcome::InsufficientGeometry;
    EXPECT_EQ(registration_classification_exit_code(registration::classify_registration(d)),
              cli_exit::kRegistrationFailure);
    d.outcome = registration::AutoRegistrationOutcome::InternalFailure;
    EXPECT_EQ(registration_classification_exit_code(registration::classify_registration(d)),
              cli_exit::kInternalError);
    static_assert(cli_exit::kFail != cli_exit::kRegistrationFailure);
}

}  // namespace
