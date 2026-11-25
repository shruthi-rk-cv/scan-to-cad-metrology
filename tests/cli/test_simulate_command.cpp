// Category: unit.
//
// Tests of the `simulate` argument parser and of the exit-code mapping of
// run_simulate_command() for input and configuration errors (SPEC §6.9,
// §10.2, §14). parse_simulate_args() is a pure function: no file is read and
// no random number is drawn. The only file-system use is a unique temporary
// directory for the two exit-code tests that call run_simulate_command(),
// which must fail before any output is created. The end-to-end success path
// of the command is covered in test_simulate_scan.cpp.
//
// No numerical tolerances are used: parsed values are compared for equality
// with the decimal literal they were written from (std::from_chars is exact
// and locale independent). The rotation tolerance 1e-12 in the argument sets
// is a numerical bound for the explicit transform check, unrelated to any
// manufacturing tolerance (SPEC §12).

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <stdexcept>
#include <utility>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <iostream>
#include <sstream>

#include <Eigen/Core>

#include "cli/exit_codes.hpp"
#include "cli/simulate_command.hpp"
#include "cli/simulate_scan.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"

#ifdef _WIN32
#error "POSIX process identifiers are used for unique temporary names"
#endif
#include <unistd.h>

// Redirects std::cout and std::cerr into memory for the lifetime of the object.
// gtest's stream capture writes under /tmp, which is avoided here.
class StreamRedirect {
public:
    StreamRedirect()
        : old_out_(std::cout.rdbuf(out_.rdbuf())),
          old_err_(std::cerr.rdbuf(err_.rdbuf())) {}
    ~StreamRedirect() {
        std::cout.rdbuf(old_out_);
        std::cerr.rdbuf(old_err_);
    }
    StreamRedirect(const StreamRedirect&) = delete;
    StreamRedirect& operator=(const StreamRedirect&) = delete;
    std::string out() const { return out_.str(); }
    std::string err() const { return err_.str(); }
private:
    std::ostringstream out_;
    std::ostringstream err_;
    std::streambuf* old_out_;
    std::streambuf* old_err_;
};

namespace {

namespace fs = std::filesystem;
using scan_to_cad::DefectProfile;
using scan_to_cad::LengthUnit;
using scan_to_cad::SimulateScanConfig;
using scan_to_cad::TransformMode;
using scan_to_cad::VisibilityMode;
using scan_to_cad::parse_simulate_args;
using scan_to_cad::simulate_usage_text;
using Args = std::vector<std::string>;

// ---------------------------------------------------------------------------
// Argument-set helpers
// ---------------------------------------------------------------------------

const char* const kIdentity = "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1";

Args explicit_args() {
    return {"--cad", "part.stl",
            "--unit", "mm",
            "--out-dir", "out",
            "--samples", "100",
            "--seed", "7",
            "--rotation-tolerance", "1e-12",
            "--noise-sigma-mm", "0",
            "--outlier-fraction", "0",
            "--transform-mode", "explicit",
            "--transform", kIdentity,
            "--visibility", "off"};
}

Args without_flag(Args a, const std::string& flag) {
    for (std::size_t i = 0; i + 1 < a.size(); i += 2) {
        if (a[i] == flag) {
            a.erase(a.begin() + static_cast<std::ptrdiff_t>(i),
                    a.begin() + static_cast<std::ptrdiff_t>(i) + 2);
            return a;
        }
    }
    throw std::logic_error("flag not present in the base set: " + flag);
}

Args sampled_args() {
    Args a = without_flag(explicit_args(), "--transform");
    for (std::size_t i = 0; i + 1 < a.size(); i += 2) {
        if (a[i] == "--transform-mode") {
            a[i + 1] = "sampled";
        }
    }
    for (const char* x : {"--transform-seed", "11", "--theta-max-rad", "0.5",
                          "--t-max-mm", "10", "--max-rotation-attempts", "1000"}) {
        a.push_back(x);
    }
    return a;
}

Args with_value(Args a, const std::string& flag, const std::string& value) {
    for (std::size_t i = 0; i + 1 < a.size(); i += 2) {
        if (a[i] == flag) {
            a[i + 1] = value;
            return a;
        }
    }
    throw std::logic_error("flag not present in the base set: " + flag);
}

Args with_extra(Args a, const std::string& flag, const std::string& value) {
    a.push_back(flag);
    a.push_back(value);
    return a;
}

// Replaces the visibility settings of a base set.
Args with_visibility(Args a, const std::string& mode,
                     const std::vector<std::pair<std::string, std::string>>& extra) {
    a = with_value(std::move(a), "--visibility", mode);
    for (const auto& e : extra) {
        a = with_extra(std::move(a), e.first, e.second);
    }
    return a;
}

Args view_args() {
    return with_visibility(explicit_args(), "view",
                           {{"--view-direction", "0,0,-1"},
                            {"--grazing-tolerance", "0.1"}});
}

Args cone_args() {
    return with_visibility(explicit_args(), "cone",
                           {{"--cone-apex-mm", "1,2,3"},
                            {"--cone-axis", "0,0,1"},
                            {"--cone-half-angle-rad", "0.5"},
                            {"--grazing-tolerance", "0.05"}});
}

const char* const kGaussianDefect = "bump-1,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2";
const char* const kPocketDefect = "pocket.A_2,2,0.25,0.5,0.25,flat_pocket,-0.3,5,1e-6,1e-9";

// Expects a parse failure whose message names `flag`.
void expect_rejected(const Args& args, const std::string& flag,
                     const std::string& what) {
    SimulateScanConfig cfg;
    const auto st = parse_simulate_args(args, cfg);
    EXPECT_FALSE(st.is_ok()) << what;
    if (!flag.empty()) {
        EXPECT_NE(st.message().find(flag), std::string::npos)
            << what << ": message was '" << st.message() << "'";
    }
}

void expect_accepted(const Args& args, SimulateScanConfig& cfg,
                     const std::string& what) {
    const auto st = parse_simulate_args(args, cfg);
    ASSERT_TRUE(st.is_ok()) << what << ": " << st.message();
}

// ---------------------------------------------------------------------------
// Accepted configurations
// ---------------------------------------------------------------------------

TEST(SimulateParserTest, ExplicitModeFillsEveryField) {
    SimulateScanConfig cfg;
    Args a = with_value(explicit_args(), "--transform",
                        "0,-1,0,5,1,0,0,-2,0,0,1,3,0,0,0,1");
    a = with_value(a, "--seed", "18446744073709551615");
    expect_accepted(a, cfg, "explicit");
    EXPECT_EQ(cfg.cad_path, "part.stl");
    EXPECT_EQ(cfg.cad_unit, LengthUnit::Millimetre);
    EXPECT_EQ(cfg.cad_unit_label, "mm");
    EXPECT_EQ(cfg.out_dir, "out");
    EXPECT_EQ(cfg.sample_count, 100u);
    EXPECT_EQ(cfg.seed, 18446744073709551615ULL);
    EXPECT_EQ(cfg.rotation_tolerance, 1e-12);
    EXPECT_EQ(cfg.transform_mode, TransformMode::EXPLICIT);
    Eigen::Matrix4d expected;
    expected << 0, -1, 0, 5,  //
        1, 0, 0, -2,          //
        0, 0, 1, 3,           //
        0, 0, 0, 1;
    EXPECT_TRUE(cfg.explicit_T_scan_to_cad.homogeneous() == expected);
    EXPECT_EQ(cfg.imperfections.noise_sigma_mm, 0.0);
    EXPECT_EQ(cfg.imperfections.noise_seed, 0u);  // inactive stream holds 0
    EXPECT_EQ(cfg.imperfections.outlier_fraction, 0.0);
    EXPECT_EQ(cfg.imperfections.outlier_seed, 0u);
    EXPECT_EQ(cfg.imperfections.visibility.mode, VisibilityMode::DISABLED);
    EXPECT_TRUE(cfg.defects.empty());
}

TEST(SimulateParserTest, SampledModeFillsSamplingConfiguration) {
    SimulateScanConfig cfg;
    expect_accepted(sampled_args(), cfg, "sampled");
    EXPECT_EQ(cfg.transform_mode, TransformMode::SAMPLED);
    EXPECT_EQ(cfg.sampling.seed, 11u);
    EXPECT_EQ(cfg.sampling.theta_max_rad, 0.5);
    EXPECT_EQ(cfg.sampling.t_max_mm, 10.0);
    EXPECT_EQ(cfg.sampling.max_rotation_attempts, 1000u);
    EXPECT_EQ(cfg.seed, 7u);  // sampling seed stays separate from the transform seed
}

TEST(SimulateParserTest, UnitLabelsMapToLengthUnits) {
    const std::pair<const char*, LengthUnit> table[] = {
        {"mm", LengthUnit::Millimetre}, {"cm", LengthUnit::Centimetre},
        {"m", LengthUnit::Metre},       {"um", LengthUnit::Micrometre},
        {"in", LengthUnit::Inch}};
    for (const auto& [label, unit] : table) {
        SimulateScanConfig cfg;
        expect_accepted(with_value(explicit_args(), "--unit", label), cfg, label);
        EXPECT_EQ(cfg.cad_unit, unit) << label;
        EXPECT_EQ(cfg.cad_unit_label, label);
    }
    for (const char* bad : {"", "mum", "MM", "feet", "mm "}) {
        expect_rejected(with_value(explicit_args(), "--unit", bad), "--unit",
                        std::string("unit '") + bad + "'");
    }
}

TEST(SimulateParserTest, NoiseAndOutlierSeedsFollowTheirStreams) {
    SimulateScanConfig cfg;
    Args a = with_value(explicit_args(), "--noise-sigma-mm", "0.05");
    a = with_extra(a, "--noise-seed", "5");
    a = with_value(a, "--outlier-fraction", "0.1");
    a = with_extra(a, "--outlier-seed", "6");
    expect_accepted(a, cfg, "active streams");
    EXPECT_EQ(cfg.imperfections.noise_sigma_mm, 0.05);
    EXPECT_EQ(cfg.imperfections.noise_seed, 5u);
    EXPECT_EQ(cfg.imperfections.outlier_fraction, 0.1);
    EXPECT_EQ(cfg.imperfections.outlier_seed, 6u);

    // Seed required exactly when the stream is active.
    expect_rejected(with_value(explicit_args(), "--noise-sigma-mm", "0.05"),
                    "--noise-seed", "sigma > 0 without seed");
    expect_rejected(with_extra(explicit_args(), "--noise-seed", "5"),
                    "--noise-seed", "sigma == 0 with seed");
    expect_rejected(with_extra(with_value(explicit_args(), "--noise-sigma-mm", "0.0"),
                               "--noise-seed", "5"),
                    "--noise-seed", "sigma 0.0 with seed");
    expect_rejected(with_value(explicit_args(), "--outlier-fraction", "0.1"),
                    "--outlier-seed", "fraction > 0 without seed");
    expect_rejected(with_extra(explicit_args(), "--outlier-seed", "6"),
                    "--outlier-seed", "fraction == 0 with seed");
}

TEST(SimulateParserTest, VisibilityModesRequireTheirOwnFlags) {
    SimulateScanConfig cfg;
    expect_accepted(view_args(), cfg, "view");
    EXPECT_EQ(cfg.imperfections.visibility.mode, VisibilityMode::VIEW_DIRECTION);
    EXPECT_TRUE(cfg.imperfections.visibility.view_direction_scan ==
                Eigen::Vector3d(0.0, 0.0, -1.0));
    EXPECT_EQ(cfg.imperfections.visibility.grazing_tolerance, 0.1);

    expect_accepted(cone_args(), cfg, "cone");
    const auto& v = cfg.imperfections.visibility;
    EXPECT_EQ(v.mode, VisibilityMode::CONE);
    EXPECT_TRUE(v.cone_apex_mm == Eigen::Vector3d(1.0, 2.0, 3.0));
    EXPECT_TRUE(v.cone_axis_scan == Eigen::Vector3d(0.0, 0.0, 1.0));
    EXPECT_EQ(v.cone_half_angle_rad, 0.5);
    EXPECT_EQ(v.grazing_tolerance, 0.05);

    for (const char* flag : {"--view-direction", "--grazing-tolerance"}) {
        expect_rejected(without_flag(view_args(), flag), flag,
                        std::string("view without ") + flag);
    }
    for (const char* flag : {"--cone-apex-mm", "--cone-axis",
                             "--cone-half-angle-rad", "--grazing-tolerance"}) {
        expect_rejected(without_flag(cone_args(), flag), flag,
                        std::string("cone without ") + flag);
    }
    // Irrelevant flags for the selected mode.
    for (const char* flag : {"--view-direction", "--cone-apex-mm", "--cone-axis",
                             "--cone-half-angle-rad", "--grazing-tolerance"}) {
        const std::string value =
            std::string(flag) == "--cone-half-angle-rad" ||
                    std::string(flag) == "--grazing-tolerance"
                ? "0.1"
                : "0,0,1";
        expect_rejected(with_extra(explicit_args(), flag, value), flag,
                        std::string("off with ") + flag);
    }
    expect_rejected(with_extra(view_args(), "--cone-axis", "0,0,1"),
                    "--cone-axis", "view with cone flag");
    expect_rejected(with_extra(cone_args(), "--view-direction", "0,0,-1"),
                    "--view-direction", "cone with view flag");
    expect_rejected(with_value(explicit_args(), "--visibility", "on"),
                    "--visibility", "unknown visibility");
}

TEST(SimulateParserTest, TransformModeRulesAreEnforced) {
    // Flags forbidden in explicit mode.
    for (const auto& [flag, value] : std::vector<std::pair<std::string, std::string>>{
             {"--transform-seed", "1"},
             {"--theta-max-rad", "0.5"},
             {"--t-max-mm", "1"},
             {"--max-rotation-attempts", "10"}}) {
        expect_rejected(with_extra(explicit_args(), flag, value), flag,
                        "explicit with " + flag);
    }
    // Flag forbidden in sampled mode.
    expect_rejected(with_extra(sampled_args(), "--transform", kIdentity),
                    "--transform", "sampled with --transform");
    // Every sampled-mode flag is required.
    for (const char* flag : {"--transform-seed", "--theta-max-rad", "--t-max-mm",
                             "--max-rotation-attempts"}) {
        expect_rejected(without_flag(sampled_args(), flag), flag,
                        std::string("sampled without ") + flag);
    }
    expect_rejected(without_flag(explicit_args(), "--transform"), "--transform",
                    "explicit without --transform");
    for (const char* mode : {"", "auto", "both"}) {
        expect_rejected(with_value(explicit_args(), "--transform-mode", mode),
                        "--transform-mode", std::string("mode '") + mode + "'");
    }
}

TEST(SimulateParserTest, RequiredFlagsAndSingleUse) {
    for (const char* flag :
         {"--cad", "--unit", "--out-dir", "--samples", "--seed",
          "--rotation-tolerance", "--noise-sigma-mm", "--outlier-fraction",
          "--visibility", "--transform"}) {
        expect_rejected(without_flag(explicit_args(), flag), flag,
                        std::string("missing ") + flag);
    }
    // --transform-mode removal: the message may name the mode or the
    // now-unexplained --transform flag, so only the failure is asserted.
    expect_rejected(without_flag(explicit_args(), "--transform-mode"), "",
                    "missing --transform-mode");

    // Every flag may appear at most once, also with an identical value.
    const Args base = explicit_args();
    for (std::size_t i = 0; i + 1 < base.size(); i += 2) {
        expect_rejected(with_extra(base, base[i], base[i + 1]), base[i],
                        "repeated " + base[i]);
    }
    // Structural errors.
    expect_rejected({}, "", "no arguments");
    expect_rejected(with_extra(explicit_args(), "--no-such-flag", "1"),
                    "--no-such-flag", "unknown flag");
    Args dangling = explicit_args();
    dangling.push_back("--noise-seed");
    expect_rejected(dangling, "--noise-seed", "flag without value");
    Args stray = explicit_args();
    stray.push_back("stray");
    expect_rejected(stray, "", "positional argument");
}

TEST(SimulateParserTest, NumbersAreStrictDecimals) {
    const std::vector<std::string> bad_u64 = {"-1",  "1.5",  "",         " 1",
                                              "1 ",  "+1",   "0x10",     "abc",
                                              "1e3", "18446744073709551616"};
    for (const char* flag : {"--samples", "--seed"}) {
        for (const std::string& v : bad_u64) {
            expect_rejected(with_value(explicit_args(), flag, v), flag,
                            std::string(flag) + " '" + v + "'");
        }
    }
    expect_rejected(with_value(explicit_args(), "--samples", "0"), "--samples",
                    "zero samples");
    for (const char* flag : {"--transform-seed", "--max-rotation-attempts"}) {
        for (const std::string& v : bad_u64) {
            expect_rejected(with_value(sampled_args(), flag, v), flag,
                            std::string(flag) + " '" + v + "'");
        }
    }
    const std::vector<std::string> bad_double = {
        "nan", "inf", "-inf", "infinity", "1e999", "", " 1", "1 ", "1x", "+1", "0x1p0"};
    for (const char* flag :
         {"--rotation-tolerance", "--noise-sigma-mm", "--outlier-fraction"}) {
        for (const std::string& v : bad_double) {
            expect_rejected(with_value(explicit_args(), flag, v), flag,
                            std::string(flag) + " '" + v + "'");
        }
    }
    for (const char* flag : {"--theta-max-rad", "--t-max-mm"}) {
        for (const std::string& v : bad_double) {
            expect_rejected(with_value(sampled_args(), flag, v), flag,
                            std::string(flag) + " '" + v + "'");
        }
    }
    const std::vector<std::string> bad_vector = {
        "0,0", "0,0,1,2", "0,0,x", "0 ,0,1", "0,0,", ",0,1", "0,0,nan", "0,0,inf"};
    for (const std::string& v : bad_vector) {
        Args a = with_value(explicit_args(), "--visibility", "view");
        a = with_extra(a, "--view-direction", v);
        a = with_extra(a, "--grazing-tolerance", "0.1");
        expect_rejected(a, "--view-direction", "vector '" + v + "'");
    }
}

TEST(SimulateParserTest, ExplicitTransformMustBeAValidRigidTransform) {
    const std::vector<std::string> bad = {
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0",           // 15 numbers
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,0",       // 17 numbers
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,",        // trailing comma
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,2",         // bottom row not [0 0 0 1]
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,1,1",         // bottom row not [0 0 0 1]
        "1,0,0,0,0,1,0,0,0,0,-1,0,0,0,0,1",        // reflection, det = -1
        "1.1,0,0,0,0,1.1,0,0,0,0,1.1,0,0,0,0,1",   // not orthonormal
        "1,0,0,nan,0,1,0,0,0,0,1,0,0,0,0,1",       // non-finite
        "1,0,0,0, 0,1,0,0,0,0,1,0,0,0,0,1",        // whitespace
        "1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,x"};        // not a number
    for (const std::string& v : bad) {
        expect_rejected(with_value(explicit_args(), "--transform", v),
                        "--transform", "transform '" + v + "'");
    }
}

TEST(SimulateParserTest, DefectsAreParsedInFixedFieldOrder) {
    SimulateScanConfig cfg;
    Args a = with_extra(explicit_args(), "--defect", kGaussianDefect);
    a = with_extra(a, "--defect", kPocketDefect);
    expect_accepted(a, cfg, "two defects");
    ASSERT_EQ(cfg.defects.size(), 2u);

    const auto& g = cfg.defects[0];
    EXPECT_EQ(g.id, "bump-1");
    EXPECT_EQ(g.centre_face, 3u);
    EXPECT_EQ(g.centre_barycentric.u, 0.25);
    EXPECT_EQ(g.centre_barycentric.v, 0.25);
    EXPECT_EQ(g.centre_barycentric.w, 0.5);
    EXPECT_EQ(g.profile, DefectProfile::GAUSSIAN);
    EXPECT_EQ(g.amplitude_mm, 0.5);
    EXPECT_EQ(g.support_radius_mm, 5.0);
    EXPECT_EQ(g.coplanarity_angle_tolerance_rad, 1e-6);
    EXPECT_EQ(g.coplanarity_distance_tolerance_mm, 1e-9);
    EXPECT_EQ(g.sigma_mm, 2.0);

    const auto& p = cfg.defects[1];  // order of the command line is kept
    EXPECT_EQ(p.id, "pocket.A_2");
    EXPECT_EQ(p.centre_face, 2u);
    EXPECT_EQ(p.centre_barycentric.u, 0.25);
    EXPECT_EQ(p.centre_barycentric.v, 0.5);
    EXPECT_EQ(p.centre_barycentric.w, 0.25);
    EXPECT_EQ(p.profile, DefectProfile::FLAT_POCKET);
    EXPECT_EQ(p.amplitude_mm, -0.3);
    EXPECT_EQ(p.support_radius_mm, 5.0);
}

TEST(SimulateParserTest, InvalidDefectsAreRejected) {
    const std::string tail = ",0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2";
    const std::vector<std::string> bad = {
        "bump,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9",             // sigma missing
        "p,3,0.25,0.25,0.5,flat_pocket,-0.3,5,1e-6,1e-9,2",          // sigma forbidden
        "p,3,0.25,0.25,0.5,bump,-0.3,5,1e-6,1e-9",                   // unknown profile
        "p,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6",                     // too few fields
        "p,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2,9",            // too many fields
        "",                                                          // empty
        ",3" + tail,                                                 // empty id
        "-a,3" + tail,                                               // leading '-'
        ".a,3" + tail,                                               // leading '.'
        "_a,3" + tail,                                               // leading '_'
        "a b,3" + tail,                                              // space
        "a/b,3" + tail,                                              // slash
        "a:b,3" + tail,                                              // colon
        std::string(65, 'a') + ",3" + tail,                          // 65 characters
        "a,-1" + tail,                                               // negative face
        "a,1.5" + tail,                                              // fractional face
        "a,x" + tail,                                                // face not a number
        "a,3,x,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2",                 // u not a number
        "a,3,0.25,0.25,0.5,gaussian,nan,5,1e-6,1e-9,2",              // non-finite
        "a,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,inf"};           // non-finite
    for (const std::string& v : bad) {
        expect_rejected(with_extra(explicit_args(), "--defect", v), "--defect",
                        "defect '" + v + "'");
    }
    // Duplicate identifiers.
    Args dup = with_extra(explicit_args(), "--defect", "same,3" + tail);
    dup = with_extra(dup, "--defect", "same,2" + tail);
    expect_rejected(dup, "--defect", "duplicate defect id");

    // Boundary: 64-character identifier and a digit start are valid.
    SimulateScanConfig cfg;
    Args ok = with_extra(explicit_args(), "--defect",
                         std::string(64, 'a') + ",3" + tail);
    ok = with_extra(ok, "--defect", "0A9_.-x,2" + tail);
    expect_accepted(ok, cfg, "boundary ids");
    ASSERT_EQ(cfg.defects.size(), 2u);
    EXPECT_EQ(cfg.defects[0].id.size(), 64u);
    EXPECT_EQ(cfg.defects[1].id, "0A9_.-x");
}

// ---------------------------------------------------------------------------
// Usage text, exit codes
// ---------------------------------------------------------------------------

TEST(SimulateCommandTest, UsageTextDocumentsEveryFlag) {
    const std::string usage = simulate_usage_text();
    for (const char* flag :
         {"--cad", "--unit", "--out-dir", "--samples", "--seed",
          "--rotation-tolerance", "--noise-sigma-mm", "--noise-seed",
          "--outlier-fraction", "--outlier-seed", "--transform-mode",
          "--transform", "--transform-seed", "--theta-max-rad", "--t-max-mm",
          "--max-rotation-attempts", "--visibility", "--view-direction",
          "--cone-apex-mm", "--cone-axis", "--cone-half-angle-rad",
          "--grazing-tolerance", "--defect", "--help"}) {
        EXPECT_NE(usage.find(flag), std::string::npos) << flag;
    }
}

TEST(SimulateCommandTest, ExitCodesFollowTheContract) {
    namespace ex = scan_to_cad::cli_exit;
    EXPECT_EQ(ex::kPass, 0);
    EXPECT_EQ(ex::kInputOrConfigError, 2);
    EXPECT_EQ(ex::kFail, 3);
    EXPECT_EQ(ex::kInsufficientCoverage, 4);
    EXPECT_EQ(ex::kRegistrationFailure, 5);
    EXPECT_EQ(ex::kInternalError, 6);
}

class SimulateCommandRunTest : public ::testing::Test {
protected:
    void SetUp() override {
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        dir_ = fs::temp_directory_path() /
               (std::string("scan_to_cad_simulate_command_") + info->name() +
                "_" + std::to_string(::getpid()));
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override { fs::remove_all(dir_); }

    // Runs `simulate` with the given arguments and returns the exit code;
    // captured stdout/stderr are returned through the references.
    int run(const Args& args, std::string& out, std::string& err) {
        std::vector<std::string> storage = {"scan-to-cad-metrology", "simulate"};
        storage.insert(storage.end(), args.begin(), args.end());
        std::vector<char*> argv;
        for (std::string& s : storage) {
            argv.push_back(s.data());
        }
        argv.push_back(nullptr);
        int code = 0;
        {
            StreamRedirect redirect;
            code = scan_to_cad::run_simulate_command(
                static_cast<int>(storage.size()), argv.data());
            out = redirect.out();
            err = redirect.err();
        }
        return code;
    }
    fs::path dir_;
};

TEST_F(SimulateCommandRunTest, HelpPrintsUsageToStdoutAndSucceeds) {
    for (const char* flag : {"--help", "-h"}) {
        std::string out;
        std::string err;
        EXPECT_EQ(run({flag}, out, err), scan_to_cad::cli_exit::kPass) << flag;
        EXPECT_NE(out.find("--cad"), std::string::npos) << flag;
        EXPECT_NE(out.find("--transform-mode"), std::string::npos) << flag;
        EXPECT_NE(out.find("--defect"), std::string::npos) << flag;
    }
}

TEST_F(SimulateCommandRunTest, UsageAndConfigurationErrorsExitWithTwo) {
    std::string out;
    std::string err;
    EXPECT_EQ(run({}, out, err), scan_to_cad::cli_exit::kInputOrConfigError);
    EXPECT_FALSE(err.empty());
    EXPECT_EQ(run({"--bogus", "1"}, out, err),
              scan_to_cad::cli_exit::kInputOrConfigError);
    EXPECT_FALSE(err.empty());

    // A well-formed command whose CAD file does not exist: input error, and
    // no output directory is created.
    Args a = with_value(explicit_args(), "--cad", (dir_ / "missing.stl").string());
    a = with_value(a, "--out-dir", (dir_ / "out").string());
    EXPECT_EQ(run(a, out, err), scan_to_cad::cli_exit::kInputOrConfigError);
    EXPECT_FALSE(err.empty());
    EXPECT_FALSE(fs::exists(dir_ / "out"));
}

}  // namespace
