// Category: unit.
//
// Tests of the pure serializers declared in validation/icp_export.hpp
// (SPEC §8.2, §14, §17, §18): serialize_convergence_csv(),
// serialize_registration_summary(), icp_outcome_name() and
// icp_outcome_spec_status(). The serializers perform no file I/O, so every
// test drives them with small hand-built plain structs (IcpDiagnostics,
// IcpIterationRecord, IcpEvaluation, RegistrationSummaryInput). No ICP is run
// and no random numbers are used.
//
// Numerical tolerances: none are needed. Doubles are written as shortest
// round-trip decimals (CSV: fixed notation; JSON: at most 17 significant
// digits), so every value read back with std::strtod must equal the stored
// double exactly (difference 0). Structural checks (column counts, key order,
// null placement) are exact string comparisons.
//
// The JSON checks operate on a "compact" copy of the output with spaces and
// newlines removed, so they do not depend on the indentation style; test
// strings that are compared inside JSON therefore contain no spaces.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "validation/icp_export.hpp"

namespace sv = scan_to_cad::validation;
namespace sr = scan_to_cad::registration;
using scan_to_cad::RigidTransform;
using scan_to_cad::Status;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// ---------------------------------------------------------------- helpers

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cur;
    for (const char c : s) {
        if (c == sep) {
            out.push_back(cur);
            cur.clear();
        } else {
            cur.push_back(c);
        }
    }
    out.push_back(cur);
    return out;
}

// Lines of an LF-terminated text (the final empty piece is dropped).
std::vector<std::string> lines_of(const std::string& text) {
    std::vector<std::string> l = split(text, '\n');
    if (!l.empty() && l.back().empty()) {
        l.pop_back();
    }
    return l;
}

std::size_t count_char(const std::string& s, char c) {
    return static_cast<std::size_t>(std::count(s.begin(), s.end(), c));
}

std::string lower(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

std::string compact(const std::string& s) {
    std::string out;
    for (const char c : s) {
        if (c != ' ' && c != '\n' && c != '\r' && c != '\t') {
            out.push_back(c);
        }
    }
    return out;
}

bool contains(const std::string& hay, const std::string& needle) {
    return hay.find(needle) != std::string::npos;
}

// Asserts: fixed notation (digits, one '.', optional '-'), >= 9 fractional
// digits, and exact round trip through std::strtod.
void expect_fixed_roundtrip(const std::string& field, double expected) {
    ASSERT_FALSE(field.empty());
    EXPECT_EQ(field.find_first_of("eEnNiI"), std::string::npos) << field;
    const std::size_t dot = field.find('.');
    ASSERT_NE(dot, std::string::npos) << field;
    EXPECT_GE(field.size() - dot - 1, 9u) << field;
    char* end = nullptr;
    const double parsed = std::strtod(field.c_str(), &end);
    EXPECT_EQ(end, field.c_str() + field.size()) << field;
    EXPECT_EQ(parsed, expected) << field;
}

void expect_integer(const std::string& field, std::size_t expected) {
    ASSERT_FALSE(field.empty());
    EXPECT_EQ(field.find_first_not_of("0123456789"), std::string::npos)
        << field;
    EXPECT_EQ(std::stoull(field), expected);
}

sr::IcpEvaluation make_eval(std::size_t source, std::size_t accepted,
                            std::optional<double> fitness,
                            std::optional<double> rmse) {
    sr::IcpEvaluation e;
    e.source_count = source;
    e.accepted_count = accepted;
    e.rejected_by_distance_count = source - accepted;
    e.fitness = fitness;
    e.inlier_rmse_mm = rmse;
    return e;
}

sr::IcpIterationRecord make_record(std::size_t k, const sr::IcpEvaluation& pre,
                                   double rot, double trans,
                                   std::optional<sr::IcpEvaluation> post) {
    sr::IcpIterationRecord r;
    r.iteration = k;
    r.pre_update = pre;
    r.rotation_increment_rad = rot;
    r.translation_increment_mm = trans;
    r.post_update = post;
    return r;
}

const char* const kHeader =
    "iteration,pre_correspondences,post_correspondences,pre_fitness,"
    "post_fitness,pre_rmse_mm,post_rmse_mm,rotation_increment_rad,"
    "translation_increment_mm";

// Success-like diagnostics: initial evaluation plus three updates. All counts
// are distinct so a pre/post mix-up is observable.
sr::IcpDiagnostics make_success_diagnostics() {
    sr::IcpDiagnostics d;
    d.outcome = sr::IcpOutcome::Success;
    d.initial_evaluation = make_eval(100, 80, 0.8, 1.0 / 3.0);
    const sr::IcpEvaluation e1 = make_eval(100, 90, 0.9, 0.25);
    const sr::IcpEvaluation e2 = make_eval(100, 95, 0.95, 0.125);
    const sr::IcpEvaluation e3 = make_eval(100, 99, 0.99, 1e-12);
    d.iterations.push_back(
        make_record(1, *d.initial_evaluation, 0.1 + 0.2, 2.5, e1));
    d.iterations.push_back(make_record(2, e1, 0.01, 0.125, e2));
    d.iterations.push_back(make_record(3, e2, 1e-10, 1e-9, e3));
    return d;
}

std::string csv_ok(const sr::IcpDiagnostics& d) {
    std::string out;
    const Status st = sv::serialize_convergence_csv(d, out);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return out;
}

// --------------------------------------------------------- summary fixtures

RigidTransform make_transform(const Eigen::Matrix3d& R,
                              const Eigen::Vector3d& t) {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(R, t, 1e-12, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return T;
}

Eigen::Matrix3d rot_z_90() {
    Eigen::Matrix3d R;
    R << 0, -1, 0, 1, 0, 0, 0, 0, 1;  // exact quarter turn about +z
    return R;
}

sr::IcpParameters make_params() {
    sr::IcpParameters p{};
    p.correspondence = {2.0, 3};
    p.kabsch = {1e-9, 1e-12, 50.0, 1e-9};
    p.max_iterations = 30;
    p.rotation_threshold_rad = 1e-8;
    p.translation_threshold_mm = 1e-6;
    p.min_fitness = 0.9;
    p.max_inlier_rmse_mm = 0.5;
    p.rmse_increase_tolerance_mm = 0.01;
    p.max_translation_from_initial_mm = 20.0;
    p.max_rotation_from_initial_rad = 0.5;
    return p;
}

sv::RegistrationSummaryInput make_success_input() {
    sv::RegistrationSummaryInput in;
    in.description.case_name = "exact_pairing_l_prism";
    in.description.case_kind = "exact_pairing";
    in.description.cad_file_name = "l_prism_40x25x10.stl";
    in.description.target_source = "simulator_nominal_cad_samples";
    in.description.scan_point_count = 500;
    in.description.target_point_count = 500;
    in.description.scan_seed = 12345;
    in.description.target_seed = std::nullopt;
    in.description.rng_engine = "std::mt19937_64";
    in.description.fixture_scale_mm = 40.0;
    in.description.norm_scale_mm = 50.0;
    in.description.perturbation_axis = Eigen::Vector3d(0.0, 0.0, 1.0);
    in.description.perturbation_rotation_rad = 0.1;
    in.description.perturbation_center_mm = Eigen::Vector3d(1.0, 2.0, 3.0);
    in.description.perturbation_translation_mm = Eigen::Vector3d(0.5, 0.0, 0.0);
    in.icp = make_params();
    in.outcome = sr::IcpOutcome::Success;
    in.iteration_count = 3;
    in.failure_iteration = std::nullopt;
    in.T_initial = make_transform(Eigen::Matrix3d::Identity(),
                                  Eigen::Vector3d(0.5, 0.0, 0.0));
    in.T_scan_to_cad_est =
        make_transform(rot_z_90(), Eigen::Vector3d(1.0, 2.0, 3.0));
    in.initial_evaluation = make_eval(500, 400, 0.8, 0.75);
    in.final_evaluation = make_eval(500, 500, 1.0, 1e-3);

    sv::EvaluationRecord& ev = in.evaluation;
    ev.T_scan_to_cad_true = Eigen::Matrix4d::Identity();
    ev.T_scan_to_cad_true(0, 3) = 1.0;
    ev.pose_errors_available = true;
    ev.metrics = {{"rotation_error", "rad", 1e-15},
                  {"translation_error", "mm", 2e-14},
                  {"final_rmse", "mm", 0.1 + 0.2}};
    ev.criteria = {{"rotation_error_bound", "numerical", "rad", 1e-15, 1e-9,
                    true},
                   {"final_rmse_bound", "practical", "mm", 0.3, 0.5, true}};
    ev.demonstration_passed = true;
    ev.claim_level = "exact_numerical";
    ev.practical_criteria_passed = true;
    ev.notes = {"plain_note"};
    return in;
}

// NotConverged: no estimate, no final evaluation, metric values unavailable.
sv::RegistrationSummaryInput make_failure_input() {
    sv::RegistrationSummaryInput in = make_success_input();
    in.outcome = sr::IcpOutcome::NotConverged;
    in.iteration_count = 30;
    in.failure_iteration = 30;
    in.T_scan_to_cad_est = std::nullopt;
    in.final_evaluation = std::nullopt;
    sv::EvaluationRecord& ev = in.evaluation;
    ev.pose_errors_available = false;
    for (sv::EvaluationMetric& m : ev.metrics) {
        m.value = std::nullopt;
    }
    for (sv::EvaluationCriterion& c : ev.criteria) {
        c.value = std::nullopt;
        c.passed = std::nullopt;
    }
    ev.demonstration_passed = false;
    ev.practical_criteria_passed = std::nullopt;
    return in;
}

std::string json_ok(const sv::RegistrationSummaryInput& in) {
    std::string out;
    const Status st = sv::serialize_registration_summary(in, out);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return out;
}

// Expects an error and an untouched output string.
void expect_summary_error(const sv::RegistrationSummaryInput& in) {
    const std::string sentinel = "SENTINEL-UNCHANGED";
    std::string out = sentinel;
    const Status st = sv::serialize_registration_summary(in, out);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(out, sentinel);
}

// All values of the form "name":"X" (metric and criterion identifiers).
std::vector<std::string> extract_names(const std::string& compact_json) {
    std::vector<std::string> names;
    const std::string key = "\"name\":\"";
    std::size_t pos = 0;
    while ((pos = compact_json.find(key, pos)) != std::string::npos) {
        pos += key.size();
        const std::size_t end = compact_json.find('"', pos);
        if (end == std::string::npos) {
            break;
        }
        names.push_back(compact_json.substr(pos, end - pos));
        pos = end;
    }
    return names;
}

}  // namespace

// ------------------------------------------------------------------ 1. CSV

// Pins the exact header line and column order, LF termination, and that an
// empty record list still yields header plus the iteration-0 row.
TEST(IcpExportCsv, HeaderIsExact) {
    sr::IcpDiagnostics d;
    d.initial_evaluation = make_eval(10, 5, 0.5, 0.25);
    const std::string csv = csv_ok(d);
    const std::vector<std::string> l = lines_of(csv);
    ASSERT_EQ(l.size(), 2u);
    EXPECT_EQ(l[0], kHeader);
    EXPECT_EQ(csv.back(), '\n');
    EXPECT_EQ(csv.find('\r'), std::string::npos);
}

// ------------------------------------------------------------------ 2. CSV

// Pins row count (iterations + 1), the iteration-0 layout, pre/post timing
// (pre = evaluation at T_{k-1}, post = evaluation at T_k), fixed notation with
// >= 9 fractional digits, exact round trip, and integer counts.
TEST(IcpExportCsv, SuccessRowsTimingAndNumberFormat) {
    const sr::IcpDiagnostics d = make_success_diagnostics();
    const std::vector<std::string> l = lines_of(csv_ok(d));
    ASSERT_EQ(l.size(), d.iterations.size() + 2);  // header + 4 rows
    EXPECT_EQ(l[0], kHeader);

    // Row for iteration 0: pre_* and increments empty, post_* = initial.
    const std::vector<std::string> r0 = split(l[1], ',');
    ASSERT_EQ(r0.size(), 9u);
    expect_integer(r0[0], 0);
    EXPECT_TRUE(r0[1].empty());
    EXPECT_TRUE(r0[3].empty());
    EXPECT_TRUE(r0[5].empty());
    EXPECT_TRUE(r0[7].empty());
    EXPECT_TRUE(r0[8].empty());
    expect_integer(r0[2], d.initial_evaluation->accepted_count);
    expect_fixed_roundtrip(r0[4], *d.initial_evaluation->fitness);
    expect_fixed_roundtrip(r0[6], *d.initial_evaluation->inlier_rmse_mm);

    std::vector<std::vector<std::string>> rows;
    rows.push_back(r0);
    for (std::size_t k = 1; k <= d.iterations.size(); ++k) {
        const sr::IcpIterationRecord& rec = d.iterations[k - 1];
        const std::vector<std::string> r = split(l[k + 1], ',');
        ASSERT_EQ(r.size(), 9u) << l[k + 1];
        expect_integer(r[0], k);
        // pre_* = evaluation at T_{k-1}; post_* = evaluation at T_k.
        expect_integer(r[1], rec.pre_update.accepted_count);
        expect_integer(r[2], rec.post_update->accepted_count);
        expect_fixed_roundtrip(r[3], *rec.pre_update.fitness);
        expect_fixed_roundtrip(r[4], *rec.post_update->fitness);
        expect_fixed_roundtrip(r[5], *rec.pre_update.inlier_rmse_mm);
        expect_fixed_roundtrip(r[6], *rec.post_update->inlier_rmse_mm);
        expect_fixed_roundtrip(r[7], rec.rotation_increment_rad);
        expect_fixed_roundtrip(r[8], rec.translation_increment_mm);
        rows.push_back(r);
    }
    // Constructed so that pre_* of row k equals post_* of row k-1.
    for (std::size_t k = 1; k < rows.size(); ++k) {
        EXPECT_EQ(rows[k][1], rows[k - 1][2]);
        EXPECT_EQ(rows[k][3], rows[k - 1][4]);
        EXPECT_EQ(rows[k][5], rows[k - 1][6]);
    }
}

// ------------------------------------------------------------------ 3. CSV

// Pins the empty-field convention for unavailable values: record without
// post_update (Diverged-style), evaluation without RMSE (zero accepted), and
// a missing initial evaluation. Every line keeps exactly 8 commas and no
// 'nan' or 'inf' token appears.
TEST(IcpExportCsv, UnavailableValuesAreEmptyFields) {
    sr::IcpDiagnostics d;
    d.outcome = sr::IcpOutcome::Diverged;
    // initial_evaluation intentionally absent.
    const sr::IcpEvaluation none = make_eval(100, 0, 0.0, std::nullopt);
    d.iterations.push_back(make_record(1, none, 0.5, 3.0, none));
    d.iterations.push_back(
        make_record(2, none, 0.25, 1.5, std::nullopt));  // no post-update
    const std::string csv = csv_ok(d);
    const std::vector<std::string> l = lines_of(csv);
    ASSERT_EQ(l.size(), 4u);
    for (const std::string& line : l) {
        EXPECT_EQ(count_char(line, ','), 8u) << line;
    }
    const std::string lc = lower(csv);
    EXPECT_EQ(lc.find("nan"), std::string::npos);
    EXPECT_EQ(lc.find("inf"), std::string::npos);

    // Row 0: everything but the iteration index is empty.
    EXPECT_EQ(l[1], "0,,,,,,,,");

    // Row 1: zero accepted -> count 0, fitness 0, rmse empty.
    const std::vector<std::string> r1 = split(l[2], ',');
    ASSERT_EQ(r1.size(), 9u);
    expect_integer(r1[1], 0);
    expect_integer(r1[2], 0);
    expect_fixed_roundtrip(r1[3], 0.0);
    expect_fixed_roundtrip(r1[4], 0.0);
    EXPECT_TRUE(r1[5].empty());
    EXPECT_TRUE(r1[6].empty());
    expect_fixed_roundtrip(r1[7], 0.5);
    expect_fixed_roundtrip(r1[8], 3.0);

    // Row 2: post_* empty, pre_* and increments present.
    const std::vector<std::string> r2 = split(l[3], ',');
    ASSERT_EQ(r2.size(), 9u);
    expect_integer(r2[1], 0);
    EXPECT_TRUE(r2[2].empty());
    expect_fixed_roundtrip(r2[3], 0.0);
    EXPECT_TRUE(r2[4].empty());
    EXPECT_TRUE(r2[5].empty());
    EXPECT_TRUE(r2[6].empty());
    expect_fixed_roundtrip(r2[7], 0.25);
    expect_fixed_roundtrip(r2[8], 1.5);
}

// ------------------------------------------------------------------ 4. CSV

// Pins the non-finite contract: any NaN/Inf in a supplied value is an error
// and the output string is left unchanged.
TEST(IcpExportCsv, NonFiniteInputIsErrorAndOutputUnchanged) {
    enum Field { InitFitness, InitRmse, PreFitness, PreRmse, PostFitness,
                 PostRmse, Rot, Trans, kCount };
    for (const double bad : {kNaN, kInf, -kInf}) {
        for (int f = 0; f < kCount; ++f) {
            sr::IcpDiagnostics d = make_success_diagnostics();
            sr::IcpIterationRecord& rec = d.iterations[1];
            switch (f) {
                case InitFitness: d.initial_evaluation->fitness = bad; break;
                case InitRmse: d.initial_evaluation->inlier_rmse_mm = bad; break;
                case PreFitness: rec.pre_update.fitness = bad; break;
                case PreRmse: rec.pre_update.inlier_rmse_mm = bad; break;
                case PostFitness: rec.post_update->fitness = bad; break;
                case PostRmse: rec.post_update->inlier_rmse_mm = bad; break;
                case Rot: rec.rotation_increment_rad = bad; break;
                default: rec.translation_increment_mm = bad; break;
            }
            const std::string sentinel = "SENTINEL-UNCHANGED";
            std::string out = sentinel;
            const Status st = sv::serialize_convergence_csv(d, out);
            EXPECT_FALSE(st.is_ok()) << "field " << f << " value " << bad;
            EXPECT_EQ(out, sentinel) << "field " << f;
        }
    }
}

// ------------------------------------------------------------------ 5. names

// Pins the typed outcome names and the SPEC §8.5 status mapping for every
// IcpOutcome. InsufficientCorrespondences is UNRESOLVED, never
// ESTIMATOR_DEGENERATE.
TEST(IcpExportNames, OutcomeNameAndSpecStatusForEveryOutcome) {
    struct Row {
        sr::IcpOutcome outcome;
        const char* name;
        const char* status;
    };
    const Row rows[] = {
        {sr::IcpOutcome::Success, "Success", "SUCCESS"},
        {sr::IcpOutcome::InvalidInput, "InvalidInput",
         "NOT_A_SPEC_8_5_STATUS"},
        {sr::IcpOutcome::NonFinite, "NonFinite", "NON_FINITE"},
        {sr::IcpOutcome::InsufficientCorrespondences,
         "InsufficientCorrespondences", "UNRESOLVED"},
        {sr::IcpOutcome::EstimatorDegenerate, "EstimatorDegenerate",
         "ESTIMATOR_DEGENERATE"},
        {sr::IcpOutcome::NotConverged, "NotConverged", "ICP_NOT_CONVERGED"},
        {sr::IcpOutcome::QualityFailed, "QualityFailed",
         "ICP_QUALITY_FAILED"},
        {sr::IcpOutcome::Diverged, "Diverged", "ICP_DIVERGED"},
        {sr::IcpOutcome::InternalFailure, "InternalFailure",
         "NOT_A_SPEC_8_5_STATUS"},
    };
    for (const Row& r : rows) {
        EXPECT_STREQ(sv::icp_outcome_name(r.outcome), r.name);
        EXPECT_STREQ(sv::icp_outcome_spec_status(r.outcome), r.status);
    }
    EXPECT_STRNE(sv::icp_outcome_spec_status(
                     sr::IcpOutcome::InsufficientCorrespondences),
                 "ESTIMATOR_DEGENERATE");
}

// ------------------------------------------------------------------ 6. JSON

// Pins determinism, LF-only line endings, trailing newline and the documented
// top-level key order.
TEST(IcpExportSummary, DeterministicLfAndKeyOrder) {
    const sv::RegistrationSummaryInput in = make_success_input();
    const std::string a = json_ok(in);
    const std::string b = json_ok(in);
    EXPECT_EQ(a, b);
    ASSERT_FALSE(a.empty());
    EXPECT_EQ(a.back(), '\n');
    EXPECT_EQ(a.find('\r'), std::string::npos);

    std::size_t pos = 0;
    for (const char* key : {"\"schema_version\"", "\"units\"", "\"case\"",
                            "\"configuration\"", "\"registration\"",
                            "\"evaluation\""}) {
        const std::size_t found = a.find(key, pos);
        ASSERT_NE(found, std::string::npos) << key;
        pos = found + 1;
    }
}

// Pins that icp_success and demonstration_passed are independent fields: a
// Success registration with demonstration_passed=false reports both values
// separately, and the success case carries a non-null estimate.
TEST(IcpExportSummary, IcpSuccessAndDemonstrationPassedAreSeparate) {
    sv::RegistrationSummaryInput in = make_success_input();
    in.evaluation.demonstration_passed = false;
    const std::string c = compact(json_ok(in));
    EXPECT_TRUE(contains(c, "\"icp_success\":true"));
    EXPECT_TRUE(contains(c, "\"demonstration_passed\":false"));
    EXPECT_FALSE(contains(c, "\"demonstration_passed\":true"));
    EXPECT_FALSE(contains(c, "\"icp_success\":false"));
    EXPECT_FALSE(contains(c, "\"T_scan_to_cad_est\":null"));
    EXPECT_TRUE(contains(c, "\"T_scan_to_cad_est\":["));
    EXPECT_FALSE(contains(c, "\"final_evaluation\":null"));
    EXPECT_TRUE(contains(c, "\"icp_outcome\":\"Success\""));
    EXPECT_TRUE(contains(c, "\"spec_status\":\"SUCCESS\""));
}

// Pins the failure layout: null estimate, null final evaluation, null metric
// values, icp_success false, and an identical metric/criterion name list to
// the success case.
TEST(IcpExportSummary, FailureEmitsNullsAndSameNameList) {
    const std::string ok = compact(json_ok(make_success_input()));
    const std::string bad = compact(json_ok(make_failure_input()));
    EXPECT_TRUE(contains(bad, "\"T_scan_to_cad_est\":null"));
    EXPECT_TRUE(contains(bad, "\"final_evaluation\":null"));
    EXPECT_TRUE(contains(bad, "\"value\":null"));
    EXPECT_TRUE(contains(bad, "\"icp_success\":false"));
    EXPECT_TRUE(contains(bad, "\"icp_outcome\":\"NotConverged\""));
    EXPECT_TRUE(contains(bad, "\"spec_status\":\"ICP_NOT_CONVERGED\""));
    EXPECT_TRUE(contains(bad, "\"pose_errors_available\":false"));
    EXPECT_FALSE(contains(ok, "\"value\":null"));

    const std::vector<std::string> expected = {
        "rotation_error", "translation_error", "final_rmse",
        "rotation_error_bound", "final_rmse_bound"};
    EXPECT_EQ(extract_names(ok), expected);
    EXPECT_EQ(extract_names(bad), expected);
}

// Pins round-trip precision for JSON doubles: 0.1 + 0.2 is written with
// 17 significant digits.
TEST(IcpExportSummary, DoublesRoundTrip) {
    const std::string c = compact(json_ok(make_success_input()));
    EXPECT_TRUE(contains(c, "0.30000000000000004"));
}

// ------------------------------------------------------------------ 7. JSON

// Pins the non-finite rejections: NaN metric value, Inf in the ground-truth
// matrix, NaN in an IcpParameters field, NaN in the perturbation vector.
TEST(IcpExportSummary, NonFiniteInputsAreErrorsAndOutputUnchanged) {
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.metrics[0].value = kNaN;
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.criteria[0].bound = kInf;
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.T_scan_to_cad_true(1, 2) = kInf;
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.icp.min_fitness = kNaN;
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.description.perturbation_axis[1] = kNaN;
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.initial_evaluation->fitness = kNaN;
        expect_summary_error(in);
    }
}

// Pins the consistency rules between outcome and payload, and the text rules
// for notes.
TEST(IcpExportSummary, InconsistentInputsAndBadNotesAreErrors) {
    {  // Success without an estimate.
        sv::RegistrationSummaryInput in = make_success_input();
        in.T_scan_to_cad_est = std::nullopt;
        expect_summary_error(in);
    }
    {  // Failure carrying an estimate.
        sv::RegistrationSummaryInput in = make_failure_input();
        in.T_scan_to_cad_est =
            make_transform(Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero());
        expect_summary_error(in);
    }
    {  // Failure claiming a passed demonstration.
        sv::RegistrationSummaryInput in = make_failure_input();
        in.evaluation.demonstration_passed = true;
        expect_summary_error(in);
    }
    {  // Invalid UTF-8 (lone lead byte followed by ASCII).
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.notes = {std::string("bad\xC3\x28")};
        expect_summary_error(in);
    }
    {  // Control characters.
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.notes = {std::string("a\x01" "b")};
        expect_summary_error(in);
    }
    {
        sv::RegistrationSummaryInput in = make_success_input();
        in.evaluation.notes = {std::string("a\nb")};
        expect_summary_error(in);
    }
}

// ------------------------------------------------------------------ 8. JSON

// Pins string escaping: quote and backslash are escaped, valid UTF-8 is kept
// and the surrounding structure remains intact.
TEST(IcpExportSummary, StringsAreEscaped) {
    sv::RegistrationSummaryInput in = make_success_input();
    in.evaluation.notes = {std::string("q\"uote\\back"), "caf\xC3\xA9"};
    const std::string c = compact(json_ok(in));
    EXPECT_TRUE(contains(c, "\"q\\\"uote\\\\back\""));
    EXPECT_TRUE(contains(c, "\"caf\xC3\xA9\""));
    // The unescaped sequence must not appear.
    EXPECT_FALSE(contains(c, "q\"uote"));
}
