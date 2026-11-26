#include "validation/icp_export.hpp"

#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <system_error>
#include <utility>

namespace scan_to_cad::validation {

namespace {

using registration::IcpEvaluation;
using registration::IcpOutcome;

// Large enough for the fixed notation of any finite double.
constexpr std::size_t kNumberBufferSize = 512;

// Strict UTF-8 validation: rejects overlong forms, surrogates and code points
// above U+10FFFF.
bool is_valid_utf8(const std::string& s) {
    const auto* p = reinterpret_cast<const unsigned char*>(s.data());
    const std::size_t n = s.size();
    std::size_t i = 0;
    while (i < n) {
        const unsigned char c = p[i];
        if (c < 0x80) {
            ++i;
            continue;
        }
        std::size_t len = 0;
        std::uint32_t cp = 0;
        std::uint32_t min_cp = 0;
        if (c >= 0xC2 && c <= 0xDF) {
            len = 2; cp = c & 0x1Fu; min_cp = 0x80;
        } else if (c >= 0xE0 && c <= 0xEF) {
            len = 3; cp = c & 0x0Fu; min_cp = 0x800;
        } else if (c >= 0xF0 && c <= 0xF4) {
            len = 4; cp = c & 0x07u; min_cp = 0x10000;
        } else {
            return false;
        }
        if (i + len > n) {
            return false;
        }
        for (std::size_t k = 1; k < len; ++k) {
            if ((p[i + k] & 0xC0) != 0x80) {
                return false;
            }
            cp = (cp << 6) | (p[i + k] & 0x3Fu);
        }
        if (cp < min_cp || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
            return false;
        }
        i += len;
    }
    return true;
}

bool has_control_character(const std::string& s) {
    for (const char ch : s) {
        const auto c = static_cast<unsigned char>(ch);
        if (c < 0x20 || c == 0x7F) {
            return true;
        }
    }
    return false;
}

// Appends the integer in decimal. Returns false on a conversion failure.
template <typename Int>
bool append_integer(std::string& out, Int v) {
    std::array<char, 32> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v);
    if (r.ec != std::errc()) {
        return false;
    }
    out.append(buf.data(), r.ptr);
    return true;
}

// Fixed notation, shortest round-trip digits, at least nine decimals.
bool append_fixed_double(std::string& out, double v) {
    if (!std::isfinite(v)) {
        return false;
    }
    if (v == 0.0) {
        v = 0.0;  // drops the sign of a negative zero
    }
    std::array<char, kNumberBufferSize> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v,
                                 std::chars_format::fixed);
    if (r.ec != std::errc()) {
        return false;
    }
    std::string text(buf.data(), r.ptr);
    const std::size_t dot = text.find('.');
    std::size_t decimals = 0;
    if (dot == std::string::npos) {
        text.push_back('.');
    } else {
        decimals = text.size() - dot - 1;
    }
    if (decimals < 9) {
        text.append(9 - decimals, '0');
    }
    out += text;
    return true;
}

// Shortest round-trip representation with at most 17 significant digits.
// The general format yields valid JSON numbers (for example 1e-12, 1e+20).
bool append_general_double(std::string& out, double v) {
    if (!std::isfinite(v)) {
        return false;
    }
    if (v == 0.0) {
        v = 0.0;
    }
    std::array<char, 64> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v,
                                 std::chars_format::general, 17);
    if (r.ec != std::errc()) {
        return false;
    }
    out.append(buf.data(), r.ptr);
    return true;
}

// Minimal deterministic JSON emitter: two-space indentation, LF endings.
// Errors (non-finite number, invalid text) are latched and reported once.
class JsonWriter {
public:
    void begin_object(const char* key = nullptr) { open(key, '{'); }
    void end_object() { close('}'); }
    void begin_array(const char* key = nullptr) { open(key, '['); }
    void end_array() { close(']'); }

    void field_double(const char* key, double v) {
        prefix(key);
        number(v);
    }
    void field_u64(const char* key, std::uint64_t v) {
        prefix(key);
        if (!append_integer(out_, v)) {
            fail("integer conversion failed");
        }
    }
    void field_bool(const char* key, bool v) {
        prefix(key);
        out_ += v ? "true" : "false";
    }
    void field_string(const char* key, const std::string& s) {
        prefix(key);
        string(s);
    }
    void field_null(const char* key) {
        prefix(key);
        out_ += "null";
    }
    void field_optional_double(const char* key, const std::optional<double>& v) {
        if (v.has_value()) {
            field_double(key, *v);
        } else {
            field_null(key);
        }
    }
    void field_optional_bool(const char* key, const std::optional<bool>& v) {
        if (v.has_value()) {
            field_bool(key, *v);
        } else {
            field_null(key);
        }
    }
    // Inline array of numbers on one line.
    void field_double_array(const char* key, const double* v, std::size_t n) {
        prefix(key);
        out_.push_back('[');
        for (std::size_t i = 0; i < n; ++i) {
            if (i != 0) {
                out_ += ", ";
            }
            number(v[i]);
        }
        out_.push_back(']');
    }
    void field_string_array(const char* key, const std::vector<std::string>& v) {
        prefix(key);
        out_.push_back('[');
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i != 0) {
                out_ += ", ";
            }
            string(v[i]);
        }
        out_.push_back(']');
    }

    [[nodiscard]] bool ok() const { return error_.empty(); }
    [[nodiscard]] const std::string& error() const { return error_; }
    // Final text with the terminating newline.
    [[nodiscard]] std::string finish() {
        out_.push_back('\n');
        return std::move(out_);
    }

private:
    void fail(const std::string& message) {
        if (error_.empty()) {
            error_ = message;
        }
    }
    void indent(std::size_t depth) { out_.append(2 * depth, ' '); }
    void prefix(const char* key) {
        if (!has_items_.empty()) {
            out_ += has_items_.back() ? ",\n" : "\n";
            has_items_.back() = true;
            indent(has_items_.size());
        }
        if (key != nullptr) {
            string(key);
            out_ += ": ";
        }
    }
    void open(const char* key, char bracket) {
        prefix(key);
        out_.push_back(bracket);
        has_items_.push_back(false);
    }
    void close(char bracket) {
        const bool had = has_items_.back();
        has_items_.pop_back();
        if (had) {
            out_.push_back('\n');
            indent(has_items_.size());
        }
        out_.push_back(bracket);
    }
    void number(double v) {
        if (!append_general_double(out_, v)) {
            fail("non-finite number in summary");
        }
    }
    void string(const std::string& s) {
        if (!is_valid_utf8(s)) {
            fail("invalid UTF-8 in summary string");
            return;
        }
        if (has_control_character(s)) {
            fail("control character in summary string");
            return;
        }
        out_.push_back('"');
        for (const char ch : s) {
            if (ch == '"') {
                out_ += "\\\"";
            } else if (ch == '\\') {
                out_ += "\\\\";
            } else {
                out_.push_back(ch);
            }
        }
        out_.push_back('"');
    }

    std::string out_;
    std::string error_;
    std::vector<bool> has_items_;  // one entry per open container
};

void write_matrix(JsonWriter& w, const char* key, const Eigen::Matrix4d& T) {
    w.begin_array(key);
    for (int r = 0; r < 4; ++r) {
        const double row[4] = {T(r, 0), T(r, 1), T(r, 2), T(r, 3)};
        w.field_double_array(nullptr, row, 4);
    }
    w.end_array();
}

void write_vec3(JsonWriter& w, const char* key, const Eigen::Vector3d& v) {
    const double a[3] = {v.x(), v.y(), v.z()};
    w.field_double_array(key, a, 3);
}

void write_evaluation(JsonWriter& w, const char* key,
                      const std::optional<IcpEvaluation>& e) {
    if (!e.has_value()) {
        w.field_null(key);
        return;
    }
    w.begin_object(key);
    w.field_u64("source_count", e->source_count);
    w.field_u64("accepted_count", e->accepted_count);
    w.field_u64("rejected_by_distance_count", e->rejected_by_distance_count);
    w.field_optional_double("fitness", e->fitness);
    w.field_optional_double("inlier_rmse_mm", e->inlier_rmse_mm);
    w.end_object();
}

// CSV helpers. Each returns false on a non-finite value.
bool append_count(std::string& row, const std::optional<IcpEvaluation>& e) {
    return !e.has_value() || append_integer(row, e->accepted_count);
}

bool append_optional_fixed(std::string& row, const std::optional<double>& v) {
    return !v.has_value() || append_fixed_double(row, *v);
}

bool append_fitness(std::string& row, const std::optional<IcpEvaluation>& e) {
    return !e.has_value() || append_optional_fixed(row, e->fitness);
}

bool append_rmse(std::string& row, const std::optional<IcpEvaluation>& e) {
    return !e.has_value() || append_optional_fixed(row, e->inlier_rmse_mm);
}

}  // namespace

const char* icp_outcome_name(registration::IcpOutcome outcome) {
    switch (outcome) {
        case IcpOutcome::Success: return "Success";
        case IcpOutcome::InvalidInput: return "InvalidInput";
        case IcpOutcome::NonFinite: return "NonFinite";
        case IcpOutcome::InsufficientCorrespondences:
            return "InsufficientCorrespondences";
        case IcpOutcome::EstimatorDegenerate: return "EstimatorDegenerate";
        case IcpOutcome::NotConverged: return "NotConverged";
        case IcpOutcome::QualityFailed: return "QualityFailed";
        case IcpOutcome::Diverged: return "Diverged";
        case IcpOutcome::InternalFailure: return "InternalFailure";
    }
    return "Unknown";
}

const char* icp_outcome_spec_status(registration::IcpOutcome outcome) {
    switch (outcome) {
        case IcpOutcome::Success: return "SUCCESS";
        case IcpOutcome::NonFinite: return "NON_FINITE";
        case IcpOutcome::EstimatorDegenerate: return "ESTIMATOR_DEGENERATE";
        case IcpOutcome::NotConverged: return "ICP_NOT_CONVERGED";
        case IcpOutcome::QualityFailed: return "ICP_QUALITY_FAILED";
        case IcpOutcome::Diverged: return "ICP_DIVERGED";
        case IcpOutcome::InsufficientCorrespondences: return "UNRESOLVED";
        case IcpOutcome::InvalidInput:
        case IcpOutcome::InternalFailure:
            return "NOT_A_SPEC_8_5_STATUS";
    }
    return "NOT_A_SPEC_8_5_STATUS";
}

Status serialize_convergence_csv(const registration::IcpDiagnostics& diagnostics,
                                 std::string& csv_out) {
    std::string csv =
        "iteration,pre_correspondences,post_correspondences,pre_fitness,"
        "post_fitness,pre_rmse_mm,post_rmse_mm,rotation_increment_rad,"
        "translation_increment_mm\n";
    const std::optional<IcpEvaluation> none;

    // Appends one row: pre/post evaluations and optional increments.
    auto add_row = [&csv](std::size_t iteration,
                          const std::optional<IcpEvaluation>& pre,
                          const std::optional<IcpEvaluation>& post,
                          const double* rotation, const double* translation) {
        bool ok = append_integer(csv, iteration);
        csv.push_back(',');
        ok = append_count(csv, pre) && ok;
        csv.push_back(',');
        ok = append_count(csv, post) && ok;
        csv.push_back(',');
        ok = append_fitness(csv, pre) && ok;
        csv.push_back(',');
        ok = append_fitness(csv, post) && ok;
        csv.push_back(',');
        ok = append_rmse(csv, pre) && ok;
        csv.push_back(',');
        ok = append_rmse(csv, post) && ok;
        csv.push_back(',');
        if (rotation != nullptr) {
            ok = append_fixed_double(csv, *rotation) && ok;
        }
        csv.push_back(',');
        if (translation != nullptr) {
            ok = append_fixed_double(csv, *translation) && ok;
        }
        csv.push_back('\n');
        return ok;
    };

    bool ok = add_row(0, none, diagnostics.initial_evaluation, nullptr, nullptr);
    for (const registration::IcpIterationRecord& rec : diagnostics.iterations) {
        const std::optional<IcpEvaluation> pre = rec.pre_update;
        ok = add_row(rec.iteration, pre, rec.post_update,
                     &rec.rotation_increment_rad,
                     &rec.translation_increment_mm) &&
             ok;
    }
    if (!ok) {
        return Status::error(
            "convergence record contains a non-finite value");
    }
    csv_out = std::move(csv);
    return Status::ok();
}

Status serialize_registration_summary(const RegistrationSummaryInput& in,
                                      std::string& json_out) {
    const bool success = in.outcome == IcpOutcome::Success;
    if (success && !in.T_scan_to_cad_est.has_value()) {
        return Status::error(
            "successful outcome requires an estimated transform");
    }
    if (!success && (in.T_scan_to_cad_est.has_value() ||
                     in.final_evaluation.has_value())) {
        return Status::error(
            "failed outcome must not carry an estimated transform or final "
            "evaluation");
    }
    if (!success && (in.evaluation.pose_errors_available ||
                     in.evaluation.demonstration_passed)) {
        return Status::error(
            "failed outcome must not report pose errors or a passed "
            "demonstration");
    }

    const CaseDescription& c = in.description;
    const registration::IcpParameters& p = in.icp;
    const EvaluationRecord& ev = in.evaluation;

    JsonWriter w;
    w.begin_object();
    w.field_u64("schema_version", 1);

    w.begin_object("units");
    w.field_string("length", "mm");
    w.field_string("angle", "rad");
    w.end_object();

    w.begin_object("case");
    w.field_string("case_name", c.case_name);
    w.field_string("case_kind", c.case_kind);
    w.field_string("cad_file_name", c.cad_file_name);
    w.field_string("target_source", c.target_source);
    w.field_u64("scan_point_count", c.scan_point_count);
    w.field_u64("target_point_count", c.target_point_count);
    w.field_u64("scan_seed", c.scan_seed);
    if (c.target_seed.has_value()) {
        w.field_u64("target_seed", *c.target_seed);
    } else {
        w.field_null("target_seed");
    }
    w.field_string("rng_engine", c.rng_engine);
    w.field_double("fixture_scale_mm", c.fixture_scale_mm);
    w.field_double("norm_scale_mm", c.norm_scale_mm);
    w.begin_object("initial_perturbation");
    write_vec3(w, "axis", c.perturbation_axis);
    w.field_double("rotation_rad", c.perturbation_rotation_rad);
    write_vec3(w, "center_mm", c.perturbation_center_mm);
    write_vec3(w, "translation_mm", c.perturbation_translation_mm);
    w.end_object();
    w.end_object();

    w.begin_object("configuration");
    w.begin_object("correspondence");
    w.field_double("max_distance_mm", p.correspondence.max_distance_mm);
    w.field_u64("min_correspondences", p.correspondence.min_correspondences);
    w.end_object();
    w.begin_object("kabsch");
    w.field_double("tau_rel", p.kabsch.tau_rel);
    w.field_double("tau_abs", p.kabsch.tau_abs);
    w.field_double("coordinate_scale_mm", p.kabsch.coordinate_scale_mm);
    w.field_double("rotation_tolerance", p.kabsch.rotation_tolerance);
    w.end_object();
    w.field_u64("max_iterations", p.max_iterations);
    w.field_double("rotation_threshold_rad", p.rotation_threshold_rad);
    w.field_double("translation_threshold_mm", p.translation_threshold_mm);
    w.field_double("min_fitness", p.min_fitness);
    w.field_double("max_inlier_rmse_mm", p.max_inlier_rmse_mm);
    w.field_double("rmse_increase_tolerance_mm", p.rmse_increase_tolerance_mm);
    w.field_double("max_translation_from_initial_mm",
                   p.max_translation_from_initial_mm);
    w.field_double("max_rotation_from_initial_rad",
                   p.max_rotation_from_initial_rad);
    w.end_object();

    w.begin_object("registration");
    w.field_string("icp_outcome", icp_outcome_name(in.outcome));
    w.field_bool("icp_success", success);
    w.field_string("spec_status", icp_outcome_spec_status(in.outcome));
    w.field_u64("iteration_count", in.iteration_count);
    if (in.failure_iteration.has_value()) {
        w.field_u64("failure_iteration", *in.failure_iteration);
    } else {
        w.field_null("failure_iteration");
    }
    write_matrix(w, "T_initial", in.T_initial.homogeneous());
    if (in.T_scan_to_cad_est.has_value()) {
        write_matrix(w, "T_scan_to_cad_est", in.T_scan_to_cad_est->homogeneous());
    } else {
        w.field_null("T_scan_to_cad_est");
    }
    write_evaluation(w, "initial_evaluation", in.initial_evaluation);
    write_evaluation(w, "final_evaluation", in.final_evaluation);
    w.end_object();

    w.begin_object("evaluation");
    w.begin_object("ground_truth");
    write_matrix(w, "T_scan_to_cad_true", ev.T_scan_to_cad_true);
    w.end_object();
    w.field_bool("pose_errors_available", ev.pose_errors_available);
    w.field_string("claim_level", ev.claim_level);
    w.field_bool("demonstration_passed", ev.demonstration_passed);
    w.field_optional_bool("practical_criteria_passed",
                          ev.practical_criteria_passed);
    w.begin_array("metrics");
    for (const EvaluationMetric& m : ev.metrics) {
        w.begin_object();
        w.field_string("name", m.name);
        w.field_string("unit", m.unit);
        w.field_optional_double("value", m.value);
        w.end_object();
    }
    w.end_array();
    w.begin_array("criteria");
    for (const EvaluationCriterion& k : ev.criteria) {
        w.begin_object();
        w.field_string("name", k.name);
        w.field_string("category", k.category);
        w.field_string("unit", k.unit);
        w.field_optional_double("value", k.value);
        w.field_optional_double("bound", k.bound);
        w.field_optional_bool("passed", k.passed);
        w.end_object();
    }
    w.end_array();
    w.field_string_array("notes", ev.notes);
    w.end_object();

    w.end_object();

    if (!w.ok()) {
        return Status::error("registration summary serialization failed: " +
                             w.error());
    }
    json_out = w.finish();
    return Status::ok();
}

}  // namespace scan_to_cad::validation
