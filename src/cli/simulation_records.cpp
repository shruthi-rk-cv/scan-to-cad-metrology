#include "cli/simulation_records.hpp"

#include <array>
#include <charconv>
#include <cmath>
#include <optional>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "core/rng.hpp"

namespace scan_to_cad {

namespace {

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

// RFC 4180 field quoting for the defect identifier.
void append_csv_text(std::string& out, const std::string& s) {
    if (s.find_first_of(",\"\r\n") == std::string::npos) {
        out += s;
        return;
    }
    out.push_back('"');
    for (const char c : s) {
        if (c == '"') {
            out.push_back('"');
        }
        out.push_back(c);
    }
    out.push_back('"');
}

// Shared structural checks of the ground truth against the scan (SPEC §10.3,
// §11): array sizes, role/correspondence rules and counts.
Status check_truth(const ScannerSimulationGroundTruth& truth,
                   std::size_t scan_point_count) {
    const ScannerRealization& re = truth.realization;
    const std::size_t n = re.sample_count;
    const SimulationGroundTruth& st = truth.sample_truth;
    if (st.nominal_cad.face_index.size() != n ||
        st.nominal_cad.barycentric.size() != n ||
        st.nominal_cad.points.size() != n ||
        st.defected.displacement_mm.size() != n ||
        st.defected.defect_id.size() != n ||
        st.defected.defected_cad_mm.size() != n ||
        truth.visible_by_sample.size() != n) {
        return Status::error(
            "ground truth sample arrays do not match the realized sample count");
    }
    if (truth.scan_points.size() != scan_point_count) {
        return Status::error(
            "ground truth scan point records do not match the scan point count");
    }
    if (re.visible_count + re.outlier_count != scan_point_count) {
        return Status::error(
            "visible and outlier counts do not sum to the scan point count");
    }
    if (re.visible_count + re.removed_by_visibility != n) {
        return Status::error(
            "visible and removed counts do not sum to the sample count");
    }
    std::vector<char> used(n, 0);
    std::size_t inliers = 0;
    std::size_t outliers = 0;
    for (std::size_t i = 0; i < truth.scan_points.size(); ++i) {
        const ScanPointTruth& p = truth.scan_points[i];
        if (p.role == ScanPointRole::INLIER) {
            if (outliers != 0) {
                return Status::error("inlier record follows an outlier record");
            }
            if (!p.source_sample_index.has_value() ||
                *p.source_sample_index >= n ||
                truth.visible_by_sample[*p.source_sample_index] != 1) {
                return Status::error("scan point " + std::to_string(i) +
                                     " has an invalid source sample index");
            }
            char& flag = used[*p.source_sample_index];
            if (flag != 0) {
                return Status::error("sample " +
                                     std::to_string(*p.source_sample_index) +
                                     " is the source of more than one scan point");
            }
            flag = 1;
            ++inliers;
        } else {
            if (p.source_sample_index.has_value()) {
                return Status::error("outlier scan point " + std::to_string(i) +
                                     " has a source sample index");
            }
            ++outliers;
        }
    }
    if (inliers != re.visible_count || outliers != re.outlier_count) {
        return Status::error(
            "scan point role counts do not match the realization counts");
    }
    return Status::ok();
}

// Minimal deterministic JSON emitter: two-space indentation, LF endings.
// Errors (non-finite number, invalid UTF-8) are latched and reported once.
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
            fail("non-finite number in manifest");
        }
    }
    void string(const std::string& s) {
        if (!is_valid_utf8(s)) {
            fail("invalid UTF-8 in manifest string");
            return;
        }
        static const char* kHex = "0123456789abcdef";
        out_.push_back('"');
        for (const char ch : s) {
            const auto c = static_cast<unsigned char>(ch);
            switch (c) {
                case '"': out_ += "\\\""; break;
                case '\\': out_ += "\\\\"; break;
                case '\b': out_ += "\\b"; break;
                case '\f': out_ += "\\f"; break;
                case '\n': out_ += "\\n"; break;
                case '\r': out_ += "\\r"; break;
                case '\t': out_ += "\\t"; break;
                default:
                    if (c < 0x20) {
                        out_ += "\\u00";
                        out_.push_back(kHex[c >> 4]);
                        out_.push_back(kHex[c & 0x0F]);
                    } else {
                        out_.push_back(ch);
                    }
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

}  // namespace

Status serialize_ground_truth_csv(const ScannerSimulationGroundTruth& truth,
                                  std::size_t scan_point_count,
                                  std::string& csv_out) {
    Status s = check_truth(truth, scan_point_count);
    if (!s.is_ok()) {
        return s;
    }
    const SimulationGroundTruth& st = truth.sample_truth;
    std::string csv =
        "index,gt_role,gt_cad_face,gt_cad_barycentric_u,gt_cad_barycentric_v,"
        "gt_cad_barycentric_w,gt_defect_displacement_mm,gt_defect_id\n";
    for (std::size_t i = 0; i < truth.scan_points.size(); ++i) {
        const ScanPointTruth& p = truth.scan_points[i];
        bool ok = append_integer(csv, i);
        if (p.role == ScanPointRole::OUTLIER) {
            csv += ",OUTLIER,,,,,,\n";
            if (!ok) {
                return Status::error("integer conversion failed");
            }
            continue;
        }
        const std::size_t k = *p.source_sample_index;
        const Barycentric& b = st.nominal_cad.barycentric[k];
        const std::string& id = st.defected.defect_id[k];
        if (has_control_character(id) || !is_valid_utf8(id)) {
            return Status::error("defect id of sample " + std::to_string(k) +
                                 " contains a control character or invalid UTF-8");
        }
        csv += ",INLIER,";
        ok = ok && append_integer(csv, st.nominal_cad.face_index[k]);
        csv.push_back(',');
        ok = ok && append_fixed_double(csv, b.u);
        csv.push_back(',');
        ok = ok && append_fixed_double(csv, b.v);
        csv.push_back(',');
        ok = ok && append_fixed_double(csv, b.w);
        csv.push_back(',');
        ok = ok && append_fixed_double(csv, st.defected.displacement_mm[k]);
        csv.push_back(',');
        append_csv_text(csv, id);
        csv.push_back('\n');
        if (!ok) {
            return Status::error("ground truth row " + std::to_string(i) +
                                 " contains a non-finite value");
        }
    }
    csv_out = std::move(csv);
    return Status::ok();
}

Status serialize_simulation_manifest(const SimulationManifestInput& in,
                                     std::string& json_out) {
    if (in.truth == nullptr) {
        return Status::error("manifest input has no ground truth");
    }
    const ScannerSimulationGroundTruth& truth = *in.truth;
    Status s = check_truth(truth, in.scan_point_count);
    if (!s.is_ok()) {
        return s;
    }
    const SimulationGroundTruth& st = truth.sample_truth;
    const ScannerImperfections& imp = truth.imperfections;
    const ScannerRealization& re = truth.realization;
    const bool sampled = in.transform.mode == TransformMode::SAMPLED;
    const bool noise_active = imp.noise_sigma_mm > 0.0;
    const bool outlier_active = imp.outlier_fraction > 0.0;

    JsonWriter w;
    w.begin_object();
    w.field_u64("schema_version", 1);

    w.begin_object("units");
    w.field_string("length", "mm");
    w.field_string("angle", "rad");
    w.end_object();

    w.begin_object("cad");
    w.field_string("file_name", in.cad.file_name);
    w.field_u64("file_size_bytes", in.cad.file_size_bytes);
    w.field_string("declared_unit", in.cad.declared_unit);
    w.field_u64("vertex_count", in.cad.vertex_count);
    w.field_u64("triangle_count", in.cad.triangle_count);
    w.end_object();

    w.begin_object("scan");
    w.field_string("file_name", in.scan_file_name);
    w.field_u64("point_count", in.scan_point_count);
    w.end_object();

    w.begin_object("random");
    w.field_string("engine", SeededRng::engine_id());
    w.field_u64("seed", st.seed);
    if (sampled) {
        w.field_u64("transform_seed", in.transform.sampling.seed);
    } else {
        w.field_null("transform_seed");
    }
    if (noise_active) {
        w.field_u64("noise_seed", imp.noise_seed);
    } else {
        w.field_null("noise_seed");
    }
    if (outlier_active) {
        w.field_u64("outlier_seed", imp.outlier_seed);
    } else {
        w.field_null("outlier_seed");
    }
    std::vector<std::string> streams = {"sampling"};
    if (sampled) streams.emplace_back("transform");
    if (noise_active) streams.emplace_back("noise");
    if (outlier_active) streams.emplace_back("outlier");
    w.field_string_array("active_streams", streams);
    w.end_object();

    w.begin_object("transform");
    w.field_string("source", sampled ? "SAMPLED" : "EXPLICIT");
    w.field_double("rotation_tolerance", in.transform.rotation_tolerance);
    if (sampled) {
        w.field_double("theta_max_rad", in.transform.sampling.theta_max_rad);
        w.field_double("t_max_mm", in.transform.sampling.t_max_mm);
        w.field_u64("max_rotation_attempts",
                    in.transform.sampling.max_rotation_attempts);
        w.field_u64("rotation_attempts", in.transform.rotation_attempts);
    } else {
        w.field_null("theta_max_rad");
        w.field_null("t_max_mm");
        w.field_null("max_rotation_attempts");
        w.field_null("rotation_attempts");
    }
    write_matrix(w, "T_scan_to_cad_true", st.T_scan_to_cad_true.homogeneous());
    write_matrix(w, "T_cad_to_scan_true", st.T_cad_to_scan_true.homogeneous());
    w.end_object();

    w.begin_object("generation");
    w.field_u64("sample_count", re.sample_count);
    w.end_object();

    const VisibilityConfig& vis = imp.visibility;
    w.begin_object("visibility");
    switch (vis.mode) {
        case VisibilityMode::DISABLED:
            w.field_string("mode", "DISABLED");
            break;
        case VisibilityMode::VIEW_DIRECTION:
            w.field_string("mode", "VIEW_DIRECTION");
            write_vec3(w, "view_direction_scan", vis.view_direction_scan);
            w.field_double("grazing_tolerance", vis.grazing_tolerance);
            break;
        case VisibilityMode::CONE:
            w.field_string("mode", "CONE");
            write_vec3(w, "cone_apex_mm", vis.cone_apex_mm);
            write_vec3(w, "cone_axis_scan", vis.cone_axis_scan);
            w.field_double("cone_half_angle_rad", vis.cone_half_angle_rad);
            w.field_double("grazing_tolerance", vis.grazing_tolerance);
            break;
    }
    w.end_object();

    w.begin_object("noise");
    w.field_double("sigma_mm", imp.noise_sigma_mm);
    w.end_object();

    w.begin_object("outliers");
    w.field_double("fraction", imp.outlier_fraction);
    w.end_object();

    w.begin_array("defects");
    for (const DefectSpec& d : st.defects) {
        w.begin_object();
        w.field_string("id", d.id);
        w.field_u64("centre_face", d.centre_face);
        const double bary[3] = {d.centre_barycentric.u, d.centre_barycentric.v,
                                d.centre_barycentric.w};
        w.field_double_array("centre_barycentric", bary, 3);
        w.field_string("profile",
                       d.profile == DefectProfile::GAUSSIAN ? "GAUSSIAN"
                                                            : "FLAT_POCKET");
        w.field_double("amplitude_mm", d.amplitude_mm);
        w.field_double("support_radius_mm", d.support_radius_mm);
        if (d.profile == DefectProfile::GAUSSIAN) {
            w.field_double("sigma_mm", d.sigma_mm);
        }
        w.field_double("coplanarity_angle_tolerance_rad",
                       d.coplanarity_angle_tolerance_rad);
        w.field_double("coplanarity_distance_tolerance_mm",
                       d.coplanarity_distance_tolerance_mm);
        w.end_object();
    }
    w.end_array();

    w.begin_object("simulation_log");
    w.field_u64("sample_count", re.sample_count);
    w.field_u64("visible_count", re.visible_count);
    w.field_u64("removed_by_visibility", re.removed_by_visibility);
    w.field_u64("outlier_count", re.outlier_count);
    w.field_u64("scan_point_count", in.scan_point_count);
    w.field_double("visible_fraction_by_count", re.visible_fraction_by_count);
    w.field_double("requested_outlier_fraction", re.requested_outlier_fraction);
    w.field_double("realized_outlier_fraction", re.realized_outlier_fraction);
    w.field_optional_double("nominal_facing_area_fraction",
                            re.nominal_facing_area_fraction);
    w.end_object();

    w.begin_object("versions");
    w.field_string("open3d", in.versions.open3d);
    w.field_string("eigen", in.versions.eigen);
    w.end_object();

    w.end_object();

    if (!w.ok()) {
        return Status::error("manifest serialization failed: " + w.error());
    }
    json_out = w.finish();
    return Status::ok();
}

}  // namespace scan_to_cad
