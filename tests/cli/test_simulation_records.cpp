// Category: unit.
//
// Tests of the pure serializers of the simulator-owned records (SPEC §10.3,
// §17, §18.6): serialize_ground_truth_csv() and
// serialize_simulation_manifest(). The serializers perform no file I/O, so
// every test drives them with a small hand-built ScannerSimulationGroundTruth
// whose scan index space differs from its sample index space (two samples are
// removed by visibility and two outliers follow the inliers), which makes a
// scan-index/sample-index mix-up observable. No random numbers are used.
//
// Numerical tolerances: none are needed. CSV doubles are written as shortest
// round-trip decimals and the manifest doubles with 17 significant digits, so
// every double read back must equal the stored double exactly (difference 0).
// Test code parses the output with a minimal RFC 4180 CSV reader and a
// strict JSON reader defined in this file; the production code is not used
// to check itself.

#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Geometry>

#include "cli/simulate_scan.hpp"
#include "cli/simulation_records.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"

namespace {

using scan_to_cad::Barycentric;
using scan_to_cad::DefectProfile;
using scan_to_cad::DefectSpec;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::ScannerSimulationGroundTruth;
using scan_to_cad::ScanPointRole;
using scan_to_cad::ScanPointTruth;
using scan_to_cad::SeededRng;
using scan_to_cad::SimulationManifestInput;
using scan_to_cad::TransformMode;
using scan_to_cad::VisibilityMode;
using scan_to_cad::serialize_ground_truth_csv;
using scan_to_cad::serialize_simulation_manifest;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// ---------------------------------------------------------------------------
// Minimal readers for the output formats
// ---------------------------------------------------------------------------

// RFC 4180 reader: LF row terminator, double-quote quoting with doubling.
std::vector<std::vector<std::string>> parse_csv(const std::string& text) {
    std::vector<std::vector<std::string>> rows;
    std::vector<std::string> row;
    std::string field;
    bool quoted = false;
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        if (quoted) {
            if (c == '"') {
                if (i + 1 < text.size() && text[i + 1] == '"') {
                    field += '"';
                    ++i;
                } else {
                    quoted = false;
                }
            } else {
                field += c;
            }
        } else if (c == '"' && field.empty()) {
            quoted = true;
        } else if (c == ',') {
            row.push_back(field);
            field.clear();
        } else if (c == '\n') {
            row.push_back(field);
            field.clear();
            rows.push_back(row);
            row.clear();
        } else {
            field += c;
        }
    }
    return rows;
}

std::vector<std::string> split_lines(const std::string& text) {
    std::vector<std::string> lines;
    std::size_t start = 0;
    while (start < text.size()) {
        const std::size_t nl = text.find('\n', start);
        lines.push_back(text.substr(start, nl - start));
        start = nl + 1;
    }
    return lines;
}

double parse_double(const std::string& s) {
    double v = 0.0;
    const auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size()) {
        throw std::runtime_error("not a double: '" + s + "'");
    }
    return v;
}

std::size_t decimals_of(const std::string& s) {
    const std::size_t dot = s.find('.');
    return dot == std::string::npos ? 0 : s.size() - dot - 1;
}

struct Json {
    enum class Kind { Null, Bool, Number, String, Array, Object };
    Kind kind = Kind::Null;
    bool boolean = false;
    std::string text;  // number token or decoded string
    std::vector<Json> items;
    std::vector<std::string> member_keys;
    std::vector<Json> member_values;

    const Json* find(const std::string& key) const {
        for (std::size_t i = 0; i < member_keys.size(); ++i) {
            if (member_keys[i] == key) {
                return &member_values[i];
            }
        }
        return nullptr;
    }
    const Json& at(const std::string& key) const {
        const Json* p = find(key);
        if (p == nullptr) {
            throw std::runtime_error("missing key '" + key + "'");
        }
        return *p;
    }
    double number() const {
        if (kind != Kind::Number) {
            throw std::runtime_error("not a number");
        }
        return parse_double(text);
    }
    bool is_null() const { return kind == Kind::Null; }
};

// Strict RFC 8259 reader. Rejects NaN/Infinity tokens, duplicate keys and
// unescaped control characters in strings.
class JsonParser {
public:
    explicit JsonParser(const std::string& s) : s_(s) {}
    bool parse(Json& out) {
        skip_ws();
        if (!value(out)) {
            return false;
        }
        skip_ws();
        return pos_ == s_.size();
    }

private:
    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }
    static bool digit(char c) { return c >= '0' && c <= '9'; }
    void skip_ws() {
        while (peek() == ' ' || peek() == '\n' || peek() == '\t' ||
               peek() == '\r') {
            ++pos_;
        }
    }
    bool literal(const char* word) {
        const std::string w(word);
        if (s_.compare(pos_, w.size(), w) != 0) {
            return false;
        }
        pos_ += w.size();
        return true;
    }
    bool value(Json& out) {
        switch (peek()) {
            case '{':
                return object(out);
            case '[':
                return array(out);
            case '"':
                out.kind = Json::Kind::String;
                return string(out.text);
            case 't':
                out.kind = Json::Kind::Bool;
                out.boolean = true;
                return literal("true");
            case 'f':
                out.kind = Json::Kind::Bool;
                out.boolean = false;
                return literal("false");
            case 'n':
                out.kind = Json::Kind::Null;
                return literal("null");
            default:
                return number(out);
        }
    }
    bool number(Json& out) {
        const std::size_t start = pos_;
        if (peek() == '-') {
            ++pos_;
        }
        if (peek() == '0') {
            ++pos_;
        } else if (peek() >= '1' && peek() <= '9') {
            while (digit(peek())) {
                ++pos_;
            }
        } else {
            return false;
        }
        if (peek() == '.') {
            ++pos_;
            if (!digit(peek())) {
                return false;
            }
            while (digit(peek())) {
                ++pos_;
            }
        }
        if (peek() == 'e' || peek() == 'E') {
            ++pos_;
            if (peek() == '+' || peek() == '-') {
                ++pos_;
            }
            if (!digit(peek())) {
                return false;
            }
            while (digit(peek())) {
                ++pos_;
            }
        }
        out.kind = Json::Kind::Number;
        out.text = s_.substr(start, pos_ - start);
        return true;
    }
    static void append_utf8(std::string& out, unsigned cp) {
        if (cp < 0x80) {
            out += static_cast<char>(cp);
        } else if (cp < 0x800) {
            out += static_cast<char>(0xC0 | (cp >> 6));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else if (cp < 0x10000) {
            out += static_cast<char>(0xE0 | (cp >> 12));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else {
            out += static_cast<char>(0xF0 | (cp >> 18));
            out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        }
    }
    bool hex4(unsigned& v) {
        v = 0;
        for (int i = 0; i < 4; ++i) {
            const char c = peek();
            unsigned d = 0;
            if (c >= '0' && c <= '9') {
                d = static_cast<unsigned>(c - '0');
            } else if (c >= 'a' && c <= 'f') {
                d = static_cast<unsigned>(c - 'a' + 10);
            } else if (c >= 'A' && c <= 'F') {
                d = static_cast<unsigned>(c - 'A' + 10);
            } else {
                return false;
            }
            v = v * 16 + d;
            ++pos_;
        }
        return true;
    }
    bool string(std::string& out) {
        out.clear();
        ++pos_;  // opening quote
        while (pos_ < s_.size()) {
            const unsigned char c = static_cast<unsigned char>(s_[pos_]);
            if (c == '"') {
                ++pos_;
                return true;
            }
            if (c < 0x20) {
                return false;
            }
            if (c != '\\') {
                out += static_cast<char>(c);
                ++pos_;
                continue;
            }
            ++pos_;
            const char e = peek();
            ++pos_;
            switch (e) {
                case '"': out += '"'; break;
                case '\\': out += '\\'; break;
                case '/': out += '/'; break;
                case 'b': out += '\b'; break;
                case 'f': out += '\f'; break;
                case 'n': out += '\n'; break;
                case 'r': out += '\r'; break;
                case 't': out += '\t'; break;
                case 'u': {
                    unsigned cp = 0;
                    if (!hex4(cp)) {
                        return false;
                    }
                    if (cp >= 0xD800 && cp <= 0xDBFF) {
                        unsigned lo = 0;
                        if (peek() != '\\') {
                            return false;
                        }
                        ++pos_;
                        if (peek() != 'u') {
                            return false;
                        }
                        ++pos_;
                        if (!hex4(lo) || lo < 0xDC00 || lo > 0xDFFF) {
                            return false;
                        }
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                    }
                    append_utf8(out, cp);
                    break;
                }
                default:
                    return false;
            }
        }
        return false;
    }
    bool array(Json& out) {
        out.kind = Json::Kind::Array;
        ++pos_;
        skip_ws();
        if (peek() == ']') {
            ++pos_;
            return true;
        }
        while (true) {
            skip_ws();
            Json item;
            if (!value(item)) {
                return false;
            }
            out.items.push_back(std::move(item));
            skip_ws();
            if (peek() == ',') {
                ++pos_;
                continue;
            }
            if (peek() == ']') {
                ++pos_;
                return true;
            }
            return false;
        }
    }
    bool object(Json& out) {
        out.kind = Json::Kind::Object;
        ++pos_;
        skip_ws();
        if (peek() == '}') {
            ++pos_;
            return true;
        }
        while (true) {
            skip_ws();
            if (peek() != '"') {
                return false;
            }
            std::string key;
            if (!string(key)) {
                return false;
            }
            for (const std::string& k : out.member_keys) {
                if (k == key) {
                    return false;  // duplicate key
                }
            }
            skip_ws();
            if (peek() != ':') {
                return false;
            }
            ++pos_;
            skip_ws();
            Json v;
            if (!value(v)) {
                return false;
            }
            out.member_keys.push_back(std::move(key));
            out.member_values.push_back(std::move(v));
            skip_ws();
            if (peek() == ',') {
                ++pos_;
                continue;
            }
            if (peek() == '}') {
                ++pos_;
                return true;
            }
            return false;
        }
    }

    const std::string& s_;
    std::size_t pos_ = 0;
};

Json parse_json(const std::string& text) {
    Json j;
    JsonParser p(text);
    if (!p.parse(j)) {
        throw std::runtime_error("output is not valid JSON");
    }
    return j;
}

Eigen::Matrix4d matrix_of(const Json& j) {
    if (j.items.size() != 4) {
        throw std::runtime_error("matrix needs 4 rows");
    }
    Eigen::Matrix4d m;
    for (int r = 0; r < 4; ++r) {
        const Json& row = j.items[static_cast<std::size_t>(r)];
        if (row.items.size() != 4) {
            throw std::runtime_error("matrix row needs 4 entries");
        }
        for (int c = 0; c < 4; ++c) {
            m(r, c) = row.items[static_cast<std::size_t>(c)].number();
        }
    }
    return m;
}

Eigen::Vector3d vector_of(const Json& j) {
    if (j.items.size() != 3) {
        throw std::runtime_error("vector needs 3 entries");
    }
    return Eigen::Vector3d(j.items[0].number(), j.items[1].number(),
                           j.items[2].number());
}

std::vector<std::string> keys_of(const Json& j) { return j.member_keys; }

using Strings = std::vector<std::string>;

// ---------------------------------------------------------------------------
// Fixture: 5 samples, samples 1 and 4 removed by visibility, 3 inliers
// (sources 0, 2, 3) followed by 2 outliers: scan size 5.
// ---------------------------------------------------------------------------

void must(const scan_to_cad::Status& s) {
    if (!s.is_ok()) {
        throw std::logic_error(s.message());
    }
}

Barycentric bary(double u, double v, double w) {
    Barycentric b;
    b.u = u;
    b.v = v;
    b.w = w;
    return b;
}

struct Fixture {
    ScannerSimulationGroundTruth truth;
    std::size_t scan_point_count = 5;
};

Fixture make_fixture() {
    Fixture f;
    ScannerSimulationGroundTruth& t = f.truth;
    auto& s = t.sample_truth;
    s.seed = 4242;
    s.rng_engine_id = SeededRng::engine_id();
    const Eigen::Matrix3d R =
        Eigen::AngleAxisd(0.6, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    must(RigidTransform::from_rotation_translation(
        R, Eigen::Vector3d(12.5, -7.25, 3.0), 1e-12, s.T_scan_to_cad_true));
    s.T_cad_to_scan_true = s.T_scan_to_cad_true.inverse();

    const std::vector<Eigen::Vector3d> pts = {
        Eigen::Vector3d(1.0, 2.0, 3.0), Eigen::Vector3d(4.0, 5.0, 6.0),
        Eigen::Vector3d(7.0, 8.0, 9.0), Eigen::Vector3d(10.0, 11.0, 12.0),
        Eigen::Vector3d(13.0, 14.0, 15.0)};
    must(PointCloud::from_points(pts, s.nominal_cad.points));
    s.nominal_cad.face_index = {7, 3, 11, 0, 5};
    s.nominal_cad.barycentric = {bary(0.25, 0.5, 0.25),
                                 bary(0.1, 0.2, 1.0 - 0.1 - 0.2),
                                 bary(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
                                 bary(0.7, 0.1, 0.2),
                                 bary(0.5, 0.25, 0.25)};
    s.nominal_cad.seed = 4242;
    s.defected.defected_cad_mm = pts;
    s.defected.displacement_mm = {0.0, -0.25, -0.1, 0.123456789012345678, 0.0};
    s.defected.defect_id = {"", "gone", "pit-1", "id-3", ""};

    t.visible_by_sample = {1, 0, 1, 1, 0};
    const std::size_t sources[3] = {0, 2, 3};
    for (std::size_t src : sources) {
        ScanPointTruth p;
        p.role = ScanPointRole::INLIER;
        p.source_sample_index = src;
        p.realized_noise_mm = Eigen::Vector3d::Zero();
        t.scan_points.push_back(p);
    }
    for (int i = 0; i < 2; ++i) {
        ScanPointTruth p;
        p.role = ScanPointRole::OUTLIER;
        t.scan_points.push_back(p);
    }
    t.realization.sample_count = 5;
    t.realization.visible_count = 3;
    t.realization.removed_by_visibility = 2;
    t.realization.outlier_count = 2;
    t.realization.visible_fraction_by_count = 0.6;
    t.realization.nominal_facing_area_fraction = std::nullopt;
    t.realization.requested_outlier_fraction = 0.4;
    t.realization.realized_outlier_fraction = 0.4;

    t.imperfections.noise_sigma_mm = 0.0;
    t.imperfections.noise_seed = 0;
    t.imperfections.outlier_fraction = 0.4;
    t.imperfections.outlier_seed = 11;
    return f;
}

SimulationManifestInput make_input(const Fixture& f) {
    SimulationManifestInput in;
    in.cad.file_name = "package_box_40x25x10.stl";
    in.cad.file_size_bytes = 1234;
    in.cad.declared_unit = "mm";
    in.cad.vertex_count = 8;
    in.cad.triangle_count = 12;
    in.transform.mode = TransformMode::EXPLICIT;
    in.transform.rotation_tolerance = 2.2e-14;
    in.transform.rotation_attempts = 0;
    in.versions.open3d = "0.19.0";
    in.versions.eigen = "3.4.0";
    in.scan_file_name = "scan.ply";
    in.scan_point_count = f.scan_point_count;
    in.truth = &f.truth;
    return in;
}

std::string csv_of(const Fixture& f) {
    std::string out = "X";
    must(serialize_ground_truth_csv(f.truth, f.scan_point_count, out));
    return out;
}

std::string manifest_of(const SimulationManifestInput& in) {
    std::string out = "X";
    must(serialize_simulation_manifest(in, out));
    return out;
}

const Strings kCsvHeader = {"index",
                            "gt_role",
                            "gt_cad_face",
                            "gt_cad_barycentric_u",
                            "gt_cad_barycentric_v",
                            "gt_cad_barycentric_w",
                            "gt_defect_displacement_mm",
                            "gt_defect_id"};

// ---------------------------------------------------------------------------
// Ground-truth CSV
// ---------------------------------------------------------------------------

TEST(GroundTruthCsvTest, LayoutAndScanToSampleCorrespondence) {
    const Fixture f = make_fixture();
    const std::string csv = csv_of(f);
    EXPECT_EQ(csv.find('\r'), std::string::npos);
    ASSERT_FALSE(csv.empty());
    EXPECT_EQ(csv.back(), '\n');

    const std::vector<std::string> lines = split_lines(csv);
    ASSERT_EQ(lines.size(), 6u);  // header + one row per scan point
    EXPECT_EQ(lines[0],
              "index,gt_role,gt_cad_face,gt_cad_barycentric_u,"
              "gt_cad_barycentric_v,gt_cad_barycentric_w,"
              "gt_defect_displacement_mm,gt_defect_id");
    // Exact text: zero displacement is 0.000000000 (not empty), no defect id.
    EXPECT_EQ(lines[1],
              "0,INLIER,7,0.250000000,0.500000000,0.250000000,0.000000000,");
    // Outliers: every field after the role is zero-length.
    EXPECT_EQ(lines[4], "3,OUTLIER,,,,,,");
    EXPECT_EQ(lines[5], "4,OUTLIER,,,,,,");

    // Scan rows 0..2 map to samples 0, 2, 3 (samples 1 and 4 were removed).
    const auto rows = parse_csv(csv);
    ASSERT_EQ(rows.size(), 6u);
    EXPECT_EQ(rows[0], kCsvHeader);
    const std::size_t sources[3] = {0, 2, 3};
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t k = sources[i];
        const auto& row = rows[i + 1];
        ASSERT_EQ(row.size(), 8u);
        EXPECT_EQ(row[0], std::to_string(i));
        EXPECT_EQ(row[1], "INLIER");
        EXPECT_EQ(row[2], std::to_string(f.truth.sample_truth.nominal_cad.face_index[k]));
        const Barycentric& b = f.truth.sample_truth.nominal_cad.barycentric[k];
        EXPECT_EQ(parse_double(row[3]), b.u);
        EXPECT_EQ(parse_double(row[4]), b.v);
        EXPECT_EQ(parse_double(row[5]), b.w);  // stored w, not recomputed
        EXPECT_EQ(parse_double(row[6]),
                  f.truth.sample_truth.defected.displacement_mm[k]);
        EXPECT_EQ(row[7], f.truth.sample_truth.defected.defect_id[k]);
    }
    for (std::size_t i = 3; i < 5; ++i) {
        ASSERT_EQ(rows[i + 1].size(), 8u);
        EXPECT_EQ(rows[i + 1][0], std::to_string(i));
        EXPECT_EQ(rows[i + 1][1], "OUTLIER");
        for (std::size_t c = 2; c < 8; ++c) {
            EXPECT_TRUE(rows[i + 1][c].empty()) << "row " << i << " col " << c;
        }
    }
}

TEST(GroundTruthCsvTest, DoublesAreFixedNotationAndRoundTripExactly) {
    const double values[] = {0.5,
                             0.1 + 0.2,
                             1e-20,
                             5e-324,
                             1e20,
                             std::numeric_limits<double>::max(),
                             -2.5e-7,
                             -0.0001234};
    for (double v : values) {
        Fixture f = make_fixture();
        f.truth.sample_truth.defected.displacement_mm[0] = v;
        const auto rows = parse_csv(csv_of(f));
        ASSERT_EQ(rows.size(), 6u);
        const std::string& text = rows[1][6];
        EXPECT_EQ(parse_double(text), v) << text;
        EXPECT_EQ(text.find_first_of("eE"), std::string::npos) << text;
        EXPECT_GE(decimals_of(text), 9u) << text;
    }
    // Barycentric coordinates round-trip as well, including the stored w.
    Fixture f = make_fixture();
    f.truth.sample_truth.nominal_cad.barycentric[0] =
        bary(0.1, 0.2, 1.0 - 0.1 - 0.2);
    const auto rows = parse_csv(csv_of(f));
    EXPECT_EQ(parse_double(rows[1][3]), 0.1);
    EXPECT_EQ(parse_double(rows[1][4]), 0.2);
    EXPECT_EQ(parse_double(rows[1][5]), 1.0 - 0.1 - 0.2);
}

TEST(GroundTruthCsvTest, DefectIdQuotingFollowsRfc4180) {
    const std::string ids[] = {"a,b", "a\"b", "\"", ",", "plain-id.1_A",
                               "d\xC3\xA9" "faut"};
    for (const std::string& id : ids) {
        Fixture f = make_fixture();
        f.truth.sample_truth.defected.defect_id[0] = id;
        f.truth.sample_truth.defected.displacement_mm[0] = -0.5;
        const std::string csv = csv_of(f);
        const auto rows = parse_csv(csv);
        ASSERT_EQ(rows.size(), 6u) << id;
        ASSERT_EQ(rows[1].size(), 8u) << id;
        EXPECT_EQ(rows[1][7], id);
        const bool needs_quotes = id.find_first_of(",\"") != std::string::npos;
        const std::string line = split_lines(csv)[1];
        EXPECT_EQ(line.back() == '"', needs_quotes) << line;
    }
    Fixture f = make_fixture();
    f.truth.sample_truth.defected.defect_id[0] = "a\"b";
    EXPECT_NE(csv_of(f).find(",\"a\"\"b\"\n"), std::string::npos);
}

TEST(GroundTruthCsvTest, RejectsControlCharactersAndInvalidUtf8InDefectId) {
    const std::string bad[] = {"a\tb",         "a\x01" "b",  "a\x7f" "b",
                               "\xC3\x28",     "\xFF",        "\xC0\xAF",
                               "\xED\xA0\x80", "\xE2\x82"};
    for (const std::string& id : bad) {
        Fixture f = make_fixture();
        f.truth.sample_truth.defected.defect_id[0] = id;
        f.truth.sample_truth.defected.displacement_mm[0] = -0.5;
        std::string out = "SENTINEL";
        const auto st = serialize_ground_truth_csv(f.truth, f.scan_point_count, out);
        EXPECT_FALSE(st.is_ok()) << "id bytes of length " << id.size();
        EXPECT_EQ(out, "SENTINEL");
    }
}

TEST(GroundTruthCsvTest, RejectsNonFiniteEmittedValues) {
    struct Case {
        const char* name;
        std::function<void(Fixture&)> mutate;
    };
    const Case cases[] = {
        {"displacement NaN",
         [](Fixture& f) { f.truth.sample_truth.defected.displacement_mm[0] = kNaN; }},
        {"displacement inf",
         [](Fixture& f) { f.truth.sample_truth.defected.displacement_mm[2] = kInf; }},
        {"barycentric u NaN",
         [](Fixture& f) { f.truth.sample_truth.nominal_cad.barycentric[0].u = kNaN; }},
        {"barycentric w -inf",
         [](Fixture& f) { f.truth.sample_truth.nominal_cad.barycentric[3].w = -kInf; }},
    };
    for (const Case& c : cases) {
        Fixture f = make_fixture();
        c.mutate(f);
        std::string out = "SENTINEL";
        EXPECT_FALSE(serialize_ground_truth_csv(f.truth, f.scan_point_count, out)
                         .is_ok())
            << c.name;
        EXPECT_EQ(out, "SENTINEL") << c.name;
    }
}

// Inconsistencies shared by both serializers (SPEC §11.4 style accounting):
// nothing may be emitted and the output string stays unchanged.
TEST(RecordsConsistencyTest, BothSerializersRejectInconsistentInput) {
    struct Case {
        const char* name;
        std::function<void(Fixture&)> mutate;
    };
    const std::vector<Eigen::Vector3d> four = {
        Eigen::Vector3d(0.0, 0.0, 0.0), Eigen::Vector3d(1.0, 1.0, 1.0),
        Eigen::Vector3d(2.0, 2.0, 2.0), Eigen::Vector3d(3.0, 3.0, 3.0)};
    const Case cases[] = {
        {"face_index size", [](Fixture& f) { f.truth.sample_truth.nominal_cad.face_index.pop_back(); }},
        {"barycentric size", [](Fixture& f) { f.truth.sample_truth.nominal_cad.barycentric.pop_back(); }},
        {"nominal points size", [&four](Fixture& f) { must(PointCloud::from_points(four, f.truth.sample_truth.nominal_cad.points)); }},
        {"displacement size", [](Fixture& f) { f.truth.sample_truth.defected.displacement_mm.push_back(0.0); }},
        {"defect_id size", [](Fixture& f) { f.truth.sample_truth.defected.defect_id.pop_back(); }},
        {"defected_cad_mm size", [](Fixture& f) { f.truth.sample_truth.defected.defected_cad_mm.pop_back(); }},
        {"visible_by_sample size", [](Fixture& f) { f.truth.visible_by_sample.pop_back(); }},
        {"scan_points size", [](Fixture& f) { f.truth.scan_points.pop_back(); }},
        {"scan_point_count argument", [](Fixture& f) { f.scan_point_count = 6; }},
        {"inlier source out of range", [](Fixture& f) { f.truth.scan_points[0].source_sample_index = 5; }},
        {"inlier source not visible", [](Fixture& f) { f.truth.scan_points[0].source_sample_index = 1; }},
        {"inlier without source", [](Fixture& f) { f.truth.scan_points[0].source_sample_index.reset(); }},
        {"outlier with source", [](Fixture& f) { f.truth.scan_points[3].source_sample_index = 0; }},
        {"visible_count", [](Fixture& f) { f.truth.realization.visible_count = 4; }},
        {"removed_by_visibility", [](Fixture& f) { f.truth.realization.removed_by_visibility = 3; }},
        {"outlier_count", [](Fixture& f) { f.truth.realization.outlier_count = 1; }},
        {"realization sample_count", [](Fixture& f) { f.truth.realization.sample_count = 6; }},
        {"outlier before inlier", [](Fixture& f) { std::swap(f.truth.scan_points[2], f.truth.scan_points[3]); }},
        {"role counts", [](Fixture& f) {
             f.truth.scan_points[2].role = ScanPointRole::OUTLIER;
             f.truth.scan_points[2].source_sample_index.reset();
         }},
    };
    for (const Case& c : cases) {
        Fixture f = make_fixture();
        c.mutate(f);
        std::string csv = "SENTINEL";
        EXPECT_FALSE(
            serialize_ground_truth_csv(f.truth, f.scan_point_count, csv).is_ok())
            << "csv: " << c.name;
        EXPECT_EQ(csv, "SENTINEL") << "csv: " << c.name;

        const SimulationManifestInput in = make_input(f);
        std::string json = "SENTINEL";
        EXPECT_FALSE(serialize_simulation_manifest(in, json).is_ok())
            << "manifest: " << c.name;
        EXPECT_EQ(json, "SENTINEL") << "manifest: " << c.name;
    }
}

// ---------------------------------------------------------------------------
// Simulation manifest
// ---------------------------------------------------------------------------

TEST(SimulationManifestTest, ExplicitTransformDisabledVisibilityLayout) {
    const Fixture f = make_fixture();
    const SimulationManifestInput in = make_input(f);
    const std::string text = manifest_of(in);

    EXPECT_EQ(text.rfind("{\n  \"schema_version\"", 0), 0u);
    EXPECT_EQ(text.substr(text.size() - 2), "}\n");
    EXPECT_EQ(text.find('\r'), std::string::npos);
    EXPECT_EQ(manifest_of(in), text);  // deterministic

    const Json j = parse_json(text);
    EXPECT_EQ(keys_of(j),
              (Strings{"schema_version", "units", "cad", "scan", "random",
                       "transform", "generation", "visibility", "noise",
                       "outliers", "defects", "simulation_log", "versions"}));
    EXPECT_EQ(j.at("schema_version").text, "1");
    EXPECT_EQ(keys_of(j.at("units")), (Strings{"length", "angle"}));
    EXPECT_EQ(j.at("units").at("length").text, "mm");
    EXPECT_EQ(j.at("units").at("angle").text, "rad");

    const Json& cad = j.at("cad");
    EXPECT_EQ(keys_of(cad), (Strings{"file_name", "file_size_bytes",
                                     "declared_unit", "vertex_count",
                                     "triangle_count"}));
    EXPECT_EQ(cad.at("file_name").text, "package_box_40x25x10.stl");
    EXPECT_EQ(cad.at("file_size_bytes").text, "1234");
    EXPECT_EQ(cad.at("declared_unit").text, "mm");
    EXPECT_EQ(cad.at("vertex_count").text, "8");
    EXPECT_EQ(cad.at("triangle_count").text, "12");
    EXPECT_EQ(keys_of(j.at("scan")), (Strings{"file_name", "point_count"}));
    EXPECT_EQ(j.at("scan").at("file_name").text, "scan.ply");
    EXPECT_EQ(j.at("scan").at("point_count").text, "5");

    // Random streams: sampling and outlier active, noise and transform not.
    const Json& rnd = j.at("random");
    EXPECT_EQ(keys_of(rnd),
              (Strings{"engine", "seed", "transform_seed", "noise_seed",
                       "outlier_seed", "active_streams"}));
    EXPECT_EQ(rnd.at("engine").text, SeededRng::engine_id());
    EXPECT_EQ(rnd.at("seed").text, "4242");
    EXPECT_TRUE(rnd.at("transform_seed").is_null());
    EXPECT_TRUE(rnd.at("noise_seed").is_null());
    EXPECT_EQ(rnd.at("outlier_seed").text, "11");
    Strings active;
    for (const Json& s : rnd.at("active_streams").items) {
        active.push_back(s.text);
    }
    EXPECT_EQ(active, (Strings{"sampling", "outlier"}));

    // Transform: provenance fields are null in EXPLICIT mode; the matrices
    // come from the truth object and round-trip exactly.
    const Json& tr = j.at("transform");
    EXPECT_EQ(keys_of(tr),
              (Strings{"source", "rotation_tolerance", "theta_max_rad",
                       "t_max_mm", "max_rotation_attempts",
                       "rotation_attempts", "T_scan_to_cad_true",
                       "T_cad_to_scan_true"}));
    EXPECT_EQ(tr.at("source").text, "EXPLICIT");
    EXPECT_EQ(tr.at("rotation_tolerance").number(), 2.2e-14);
    EXPECT_TRUE(tr.at("theta_max_rad").is_null());
    EXPECT_TRUE(tr.at("t_max_mm").is_null());
    EXPECT_TRUE(tr.at("max_rotation_attempts").is_null());
    EXPECT_TRUE(tr.at("rotation_attempts").is_null());
    EXPECT_TRUE(matrix_of(tr.at("T_scan_to_cad_true")) ==
                f.truth.sample_truth.T_scan_to_cad_true.homogeneous());
    EXPECT_TRUE(matrix_of(tr.at("T_cad_to_scan_true")) ==
                f.truth.sample_truth.T_cad_to_scan_true.homogeneous());

    EXPECT_EQ(j.at("generation").at("sample_count").text, "5");

    // Disabled visibility: the mode only, no NaN sentinels.
    const Json& vis = j.at("visibility");
    EXPECT_EQ(keys_of(vis), (Strings{"mode"}));
    EXPECT_EQ(vis.at("mode").text, "DISABLED");

    EXPECT_EQ(j.at("noise").at("sigma_mm").number(), 0.0);
    EXPECT_EQ(j.at("outliers").at("fraction").number(), 0.4);
    EXPECT_EQ(j.at("defects").kind, Json::Kind::Array);
    EXPECT_TRUE(j.at("defects").items.empty());

    const Json& log = j.at("simulation_log");
    EXPECT_EQ(keys_of(log),
              (Strings{"sample_count", "visible_count", "removed_by_visibility",
                       "outlier_count", "scan_point_count",
                       "visible_fraction_by_count", "requested_outlier_fraction",
                       "realized_outlier_fraction",
                       "nominal_facing_area_fraction"}));
    EXPECT_EQ(log.at("sample_count").text, "5");
    EXPECT_EQ(log.at("visible_count").text, "3");
    EXPECT_EQ(log.at("removed_by_visibility").text, "2");
    EXPECT_EQ(log.at("outlier_count").text, "2");
    EXPECT_EQ(log.at("scan_point_count").text, "5");
    EXPECT_EQ(log.at("visible_fraction_by_count").number(), 0.6);
    EXPECT_EQ(log.at("requested_outlier_fraction").number(), 0.4);
    EXPECT_EQ(log.at("realized_outlier_fraction").number(), 0.4);
    EXPECT_TRUE(log.at("nominal_facing_area_fraction").is_null());

    EXPECT_EQ(keys_of(j.at("versions")), (Strings{"open3d", "eigen"}));
    EXPECT_EQ(j.at("versions").at("open3d").text, "0.19.0");
    EXPECT_EQ(j.at("versions").at("eigen").text, "3.4.0");
}

TEST(SimulationManifestTest, SampledTransformAndUint64SeedsAreExact) {
    Fixture f = make_fixture();
    f.truth.sample_truth.seed = 18446744073709551615ULL;           // 2^64 - 1
    f.truth.imperfections.noise_sigma_mm = 0.05;
    f.truth.imperfections.noise_seed = 18446744073709551614ULL;
    f.truth.imperfections.outlier_seed = 9007199254740993ULL;      // 2^53 + 1
    SimulationManifestInput in = make_input(f);
    in.transform.mode = TransformMode::SAMPLED;
    in.transform.sampling.seed = 12345678901234567890ULL;
    in.transform.sampling.theta_max_rad = 0.4;
    in.transform.sampling.t_max_mm = 5.5;
    in.transform.sampling.max_rotation_attempts = 10000;
    in.transform.rotation_attempts = 9;

    const Json j = parse_json(manifest_of(in));
    const Json& rnd = j.at("random");
    EXPECT_EQ(rnd.at("seed").text, "18446744073709551615");
    EXPECT_EQ(rnd.at("transform_seed").text, "12345678901234567890");
    EXPECT_EQ(rnd.at("noise_seed").text, "18446744073709551614");
    EXPECT_EQ(rnd.at("outlier_seed").text, "9007199254740993");
    Strings active;
    for (const Json& s : rnd.at("active_streams").items) {
        active.push_back(s.text);
    }
    EXPECT_EQ(active, (Strings{"sampling", "transform", "noise", "outlier"}));

    const Json& tr = j.at("transform");
    EXPECT_EQ(tr.at("source").text, "SAMPLED");
    EXPECT_EQ(tr.at("theta_max_rad").number(), 0.4);
    EXPECT_EQ(tr.at("t_max_mm").number(), 5.5);
    EXPECT_EQ(tr.at("max_rotation_attempts").text, "10000");
    EXPECT_EQ(tr.at("rotation_attempts").text, "9");
    EXPECT_EQ(j.at("noise").at("sigma_mm").number(), 0.05);
}

TEST(SimulationManifestTest, VisibilityFieldsFollowTheMode) {
    {
        Fixture f = make_fixture();
        auto& v = f.truth.imperfections.visibility;
        v.mode = VisibilityMode::VIEW_DIRECTION;
        v.view_direction_scan = Eigen::Vector3d(0.0, 0.0, -1.0);
        v.grazing_tolerance = 0.125;
        f.truth.realization.nominal_facing_area_fraction = 0.25;
        const Json j = parse_json(manifest_of(make_input(f)));
        const Json& vis = j.at("visibility");
        EXPECT_EQ(keys_of(vis), (Strings{"mode", "view_direction_scan",
                                         "grazing_tolerance"}));
        EXPECT_EQ(vis.at("mode").text, "VIEW_DIRECTION");
        EXPECT_TRUE(vector_of(vis.at("view_direction_scan")) ==
                    Eigen::Vector3d(0.0, 0.0, -1.0));
        EXPECT_EQ(vis.at("grazing_tolerance").number(), 0.125);
        EXPECT_EQ(
            j.at("simulation_log").at("nominal_facing_area_fraction").number(),
            0.25);
    }
    {
        Fixture f = make_fixture();
        auto& v = f.truth.imperfections.visibility;
        v.mode = VisibilityMode::CONE;
        v.cone_apex_mm = Eigen::Vector3d(1.0, 2.0, 3.0);
        v.cone_axis_scan = Eigen::Vector3d(0.0, 0.0, 1.0);
        v.cone_half_angle_rad = 0.75;
        v.grazing_tolerance = 0.0625;
        const Json j = parse_json(manifest_of(make_input(f)));
        const Json& vis = j.at("visibility");
        EXPECT_EQ(keys_of(vis),
                  (Strings{"mode", "cone_apex_mm", "cone_axis_scan",
                           "cone_half_angle_rad", "grazing_tolerance"}));
        EXPECT_EQ(vis.at("mode").text, "CONE");
        EXPECT_TRUE(vector_of(vis.at("cone_apex_mm")) ==
                    Eigen::Vector3d(1.0, 2.0, 3.0));
        EXPECT_TRUE(vector_of(vis.at("cone_axis_scan")) ==
                    Eigen::Vector3d(0.0, 0.0, 1.0));
        EXPECT_EQ(vis.at("cone_half_angle_rad").number(), 0.75);
        EXPECT_EQ(vis.at("grazing_tolerance").number(), 0.0625);
        EXPECT_TRUE(j.at("simulation_log")
                        .at("nominal_facing_area_fraction")
                        .is_null());
    }
}

TEST(SimulationManifestTest, DefectParametersAreRecordedPerProfile) {
    Fixture f = make_fixture();
    DefectSpec g;
    g.id = "bump-1";
    g.centre_face = 3;
    g.centre_barycentric = bary(0.25, 0.25, 0.5);
    g.profile = DefectProfile::GAUSSIAN;
    g.amplitude_mm = 0.5;
    g.support_radius_mm = 5.0;
    g.sigma_mm = 2.0;
    g.coplanarity_angle_tolerance_rad = 1e-6;
    g.coplanarity_distance_tolerance_mm = 1e-9;
    DefectSpec p = g;
    p.id = "pocket-2";
    p.centre_face = 2;
    p.centre_barycentric = bary(0.25, 0.5, 0.25);
    p.profile = DefectProfile::FLAT_POCKET;
    p.amplitude_mm = -0.3;
    p.sigma_mm = 3.0;  // ignored for FLAT_POCKET: must not be recorded
    f.truth.sample_truth.defects = {g, p};

    const Json j = parse_json(manifest_of(make_input(f)));
    const Json& defects = j.at("defects");
    ASSERT_EQ(defects.items.size(), 2u);

    const Json& d0 = defects.items[0];
    EXPECT_EQ(keys_of(d0),
              (Strings{"id", "centre_face", "centre_barycentric", "profile",
                       "amplitude_mm", "support_radius_mm", "sigma_mm",
                       "coplanarity_angle_tolerance_rad",
                       "coplanarity_distance_tolerance_mm"}));
    EXPECT_EQ(d0.at("id").text, "bump-1");
    EXPECT_EQ(d0.at("centre_face").text, "3");
    EXPECT_TRUE(vector_of(d0.at("centre_barycentric")) ==
                Eigen::Vector3d(0.25, 0.25, 0.5));
    EXPECT_EQ(d0.at("profile").text, "GAUSSIAN");
    EXPECT_EQ(d0.at("amplitude_mm").number(), 0.5);
    EXPECT_EQ(d0.at("support_radius_mm").number(), 5.0);
    EXPECT_EQ(d0.at("sigma_mm").number(), 2.0);
    EXPECT_EQ(d0.at("coplanarity_angle_tolerance_rad").number(), 1e-6);
    EXPECT_EQ(d0.at("coplanarity_distance_tolerance_mm").number(), 1e-9);

    const Json& d1 = defects.items[1];
    EXPECT_EQ(keys_of(d1),
              (Strings{"id", "centre_face", "centre_barycentric", "profile",
                       "amplitude_mm", "support_radius_mm",
                       "coplanarity_angle_tolerance_rad",
                       "coplanarity_distance_tolerance_mm"}));
    EXPECT_EQ(d1.at("id").text, "pocket-2");
    EXPECT_EQ(d1.at("profile").text, "FLAT_POCKET");
    EXPECT_EQ(d1.at("amplitude_mm").number(), -0.3);
}

TEST(SimulationManifestTest, StringsAreEscapedAndInvalidUtf8IsRejected) {
    const Fixture f = make_fixture();
    SimulationManifestInput in = make_input(f);
    in.cad.file_name = std::string("we\"ird\\na\tme\x01_\xC3\xA9.stl");
    const std::string text = manifest_of(in);
    for (char c : text) {
        // Only the structural LF may be a raw control character.
        EXPECT_TRUE(static_cast<unsigned char>(c) >= 0x20 || c == '\n');
    }
    EXPECT_EQ(parse_json(text).at("cad").at("file_name").text,
              in.cad.file_name);

    const std::string bad[] = {"\xC3\x28", "\xFF", "\xC0\xAF", "\xED\xA0\x80"};
    for (const std::string& name : bad) {
        in.cad.file_name = name;
        std::string out = "SENTINEL";
        EXPECT_FALSE(serialize_simulation_manifest(in, out).is_ok());
        EXPECT_EQ(out, "SENTINEL");
    }
}

TEST(SimulationManifestTest, RejectsNonFiniteEmittedValues) {
    struct Case {
        const char* name;
        std::function<void(Fixture&, SimulationManifestInput&)> mutate;
    };
    const Case cases[] = {
        {"noise sigma NaN",
         [](Fixture& f, SimulationManifestInput&) { f.truth.imperfections.noise_sigma_mm = kNaN; }},
        {"outlier fraction inf",
         [](Fixture& f, SimulationManifestInput&) { f.truth.imperfections.outlier_fraction = kInf; }},
        {"visible fraction NaN",
         [](Fixture& f, SimulationManifestInput&) { f.truth.realization.visible_fraction_by_count = kNaN; }},
        {"realized outlier fraction NaN",
         [](Fixture& f, SimulationManifestInput&) { f.truth.realization.realized_outlier_fraction = kNaN; }},
        {"rotation tolerance NaN",
         [](Fixture&, SimulationManifestInput& in) { in.transform.rotation_tolerance = kNaN; }},
        {"theta_max NaN (sampled)",
         [](Fixture&, SimulationManifestInput& in) {
             in.transform.mode = TransformMode::SAMPLED;
             in.transform.sampling.theta_max_rad = kNaN;
             in.transform.sampling.t_max_mm = 1.0;
             in.transform.sampling.max_rotation_attempts = 10;
         }},
        {"view direction inf",
         [](Fixture& f, SimulationManifestInput&) {
             auto& v = f.truth.imperfections.visibility;
             v.mode = VisibilityMode::VIEW_DIRECTION;
             v.view_direction_scan = Eigen::Vector3d(0.0, kInf, -1.0);
             v.grazing_tolerance = 0.1;
         }},
        {"cone half angle NaN (default sentinel)",
         [](Fixture& f, SimulationManifestInput&) {
             auto& v = f.truth.imperfections.visibility;
             v.mode = VisibilityMode::CONE;
             v.cone_apex_mm = Eigen::Vector3d::Zero();
             v.cone_axis_scan = Eigen::Vector3d::UnitZ();
             v.grazing_tolerance = 0.1;  // cone_half_angle_rad stays NaN
         }},
    };
    for (const Case& c : cases) {
        Fixture f = make_fixture();
        SimulationManifestInput in = make_input(f);
        c.mutate(f, in);
        std::string out = "SENTINEL";
        EXPECT_FALSE(serialize_simulation_manifest(in, out).is_ok()) << c.name;
        EXPECT_EQ(out, "SENTINEL") << c.name;
    }
}

}  // namespace
