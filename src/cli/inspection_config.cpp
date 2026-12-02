#include "cli/inspection_config.hpp"

#include <cmath>
#include <limits>
#include <set>
#include <utility>

#include "io/json_reader.hpp"

namespace scan_to_cad {

namespace {

using Type = JsonValue::Type;

enum class Num { Any, Positive, NonNegative, ZeroToOneHalfOpen /*[0,1)*/, UnitFractionPositive /*(0,1]*/ };

// Accumulates the first error; every accessor is a no-op once an error exists.
struct Reader {
    std::string error;
    bool ok() const { return error.empty(); }
    void fail(const std::string& path, const JsonValue* at, const std::string& why) {
        if (!ok()) return;
        error = "configuration field '" + path + "': " + why;
        if (at != nullptr) {
            error += " (line " + std::to_string(at->line) + ", column " +
                     std::to_string(at->column) + ")";
        }
    }
};

// One JSON object whose members are consumed explicitly; leftovers are unknown.
class Obj {
public:
    Obj(Reader& r, const JsonValue* v, std::string path) : r_(r), v_(v), path_(std::move(path)) {
        if (v_ == nullptr || v_->type != Type::Object) {
            r_.fail(path_, v_, "must be an object");
            v_ = nullptr;
        }
    }

    bool valid() const { return v_ != nullptr && r_.ok(); }
    std::string child_path(const std::string& key) const {
        return path_.empty() ? key : path_ + "." + key;
    }

    // Marks `key` as known and returns it, or nullptr when absent.
    const JsonValue* take(const std::string& key) {
        if (!valid()) return nullptr;
        used_.insert(key);
        return v_->find(key);
    }
    const JsonValue* require(const std::string& key) {
        const JsonValue* f = take(key);
        if (valid() && f == nullptr) r_.fail(child_path(key), v_, "required field is missing");
        return f;
    }

    // Reports the first member that was never taken.
    void finish() {
        if (!valid()) return;
        for (const auto& m : v_->members) {
            if (used_.count(m.first) == 0) {
                r_.fail(child_path(m.first), &m.second, "unknown field");
                return;
            }
        }
    }

    Obj sub(const std::string& key, bool required = true) {
        const JsonValue* f = required ? require(key) : take(key);
        if (f == nullptr) return Obj(r_, nullptr, child_path(key), true);
        return Obj(r_, f, child_path(key));
    }

    bool has(const std::string& key) const { return v_ != nullptr && v_->find(key) != nullptr; }

    double num(const std::string& key, Num c, bool required = true) {
        const JsonValue* f = required ? require(key) : take(key);
        return num_of(f, key, c);
    }
    std::optional<double> opt_num(const std::string& key, Num c) {
        const JsonValue* f = take(key);
        if (f == nullptr) return std::nullopt;
        return num_of(f, key, c);
    }
    std::uint64_t count(const std::string& key, std::uint64_t min, std::uint64_t max) {
        const JsonValue* f = require(key);
        if (f == nullptr || !valid()) return 0;
        std::uint64_t v = 0;
        if (f->type != Type::Number || !json_as_u64(*f, v)) {
            r_.fail(child_path(key), f, "must be a non-negative integer (no sign, fraction or exponent)");
            return 0;
        }
        if (v < min || v > max) {
            r_.fail(child_path(key), f, "value " + f->text + " is outside the range [" +
                                            std::to_string(min) + ", " + std::to_string(max) + "]");
            return 0;
        }
        return v;
    }
    std::string str(const std::string& key) {
        const JsonValue* f = require(key);
        if (f == nullptr || !valid()) return {};
        if (f->type != Type::String) {
            r_.fail(child_path(key), f, "must be a string");
            return {};
        }
        return f->text;
    }
    bool vec3(const std::string& key, Eigen::Vector3d& out) {
        const JsonValue* f = require(key);
        if (f == nullptr || !valid()) return false;
        if (f->type != Type::Array || f->items.size() != 3) {
            r_.fail(child_path(key), f, "must be an array of exactly three numbers");
            return false;
        }
        for (int i = 0; i < 3; ++i) {
            double d = 0.0;
            if (!json_as_double(f->items[static_cast<std::size_t>(i)], d)) {
                r_.fail(child_path(key), &f->items[static_cast<std::size_t>(i)],
                        "elements must be finite numbers");
                return false;
            }
            out[i] = d;
        }
        return true;
    }

private:
    Obj(Reader& r, const JsonValue* v, std::string path, bool /*absent*/)
        : r_(r), v_(v), path_(std::move(path)) {}

    double num_of(const JsonValue* f, const std::string& key, Num c) {
        if (f == nullptr || !valid()) return 0.0;
        double d = 0.0;
        if (f->type != Type::Number || !json_as_double(*f, d)) {
            r_.fail(child_path(key), f, "must be a finite number");
            return 0.0;
        }
        bool good = true;
        const char* want = "";
        switch (c) {
            case Num::Any: break;
            case Num::Positive: good = d > 0.0; want = "must be > 0"; break;
            case Num::NonNegative: good = d >= 0.0; want = "must be >= 0"; break;
            case Num::ZeroToOneHalfOpen: good = d >= 0.0 && d < 1.0; want = "must be in [0, 1)"; break;
            case Num::UnitFractionPositive: good = d > 0.0 && d <= 1.0; want = "must be in (0, 1]"; break;
        }
        if (!good) r_.fail(child_path(key), f, want);
        return d;
    }

    Reader& r_;
    const JsonValue* v_;
    std::string path_;
    std::set<std::string> used_;
};

constexpr std::uint64_t kIntMax = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
constexpr std::uint64_t kSizeMax = static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max());

bool parse_unit(const std::string& s, LengthUnit& out) {
    if (s == "mm") { out = LengthUnit::Millimetre; return true; }
    if (s == "cm") { out = LengthUnit::Centimetre; return true; }
    if (s == "m") { out = LengthUnit::Metre; return true; }
    if (s == "um") { out = LengthUnit::Micrometre; return true; }
    if (s == "in") { out = LengthUnit::Inch; return true; }
    return false;
}

void read_kabsch(Obj o, registration::KabschParameters& k) {
    k.tau_rel = o.num("tau_rel", Num::ZeroToOneHalfOpen);
    k.tau_abs = o.num("tau_abs", Num::NonNegative);
    k.rotation_tolerance = o.num("rotation_tolerance", Num::NonNegative);
    k.coordinate_scale_mm = 0.0;  // derived by the workflow (SPEC §8.3)
    o.finish();
}

void read_registration(Reader& r, Obj o, registration::AutoRegistrationParameters& p) {
    using registration::LocalRefinementMethod;
    const std::string method = o.str("method");
    bool known = false;
    for (const LocalRefinementMethod m :
         {LocalRefinementMethod::EigenPointToPoint, LocalRefinementMethod::Open3dPointToPoint,
          LocalRefinementMethod::Open3dPointToPlane,
          LocalRefinementMethod::EigenTrimmedPointToPoint}) {
        if (method == registration::local_refinement_method_name(m)) {
            p.method = m;
            known = true;
        }
    }
    if (o.valid() && !known) {
        r.fail(o.child_path("method"), nullptr,
               "unsupported method '" + method +
                   "' (eigen_point_to_point, open3d_point_to_point, open3d_point_to_plane, "
                   "eigen_trimmed_point_to_point)");
    }
    const double voxel = o.num("voxel_size_mm", Num::Positive);
    p.preprocessing.voxel_size_mm = voxel;
    p.global.voxel_size_mm = voxel;
    p.global.seed = static_cast<std::uint32_t>(
        o.count("ransac_seed", 0, std::numeric_limits<std::uint32_t>::max()));

    {
        Obj pre = o.sub("preprocessing");
        auto& q = p.preprocessing;
        q.normal_radius_factor = pre.num("normal_radius_factor", Num::Positive);
        q.normal_max_nn = static_cast<std::size_t>(pre.count("normal_max_nn", 3, kIntMax));
        q.fpfh_radius_factor = pre.num("fpfh_radius_factor", Num::Positive);
        q.fpfh_max_nn = static_cast<std::size_t>(pre.count("fpfh_max_nn", 3, kIntMax));
        q.normal_radius_override_mm = pre.opt_num("normal_radius_override_mm", Num::Positive);
        q.fpfh_radius_override_mm = pre.opt_num("fpfh_radius_override_mm", Num::Positive);
        q.min_downsampled_points =
            static_cast<std::size_t>(pre.count("min_downsampled_points", 0, kSizeMax));
        q.rank_relative_tolerance = pre.num("rank_relative_tolerance", Num::ZeroToOneHalfOpen);
        q.rank_absolute_tolerance = pre.num("rank_absolute_tolerance", Num::NonNegative);
        q.orientation_ambiguity_abs_cos = pre.num("orientation_ambiguity_abs_cos", Num::Any);
        // SPEC §8.1: present enables the registration-only support exclusion; cap in [0, 1).
        q.max_unsupported_exclusion_fraction =
            pre.opt_num("max_unsupported_exclusion_fraction", Num::ZeroToOneHalfOpen);
        pre.finish();
    }
    {
        Obj g = o.sub("global");
        auto& q = p.global;
        q.ransac_distance_factor = g.num("ransac_distance_factor", Num::Positive);
        q.evaluation_distance_factor = g.num("evaluation_distance_factor", Num::Positive);
        q.ransac_distance_override_mm = g.opt_num("ransac_distance_override_mm", Num::Positive);
        q.evaluation_distance_override_mm =
            g.opt_num("evaluation_distance_override_mm", Num::Positive);
        q.edge_length_similarity = g.num("edge_length_similarity", Num::Any);
        q.sample_size = static_cast<std::size_t>(g.count("sample_size", 0, kSizeMax));
        q.max_iterations = static_cast<std::size_t>(g.count("max_iterations", 0, kSizeMax));
        q.confidence = g.num("confidence", Num::Any);
        q.min_mutual_correspondences =
            static_cast<std::size_t>(g.count("min_mutual_correspondences", 0, kSizeMax));
        read_kabsch(g.sub("kabsch"), q.kabsch);
        q.min_geometric_correspondences =
            static_cast<std::size_t>(g.count("min_geometric_correspondences", 0, kSizeMax));
        q.min_fitness = g.num("min_fitness", Num::Any);
        q.max_inlier_rmse_mm = g.num("max_inlier_rmse_mm", Num::NonNegative);
        g.finish();
    }
    {
        Obj i = o.sub("icp");
        auto& q = p.icp;
        {
            Obj c = i.sub("correspondence");
            q.correspondence.max_distance_mm = c.num("max_distance_mm", Num::Positive);
            q.correspondence.min_correspondences =
                static_cast<std::size_t>(c.count("min_correspondences", 0, kSizeMax));
            c.finish();
        }
        read_kabsch(i.sub("kabsch"), q.kabsch);
        q.max_iterations = static_cast<std::size_t>(i.count("max_iterations", 0, kSizeMax));
        q.rotation_threshold_rad = i.num("rotation_threshold_rad", Num::NonNegative);
        q.translation_threshold_mm = i.num("translation_threshold_mm", Num::NonNegative);
        q.min_fitness = i.num("min_fitness", Num::Any);
        q.max_inlier_rmse_mm = i.num("max_inlier_rmse_mm", Num::NonNegative);
        q.rmse_increase_tolerance_mm = i.num("rmse_increase_tolerance_mm", Num::NonNegative);
        q.max_translation_from_initial_mm =
            i.num("max_translation_from_initial_mm", Num::NonNegative);
        q.max_rotation_from_initial_rad = i.num("max_rotation_from_initial_rad", Num::NonNegative);
        i.finish();
    }

    // Method-specific blocks: present if and only if the method uses them.
    const bool trimmed = known && p.method == LocalRefinementMethod::EigenTrimmedPointToPoint;
    const bool plane = known && p.method == LocalRefinementMethod::Open3dPointToPlane;
    if (o.valid() && !trimmed && o.has("trimmed")) {
        r.fail(o.child_path("trimmed"), nullptr, "is accepted only for method eigen_trimmed_point_to_point");
    }
    if (o.valid() && !plane && o.has("point_to_plane")) {
        r.fail(o.child_path("point_to_plane"), nullptr, "is accepted only for method open3d_point_to_plane");
    }
    p.trimmed.reset();
    p.point_to_plane.reset();
    if (trimmed) {
        Obj t = o.sub("trimmed");
        registration::TrimmedSettings ts{};
        ts.retained_fraction = t.num("retained_fraction", Num::UnitFractionPositive);
        ts.min_retained_correspondences =
            static_cast<std::size_t>(t.count("min_retained_correspondences", 0, kSizeMax));
        t.finish();
        p.trimmed = ts;
    }
    if (plane) {
        Obj pl = o.sub("point_to_plane");
        registration::PointToPlaneSettings ps{};
        {
            Obj n = pl.sub("target_normals");
            ps.target_normals.radius_mm = n.num("radius_mm", Num::Positive);
            ps.target_normals.max_nn = static_cast<std::size_t>(n.count("max_nn", 3, kIntMax));
            ps.target_normals.rank_relative_tolerance =
                n.num("rank_relative_tolerance", Num::ZeroToOneHalfOpen);
            ps.target_normals.rank_absolute_tolerance =
                n.num("rank_absolute_tolerance", Num::NonNegative);
            n.finish();
        }
        {
            Obj ob = pl.sub("observability");
            ps.observability.tau_rel = ob.num("tau_rel", Num::ZeroToOneHalfOpen);
            ps.observability.tau_abs = ob.num("tau_abs", Num::NonNegative);
            ob.finish();
        }
        pl.finish();
        p.point_to_plane = ps;
    }
    o.finish();
}

}  // namespace

namespace {

Status from_document(const JsonValue& doc, InspectionConfig& out) {
    Reader r;
    InspectionConfig c{};
    Obj root(r, &doc, "");
    {
        const JsonValue* v = root.require("schema_version");
        std::uint64_t ver = 0;
        if (v != nullptr && root.valid()) {
            if (v->type != Type::Number || !json_as_u64(*v, ver)) {
                r.fail("schema_version", v, "must be a non-negative integer");
            } else if (ver != kInspectionConfigSchemaVersion) {
                r.fail("schema_version", v, "unsupported schema version " + v->text +
                                                " (supported: " +
                                                std::to_string(kInspectionConfigSchemaVersion) + ")");
            }
        }
    }
    c.component_id = root.str("component_id");
    if (r.ok() && c.component_id.empty()) r.fail("component_id", nullptr, "must not be empty");

    {
        Obj u = root.sub("units");
        // SPEC §4.1: the CAD unit is optional and defaults to mm.
        c.cad_unit = LengthUnit::Millimetre;
        if (u.has("cad")) {
            const std::string t = u.str("cad");
            if (r.ok() && !parse_unit(t, c.cad_unit)) {
                r.fail("units.cad", nullptr, "unsupported unit '" + t + "' (mm, cm, m, um, in)");
            }
        }
        const std::string t = u.str("scan");  // always explicit (SPEC §4.2)
        if (r.ok() && !parse_unit(t, c.scan_unit)) {
            r.fail("units.scan", nullptr, "unsupported unit '" + t + "' (mm, cm, m, um, in)");
        }
        // SPEC §17: the action of the unit plausibility check is optional;
        // absent means WARN.
        c.unit_mismatch_action = UnitMismatchAction::Warn;
        if (u.has("on_suspected_mismatch")) {
            const std::string a = u.str("on_suspected_mismatch");
            if (r.ok()) {
                if (a == "WARN") c.unit_mismatch_action = UnitMismatchAction::Warn;
                else if (a == "ABORT") c.unit_mismatch_action = UnitMismatchAction::Abort;
                else r.fail("units.on_suspected_mismatch", nullptr, "must be \"WARN\" or \"ABORT\"");
            }
        }
        u.finish();
    }
    {
        const std::string src = root.str("scan_source");
        if (r.ok()) {
            if (src == "REAL") c.scan_source = PointSource::Real;
            else if (src == "SYNTHETIC") c.scan_source = PointSource::Synthetic;
            else r.fail("scan_source", nullptr, "must be \"REAL\" or \"SYNTHETIC\"");
        }
    }
    {
        Obj t = root.sub("tolerance");
        const double tm = t.num("t_minus_mm", Num::NonNegative);
        const double tp = t.num("t_plus_mm", Num::NonNegative);
        t.finish();
        if (r.ok()) {
            const Status bs = ToleranceBand::create(tm, tp, c.band);
            if (!bs.is_ok()) r.fail("tolerance", nullptr, bs.message());
        }
    }
    if (root.has("roi")) {
        Obj ro = root.sub("roi", false);
        Eigen::Vector3d mn = Eigen::Vector3d::Zero(), mx = Eigen::Vector3d::Zero();
        const bool a = ro.vec3("min_mm", mn);
        const bool b = ro.vec3("max_mm", mx);
        ro.finish();
        if (r.ok() && a && b) {
            InspectionRegion region;
            const Status rs = InspectionRegion::create(mn, mx, region);
            if (!rs.is_ok()) r.fail("roi", nullptr, rs.message());
            else c.region = region;
        }
    } else {
        root.take("roi");
    }
    {
        Obj d = root.sub("defects");
        c.grouping.cluster_radius_mm = d.num("cluster_radius_mm", Num::Positive);
        c.grouping.min_region_points =
            static_cast<std::size_t>(d.count("min_region_points", 1, kSizeMax));
        d.finish();
    }
    {
        Obj cv = root.sub("coverage");
        c.coverage.reference_sample_count =
            static_cast<std::size_t>(cv.count("reference_sample_count", 1, kSizeMax));
        c.coverage.sampling_seed = cv.count("sampling_seed", 0, std::numeric_limits<std::uint64_t>::max());
        c.coverage.support_radius_mm = cv.num("support_radius_mm", Num::Positive);
        c.coverage.min_support_points =
            static_cast<std::size_t>(cv.count("min_support_points", 1, kSizeMax));
        c.coverage.min_coverage_fraction = cv.num("min_coverage_fraction", Num::UnitFractionPositive);
        cv.finish();
    }
    {
        Obj cs = root.sub("cad_sampling");
        c.cad_sample_count = static_cast<std::size_t>(cs.count("sample_count", 1, kSizeMax));
        c.cad_sample_seed = cs.count("seed", 0, std::numeric_limits<std::uint64_t>::max());
        cs.finish();
    }
    {
        Obj op = root.sub("output");
        c.heatmap_range_mm = op.num("heatmap_range_mm", Num::Positive);
        op.finish();
    }
    if (root.has("outlier_diagnostics")) {
        // SPEC §11.5: optional; presence enables the non-authoritative diagnostics.
        Obj od = root.sub("outlier_diagnostics");
        c.outlier_radius_mm = od.num("radius_mm", Num::Positive);
        od.finish();
    }
    read_registration(r, root.sub("registration"), c.registration);
    root.finish();

    if (!r.ok()) return Status::error(r.error);
    out = std::move(c);
    return Status::ok();
}

}  // namespace

Status parse_inspection_config(const std::string& json_text, InspectionConfig& out) {
    JsonValue doc;
    const Status s = parse_json(json_text, doc);
    if (!s.is_ok()) return s;
    return from_document(doc, out);
}

Status load_inspection_config(const std::string& path, InspectionConfig& out) {
    JsonValue doc;
    Status s = read_json_file(path, doc);
    if (!s.is_ok()) return s;
    s = from_document(doc, out);
    if (!s.is_ok()) return Status::error(path + ": " + s.message());
    return Status::ok();
}

}  // namespace scan_to_cad
