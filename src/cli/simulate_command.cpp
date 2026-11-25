#include "cli/simulate_command.hpp"

#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "cli/exit_codes.hpp"
#include "cli/simulate_scan.hpp"
#include "core/rigid_transform.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"

namespace scan_to_cad {

namespace {

const std::set<std::string>& known_flags() {
    static const std::set<std::string> flags = {
        "--cad", "--unit", "--out-dir", "--samples", "--seed",
        "--rotation-tolerance", "--noise-sigma-mm", "--outlier-fraction",
        "--transform-mode", "--visibility", "--transform", "--transform-seed",
        "--theta-max-rad", "--t-max-mm", "--max-rotation-attempts",
        "--noise-seed", "--outlier-seed", "--view-direction",
        "--cone-apex-mm", "--cone-axis", "--cone-half-angle-rad",
        "--grazing-tolerance", "--defect"};
    return flags;
}

bool parse_double(const std::string& s, double& out) {
    if (s.empty()) {
        return false;
    }
    double v = 0.0;
    const char* first = s.data();
    const char* last = s.data() + s.size();
    const auto r = std::from_chars(first, last, v);
    if (r.ec != std::errc() || r.ptr != last || !std::isfinite(v)) {
        return false;
    }
    out = v;
    return true;
}

bool parse_u64(const std::string& s, std::uint64_t& out) {
    if (s.empty()) {
        return false;
    }
    for (const char c : s) {
        if (c < '0' || c > '9') {
            return false;
        }
    }
    std::uint64_t v = 0;
    const auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size()) {
        return false;
    }
    out = v;
    return true;
}

bool parse_size(const std::string& s, std::size_t& out) {
    std::uint64_t v = 0;
    if (!parse_u64(s, v) || v > std::numeric_limits<std::size_t>::max()) {
        return false;
    }
    out = static_cast<std::size_t>(v);
    return true;
}

std::vector<std::string> split_commas(const std::string& s) {
    std::vector<std::string> parts;
    std::size_t start = 0;
    while (true) {
        const std::size_t pos = s.find(',', start);
        if (pos == std::string::npos) {
            parts.push_back(s.substr(start));
            return parts;
        }
        parts.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
}

bool parse_vec3(const std::string& s, Eigen::Vector3d& out) {
    const std::vector<std::string> parts = split_commas(s);
    if (parts.size() != 3) {
        return false;
    }
    Eigen::Vector3d v;
    for (std::size_t i = 0; i < 3; ++i) {
        double x = 0.0;
        if (!parse_double(parts[i], x)) {
            return false;
        }
        v[static_cast<Eigen::Index>(i)] = x;
    }
    out = v;
    return true;
}

bool parse_unit(const std::string& s, LengthUnit& out) {
    if (s == "mm") { out = LengthUnit::Millimetre; return true; }
    if (s == "cm") { out = LengthUnit::Centimetre; return true; }
    if (s == "m")  { out = LengthUnit::Metre;      return true; }
    if (s == "um") { out = LengthUnit::Micrometre; return true; }
    if (s == "in") { out = LengthUnit::Inch;       return true; }
    return false;
}

bool valid_defect_id(const std::string& id) {
    if (id.empty() || id.size() > 64) {
        return false;
    }
    auto alnum = [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'z') ||
               (c >= 'A' && c <= 'Z');
    };
    if (!alnum(id[0])) {
        return false;
    }
    for (const char c : id) {
        if (!alnum(c) && c != '_' && c != '.' && c != '-') {
            return false;
        }
    }
    return true;
}

Status bad_value(const std::string& flag, const std::string& expected,
                 const std::string& value) {
    return Status::error(flag + " must be " + expected + ", got '" + value + "'");
}

Status parse_defect(const std::string& text, DefectSpec& out) {
    const std::string flag = "--defect";
    const std::vector<std::string> f = split_commas(text);
    if (f.size() < 6) {
        return Status::error(flag + " has too few fields: '" + text + "'");
    }
    DefectSpec d;
    d.id = f[0];
    if (!valid_defect_id(d.id)) {
        return bad_value(flag + " id", "[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", f[0]);
    }
    if (!parse_size(f[1], d.centre_face)) {
        return bad_value(flag + " face", "a non-negative integer", f[1]);
    }
    if (!parse_double(f[2], d.centre_barycentric.u) ||
        !parse_double(f[3], d.centre_barycentric.v) ||
        !parse_double(f[4], d.centre_barycentric.w)) {
        return Status::error(flag + " barycentric u,v,w must be finite numbers");
    }
    std::size_t expected_fields = 0;
    if (f[5] == "gaussian") {
        d.profile = DefectProfile::GAUSSIAN;
        expected_fields = 11;
    } else if (f[5] == "flat_pocket") {
        d.profile = DefectProfile::FLAT_POCKET;
        expected_fields = 10;
    } else {
        return bad_value(flag + " profile", "gaussian or flat_pocket", f[5]);
    }
    if (f.size() != expected_fields) {
        return Status::error(
            flag + " profile " + f[5] + " requires " +
            std::to_string(expected_fields) + " fields (sigma_mm is " +
            (d.profile == DefectProfile::GAUSSIAN ? "required" : "forbidden") +
            "), got " + std::to_string(f.size()));
    }
    if (!parse_double(f[6], d.amplitude_mm) ||
        !parse_double(f[7], d.support_radius_mm) ||
        !parse_double(f[8], d.coplanarity_angle_tolerance_rad) ||
        !parse_double(f[9], d.coplanarity_distance_tolerance_mm)) {
        return Status::error(flag + " numeric fields must be finite decimals");
    }
    if (d.profile == DefectProfile::GAUSSIAN &&
        !parse_double(f[10], d.sigma_mm)) {
        return bad_value(flag + " sigma_mm", "a finite number", f[10]);
    }
    out = d;
    return Status::ok();
}

}  // namespace

std::string simulate_usage_text() {
    return
        "usage: scan-to-cad-metrology simulate [options]\n"
        "\n"
        "Generates a synthetic scan, its ground truth and a manifest:\n"
        "  <out-dir>/scan.ply\n"
        "  <out-dir>/simulation/ground_truth.csv\n"
        "  <out-dir>/simulation/simulation_manifest.json\n"
        "Existing output files are never replaced. No scientific parameter has a\n"
        "default. Lengths are in millimetres, angles in radians.\n"
        "\n"
        "Always required:\n"
        "  --cad <file.stl>              CAD reference\n"
        "  --unit <mm|cm|m|um|in>        declared unit of the STL\n"
        "  --out-dir <dir>               output directory\n"
        "  --samples <n>                 surface sample count (> 0)\n"
        "  --seed <n>                    sampling seed\n"
        "  --rotation-tolerance <x>      rotation validation tolerance\n"
        "  --noise-sigma-mm <x>          Gaussian noise sigma (0 disables)\n"
        "  --outlier-fraction <x>        outlier fraction (0 disables)\n"
        "  --transform-mode <explicit|sampled>\n"
        "  --visibility <off|view|cone>\n"
        "\n"
        "Transform mode explicit:\n"
        "  --transform m00,m01,...,m33   row-major 4x4 T_scan_to_cad (translation in mm)\n"
        "Transform mode sampled:\n"
        "  --transform-seed <n> --theta-max-rad <x> --t-max-mm <x>\n"
        "  --max-rotation-attempts <n>\n"
        "\n"
        "Noise and outliers:\n"
        "  --noise-seed <n>              required iff --noise-sigma-mm > 0\n"
        "  --outlier-seed <n>            required iff --outlier-fraction > 0\n"
        "\n"
        "Visibility:\n"
        "  view: --view-direction x,y,z --grazing-tolerance <x>\n"
        "  cone: --cone-apex-mm x,y,z --cone-axis x,y,z --cone-half-angle-rad <x>\n"
        "        --grazing-tolerance <x>\n"
        "  off:  none of the above\n"
        "\n"
        "Defects (repeatable), one comma-separated value:\n"
        "  --defect id,face,u,v,w,profile,amplitude_mm,support_radius_mm,\n"
        "           coplanarity_angle_tolerance_rad,coplanarity_distance_tolerance_mm[,sigma_mm]\n"
        "  profile gaussian requires sigma_mm; flat_pocket forbids it.\n"
        "\n"
        "Examples:\n"
        "  scan-to-cad-metrology simulate --cad part.stl --unit mm --out-dir out \\\n"
        "    --samples 20000 --seed 1 --rotation-tolerance <x> --noise-sigma-mm 0 \\\n"
        "    --outlier-fraction 0 --visibility off --transform-mode explicit \\\n"
        "    --transform 1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1\n"
        "  scan-to-cad-metrology simulate --cad part.stl --unit mm --out-dir out \\\n"
        "    --samples 20000 --seed 1 --rotation-tolerance <x> --noise-sigma-mm <s> \\\n"
        "    --noise-seed 2 --outlier-fraction 0 --visibility view \\\n"
        "    --view-direction 0,0,1 --grazing-tolerance <g> --transform-mode sampled \\\n"
        "    --transform-seed 3 --theta-max-rad <a> --t-max-mm <t> \\\n"
        "    --max-rotation-attempts <n>\n"
        "  options: --help, -h\n";
}

Status parse_simulate_args(const std::vector<std::string>& args,
                           SimulateScanConfig& cfg_out) {
    std::map<std::string, std::string> v;
    std::vector<std::string> defect_texts;
    for (std::size_t i = 0; i < args.size(); i += 2) {
        const std::string& flag = args[i];
        if (known_flags().count(flag) == 0) {
            return Status::error("unknown argument '" + flag + "'");
        }
        if (i + 1 >= args.size()) {
            return Status::error("missing value for " + flag);
        }
        const std::string& value = args[i + 1];
        if (value.empty()) {
            return Status::error(flag + " value is empty");
        }
        if (flag == "--defect") {
            defect_texts.push_back(value);
        } else if (!v.emplace(flag, value).second) {
            return Status::error("repeated argument " + flag);
        }
    }

    auto has = [&](const char* f) { return v.count(f) != 0; };
    auto get = [&](const char* f) -> const std::string& { return v.at(f); };
    for (const char* f :
         {"--cad", "--unit", "--out-dir", "--samples", "--seed",
          "--rotation-tolerance", "--noise-sigma-mm", "--outlier-fraction",
          "--transform-mode", "--visibility"}) {
        if (!has(f)) {
            return Status::error(std::string("missing required argument ") + f);
        }
    }
    auto forbid = [&](std::initializer_list<const char*> flags,
                      const std::string& why) -> Status {
        for (const char* f : flags) {
            if (has(f)) {
                return Status::error(std::string(f) + " is not allowed " + why);
            }
        }
        return Status::ok();
    };

    SimulateScanConfig cfg;
    cfg.cad_path = get("--cad");
    cfg.out_dir = get("--out-dir");
    if (!parse_unit(get("--unit"), cfg.cad_unit)) {
        return bad_value("--unit", "one of mm, cm, m, um, in", get("--unit"));
    }
    cfg.cad_unit_label = get("--unit");
    if (!parse_size(get("--samples"), cfg.sample_count) || cfg.sample_count == 0) {
        return bad_value("--samples", "a positive integer", get("--samples"));
    }
    if (!parse_u64(get("--seed"), cfg.seed)) {
        return bad_value("--seed", "a non-negative integer below 2^64",
                         get("--seed"));
    }
    if (!parse_double(get("--rotation-tolerance"), cfg.rotation_tolerance)) {
        return bad_value("--rotation-tolerance", "a finite number",
                         get("--rotation-tolerance"));
    }

    // Transform.
    const std::string& tmode = get("--transform-mode");
    if (tmode == "explicit") {
        cfg.transform_mode = TransformMode::EXPLICIT;
        Status s = forbid({"--transform-seed", "--theta-max-rad", "--t-max-mm",
                           "--max-rotation-attempts"},
                          "with --transform-mode explicit");
        if (!s.is_ok()) return s;
        if (!has("--transform")) {
            return Status::error(
                "missing required argument --transform for --transform-mode "
                "explicit");
        }
        const std::vector<std::string> parts = split_commas(get("--transform"));
        if (parts.size() != 16) {
            return Status::error("--transform requires 16 comma-separated numbers");
        }
        Eigen::Matrix4d M;
        for (std::size_t k = 0; k < 16; ++k) {
            double x = 0.0;
            if (!parse_double(parts[k], x)) {
                return bad_value("--transform entry", "a finite number", parts[k]);
            }
            M(static_cast<Eigen::Index>(k / 4), static_cast<Eigen::Index>(k % 4)) = x;
        }
        s = RigidTransform::from_homogeneous(M, cfg.rotation_tolerance,
                                             cfg.explicit_T_scan_to_cad);
        if (!s.is_ok()) {
            return Status::error("--transform: " + s.message());
        }
    } else if (tmode == "sampled") {
        cfg.transform_mode = TransformMode::SAMPLED;
        Status s = forbid({"--transform"}, "with --transform-mode sampled");
        if (!s.is_ok()) return s;
        for (const char* f : {"--transform-seed", "--theta-max-rad", "--t-max-mm",
                              "--max-rotation-attempts"}) {
            if (!has(f)) {
                return Status::error(
                    std::string("missing required argument ") + f +
                    " for --transform-mode sampled");
            }
        }
        if (!parse_u64(get("--transform-seed"), cfg.sampling.seed)) {
            return bad_value("--transform-seed", "a non-negative integer",
                             get("--transform-seed"));
        }
        if (!parse_double(get("--theta-max-rad"), cfg.sampling.theta_max_rad)) {
            return bad_value("--theta-max-rad", "a finite number",
                             get("--theta-max-rad"));
        }
        if (!parse_double(get("--t-max-mm"), cfg.sampling.t_max_mm)) {
            return bad_value("--t-max-mm", "a finite number", get("--t-max-mm"));
        }
        if (!parse_size(get("--max-rotation-attempts"),
                        cfg.sampling.max_rotation_attempts)) {
            return bad_value("--max-rotation-attempts", "a non-negative integer",
                             get("--max-rotation-attempts"));
        }
        cfg.sampling.rotation_tolerance = cfg.rotation_tolerance;
    } else {
        return bad_value("--transform-mode", "explicit or sampled", tmode);
    }

    // Noise and outliers.
    ScannerImperfections& imp = cfg.imperfections;
    if (!parse_double(get("--noise-sigma-mm"), imp.noise_sigma_mm)) {
        return bad_value("--noise-sigma-mm", "a finite number",
                         get("--noise-sigma-mm"));
    }
    if (imp.noise_sigma_mm > 0.0) {
        if (!has("--noise-seed")) {
            return Status::error(
                "--noise-seed is required when --noise-sigma-mm > 0");
        }
    } else if (imp.noise_sigma_mm == 0.0 && has("--noise-seed")) {
        return Status::error("--noise-seed is not allowed when --noise-sigma-mm is 0");
    }
    if (has("--noise-seed") &&
        !parse_u64(get("--noise-seed"), imp.noise_seed)) {
        return bad_value("--noise-seed", "a non-negative integer",
                         get("--noise-seed"));
    }
    if (!parse_double(get("--outlier-fraction"), imp.outlier_fraction)) {
        return bad_value("--outlier-fraction", "a finite number",
                         get("--outlier-fraction"));
    }
    if (imp.outlier_fraction > 0.0) {
        if (!has("--outlier-seed")) {
            return Status::error(
                "--outlier-seed is required when --outlier-fraction > 0");
        }
    } else if (imp.outlier_fraction == 0.0 && has("--outlier-seed")) {
        return Status::error(
            "--outlier-seed is not allowed when --outlier-fraction is 0");
    }
    if (has("--outlier-seed") &&
        !parse_u64(get("--outlier-seed"), imp.outlier_seed)) {
        return bad_value("--outlier-seed", "a non-negative integer",
                         get("--outlier-seed"));
    }

    // Visibility.
    VisibilityConfig& vis = imp.visibility;
    const std::string& vmode = get("--visibility");
    if (vmode == "off") {
        vis.mode = VisibilityMode::DISABLED;
        const Status s = forbid({"--view-direction", "--cone-apex-mm", "--cone-axis",
                                 "--cone-half-angle-rad", "--grazing-tolerance"},
                                "with --visibility off");
        if (!s.is_ok()) return s;
    } else if (vmode == "view") {
        vis.mode = VisibilityMode::VIEW_DIRECTION;
        Status s = forbid({"--cone-apex-mm", "--cone-axis", "--cone-half-angle-rad"},
                          "with --visibility view");
        if (!s.is_ok()) return s;
        for (const char* f : {"--view-direction", "--grazing-tolerance"}) {
            if (!has(f)) {
                return Status::error(std::string("missing required argument ") + f +
                                     " for --visibility view");
            }
        }
        if (!parse_vec3(get("--view-direction"), vis.view_direction_scan)) {
            return bad_value("--view-direction", "three finite numbers x,y,z",
                             get("--view-direction"));
        }
        if (!parse_double(get("--grazing-tolerance"), vis.grazing_tolerance)) {
            return bad_value("--grazing-tolerance", "a finite number",
                             get("--grazing-tolerance"));
        }
    } else if (vmode == "cone") {
        vis.mode = VisibilityMode::CONE;
        Status s = forbid({"--view-direction"}, "with --visibility cone");
        if (!s.is_ok()) return s;
        for (const char* f : {"--cone-apex-mm", "--cone-axis",
                              "--cone-half-angle-rad", "--grazing-tolerance"}) {
            if (!has(f)) {
                return Status::error(std::string("missing required argument ") + f +
                                     " for --visibility cone");
            }
        }
        if (!parse_vec3(get("--cone-apex-mm"), vis.cone_apex_mm)) {
            return bad_value("--cone-apex-mm", "three finite numbers x,y,z",
                             get("--cone-apex-mm"));
        }
        if (!parse_vec3(get("--cone-axis"), vis.cone_axis_scan)) {
            return bad_value("--cone-axis", "three finite numbers x,y,z",
                             get("--cone-axis"));
        }
        if (!parse_double(get("--cone-half-angle-rad"), vis.cone_half_angle_rad)) {
            return bad_value("--cone-half-angle-rad", "a finite number",
                             get("--cone-half-angle-rad"));
        }
        if (!parse_double(get("--grazing-tolerance"), vis.grazing_tolerance)) {
            return bad_value("--grazing-tolerance", "a finite number",
                             get("--grazing-tolerance"));
        }
    } else {
        return bad_value("--visibility", "off, view or cone", vmode);
    }

    // Defects.
    std::set<std::string> ids;
    for (const std::string& text : defect_texts) {
        DefectSpec d;
        const Status s = parse_defect(text, d);
        if (!s.is_ok()) return s;
        if (!ids.insert(d.id).second) {
            return Status::error("--defect id '" + d.id + "' is not unique");
        }
        cfg.defects.push_back(d);
    }

    cfg_out = std::move(cfg);
    return Status::ok();
}

int run_simulate_command(int argc, char** argv) {
    std::vector<std::string> args;
    for (int i = 2; i < argc; ++i) {
        args.emplace_back(argv[i]);
    }
    for (const std::string& a : args) {
        if (a == "--help" || a == "-h") {
            std::cout << simulate_usage_text();
            return cli_exit::kPass;
        }
    }

    SimulateScanConfig cfg;
    Status s = parse_simulate_args(args, cfg);
    if (!s.is_ok()) {
        std::cerr << "error: " << s.message()
                  << "\nrun 'simulate --help' for usage\n";
        return cli_exit::kInputOrConfigError;
    }

    SimulateScanResult r;
    s = run_simulate_scan(cfg, r);
    if (!s.is_ok()) {
        std::cerr << "error: " << s.message() << "\n";
        return r.error_kind == SimulateErrorKind::INPUT_OR_CONFIG
                   ? cli_exit::kInputOrConfigError
                   : cli_exit::kInternalError;
    }

    for (const std::string& w : r.validation.warnings) {
        std::cerr << "warning: " << w << "\n";
    }
    std::cout << "scan_ply: " << r.scan_path << "\n"
              << "ground_truth_csv: " << r.ground_truth_path << "\n"
              << "manifest_json: " << r.manifest_path << "\n"
              << "scan_point_count: " << r.scan_point_count << "\n"
              << "visible_count: " << r.realization.visible_count << "\n"
              << "removed_by_visibility: " << r.realization.removed_by_visibility
              << "\n"
              << "outlier_count: " << r.realization.outlier_count << "\n"
              << "transform_source: "
              << (cfg.transform_mode == TransformMode::SAMPLED ? "SAMPLED"
                                                               : "EXPLICIT")
              << "\n";
    return cli_exit::kPass;
}

}  // namespace scan_to_cad
