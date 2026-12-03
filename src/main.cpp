// Command-line entry point (SPEC §6.9).
//
//   scan-to-cad-metrology inspect  --cad <file.stl> --scan <file.ply|file.pcd>
//                                  --config <file.json> --out-dir <directory>
//   scan-to-cad-metrology simulate [options]            (simulate --help)
//   scan-to-cad-metrology --cad <file.stl> --unit <mm|cm|m|um|in>
//                         --samples <n> --seed <n> --out <file.ply>
//   scan-to-cad-metrology --help | -h
//
// The last form without a subcommand is the legacy CAD reference-surface
// export: it loads and validates the STL with the declared unit, samples its
// surface (area-weighted, explicit count and seed) and writes the points as
// PLY (cli/reference_surface.hpp). It performs no registration, deviation or
// tolerance evaluation. All five of its arguments are required and no value
// has a default.
// Exit codes of the legacy export: 0 success, 1 workflow failure (load,
// validation, sampling or write), 2 usage error. The exit codes of `inspect`
// and `simulate` are those of cli/exit_codes.hpp.

#include <charconv>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <system_error>

#include "cli/inspect_command.hpp"
#include "cli/reference_surface.hpp"
#include "cli/simulate_command.hpp"

namespace {

using scan_to_cad::CheckResult;
using scan_to_cad::LengthUnit;
using scan_to_cad::Status;

constexpr int kExitUsage = 2;
constexpr int kExitFailure = 1;

bool parse_unit(const std::string& s, LengthUnit& out) {
    if (s == "mm") { out = LengthUnit::Millimetre; return true; }
    if (s == "cm") { out = LengthUnit::Centimetre; return true; }
    if (s == "m")  { out = LengthUnit::Metre;      return true; }
    if (s == "um") { out = LengthUnit::Micrometre; return true; }
    if (s == "in") { out = LengthUnit::Inch;       return true; }
    return false;
}

// Decimal digits only: no sign, whitespace, prefix or trailing characters.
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
        return false;  // overflow
    }
    out = v;
    return true;
}

const char* name(CheckResult r) {
    switch (r) {
        case CheckResult::Pass: return "PASS";
        case CheckResult::Fail: return "FAIL";
        case CheckResult::NotEvaluated: return "NOT_EVALUATED";
    }
    return "NOT_EVALUATED";
}

const char* yes_no(bool b) { return b ? "true" : "false"; }

const char* overview_text() {
    return "usage: scan-to-cad-metrology inspect  --cad <file.stl> --scan <file.ply|file.pcd> "
           "--config <file.json> --out-dir <directory>\n"
           "       scan-to-cad-metrology simulate [options]\n"
           "       scan-to-cad-metrology --cad <file.stl> --unit <mm|cm|m|um|in> "
           "--samples <n> --seed <n> --out <file.ply>\n"
           "       scan-to-cad-metrology --help\n"
           "\n"
           "  inspect    inspect a scan against a CAD reference ('inspect --help')\n"
           "  simulate   generate a synthetic scan and its simulator records ('simulate --help')\n"
           "  (none)     legacy CAD reference-surface export (the --cad form above)\n";
}

int usage_error(const std::string& message) {
    std::cerr << "error: " << message << "\n" << overview_text();
    return kExitUsage;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "simulate") {
        return scan_to_cad::run_simulate_command(argc, argv);
    }
    if (argc >= 2 && std::string(argv[1]) == "inspect") {
        return scan_to_cad::run_inspect_command(argc, argv);
    }
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::cout << overview_text();
        return 0;
    }

    scan_to_cad::ReferenceSurfaceConfig cfg;
    bool have_cad = false, have_unit = false, have_samples = false;
    bool have_seed = false, have_out = false;
    std::string unit_text;

    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        if (i + 1 >= argc) {
            return usage_error("missing value for " + flag);
        }
        const std::string value = argv[++i];
        if (flag == "--cad" && !have_cad) {
            cfg.cad_path = value;
            have_cad = !value.empty();
            if (!have_cad) return usage_error("--cad value is empty");
        } else if (flag == "--out" && !have_out) {
            cfg.output_path = value;
            have_out = !value.empty();
            if (!have_out) return usage_error("--out value is empty");
        } else if (flag == "--unit" && !have_unit) {
            if (!parse_unit(value, cfg.unit)) {
                return usage_error("unsupported unit '" + value + "'");
            }
            unit_text = value;
            have_unit = true;
        } else if (flag == "--samples" && !have_samples) {
            std::uint64_t n = 0;
            if (!parse_u64(value, n) || n == 0 ||
                n > std::numeric_limits<std::size_t>::max()) {
                return usage_error("--samples must be a positive integer, got '" +
                                   value + "'");
            }
            cfg.sample_count = static_cast<std::size_t>(n);
            have_samples = true;
        } else if (flag == "--seed" && !have_seed) {
            if (!parse_u64(value, cfg.seed)) {
                return usage_error(
                    "--seed must be a non-negative integer below 2^64, got '" +
                    value + "'");
            }
            have_seed = true;
        } else {
            return usage_error("unknown or repeated argument '" + flag + "'");
        }
    }
    if (!have_cad) return usage_error("missing required argument --cad");
    if (!have_unit) return usage_error("missing required argument --unit");
    if (!have_samples) return usage_error("missing required argument --samples");
    if (!have_seed) return usage_error("missing required argument --seed");
    if (!have_out) return usage_error("missing required argument --out");

    scan_to_cad::ReferenceSurfaceResult r;
    const Status s = scan_to_cad::run_reference_surface(cfg, r);
    if (!s.is_ok()) {
        std::cerr << "error: " << s.message() << "\n";
        return kExitFailure;
    }

    const auto& v = r.validation;
    const auto& b = v.bounds;
    std::cout.precision(17);
    std::cout
        << "cad_file: " << cfg.cad_path << "\n"
        << "declared_unit: " << unit_text << "\n"
        << "vertices: " << v.vertex_count << "\n"
        << "triangles: " << v.triangle_count << "\n"
        << "bounds_min_mm: " << b.min_mm.x() << " " << b.min_mm.y() << " "
        << b.min_mm.z() << "\n"
        << "bounds_max_mm: " << b.max_mm.x() << " " << b.max_mm.y() << " "
        << b.max_mm.z() << "\n"
        << "extent_mm: " << b.extent_mm.x() << " x " << b.extent_mm.y()
        << " x " << b.extent_mm.z() << "\n"
        << "surface_area_mm2: " << v.total_area_mm2 << "\n"
        // Divergence-theorem sum over the triangle winding about the origin.
        // Not a verified solid volume while the checks below are unevaluated.
        << "signed_mesh_volume_mm3: " << v.signed_volume_mm3 << "\n"
        << "validation:\n"
        << "  zero_area_triangles: " << v.zero_area_triangle_count << "\n"
        << "  boundary_edges: " << v.boundary_edge_count << "\n"
        << "  non_manifold_edges: " << v.non_manifold_edge_count << "\n"
        << "  inconsistent_edges: " << v.inconsistent_edge_count << "\n"
        << "  vertex_manifold: " << name(v.vertex_manifold) << "\n"
        << "  self_intersection: " << name(v.self_intersection) << "\n"
        << "  shell_count: " << v.component_count << "\n"
        << "  watertight: " << yes_no(v.watertight) << "\n"
        << "  orientation_consistent: " << yes_no(v.orientation_consistent)
        << "\n"
        << "  outward_oriented: " << yes_no(v.outward_oriented) << "\n"
        << "  topology_prerequisites_met: "
        << yes_no(v.topology_prerequisites_met) << "\n"
        << "  shell_nesting: " << name(v.shell_nesting) << "\n"
        << "  sign_verification: " << name(v.sign_verification) << "\n"
        << "  signed_distance_eligible: " << yes_no(v.signed_distance_eligible)
        << "\n";
    for (const std::string& w : v.warnings) {
        std::cout << "  warning: " << w << "\n";
    }
    std::cout << "sample_count: " << r.sample_count << "\n"
              << "seed: " << r.seed << "\n"
              << "output_ply: " << r.output_path << "\n";
    return 0;
}
