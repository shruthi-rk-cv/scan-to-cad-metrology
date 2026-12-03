// Registration-induced metrology experiments (docs/registration_metrology_validation.md).
//
//   registration_metrology_experiments <experiment> <out_dir> [--pilot] [--size N]
//                                       [--fixtures dir]
//
// experiment: alignment | absorption | auto | runtime | pilot
//   alignment   experiment A (3 conditions x 5 seeds, reference + perturbed alignments)
//   absorption  experiment B (6 conditions x 5 seeds, true / trimmed ICP / Eigen ICP)
//   auto        experiment C (2 fixtures x 3 conditions x 5 seeds, automatic registration)
//   runtime     experiment D for one --size N (both conditions, 1 warm-up + 3 repetitions)
//   pilot       seed 1 of each path (A: D0, D2; B: all six conditions, which also
//               verifies every defect profile against the simulator; C: both fixtures,
//               pocket condition; D: N = 5000), written to <out_dir>
// <out_dir> must not exist. The *_runs.csv files and experiment_config.json are
// deterministic; *_timing.csv files are not. Validation only; not an inspection
// command.

#include <charconv>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>

#include "validation/registration_metrology_experiments.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#define SCAN_TO_CAD_OPEN3D_VERSION "unknown"
#endif

using namespace scan_to_cad;
using namespace scan_to_cad::validation;
namespace fs = std::filesystem;

namespace {

bool write_csv(const fs::path& p, const std::vector<Row>& rows) {
    if (rows.empty()) return true;  // experiment not requested
    std::string text;
    const Status s = serialize_rows_csv(rows, text);
    if (!s.is_ok()) {
        std::cerr << p << ": " << s.message() << "\n";
        return false;
    }
    std::ofstream f(p, std::ios::binary);
    f << text;
    f.close();  // a buffered write error surfaces only on flush
    return !f.fail();
}

struct Outputs {
    std::vector<Row> alignment, absorption, absorption_timing, autos, auto_timing, runtime,
        runtime_timing;
};

int fail(const std::string& what, const Status& s) {
    std::cerr << what << ": " << s.message() << "\n";
    return 1;
}

Status do_alignment(const ExperimentContext& box, bool pilot, Outputs& o) {
    for (const DefectCondition& c : alignment_conditions()) {
        if (pilot && c.id == "D1") continue;
        for (int k = 1; k <= (pilot ? 1 : 5); ++k) {
            Status s = run_alignment_scan(box, c, k, o.alignment);
            if (!s.is_ok()) return s;
            std::cout << "A " << c.id << ":" << k << " done\n";
        }
    }
    return Status::ok();
}

Status do_absorption(const ExperimentContext& box, bool pilot, Outputs& o) {
    for (int k = 1; k <= (pilot ? 1 : 5); ++k) {
        AbsorptionControl control;  // C0 first: the paired control of the seed
        for (const DefectCondition& c : absorption_conditions()) {
            Status s = run_absorption_scan(box, c, k, control, o.absorption, o.absorption_timing);
            if (!s.is_ok()) return s;
            std::cout << "B " << c.id << ":" << k << " done\n";
        }
    }
    return Status::ok();
}

Status do_auto(const AutoContexts& ctxs, bool pilot, Outputs& o) {
    for (int fixture = 0; fixture < 2; ++fixture) {
        for (int cond = 0; cond < 3; ++cond) {
            if (pilot && cond != 1) continue;
            for (int k = 1; k <= (pilot ? 1 : 5); ++k) {
                Row row, timing;
                Status s = run_auto_attempt(ctxs, fixture, cond, k, row, timing);
                if (!s.is_ok()) return s;
                o.autos.push_back(std::move(row));
                o.auto_timing.push_back(std::move(timing));
                std::cout << "C " << auto_condition_name(fixture, cond) << ":" << k << " done\n";
            }
        }
    }
    return Status::ok();
}

Status do_runtime(const ExperimentContext& box, std::size_t n, Outputs& o) {
    for (int cond = 0; cond < 2; ++cond) {
        Status s = run_runtime_cell(box, n, cond, o.runtime, o.runtime_timing);
        if (!s.is_ok()) return s;
        std::cout << "D N=" << n << " cond " << cond << " done\n";
    }
    return Status::ok();
}

// Strict decimal parse of an unsigned integer: digits only (no sign, whitespace
// or trailing text) and no overflow of std::size_t.
bool parse_size(const std::string& text, std::size_t& out) {
    if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos) return false;
    unsigned long long value = 0;
    const auto r = std::from_chars(text.data(), text.data() + text.size(), value);
    if (r.ec != std::errc{} || r.ptr != text.data() + text.size()) return false;
    if (value > std::numeric_limits<std::size_t>::max()) return false;
    out = static_cast<std::size_t>(value);
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: registration_metrology_experiments "
                     "<alignment|absorption|auto|runtime|pilot> <out_dir> [--size N] [--fixtures dir]\n";
        return 2;
    }
    const std::string exp = argv[1];
    const fs::path out_dir(argv[2]);
    std::string fixtures = "data/fixtures";
    std::size_t size = 0;
    for (int i = 3; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--fixtures" && i + 1 < argc) fixtures = argv[++i];
        else if (a == "--size" && i + 1 < argc) {
            const std::string v = argv[++i];
            if (!parse_size(v, size)) {
                std::cerr << "invalid --size value (expected a non-negative integer): " << v << "\n";
                return 2;
            }
        }
        else {
            std::cerr << "unknown argument: " << a << "\n";
            return 2;
        }
    }
    std::error_code ec;
    if (fs::exists(out_dir, ec) || fs::is_symlink(out_dir, ec)) {
        std::cerr << "output directory already exists; it is never replaced: " << out_dir << "\n";
        return 2;
    }
    const bool pilot = exp == "pilot";
    if (!pilot && exp != "alignment" && exp != "absorption" && exp != "auto" && exp != "runtime") {
        std::cerr << "unknown experiment: " << exp << "\n";
        return 2;
    }
    if (exp == "runtime" && size == 0) {
        std::cerr << "runtime requires --size N\n";
        return 2;
    }
    Outputs o;
    Status s;
    if (exp == "alignment" || exp == "absorption" || exp == "runtime" || pilot) {
        ExperimentContext box;
        s = box.build(fixtures + "/package_box_40x25x10.stl");
        if (!s.is_ok()) return fail("setup", s);
        if (exp == "alignment" || pilot) { s = do_alignment(box, pilot, o); if (!s.is_ok()) return fail("alignment", s); }
        if (exp == "absorption" || pilot) { s = do_absorption(box, pilot, o); if (!s.is_ok()) return fail("absorption", s); }
        if (exp == "runtime") { s = do_runtime(box, size, o); if (!s.is_ok()) return fail("runtime", s); }
        if (pilot) { s = do_runtime(box, 5000, o); if (!s.is_ok()) return fail("runtime", s); }
    }
    if (exp == "auto" || pilot) {
        AutoContexts ctxs;
        s = ctxs.build(fixtures);
        if (!s.is_ok()) return fail("setup", s);
        s = do_auto(ctxs, pilot, o);
        if (!s.is_ok()) return fail("auto", s);
    }
    fs::create_directories(out_dir, ec);
    bool ok = !ec;
    ok = ok && write_csv(out_dir / "alignment_runs.csv", o.alignment);
    ok = ok && write_csv(out_dir / "absorption_runs.csv", o.absorption);
    ok = ok && write_csv(out_dir / "absorption_timing.csv", o.absorption_timing);
    ok = ok && write_csv(out_dir / "auto_runs.csv", o.autos);
    ok = ok && write_csv(out_dir / "auto_timing.csv", o.auto_timing);
    ok = ok && write_csv(out_dir / "runtime_results.csv", o.runtime);
    ok = ok && write_csv(out_dir / "runtime_timing.csv", o.runtime_timing);
    {
        std::ofstream f(out_dir / "experiment_config.json", std::ios::binary);
        f << serialize_metrology_config(SCAN_TO_CAD_OPEN3D_VERSION);
        f.close();  // a buffered write error surfaces only on flush
        ok = ok && !f.fail();
    }
    if (!ok) {
        std::cerr << "cannot write the outputs below " << out_dir << "\n";
        return 1;
    }
    std::cout << "completed\n";
    return 0;
}
