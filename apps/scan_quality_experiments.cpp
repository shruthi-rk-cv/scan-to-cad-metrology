// Scan-quality experiment driver (docs/scan_quality_validation.md).
//
//   scan_quality_experiments <out_dir> [--group ALL|E|P|N|Z|O|A|C1|C2] [--pilot] [--cad path]
//
// Runs the fixed experiment matrix (66 cells x 5 seeds = 330 runs; --pilot runs
// the ten representative runs) with the known true alignment, and writes
// experiment_config.json, runs.csv, discrepancies.csv and timing.csv to
// <out_dir> (which must not exist). runs.csv, discrepancies.csv and the
// configuration are deterministic; timing.csv is not. No inspection artifact set is
// written per run. Exit code 0 when every run completed and no accounting
// identity was violated; discrepancies are reported in discrepancies.csv and
// do not change the exit code.

#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <string>

#include "validation/scan_quality_experiments.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#define SCAN_TO_CAD_OPEN3D_VERSION "unknown"
#endif

namespace {
bool write_text(const std::filesystem::path& p, const std::string& text) {
    std::ofstream f(p, std::ios::binary);
    f << text;
    f.close();  // a buffered write error surfaces only on flush
    return !f.fail();
}
}  // namespace

int main(int argc, char** argv) {
    using namespace scan_to_cad;
    using namespace scan_to_cad::validation;
    if (argc < 2) {
        std::cerr << "usage: scan_quality_experiments <out_dir> [--group G] [--pilot] [--cad path]\n";
        return 2;
    }
    const std::filesystem::path out_dir(argv[1]);
    std::string group = "ALL";
    std::string cad = "data/fixtures/package_box_40x25x10.stl";
    bool pilot = false;
    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--pilot") pilot = true;
        else if (a == "--group" && i + 1 < argc) group = argv[++i];
        else if (a == "--cad" && i + 1 < argc) cad = argv[++i];
        else {
            std::cerr << "unknown argument: " << a << "\n";
            return 2;
        }
    }
    std::error_code ec;
    if (std::filesystem::exists(out_dir, ec) || std::filesystem::is_symlink(out_dir, ec)) {
        std::cerr << "output directory already exists; it is never replaced: " << out_dir << "\n";
        return 2;
    }
    ExperimentContext ctx;
    Status s = ctx.build(cad);
    if (!s.is_ok()) {
        std::cerr << "setup: " << s.message() << "\n";
        return 1;
    }
    const std::vector<CellSpec> cells = experiment_cells();
    std::set<std::string> selected;
    std::vector<std::string> selected_list;
    if (pilot) {
        selected_list = pilot_run_ids();
        selected.insert(selected_list.begin(), selected_list.end());
    }
    std::vector<RunRecord> runs;
    bool accounting_ok = true;
    for (const CellSpec& c : cells) {
        if (!pilot && group != "ALL" && c.group != group) continue;
        for (int k = 1; k <= seeds_of(c); ++k) {
            const std::string id = c.id + ":" + std::to_string(k);
            if (pilot && !selected.count(id)) continue;
            RunRecord rec;
            s = run_experiment(ctx, c, k, rec);
            if (!s.is_ok()) {
                std::cerr << id << ": " << s.message() << "\n";
                return 1;
            }
            for (const auto& col : rec.columns) {
                if (col.first == "acct_ok" && col.second != "1") accounting_ok = false;
            }
            runs.push_back(std::move(rec));
            std::cout << id << " done\n";
        }
    }
    if (pilot && runs.size() != selected.size()) {
        std::cerr << "pilot run ids do not match the experiment matrix\n";
        return 1;
    }
    std::string csv, config;
    s = serialize_runs_csv(runs, csv);
    if (s.is_ok()) {
        std::vector<std::string> ids;
        for (const RunRecord& r : runs) ids.push_back(r.run_id);
        s = serialize_experiment_config(cells, SCAN_TO_CAD_OPEN3D_VERSION, ids, config);
    }
    if (!s.is_ok()) {
        std::cerr << "serialize: " << s.message() << "\n";
        return 1;
    }
    std::filesystem::create_directories(out_dir, ec);
    if (ec || !write_text(out_dir / "runs.csv", csv) ||
        !write_text(out_dir / "experiment_config.json", config) ||
        !write_text(out_dir / "discrepancies.csv", serialize_discrepancies_csv(runs)) ||
        !write_text(out_dir / "timing.csv", serialize_timing_csv(runs))) {
        std::cerr << "cannot write the outputs below " << out_dir << "\n";
        return 1;
    }
    std::cout << runs.size() << " runs completed; accounting identities "
              << (accounting_ok ? "held" : "VIOLATED") << "\n";
    return accounting_ok ? 0 : 3;
}
