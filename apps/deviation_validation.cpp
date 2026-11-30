// Deviation measurement validation driver (SPEC §10.4, §16.1).
//
//   deviation_validation <out_dir>
//
// Runs the five fixed cases on data/fixtures/package_box_40x25x10.stl
// (relative to the current directory unless SCAN_TO_CAD_FIXTURE is given as
// the second argument) and writes, below <out_dir>, which must not exist:
//   deviations.csv, heatmap.ply   (representative case "transformed")
//   per_case.csv, summary.txt
// Exit code 0 only if every case passes.

#include <filesystem>
#include <iostream>
#include <string>

#include "io/atomic_file.hpp"
#include "report/deviation_csv.hpp"
#include "report/deviation_heatmap.hpp"
#include "validation/deviation_validation.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#define SCAN_TO_CAD_OPEN3D_VERSION "unknown"
#endif

namespace {

scan_to_cad::Status write_text(const std::string& path, const std::string& ext,
                               const std::string& text) {
    return scan_to_cad::write_file_atomic(path, "text", ext, [&](std::string& chunk) {
        chunk = text;
        return false;
    });
}

}  // namespace

int main(int argc, char** argv) {
    using namespace scan_to_cad;
    using namespace scan_to_cad::validation;
    if (argc < 2 || argc > 3) {
        std::cerr << "usage: deviation_validation <out_dir> [cad.stl]\n";
        return 2;
    }
    const std::filesystem::path out_dir(argv[1]);
    const std::string cad = argc == 3 ? argv[2] : "data/fixtures/package_box_40x25x10.stl";
    std::error_code ec;
    if (std::filesystem::exists(out_dir, ec) ||
        std::filesystem::is_symlink(out_dir, ec)) {
        std::cerr << "output directory already exists; it is never replaced: " << out_dir << "\n";
        return 2;
    }
    std::filesystem::create_directories(out_dir, ec);
    if (ec) {
        std::cerr << "cannot create " << out_dir << ": " << ec.message() << "\n";
        return 1;
    }

    std::vector<DeviationCaseResult> results;
    bool all_pass = true;
    for (const DeviationCaseSpec& spec : deviation_validation_cases()) {
        DeviationCaseRun run;
        Status s = run_deviation_case(spec, cad, run);
        if (!s.is_ok()) {
            std::cerr << "case " << spec.name << ": " << s.message() << "\n";
            return 1;
        }
        all_pass = all_pass && run.result.passed();
        std::cout << "case " << spec.name << ": " << (run.result.passed() ? "PASS" : "FAIL") << "\n";
        if (spec.name == "transformed") {
            const DeviationExportInput input{run.scan, run.T_scan_to_cad_true, run.mesh,
                                             run.unsigned_result, run.signed_result,
                                             run.decision, PointSource::Synthetic};
            HeatmapSummary h;
            s = write_deviation_csv((out_dir / "deviations.csv").string(), input);
            if (s.is_ok()) {
                s = write_deviation_heatmap_ply((out_dir / "heatmap.ply").string(), input,
                                                HeatmapConfig{kHeatmapRangeMm}, h);
            }
            if (!s.is_ok()) {
                std::cerr << "export: " << s.message() << "\n";
                return 1;
            }
        }
        results.push_back(std::move(run.result));
    }
    Status s = write_text((out_dir / "per_case.csv").string(), ".csv",
                          serialize_case_metrics_csv(results));
    if (s.is_ok()) {
        s = write_text((out_dir / "summary.txt").string(), ".txt",
                       serialize_validation_summary(results, SCAN_TO_CAD_OPEN3D_VERSION));
    }
    if (!s.is_ok()) {
        std::cerr << "summary: " << s.message() << "\n";
        return 1;
    }
    return all_pass ? 0 : 3;
}
