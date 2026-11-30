// Controlled inspection validation driver (SPEC §9.5, §22.3).
//
//   inspection_validation <out_dir> [cad.stl]
//
// Runs the six fixed cases on data/fixtures/package_box_40x25x10.stl (relative
// to the current directory unless a path is given) with a supplied identity
// alignment, publishes the artifact set of every case below
// <out_dir>/<case>/ (out_dir must not exist), and writes <out_dir>/cases.csv
// and <out_dir>/summary.txt. Exit code 0 only if every case passes and every
// artifact set is published completely.

#include <filesystem>
#include <iostream>
#include <string>

#include "io/atomic_file.hpp"
#include "report/inspection_publish.hpp"
#include "validation/inspection_validation.hpp"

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
        std::cerr << "usage: inspection_validation <out_dir> [cad.stl]\n";
        return 2;
    }
    const std::filesystem::path out_dir(argv[1]);
    const std::string cad = argc == 3 ? argv[2] : "data/fixtures/package_box_40x25x10.stl";
    std::error_code ec;
    if (std::filesystem::exists(out_dir, ec) || std::filesystem::is_symlink(out_dir, ec)) {
        std::cerr << "output directory already exists; it is never replaced: " << out_dir << "\n";
        return 2;
    }
    std::filesystem::create_directories(out_dir, ec);
    if (ec) {
        std::cerr << "cannot create " << out_dir << ": " << ec.message() << "\n";
        return 1;
    }
    std::vector<InspectionCaseResult> results;
    bool all_pass = true;
    for (const InspectionCaseSpec& spec : inspection_validation_cases()) {
        InspectionCaseRun run;
        Status s = run_inspection_case(spec, cad, run);
        if (!s.is_ok()) {
            std::cerr << "case " << spec.name << ": " << s.message() << "\n";
            return 1;
        }
        const std::filesystem::path case_dir = out_dir / spec.name;
        std::filesystem::create_directories(case_dir, ec);
        PublicationResult pub;
        s = publish_inspection_artifacts(case_dir.string(), run.model, pub);
        if (!s.is_ok() || !pub.complete) {
            std::cerr << "case " << spec.name << ": publication failed: " << s.message() << "\n";
            return 1;
        }
        all_pass = all_pass && run.result.passed();
        std::cout << "case " << spec.name << ": " << (run.result.passed() ? "PASS" : "FAIL")
                  << " (" << run.result.observed_verdict << ")\n";
        results.push_back(std::move(run.result));
    }
    Status s = write_text((out_dir / "cases.csv").string(), ".csv",
                          serialize_inspection_cases_csv(results));
    if (s.is_ok()) {
        s = write_text((out_dir / "summary.txt").string(), ".txt",
                       serialize_inspection_validation_summary(results,
                                                               SCAN_TO_CAD_OPEN3D_VERSION));
    }
    if (!s.is_ok()) {
        std::cerr << "summary: " << s.message() << "\n";
        return 1;
    }
    return all_pass ? 0 : 3;
}
