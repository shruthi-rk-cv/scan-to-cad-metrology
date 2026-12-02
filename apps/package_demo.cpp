// Synthetic semiconductor-package inspection demonstration
// (docs/package_inspection_demo.md).
//
//   package_demo <out_dir> [--policy original|candidate] [--cad <file.stl>] [--cases A,B,...]
//   package_demo --write-cad <file.stl>
//
// Runs the declared scenarios on the committed illustrative package fixture
// (loaded through the production STL path), publishes the artifact sets of each
// case below <out_dir>/<case>/ (out_dir must not exist) and writes
// <out_dir>/summary.csv, summary.md and config.json. A registration failure is
// a recorded outcome, not an error: the exit code is 0 when every case ran and
// was published. --write-cad regenerates the fixture (the file must not exist).

#include <filesystem>
#include <iostream>
#include <set>
#include <string>

#include "io/atomic_file.hpp"
#include "validation/package_demo.hpp"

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
    namespace pd = scan_to_cad::validation::package_demo;
    const std::string usage =
        "usage: package_demo <out_dir> [--policy original|candidate] [--cad <file.stl>] "
        "[--cases A,B,...]\n"
        "       package_demo --write-cad <file.stl>\n";
    if (argc == 3 && std::string(argv[1]) == "--write-cad") {
        std::string text;
        Status s = pd::serialize_package_stl(text);
        if (s.is_ok()) s = write_text(argv[2], ".stl", text);
        if (!s.is_ok()) {
            std::cerr << "write-cad: " << s.message() << "\n";
            return 1;
        }
        return 0;
    }
    if (argc < 2) {
        std::cerr << usage;
        return 2;
    }
    const std::filesystem::path out_dir(argv[1]);
    std::string cad_path = std::string("data/fixtures/") + pd::kFixtureName;
    std::set<char> selected;
    pd::RegistrationPolicy policy = pd::RegistrationPolicy::SamplingAwareCandidate;
    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--cad" && i + 1 < argc) {
            cad_path = argv[++i];
        } else if (a == "--policy" && i + 1 < argc) {
            const std::string v = argv[++i];
            if (v == "original") {
                policy = pd::RegistrationPolicy::OriginalScaled;
            } else if (v == "candidate") {
                policy = pd::RegistrationPolicy::SamplingAwareCandidate;
            } else {
                std::cerr << usage;
                return 2;
            }
        } else if (a == "--cases" && i + 1 < argc) {
            for (char ch : std::string(argv[++i])) {
                if (ch != ',') selected.insert(ch);
            }
        } else {
            std::cerr << usage;
            return 2;
        }
    }
    for (char id : selected) {
        bool known = false;
        for (const pd::ScenarioSpec& spec : pd::package_scenarios()) known = known || spec.id == id;
        if (!known) {
            std::cerr << "unknown case id '" << id << "'\n" << usage;
            return 2;
        }
    }
    std::error_code ec;
    if (std::filesystem::exists(out_dir, ec) || std::filesystem::is_symlink(out_dir, ec)) {
        std::cerr << "output directory already exists; it is never replaced: " << out_dir << "\n";
        return 2;
    }

    validation::ExperimentContext cad;
    Status s = cad.build(cad_path);
    if (!s.is_ok()) {
        std::cerr << "CAD fixture: " << s.message() << "\n";
        return 1;
    }
    std::filesystem::create_directories(out_dir, ec);
    if (ec) {
        std::cerr << "cannot create " << out_dir << ": " << ec.message() << "\n";
        return 1;
    }
    std::vector<pd::CaseSummary> cases;
    for (const pd::ScenarioSpec& spec : pd::package_scenarios()) {
        if (!selected.empty() && selected.count(spec.id) == 0) continue;
        pd::CaseSummary cs;
        s = pd::run_package_case(cad, cad_path, spec, out_dir.string(), policy, cs);
        if (!s.is_ok()) {
            std::cerr << "case " << spec.id << ": " << s.message() << "\n";
            return 1;
        }
        std::cout << "case " << spec.id << ": registration "
                  << (cs.op.registration_accepted ? "accepted" : "FAILED") << ", verdict "
                  << (cs.op.model.result.decision.verdict
                          ? to_string(*cs.op.model.result.decision.verdict)
                          : "null")
                  << "\n";
        cases.push_back(std::move(cs));
    }
    std::string csv;
    s = pd::serialize_summary_csv(cases, csv);
    if (s.is_ok()) s = write_text((out_dir / "summary.csv").string(), ".csv", csv);
    if (s.is_ok()) {
        s = write_text((out_dir / "summary.md").string(), ".md",
                       pd::serialize_summary_markdown(cases));
    }
    if (s.is_ok()) {
        s = write_text((out_dir / "config.json").string(), ".json",
                       pd::serialize_package_config(SCAN_TO_CAD_OPEN3D_VERSION, policy));
    }
    if (!s.is_ok()) {
        std::cerr << "summary: " << s.message() << "\n";
        return 1;
    }
    return 0;
}
