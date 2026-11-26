// Registration demonstration executable (validation tool, not part of the
// inspection path; SPEC §3.2, §10.4, §21).
//
//   registration_demo --cad <file.stl> --out-root <new directory>
//
// Runs the predeclared cases of validation/registration_demo.hpp and writes
// per-case artifacts under <out-root>/<case>/. The output root must not exist.
// Exit codes: 0 every case met its declared criteria; 1 harness failure;
// 2 usage error; 3 at least one case failed registration or its criteria.

#include <iostream>
#include <string>
#include <vector>

#include "validation/icp_export.hpp"
#include "validation/registration_demo.hpp"

int main(int argc, char** argv) {
    std::string cad, root;
    for (int i = 1; i + 1 < argc; i += 2) {
        const std::string k = argv[i];
        if (k == "--cad") cad = argv[i + 1];
        else if (k == "--out-root") root = argv[i + 1];
        else cad.clear();
    }
    if (argc != 5 || cad.empty() || root.empty()) {
        std::cerr << "usage: registration_demo --cad <file.stl> --out-root <new dir>\n";
        return 2;
    }
    namespace v = scan_to_cad::validation;
    std::vector<v::DemoCaseResult> results;
    const scan_to_cad::Status st =
        v::run_registration_demo(cad, root, v::default_demo_cases(), results);
    if (!st.is_ok()) {
        std::cerr << "error: " << st.message() << "\n";
        return 1;
    }
    bool all = true;
    for (const v::DemoCaseResult& r : results) {
        std::cout << r.name << ": icp_outcome=" << v::icp_outcome_name(r.icp_outcome)
                  << " iterations=" << r.iteration_count
                  << " demonstration_passed=" << (r.demonstration_passed ? "true" : "false")
                  << " dir=" << r.case_dir << "\n";
        all = all && r.icp_success && r.demonstration_passed;
    }
    return all ? 0 : 3;
}
