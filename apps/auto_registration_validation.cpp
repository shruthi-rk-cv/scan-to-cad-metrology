// Integrated global-to-local registration validation executable (validation
// tool, not part of the inspection path; SPEC §3.2, §10.4, §21).
//
//   auto_registration_validation --cad <file.stl> --out-root <new directory>
//
// Runs the configurations, seeds and criteria declared in
// src/validation/auto_registration_validation.cpp and writes summary.txt,
// per_run.csv and PLY artifacts under <out-root>, which must not exist.
// Exit codes: 0 the validation ran (registration failures are observations,
// not harness failures); 1 harness failure; 2 usage error.

#include <iostream>
#include <string>

#include "validation/auto_registration_validation.hpp"

int main(int argc, char** argv) {
    std::string cad, root;
    for (int i = 1; i + 1 < argc; i += 2) {
        const std::string k = argv[i];
        if (k == "--cad") cad = argv[i + 1];
        else if (k == "--out-root") root = argv[i + 1];
        else cad.clear();
    }
    if (argc != 5 || cad.empty() || root.empty()) {
        std::cerr << "usage: auto_registration_validation --cad <file.stl> "
                     "--out-root <new dir>\n";
        return 2;
    }
    scan_to_cad::validation::AutoValidationReport report;
    const scan_to_cad::Status st =
        scan_to_cad::validation::run_auto_registration_validation(cad, root, report);
    if (!st.is_ok()) {
        std::cerr << "error: " << st.message() << "\n";
        return 1;
    }
    std::cout << report.summary_text;
    return 0;
}
