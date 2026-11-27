// Registration benchmark executable (validation tool, not part of the
// inspection path; SPEC §3.2, §10.4, §14, §16, §21).
//
//   registration_benchmark --set smoke|nominal|comparative|boundary --plan-only
//   registration_benchmark --set <set> --cad-dir <dir> --out-root <new directory>
//                          [--filter <substring>] [--code-revision <text>] [--progress]
//
// --plan-only prints the case and run counts of the selected set after
// checking identifier and run uniqueness; it executes nothing and needs no
// CAD files. Otherwise the runs are executed and runs.csv, summary.csv,
// manifest.json and the completion marker are written under <out-root>, which
// must not exist. Registration failures are recorded observations, not harness
// failures.
// Exit codes: 0 completed; 1 harness failure; 2 usage error.

#include <iostream>
#include <string>

#include "validation/benchmark_runner.hpp"

namespace {
int usage() {
    std::cerr << "usage: registration_benchmark --set smoke|nominal|comparative|boundary "
                 "(--plan-only | --cad-dir <dir> --out-root <new dir> [--filter <substring>] "
                 "[--code-revision <text>] [--progress])\n";
    return 2;
}
}  // namespace

int main(int argc, char** argv) {
    using namespace scan_to_cad::validation;
    BenchmarkOptions opt;
    bool have_set = false, plan_only = false;
    for (int i = 1; i < argc; ++i) {
        const std::string k = argv[i];
        const auto value = [&](std::string& dst) {
            if (i + 1 >= argc) return false;
            dst = argv[++i];
            return true;
        };
        std::string v;
        if (k == "--plan-only") {
            plan_only = true;
        } else if (k == "--progress") {
            opt.context.progress = true;
        } else if (k == "--set") {
            if (!value(v)) return usage();
            if (v == "smoke") opt.set = BenchmarkSet::Smoke;
            else if (v == "nominal") opt.set = BenchmarkSet::Nominal;
            else if (v == "comparative") opt.set = BenchmarkSet::Comparative;
            else if (v == "boundary") opt.set = BenchmarkSet::Boundary;
            else return usage();
            have_set = true;
        } else if (k == "--cad-dir") {
            if (!value(opt.cad_dir)) return usage();
        } else if (k == "--out-root") {
            if (!value(opt.out_root)) return usage();
        } else if (k == "--filter") {
            if (!value(opt.case_filter)) return usage();
        } else if (k == "--code-revision") {
            if (!value(opt.context.code_revision)) return usage();
        } else {
            return usage();
        }
    }
    if (!have_set) return usage();

    if (plan_only) {
        const BenchmarkPlan plan = filter_plan(make_benchmark_plan(opt.set), opt.case_filter);
        const scan_to_cad::Status st = check_plan(plan);
        const PlanCounts n = count_plan(plan);
        std::cout << "set " << benchmark_set_name(opt.set) << ": Protocol A " << n.cases_a
                  << " cases, " << n.runs_a << " runs; Protocol B " << n.cases_b << " cases, "
                  << n.runs_b << " runs; total runs " << (n.runs_a + n.runs_b)
                  << "; plan check: " << (st.is_ok() ? "ok" : st.message()) << "\n";
        return st.is_ok() ? 0 : 1;
    }
    if (opt.cad_dir.empty() || opt.out_root.empty()) return usage();
    BenchmarkReport report;
    const scan_to_cad::Status st = run_benchmark(opt, report);
    if (!st.is_ok()) {
        std::cerr << "error: " << st.message() << "\n";
        return 1;
    }
    std::cout << report.records.size() << " runs recorded under " << opt.out_root << "\n"
              << report.summary_csv;
    return 0;
}
