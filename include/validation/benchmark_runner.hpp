#ifndef SCAN_TO_CAD_VALIDATION_BENCHMARK_RUNNER_HPP
#define SCAN_TO_CAD_VALIDATION_BENCHMARK_RUNNER_HPP

// Execution of benchmark runs, and the benchmark driver (SPEC §8.5, §10.4,
// §14, §16). Validation code only.
//
// Four properties are reported separately and must not be conflated:
//   stopping_rule_met        numerical convergence: the ICP stopping rule was
//                            met (local outcome Success or QualityFailed);
//   quality_gate_accepted    the registration result was accepted: Protocol A,
//                            local outcome Success; Protocol B, integrated
//                            outcome Success (RANSAC gate, ICP gates and the
//                            independent final assessment);
//   pose_label_*             ground-truth pose accuracy of an ACCEPTED result;
//   result_class             ACCEPTED_ACCURATE, ACCEPTED_SYMMETRY_EQUIVALENT,
//                            ACCEPTED_INACCURATE or REJECTED. A converged but
//                            inaccurate pose is never an accurate recovery.
//
// Ground-truth separation. run_single passes the registration components only
// `inputs` (and, for Protocol A, the controlled `local_init`); `truth` is read
// only after the registration call returned. Protocol B has no initial
// transformation of any kind: the only initialiser of refinement is an
// accepted RANSAC result, inside run_auto_registration. A rejected global
// transformation is never used.
//
// Rejected-run diagnostics. For a REJECTED run with a finite, valid and
// explicitly available transformation (the local method's last evaluated
// transformation, or a refined transformation rejected by the final
// assessment) the diag_* columns report its pose error, labelled by
// diag_pose_source. They are diagnostics: never counted as registration
// success or as accurate recovery. No transformation is evaluated when none
// is available and no identity is substituted.
//
// Timing policy. Target normals for point-to-plane are computed in every run
// that needs them (no caching), so t_local_total_s = t_target_normals_s +
// t_local_optimizer_s is comparable across methods; t_local_optimizer_s alone
// isolates the optimizer. Times are wall-clock (steady_clock) and are the only
// non-reproducible columns.

#include <string>
#include <vector>

#include "core/status.hpp"
#include "validation/benchmark_cases.hpp"
#include "validation/benchmark_record.hpp"

namespace scan_to_cad::validation {

struct RunContext {
    std::string code_revision = "unknown";  // supplied by the caller (script)
    bool progress = false;                  // one line per run on stderr
    std::string set_name = "custom";        // recorded in the manifest
};

// Runs one (case, method) with the frozen configuration on an already generated
// case.
// Registration failures are recorded, not returned. An error Status means a
// harness failure (for example a non-finite metric).
[[nodiscard]] Status run_single(const FixtureGeometry& fixture, const GeneratedCase& generated,
                                const CaseSpec& spec, const RunSpec& run, const RunContext& ctx,
                                RunRecord& record);

// As run_single with explicit registration parameters (used by tests that need
// an unsatisfiable gate); run_single uses make_frozen_auto_parameters.
[[nodiscard]] Status run_single_with(const FixtureGeometry& fixture,
                                     const GeneratedCase& generated, const CaseSpec& spec,
                                     const RunSpec& run,
                                     const registration::AutoRegistrationParameters& params,
                                     const RunContext& ctx, RunRecord& record);

// Runs every run of the plan, generating each case once. `out_root` may be
// empty (nothing is written); otherwise it must not exist and receives
// manifest.json, runs.csv (flushed after every row, so partial results
// survive an interruption), summary.csv and, last, the completion marker
// COMPLETE.
[[nodiscard]] Status run_plan(const BenchmarkPlan& plan, const FixtureSet& fixtures,
                              const RunContext& ctx, const std::string& out_root,
                              std::vector<RunRecord>& records);

// manifest.json content: configuration values, seeds scheme, fixtures with
// verified symmetries, definitions and limitations.
[[nodiscard]] Status serialize_manifest(const BenchmarkPlan& plan, const FixtureSet& fixtures,
                                        const RunContext& ctx, const std::string& set_name,
                                        std::string& json_out);

struct BenchmarkOptions {
    std::string cad_dir;
    std::string out_root;  // must not exist
    BenchmarkSet set = BenchmarkSet::Smoke;
    std::string case_filter;  // substring of the case id; empty = all
    RunContext context;
};

struct BenchmarkReport {
    std::vector<RunRecord> records;
    std::string summary_csv;
    std::size_t planned_runs = 0;
};

[[nodiscard]] Status run_benchmark(const BenchmarkOptions& options, BenchmarkReport& report);

[[nodiscard]] const char* benchmark_set_name(BenchmarkSet set);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_BENCHMARK_RUNNER_HPP
