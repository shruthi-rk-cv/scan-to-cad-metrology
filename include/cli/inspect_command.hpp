#ifndef SCAN_TO_CAD_CLI_INSPECT_COMMAND_HPP
#define SCAN_TO_CAD_CLI_INSPECT_COMMAND_HPP

// `inspect` command (SPEC §6.9): argument parsing and process-level behaviour.
// The command connects the configuration loader, the CAD loader, the scan
// reader, the shared inspection workflow (cli/inspection_workflow.hpp) and the
// existing artifact publisher. Exit codes are those of cli/exit_codes.hpp.

#include <string>
#include <vector>

#include "cli/inspection_workflow.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

struct InspectArgs {
    std::string cad_path;
    std::string scan_path;
    std::string config_path;
    std::string out_dir;
};

[[nodiscard]] std::string inspect_usage_text();

// Pure parser. `args` excludes the program name and the "inspect" token. Every
// flag takes one value and may appear once; all four are required.
[[nodiscard]] Status parse_inspect_args(const std::vector<std::string>& args, InspectArgs& out);

// Exit code of a completed inspection: the verdict codes of cli/exit_codes.hpp,
// or kRegistrationFailure when no verdict exists (SPEC §8.5, §9.5).
[[nodiscard]] int inspect_exit_code(const InspectionReportModel& model);

// Provisional exit-code class of a registration outcome (the SPEC §8.5 status
// mapping is pending): InvalidParameters is a configuration error, an internal
// failure is an internal error and every other non-success outcome is a
// registration failure.
[[nodiscard]] int registration_outcome_exit_code(registration::AutoRegistrationOutcome outcome);

// Entry point for argv[1] == "inspect". Help goes to stdout (exit 0); errors go
// to stderr; the summary goes to stdout.
int run_inspect_command(int argc, char** argv);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_INSPECT_COMMAND_HPP
