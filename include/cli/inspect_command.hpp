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

// Exit class of a registration classification (SPEC §6.9, §8.5, §17): a §8.5
// status or an unmapped registration failure is a registration failure (5),
// rejected parameters are an input/configuration error (2), an internal
// inconsistency is an internal error (6). Success returns 0 and the verdict
// decides the actual exit code (inspect_exit_code).
[[nodiscard]] int registration_classification_exit_code(
    const registration::RegistrationClassification& c);

// Entry point for argv[1] == "inspect". Help goes to stdout (exit 0); errors go
// to stderr; the summary goes to stdout.
int run_inspect_command(int argc, char** argv);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_INSPECT_COMMAND_HPP
