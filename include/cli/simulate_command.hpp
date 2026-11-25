#ifndef SCAN_TO_CAD_CLI_SIMULATE_COMMAND_HPP
#define SCAN_TO_CAD_CLI_SIMULATE_COMMAND_HPP

// `simulate` command: argument parsing and process-level behaviour (SPEC §6.9,
// §10). No scientific parameter has a default; every value is an explicit
// argument. Exit codes are defined in cli/exit_codes.hpp.

#include <string>
#include <vector>

#include "cli/simulate_scan.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

// Complete syntax and examples.
[[nodiscard]] std::string simulate_usage_text();

// Pure parser. `args` excludes the program name and the "simulate" token. On
// failure the error names the offending flag; `cfg` is then unspecified.
[[nodiscard]] Status parse_simulate_args(const std::vector<std::string>& args,
                                         SimulateScanConfig& cfg);

// Entry point for argv[1] == "simulate". Usage goes to stdout for --help/-h
// (exit 0); errors go to stderr; a summary goes to stdout on success.
int run_simulate_command(int argc, char** argv);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_SIMULATE_COMMAND_HPP
