#ifndef SCAN_TO_CAD_CLI_EXIT_CODES_HPP
#define SCAN_TO_CAD_CLI_EXIT_CODES_HPP

// Process exit codes (SPEC §6.9). Code 1 is reserved for the legacy
// reference-surface workflow failure, which is defined in main.cpp. Codes 3 to
// 7 are the verdict, registration-failure and internal-error codes of
// `inspect`; `simulate` uses 0, 2 and 6. Output publication failure of
// `inspect` is an internal error (6), never a verdict.

namespace scan_to_cad::cli_exit {

inline constexpr int kPass = 0;
inline constexpr int kInputOrConfigError = 2;  // equals the legacy usage-error code
inline constexpr int kFail = 3;
inline constexpr int kInsufficientCoverage = 4;
inline constexpr int kRegistrationFailure = 5;
inline constexpr int kInternalError = 6;
// INCONCLUSIVE verdict (SPEC §9.5). Appended so that existing codes keep their values.
inline constexpr int kInconclusive = 7;

}  // namespace scan_to_cad::cli_exit

#endif  // SCAN_TO_CAD_CLI_EXIT_CODES_HPP
