#ifndef SCAN_TO_CAD_VALIDATION_BENCHMARK_RECORD_HPP
#define SCAN_TO_CAD_VALIDATION_BENCHMARK_RECORD_HPP

// One benchmark run as an ordered set of named cells, and its CSV
// serialization (SPEC §14, §16.3, §17). Validation code only.
//
// Conventions
//  * Every column is declared once in benchmark_columns(); the header, the
//    rows and the tests all use that list. Setting an undeclared column is a
//    latched error.
//  * An unavailable value is the literal token "NA". It is distinct from a
//    numerical zero: a quantity that was measured as zero is written as 0.
//  * A stage or metric that does not apply to a protocol or method is "NA";
//    a stage that applies but was not reached is reported by the stage_*
//    columns as NOT_RUN, and one that ran and failed as FAILED.
//  * Units are part of the column name (_mm, _rad, _s, _fraction); counts and
//    dimensionless quantities carry no unit suffix.
//  * No NaN or Inf is ever written: set_real latches an error for a
//    non-finite value and the row is then refused by serialize_csv_row.
//  * Free text is sanitised (line breaks become spaces) and quoted by the CSV
//    writer when it contains a comma, quote or line break.

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "core/status.hpp"

namespace scan_to_cad::validation {

inline constexpr const char* kNotAvailable = "NA";

// The declared columns, in output order.
[[nodiscard]] const std::vector<std::string>& benchmark_columns();

class RunRecord {
public:
    RunRecord();  // every cell "NA"

    void set_text(const std::string& column, const std::string& value);
    // Fixed "%.12g" formatting. A non-finite value latches an error.
    void set_real(const std::string& column, double value);
    void set_real(const std::string& column, const std::optional<double>& value);
    void set_count(const std::string& column, std::uint64_t value);
    void set_bool(const std::string& column, bool value);
    void set_bool(const std::string& column, const std::optional<bool>& value);

    // Cell text; the column must be declared (throws std::out_of_range for an
    // undeclared name, which is a programming error).
    [[nodiscard]] const std::string& get(const std::string& column) const;
    [[nodiscard]] bool is_na(const std::string& column) const;
    [[nodiscard]] const std::vector<std::string>& cells() const { return cells_; }

    // OK unless an undeclared column was set or a non-finite value was given.
    [[nodiscard]] Status status() const { return status_; }

private:
    std::size_t index_of(const std::string& column);
    std::vector<std::string> cells_;
    Status status_;
};

// RFC 4180 quoting: the field is quoted when it contains a comma, a double
// quote, CR or LF; embedded quotes are doubled.
[[nodiscard]] std::string csv_quote(const std::string& field);

[[nodiscard]] std::string serialize_csv_header();
// Error (and `out` unchanged) when the record carries a latched error.
[[nodiscard]] Status serialize_csv_row(const RunRecord& record, std::string& out);

// One line per (protocol, config, coarse config, fixture, condition, method)
// group, with counts over ALL attempted runs of the group (rejected and
// inaccurate runs stay in the denominator).
[[nodiscard]] Status serialize_summary_csv(const std::vector<RunRecord>& records,
                                           std::string& out);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_BENCHMARK_RECORD_HPP
