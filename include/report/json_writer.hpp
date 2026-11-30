#ifndef SCAN_TO_CAD_REPORT_JSON_WRITER_HPP
#define SCAN_TO_CAD_REPORT_JSON_WRITER_HPP

// Minimal deterministic JSON emitter for the inspection report (SPEC §5.2,
// §17, §24 D8: a minimal project writer, no new library). It follows the
// proven pattern of the two private writers of the repository (two-space
// indentation, LF endings, insertion-ordered keys, errors latched and
// reported once) and adds control-character escaping.
//
// Numbers: shortest round-trip representation with at most 17 significant
// digits (`std::to_chars`, general format, a valid JSON number). A non-finite
// number is never written: the error is latched and finish() must not be
// used. Strings must be valid UTF-8; quote, backslash and control characters
// are escaped. Unavailable values are written with the *_null / optional
// helpers, never as zero.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace scan_to_cad {

class JsonWriter {
public:
    void begin_object(const char* key = nullptr) { open(key, '{'); }
    void end_object() { close('}'); }
    void begin_array(const char* key = nullptr) { open(key, '['); }
    void end_array() { close(']'); }

    void field_double(const char* key, double v);
    void field_u64(const char* key, std::uint64_t v);
    void field_bool(const char* key, bool v);
    void field_string(const char* key, const std::string& s);
    void field_null(const char* key);
    void field_optional_double(const char* key, const std::optional<double>& v);
    void field_optional_string(const char* key, const std::optional<std::string>& v);
    // Single-line array of numbers / unsigned integers / strings.
    void field_double_array(const char* key, const double* v, std::size_t n);
    void field_u64_array(const char* key, const std::vector<std::size_t>& v);
    void field_string_array(const char* key, const std::vector<std::string>& v);
    // Array element helpers (key == nullptr inside an array are the same
    // calls with a null key).

    [[nodiscard]] bool ok() const { return error_.empty(); }
    [[nodiscard]] const std::string& error() const { return error_; }
    // Final text with the terminating newline (call only when ok()).
    [[nodiscard]] std::string finish();

private:
    void fail(const std::string& message);
    void indent(std::size_t depth);
    void prefix(const char* key);
    void open(const char* key, char bracket);
    void close(char bracket);
    void number(double v);
    void string(const std::string& s);

    std::string out_;
    std::string error_;
    std::vector<bool> has_items_;  // one entry per open container
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_JSON_WRITER_HPP
