#ifndef SCAN_TO_CAD_IO_JSON_READER_HPP
#define SCAN_TO_CAD_IO_JSON_READER_HPP

// Minimal strict JSON reader for the inspection configuration (SPEC §4.3,
// §6.2, §24 D8: no new library). It is not a general-purpose JSON framework.
//
// Grammar: RFC 8259. The reader rejects, with the line and column of the
// offence in the message: trailing text after the document, a duplicate key in
// one object, a control character in a string, an invalid escape or Unicode
// escape (lone surrogates included), invalid UTF-8, a byte-order mark, the
// literals NaN and Infinity, leading zeros, a number outside the double range
// (it would round to Inf), and nesting deeper than kJsonMaxDepth (recursion is
// bounded). Numbers keep their source text so that integers are converted
// exactly (json_as_u64) and never through a double.

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "core/status.hpp"

namespace scan_to_cad {

// Maximum nesting depth of arrays and objects (an implementation limit that
// bounds the recursion; the inspection configuration needs 4).
inline constexpr std::size_t kJsonMaxDepth = 32;

struct JsonValue {
    enum class Type { Null, Bool, Number, String, Array, Object };
    Type type = Type::Null;
    bool boolean = false;
    std::string text;  // Number: source token; String: decoded UTF-8
    std::vector<JsonValue> items;                            // Array
    std::vector<std::pair<std::string, JsonValue>> members;  // Object, in file order
    std::size_t line = 1;    // position of the value in the source (1-based)
    std::size_t column = 1;

    // Member of an object, or nullptr (also for a non-object).
    [[nodiscard]] const JsonValue* find(const std::string& key) const;
};

[[nodiscard]] Status parse_json(const std::string& text, JsonValue& out);

// Reads the whole file and parses it. Errors name the path.
[[nodiscard]] Status read_json_file(const std::string& path, JsonValue& out);

// Exact conversions of a Number value. json_as_u64 accepts only an unsigned
// decimal integer token without sign, fraction or exponent that fits in 64
// bits. json_as_double accepts any Number whose value is finite.
[[nodiscard]] bool json_as_u64(const JsonValue& v, std::uint64_t& out);
[[nodiscard]] bool json_as_double(const JsonValue& v, double& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_JSON_READER_HPP
