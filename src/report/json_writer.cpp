#include "report/json_writer.hpp"

#include <array>
#include <charconv>
#include <cmath>
#include <utility>

namespace scan_to_cad {

namespace {

// Strict UTF-8 validation: rejects overlong forms, surrogates and code points
// above U+10FFFF.
bool is_valid_utf8(const std::string& s) {
    const auto* p = reinterpret_cast<const unsigned char*>(s.data());
    const std::size_t n = s.size();
    std::size_t i = 0;
    while (i < n) {
        const unsigned char c = p[i];
        if (c < 0x80) {
            ++i;
            continue;
        }
        std::size_t len = 0;
        std::uint32_t cp = 0;
        std::uint32_t min_cp = 0;
        if (c >= 0xC2 && c <= 0xDF) {
            len = 2; cp = c & 0x1Fu; min_cp = 0x80;
        } else if (c >= 0xE0 && c <= 0xEF) {
            len = 3; cp = c & 0x0Fu; min_cp = 0x800;
        } else if (c >= 0xF0 && c <= 0xF4) {
            len = 4; cp = c & 0x07u; min_cp = 0x10000;
        } else {
            return false;
        }
        if (i + len > n) {
            return false;
        }
        for (std::size_t k = 1; k < len; ++k) {
            if ((p[i + k] & 0xC0) != 0x80) {
                return false;
            }
            cp = (cp << 6) | (p[i + k] & 0x3Fu);
        }
        if (cp < min_cp || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
            return false;
        }
        i += len;
    }
    return true;
}

}  // namespace

void JsonWriter::field_double(const char* key, double v) {
    prefix(key);
    number(v);
}

void JsonWriter::field_u64(const char* key, std::uint64_t v) {
    prefix(key);
    std::array<char, 32> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v);
    if (r.ec != std::errc()) {
        fail("integer conversion failed");
        return;
    }
    out_.append(buf.data(), r.ptr);
}

void JsonWriter::field_bool(const char* key, bool v) {
    prefix(key);
    out_ += v ? "true" : "false";
}

void JsonWriter::field_string(const char* key, const std::string& s) {
    prefix(key);
    string(s);
}

void JsonWriter::field_null(const char* key) {
    prefix(key);
    out_ += "null";
}

void JsonWriter::field_optional_double(const char* key, const std::optional<double>& v) {
    if (v.has_value()) {
        field_double(key, *v);
    } else {
        field_null(key);
    }
}

void JsonWriter::field_optional_string(const char* key, const std::optional<std::string>& v) {
    if (v.has_value()) {
        field_string(key, *v);
    } else {
        field_null(key);
    }
}

void JsonWriter::field_double_array(const char* key, const double* v, std::size_t n) {
    prefix(key);
    out_.push_back('[');
    for (std::size_t i = 0; i < n; ++i) {
        if (i != 0) {
            out_ += ", ";
        }
        number(v[i]);
    }
    out_.push_back(']');
}

void JsonWriter::field_u64_array(const char* key, const std::vector<std::size_t>& v) {
    prefix(key);
    out_.push_back('[');
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i != 0) {
            out_ += ", ";
        }
        out_ += std::to_string(v[i]);
    }
    out_.push_back(']');
}

void JsonWriter::field_string_array(const char* key, const std::vector<std::string>& v) {
    prefix(key);
    out_.push_back('[');
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i != 0) {
            out_ += ", ";
        }
        string(v[i]);
    }
    out_.push_back(']');
}

std::string JsonWriter::finish() {
    out_.push_back('\n');
    return std::move(out_);
}

void JsonWriter::fail(const std::string& message) {
    if (error_.empty()) {
        error_ = message;
    }
}

void JsonWriter::indent(std::size_t depth) { out_.append(2 * depth, ' '); }

void JsonWriter::prefix(const char* key) {
    if (!has_items_.empty()) {
        out_ += has_items_.back() ? ",\n" : "\n";
        has_items_.back() = true;
        indent(has_items_.size());
    }
    if (key != nullptr) {
        string(key);
        out_ += ": ";
    }
}

void JsonWriter::open(const char* key, char bracket) {
    prefix(key);
    out_.push_back(bracket);
    has_items_.push_back(false);
}

void JsonWriter::close(char bracket) {
    if (has_items_.empty()) {
        fail("unbalanced JSON container");
        return;
    }
    const bool had = has_items_.back();
    has_items_.pop_back();
    if (had) {
        out_.push_back('\n');
        indent(has_items_.size());
    }
    out_.push_back(bracket);
}

void JsonWriter::number(double v) {
    if (!std::isfinite(v)) {
        fail("non-finite number in report");
        return;
    }
    if (v == 0.0) {
        v = 0.0;  // drops the sign of a negative zero
    }
    std::array<char, 64> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v,
                                 std::chars_format::general, 17);
    if (r.ec != std::errc()) {
        fail("number conversion failed");
        return;
    }
    out_.append(buf.data(), r.ptr);
}

void JsonWriter::string(const std::string& s) {
    if (!is_valid_utf8(s)) {
        fail("invalid UTF-8 in report string");
        return;
    }
    out_.push_back('"');
    for (const char ch : s) {
        const auto c = static_cast<unsigned char>(ch);
        if (ch == '"') {
            out_ += "\\\"";
        } else if (ch == '\\') {
            out_ += "\\\\";
        } else if (ch == '\n') {
            out_ += "\\n";
        } else if (ch == '\r') {
            out_ += "\\r";
        } else if (ch == '\t') {
            out_ += "\\t";
        } else if (c < 0x20 || c == 0x7F) {
            static const char* const hex = "0123456789abcdef";
            out_ += "\\u00";
            out_.push_back(hex[c >> 4]);
            out_.push_back(hex[c & 0xF]);
        } else {
            out_.push_back(ch);
        }
    }
    out_.push_back('"');
}

}  // namespace scan_to_cad
