#include "io/json_reader.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <iterator>
#include <system_error>

namespace scan_to_cad {

const JsonValue* JsonValue::find(const std::string& key) const {
    if (type != Type::Object) return nullptr;
    for (const auto& m : members) {
        if (m.first == key) return &m.second;
    }
    return nullptr;
}

namespace {

class Parser {
public:
    explicit Parser(const std::string& t) : s_(t) {}

    Status run(JsonValue& out) {
        if (s_.size() >= 3 && static_cast<unsigned char>(s_[0]) == 0xEF &&
            static_cast<unsigned char>(s_[1]) == 0xBB && static_cast<unsigned char>(s_[2]) == 0xBF) {
            return err("byte-order mark is not accepted");
        }
        skip_ws();
        JsonValue v;
        if (!value(v, 0)) return status_;
        skip_ws();
        if (pos_ != s_.size()) return err("unexpected text after the JSON document");
        out = std::move(v);
        return Status::ok();
    }

private:
    const std::string& s_;
    std::size_t pos_ = 0, line_ = 1, col_ = 1;
    Status status_;

    bool at_end() const { return pos_ >= s_.size(); }
    char peek() const { return s_[pos_]; }
    void advance() {
        if (s_[pos_] == '\n') {
            ++line_;
            col_ = 1;
        } else {
            ++col_;
        }
        ++pos_;
    }
    Status err(const std::string& m) const {
        return Status::error("JSON error at line " + std::to_string(line_) + ", column " +
                             std::to_string(col_) + ": " + m);
    }
    bool fail(const std::string& m) {
        status_ = err(m);
        return false;
    }
    void skip_ws() {
        while (!at_end() && (peek() == ' ' || peek() == '\t' || peek() == '\n' || peek() == '\r')) {
            advance();
        }
    }

    bool value(JsonValue& v, std::size_t depth) {
        if (at_end()) return fail("unexpected end of input");
        v.line = line_;
        v.column = col_;
        const char c = peek();
        if (c == '{') return object(v, depth);
        if (c == '[') return array(v, depth);
        if (c == '"') {
            v.type = JsonValue::Type::String;
            return string(v.text);
        }
        if (c == '-' || (c >= '0' && c <= '9')) return number(v);
        if (literal("true")) {
            v.type = JsonValue::Type::Bool;
            v.boolean = true;
            return true;
        }
        if (status_.is_ok() && literal("false")) {
            v.type = JsonValue::Type::Bool;
            return true;
        }
        if (status_.is_ok() && literal("null")) {
            v.type = JsonValue::Type::Null;
            return true;
        }
        if (!status_.is_ok()) return false;
        return fail(std::string("unexpected character '") + c + "'");
    }

    bool literal(const char* word) {
        std::size_t n = 0;
        while (word[n] != '\0') ++n;
        if (s_.compare(pos_, n, word) != 0) return false;
        const std::size_t after = pos_ + n;
        if (after < s_.size()) {
            const char c = s_[after];
            if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
                c == '_') {
                return false;
            }
        }
        for (std::size_t i = 0; i < n; ++i) advance();
        return true;
    }

    bool number(JsonValue& v) {
        const std::size_t start = pos_;
        if (peek() == '-') advance();
        if (at_end()) return fail("incomplete number");
        if (peek() == '0') {
            advance();
            if (!at_end() && peek() >= '0' && peek() <= '9') return fail("leading zero in number");
        } else if (peek() >= '1' && peek() <= '9') {
            while (!at_end() && peek() >= '0' && peek() <= '9') advance();
        } else {
            return fail("invalid number (NaN, Infinity and signs other than '-' are not JSON)");
        }
        if (!at_end() && peek() == '.') {
            advance();
            if (at_end() || peek() < '0' || peek() > '9') return fail("digits required after '.'");
            while (!at_end() && peek() >= '0' && peek() <= '9') advance();
        }
        if (!at_end() && (peek() == 'e' || peek() == 'E')) {
            advance();
            if (!at_end() && (peek() == '+' || peek() == '-')) advance();
            if (at_end() || peek() < '0' || peek() > '9') return fail("digits required in exponent");
            while (!at_end() && peek() >= '0' && peek() <= '9') advance();
        }
        v.type = JsonValue::Type::Number;
        v.text = s_.substr(start, pos_ - start);
        double d = 0.0;
        if (!json_as_double(v, d)) return fail("number is outside the double range");
        return true;
    }

    static void append_utf8(std::string& out, std::uint32_t cp) {
        if (cp < 0x80) {
            out += static_cast<char>(cp);
        } else if (cp < 0x800) {
            out += static_cast<char>(0xC0 | (cp >> 6));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else if (cp < 0x10000) {
            out += static_cast<char>(0xE0 | (cp >> 12));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else {
            out += static_cast<char>(0xF0 | (cp >> 18));
            out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        }
    }

    bool hex4(std::uint32_t& cp) {
        cp = 0;
        for (int i = 0; i < 4; ++i) {
            if (at_end()) return fail("incomplete \\u escape");
            const char c = peek();
            std::uint32_t d = 0;
            if (c >= '0' && c <= '9') d = static_cast<std::uint32_t>(c - '0');
            else if (c >= 'a' && c <= 'f') d = static_cast<std::uint32_t>(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = static_cast<std::uint32_t>(c - 'A' + 10);
            else return fail("invalid hexadecimal digit in \\u escape");
            cp = cp * 16 + d;
            advance();
        }
        return true;
    }

    // Validates one UTF-8 sequence starting with lead byte `b0` at the current
    // position (already consumed) and appends it.
    bool utf8_sequence(unsigned char b0, std::string& out) {
        std::size_t extra = 0;
        std::uint32_t cp = 0;
        if (b0 >= 0xC2 && b0 <= 0xDF) { extra = 1; cp = b0 & 0x1F; }
        else if (b0 >= 0xE0 && b0 <= 0xEF) { extra = 2; cp = b0 & 0x0F; }
        else if (b0 >= 0xF0 && b0 <= 0xF4) { extra = 3; cp = b0 & 0x07; }
        else return fail("invalid UTF-8");
        for (std::size_t i = 0; i < extra; ++i) {
            if (at_end()) return fail("truncated UTF-8 sequence");
            const unsigned char b = static_cast<unsigned char>(peek());
            if ((b & 0xC0) != 0x80) return fail("invalid UTF-8");
            cp = (cp << 6) | (b & 0x3F);
            advance();
        }
        const std::uint32_t min = extra == 1 ? 0x80 : (extra == 2 ? 0x800 : 0x10000);
        if (cp < min || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
            return fail("invalid UTF-8 (overlong, surrogate or out of range)");
        }
        append_utf8(out, cp);
        return true;
    }

    bool string(std::string& out) {
        out.clear();
        advance();  // opening quote
        while (true) {
            if (at_end()) return fail("unterminated string");
            const unsigned char c = static_cast<unsigned char>(peek());
            if (c == '"') {
                advance();
                return true;
            }
            if (c < 0x20) return fail("control character in string");
            if (c == '\\') {
                advance();
                if (at_end()) return fail("unterminated escape");
                const char e = peek();
                advance();
                switch (e) {
                    case '"': out += '"'; break;
                    case '\\': out += '\\'; break;
                    case '/': out += '/'; break;
                    case 'b': out += '\b'; break;
                    case 'f': out += '\f'; break;
                    case 'n': out += '\n'; break;
                    case 'r': out += '\r'; break;
                    case 't': out += '\t'; break;
                    case 'u': {
                        std::uint32_t cp = 0;
                        if (!hex4(cp)) return false;
                        if (cp >= 0xD800 && cp <= 0xDBFF) {
                            if (pos_ + 1 < s_.size() && peek() == '\\' && s_[pos_ + 1] == 'u') {
                                advance();
                                advance();
                                std::uint32_t lo = 0;
                                if (!hex4(lo)) return false;
                                if (lo < 0xDC00 || lo > 0xDFFF) {
                                    return fail("invalid low surrogate in \\u escape");
                                }
                                cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                            } else {
                                return fail("lone high surrogate in \\u escape");
                            }
                        } else if (cp >= 0xDC00 && cp <= 0xDFFF) {
                            return fail("lone low surrogate in \\u escape");
                        }
                        append_utf8(out, cp);
                        break;
                    }
                    default:
                        return fail(std::string("invalid escape '\\") + e + "'");
                }
                continue;
            }
            advance();
            if (c < 0x80) {
                out += static_cast<char>(c);
            } else if (!utf8_sequence(c, out)) {
                return false;
            }
        }
    }

    bool array(JsonValue& v, std::size_t depth) {
        if (depth + 1 > kJsonMaxDepth) return fail("nesting is too deep");
        v.type = JsonValue::Type::Array;
        advance();
        skip_ws();
        if (!at_end() && peek() == ']') {
            advance();
            return true;
        }
        while (true) {
            skip_ws();
            JsonValue item;
            if (!value(item, depth + 1)) return false;
            v.items.push_back(std::move(item));
            skip_ws();
            if (at_end()) return fail("unterminated array");
            if (peek() == ',') {
                advance();
                continue;
            }
            if (peek() == ']') {
                advance();
                return true;
            }
            return fail("expected ',' or ']'");
        }
    }

    bool object(JsonValue& v, std::size_t depth) {
        if (depth + 1 > kJsonMaxDepth) return fail("nesting is too deep");
        v.type = JsonValue::Type::Object;
        advance();
        skip_ws();
        if (!at_end() && peek() == '}') {
            advance();
            return true;
        }
        while (true) {
            skip_ws();
            if (at_end() || peek() != '"') return fail("expected a string key");
            const std::size_t kl = line_, kc = col_;
            std::string key;
            if (!string(key)) return false;
            for (const auto& m : v.members) {
                if (m.first == key) {
                    status_ = Status::error("JSON error at line " + std::to_string(kl) +
                                            ", column " + std::to_string(kc) +
                                            ": duplicate key '" + key + "'");
                    return false;
                }
            }
            skip_ws();
            if (at_end() || peek() != ':') return fail("expected ':'");
            advance();
            skip_ws();
            JsonValue member;
            if (!value(member, depth + 1)) return false;
            v.members.emplace_back(std::move(key), std::move(member));
            skip_ws();
            if (at_end()) return fail("unterminated object");
            if (peek() == ',') {
                advance();
                continue;
            }
            if (peek() == '}') {
                advance();
                return true;
            }
            return fail("expected ',' or '}'");
        }
    }
};

}  // namespace

Status parse_json(const std::string& text, JsonValue& out) { return Parser(text).run(out); }

Status read_json_file(const std::string& path, JsonValue& out) {
    std::error_code ec;
    if (!std::filesystem::is_regular_file(path, ec)) {
        return Status::error("cannot read JSON file " + path + ": not a readable regular file");
    }
    std::ifstream f(path, std::ios::binary);
    if (!f) return Status::error("cannot read JSON file " + path + ": cannot open the file");
    const std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    if (f.bad()) return Status::error("cannot read JSON file " + path + ": read failure");
    const Status s = parse_json(text, out);
    if (!s.is_ok()) return Status::error(path + ": " + s.message());
    return Status::ok();
}

bool json_as_u64(const JsonValue& v, std::uint64_t& out) {
    if (v.type != JsonValue::Type::Number || v.text.empty()) return false;
    for (const char c : v.text) {
        if (c < '0' || c > '9') return false;
    }
    std::uint64_t x = 0;
    const auto r = std::from_chars(v.text.data(), v.text.data() + v.text.size(), x);
    if (r.ec != std::errc() || r.ptr != v.text.data() + v.text.size()) return false;
    out = x;
    return true;
}

bool json_as_double(const JsonValue& v, double& out) {
    if (v.type != JsonValue::Type::Number) return false;
    double d = 0.0;
    const auto r = std::from_chars(v.text.data(), v.text.data() + v.text.size(), d);
    if (r.ec != std::errc() || r.ptr != v.text.data() + v.text.size() || !std::isfinite(d)) {
        return false;
    }
    out = d;
    return true;
}

}  // namespace scan_to_cad
