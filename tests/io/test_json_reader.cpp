// Strict JSON reader of the inspection configuration (SPEC §4.3, §17).

#include <cstdint>
#include <string>

#include <gtest/gtest.h>

#include "io/json_reader.hpp"

namespace {

using namespace scan_to_cad;

Status parse(const std::string& t, JsonValue* out = nullptr) {
    JsonValue v;
    const Status s = parse_json(t, v);
    if (out != nullptr) *out = v;
    return s;
}

TEST(JsonReader, ParsesObjectsArraysAndPreservesMemberOrder) {
    JsonValue v;
    ASSERT_TRUE(parse("{\"b\": [1, 2.5, -3e2], \"a\": {\"t\": true, \"f\": false, \"n\": null}}", &v).is_ok());
    ASSERT_EQ(v.type, JsonValue::Type::Object);
    EXPECT_EQ(v.members[0].first, "b");
    EXPECT_EQ(v.members[1].first, "a");
    const JsonValue* a = v.find("a");
    ASSERT_NE(a, nullptr);
    EXPECT_TRUE(a->find("t")->boolean);
    EXPECT_FALSE(a->find("f")->boolean);
    EXPECT_EQ(a->find("n")->type, JsonValue::Type::Null);
    double d = 0;
    ASSERT_TRUE(json_as_double(v.find("b")->items[2], d));
    EXPECT_EQ(d, -300.0);
    EXPECT_EQ(v.find("missing"), nullptr);
}

TEST(JsonReader, RejectsDuplicateKeysAndReportsThePosition) {
    const Status s = parse("{\n  \"a\": 1,\n  \"a\": 2\n}");
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("duplicate key 'a'"), std::string::npos) << s.message();
    EXPECT_NE(s.message().find("line 3"), std::string::npos) << s.message();
    // The same key in different objects is fine.
    EXPECT_TRUE(parse("{\"a\": {\"a\": 1}}").is_ok());
}

TEST(JsonReader, RejectsMalformedDocuments) {
    for (const char* bad : {"", "   ", "{", "{\"a\"}", "{\"a\": }", "[1,]", "{\"a\": 1,}", "[1 2]",
                            "{a: 1}", "{\"a\": 1} x", "1 2", "'a'", "{\"a\": tru}", "nul",
                            "\xEF\xBB\xBF{}", "{\"a\": 1}}"}) {
        EXPECT_FALSE(parse(bad).is_ok()) << bad;
    }
}

TEST(JsonReader, RejectsInvalidNumbers) {
    for (const char* bad : {"[01]", "[1.]", "[.5]", "[+1]", "[1e]", "[1e+]", "[-]", "[NaN]",
                            "[Infinity]", "[-Infinity]", "[0x10]", "[1e999]", "[-1e999]", "[1,e5]"}) {
        EXPECT_FALSE(parse(bad).is_ok()) << bad;
    }
    for (const char* good : {"[0]", "[-0]", "[0.5]", "[1e5]", "[1E-5]", "[-12.5e+3]"}) {
        EXPECT_TRUE(parse(good).is_ok()) << good;
    }
}

TEST(JsonReader, IntegersAreConvertedExactlyAndOnlyWhenIntegral) {
    JsonValue v;
    ASSERT_TRUE(parse("[18446744073709551615, 18446744073709551616, 1.0, -1, 1e3, 0]", &v).is_ok());
    std::uint64_t u = 0;
    ASSERT_TRUE(json_as_u64(v.items[0], u));
    EXPECT_EQ(u, 18446744073709551615ull);  // exact: never routed through a double
    EXPECT_FALSE(json_as_u64(v.items[1], u));  // 2^64 does not fit
    EXPECT_FALSE(json_as_u64(v.items[2], u));  // fraction
    EXPECT_FALSE(json_as_u64(v.items[3], u));  // sign
    EXPECT_FALSE(json_as_u64(v.items[4], u));  // exponent
    EXPECT_TRUE(json_as_u64(v.items[5], u));
    EXPECT_EQ(u, 0u);
}

TEST(JsonReader, DecodesEscapesAndUnicode) {
    JsonValue v;
    ASSERT_TRUE(parse("\"a\\\"b\\\\c\\/d\\b\\f\\n\\r\\t \\u00e9 \\ud83d\\ude00 é\"", &v).is_ok());
    EXPECT_EQ(v.text, std::string("a\"b\\c/d\b\f\n\r\t \xC3\xA9 \xF0\x9F\x98\x80 \xC3\xA9"));
}

TEST(JsonReader, RejectsInvalidStrings) {
    for (const char* bad : {"\"abc", "\"a\\xb\"", "\"\\u12\"", "\"\\u12G4\"", "\"\\ud83d\"",
                            "\"\\ude00\"", "\"\\ud83d\\u0041\"", "\"a\nb\"", "\"a\tb\"",
                            "\"\xC3\"", "\"\xC0\x80\"", "\"\xED\xA0\x80\"", "\"\xFF\"",
                            "\"\xF4\x90\x80\x80\"", "\"a\\"}) {
        EXPECT_FALSE(parse(bad).is_ok()) << bad;
    }
}

TEST(JsonReader, BoundsTheNestingDepth) {
    std::string ok(kJsonMaxDepth, '['), ok_close(kJsonMaxDepth, ']');
    EXPECT_TRUE(parse(ok + ok_close).is_ok());
    std::string deep(kJsonMaxDepth + 1, '['), deep_close(kJsonMaxDepth + 1, ']');
    const Status s = parse(deep + deep_close);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("deep"), std::string::npos);
    // A pathological document must fail cleanly, not exhaust the stack.
    EXPECT_FALSE(parse(std::string(200000, '[')).is_ok());
    std::string objs;
    for (int i = 0; i < 100000; ++i) objs += "{\"a\":";
    EXPECT_FALSE(parse(objs).is_ok());
}

TEST(JsonReader, MissingFileIsAnErrorNamingThePath) {
    JsonValue v;
    const Status s = read_json_file("/nonexistent/dir/none.json", v);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("none.json"), std::string::npos);
}

}  // namespace
