// Production scan reader (SPEC §4.2, §11, §17): supported PLY and PCD variants,
// non-finite coordinates, unit conversion, point order, and the malformed
// inputs that Open3D 0.19.0 accepts silently (docs/inspection_command.md).
// Exact comparisons are valid because the files store the doubles exactly (or
// as floats of exactly representable values); unit conversion is one
// multiplication by the exact factor, compared with the same expression.

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "io/scan_reader.hpp"
#include "scan_test_files.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::testfiles;
namespace fs = std::filesystem;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

const std::vector<Row> kRows = {{1.0, 2.0, 3.0}, {-4.5, 0.25, 8.0}, {0.0, -0.5, 1024.0}};
const std::vector<Row> kRowsNonFinite = {
    {1.0, 2.0, 3.0}, {kNaN, 2.0, 3.0}, {4.0, kInf, 6.0}, {7.0, 8.0, -kInf}, {0.5, 0.5, 0.5}};

class ScanReader : public ::testing::Test {
protected:
    void SetUp() override { dir_ = make_temp_dir("scan_reader_test"); }
    void TearDown() override { fs::remove_all(dir_); }
    std::string write(const std::string& name, const std::string& bytes) {
        write_bytes(dir_ / name, bytes);
        return (dir_ / name).string();
    }
    fs::path dir_;
};

void expect_points(const PointCloud& c, const std::vector<Row>& rows, double factor = 1.0) {
    ASSERT_EQ(c.size(), rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (int k = 0; k < 3; ++k) {
            const double expected = std::isfinite(rows[i][k]) ? rows[i][k] * factor : rows[i][k];
            const double got = c.point_mm(i)[k];
            if (std::isnan(expected)) {
                EXPECT_TRUE(std::isnan(got)) << i << "," << k;
            } else {
                EXPECT_EQ(got, expected) << i << "," << k;
            }
        }
    }
}

TEST_F(ScanReader, BinaryPlyVariantsPreserveOrderCountAndNonFiniteValues) {
    for (const bool as_double : {true, false}) {
        for (const bool big : {false, true}) {
            SCOPED_TRACE(std::string(as_double ? "double " : "float ") + (big ? "BE" : "LE"));
            const std::string p = write("a.ply", ply_binary(kRowsNonFinite, as_double, big,
                                                            kRowsNonFinite.size()));
            PointCloud c;
            ASSERT_TRUE(load_scan(p, LengthUnit::Millimetre, c).is_ok());
            expect_points(c, kRowsNonFinite);
            EXPECT_FALSE(c.is_finite(1));
            EXPECT_FALSE(c.is_finite(2));
            EXPECT_FALSE(c.is_finite(3));
        }
    }
}

TEST_F(ScanReader, AsciiPlyKeepsNanAndRejectsInfExplicitly) {
    PointCloud c;
    const std::vector<Row> nan_only = {{1.0, 2.0, 3.0}, {kNaN, kNaN, kNaN}, {7.0, 8.0, 9.0}};
    ASSERT_TRUE(load_scan(write("n.ply", ply_ascii(nan_only, 3)), LengthUnit::Millimetre, c).is_ok());
    expect_points(c, nan_only);

    PointCloud untouched;
    const Status s = load_scan(write("i.ply", ply_ascii(kRowsNonFinite, 5)),
                               LengthUnit::Millimetre, untouched);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("inf"), std::string::npos) << s.message();
    EXPECT_NE(s.message().find("i.ply"), std::string::npos);
    EXPECT_EQ(untouched.size(), 0u);  // output unchanged on failure
}

TEST_F(ScanReader, PcdAsciiAndBinaryKeepNanAndInf) {
    PointCloud a, b, bf;
    ASSERT_TRUE(load_scan(write("a.pcd", pcd_ascii(kRowsNonFinite, 5)), LengthUnit::Millimetre, a).is_ok());
    expect_points(a, kRowsNonFinite);
    ASSERT_TRUE(load_scan(write("b.pcd", pcd_binary(kRowsNonFinite, 5, false)),
                          LengthUnit::Millimetre, b).is_ok());
    expect_points(b, kRowsNonFinite);
    // ASCII PCD with 4-byte declared coordinates.
    std::string a4 = pcd_header(5, 1, 5, "ascii", "x y z", "4 4 4");
    for (const Row& r : kRowsNonFinite) a4 += num_text(r[0]) + " " + num_text(r[1]) + " " + num_text(r[2]) + "\n";
    ASSERT_TRUE(load_scan(write("a4.pcd", a4), LengthUnit::Millimetre, bf).is_ok());
    expect_points(bf, kRowsNonFinite);
}

TEST_F(ScanReader, BinaryPcdWithEightByteCoordinatesIsRejectedNotReadAsZero) {
    // Open3D 0.19.0 reports success and returns all-zero coordinates for this layout.
    PointCloud c;
    const Status s = load_scan(write("d8.pcd", pcd_binary(kRows, 3, true)), LengthUnit::Millimetre, c);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("4-byte"), std::string::npos) << s.message();
}

TEST_F(ScanReader, ExtraPcdFieldBeforeTheCoordinatesIsNeverMisread) {
    std::string s = pcd_header(2, 1, 2, "binary", "rgb x y z", "4 4 4 4", "F F F F", "1 1 1 1");
    for (const Row& r : std::vector<Row>{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}}) {
        put<float>(s, 0.0f, false);
        for (int k = 0; k < 3; ++k) put<float>(s, static_cast<float>(r[k]), false);
    }
    PointCloud c;
    const Status st = load_scan(write("rgb.pcd", s), LengthUnit::Millimetre, c);
    if (st.is_ok()) expect_points(c, {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}});
}

TEST_F(ScanReader, ExtraVertexPropertiesAfterTheCoordinatesAreAccepted) {
    const std::string props =
        "property double x\nproperty double y\nproperty double z\nproperty uchar red\n";
    std::vector<Row> rows = {{1.0, 2.0, 3.0, 200}, {4.0, 5.0, 6.0, 7}};
    PointCloud c;
    ASSERT_TRUE(load_scan(write("c.ply", ply_ascii(rows, 2, props)), LengthUnit::Millimetre, c).is_ok());
    expect_points(c, {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}});
}

TEST_F(ScanReader, ExtraPropertyBeforeTheCoordinatesIsNeverMisread) {
    // Whatever the backend does with this layout, wrong coordinates must not be returned.
    const std::string props =
        "property uchar red\nproperty double x\nproperty double y\nproperty double z\n";
    std::vector<Row> rows = {{9, 1.0, 2.0, 3.0}, {8, 4.0, 5.0, 6.0}};
    PointCloud c;
    const Status s = load_scan(write("d.ply", ply_ascii(rows, 2, props)), LengthUnit::Millimetre, c);
    if (s.is_ok()) expect_points(c, {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}});
}

TEST_F(ScanReader, UnitConversionScalesFiniteCoordinatesOnlyAndKeepsOrder) {
    struct U { LengthUnit u; double f; };
    for (const U& x : {U{LengthUnit::Millimetre, 1.0}, U{LengthUnit::Centimetre, 10.0},
                       U{LengthUnit::Metre, 1000.0}, U{LengthUnit::Micrometre, 0.001},
                       U{LengthUnit::Inch, 25.4}}) {
        PointCloud c;
        ASSERT_TRUE(load_scan(write("u.ply", ply_binary(kRowsNonFinite, true, false, 5)), x.u, c).is_ok());
        expect_points(c, kRowsNonFinite, x.f);
    }
    // A finite coordinate whose conversion overflows is an error, not Inf.
    PointCloud c;
    const Status s = load_scan(write("o.ply", ply_binary({{1e308, 0.0, 0.0}}, true, false, 1)),
                               LengthUnit::Metre, c);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("overflow"), std::string::npos);
}

TEST_F(ScanReader, MalformedAndUnsupportedFilesAreRejectedWithTheFileName) {
    const std::string tri = ply_ascii({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, 3, "property double x\nproperty double y\nproperty double z\n",
                                      "element face 1\nproperty list uchar int vertex_indices\n");
    struct Case { std::string name, bytes, expect; };
    const std::vector<Case> cases = {
        {"empty.ply", "", "empty"},
        {"zero.ply", ply_ascii({}, 0), "empty"},
        {"garbage.ply", "not a ply file\n", "not a PLY"},
        {"noz.ply", ply_ascii({{0.1, 0.2}, {1.0, 2.0}}, 2, "property double x\nproperty double y\n"), "x, y and z"},
        {"trunc_ascii.ply", ply_ascii(kRows, 4), "data lines"},
        {"extra_ascii.ply", ply_ascii(kRows, 2), "data lines"},
        {"trunc_bin.ply", ply_binary(kRows, true, false, 4), "incomplete"},
        {"extra_bin.ply", ply_binary(kRows, true, false, 2), "longer"},
        {"mesh.ply", tri.substr(0, tri.find("end_header")) + "end_header\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n", "element"},
        {"list.ply", ply_binary(kRows, true, false, 3, "property list uchar int extra\n"), "list"},
        {"badtype.ply", ply_ascii(kRows, 3, "property double x\nproperty double y\nproperty double z\nproperty string s\n"), "type"},
        {"intcoord.ply", ply_ascii(kRows, 3, "property int x\nproperty int y\nproperty int z\n"), "float"},
        {"trunc.pcd", pcd_ascii(kRows, 4), "data lines"},
        {"extra.pcd", pcd_ascii(kRows, 2), "data lines"},
        {"trunc_bin.pcd", pcd_binary(kRows, 4, false), "incomplete"},
        {"extra_bin.pcd", pcd_binary(kRows, 2, false), "longer"},
        {"mismatch.pcd", pcd_header(2, 1, 3, "ascii") + "1 2 3\n4 5 6\n7 8 9\n", "WIDTH"},
        {"compressed.pcd", pcd_header(3, 1, 3, "binary_compressed") + "xxxx", "binary_compressed"},
        {"noz.pcd", pcd_header(2, 1, 2, "ascii", "x y", "8 8", "F F", "1 1") + "1 2\n3 4\n", "x, y and z"},
        {"count2.pcd", pcd_header(1, 1, 1, "ascii", "x y z", "8 8 8", "F F F", "1 1 2") + "1 2 3 4\n", "COUNT"},
        {"inttype.pcd", pcd_header(1, 1, 1, "ascii", "x y z", "4 4 4", "I I I") + "1 2 3\n", "TYPE F"},
    };
    for (const Case& c : cases) {
        if (c.expect.empty()) continue;
        SCOPED_TRACE(c.name);
        PointCloud out;
        const Status s = load_scan(write(c.name, c.bytes), LengthUnit::Millimetre, out);
        ASSERT_FALSE(s.is_ok());
        EXPECT_NE(s.message().find(c.name), std::string::npos) << s.message();
        EXPECT_NE(s.message().find(c.expect), std::string::npos) << s.message();
        EXPECT_EQ(out.size(), 0u);
    }
}

TEST_F(ScanReader, AsciiLineWithTheWrongNumberOfValuesIsRejected) {
    PointCloud c;
    const Status s = load_scan(
        write("short.ply", "ply\nformat ascii 1.0\nelement vertex 2\nproperty double x\n"
                           "property double y\nproperty double z\nend_header\n1 2 3\n4 5\n"),
        LengthUnit::Millimetre, c);
    ASSERT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("values"), std::string::npos) << s.message();
}

TEST_F(ScanReader, UnsupportedExtensionMissingFileAndDirectoryAreErrors) {
    PointCloud c;
    EXPECT_FALSE(load_scan(write("a.xyz", "1 2 3\n"), LengthUnit::Millimetre, c).is_ok());
    EXPECT_FALSE(load_scan(write("a.txt", "1 2 3\n"), LengthUnit::Millimetre, c).is_ok());
    EXPECT_FALSE(load_scan((dir_ / "missing.ply").string(), LengthUnit::Millimetre, c).is_ok());
    fs::create_directories(dir_ / "dir.ply");
    EXPECT_FALSE(load_scan((dir_ / "dir.ply").string(), LengthUnit::Millimetre, c).is_ok());
    const Status s = load_scan((dir_ / "missing.ply").string(), LengthUnit::Millimetre, c);
    EXPECT_NE(s.message().find("missing.ply"), std::string::npos);
}

TEST_F(ScanReader, UppercaseExtensionAndCrLfHeaderAreAccepted) {
    std::string t = ply_ascii(kRows, 3);
    std::string crlf;
    for (const char ch : t) {
        if (ch == '\n') crlf += '\r';
        crlf += ch;
    }
    PointCloud c;
    ASSERT_TRUE(load_scan(write("U.PLY", crlf), LengthUnit::Millimetre, c).is_ok());
    expect_points(c, kRows);
}

}  // namespace
