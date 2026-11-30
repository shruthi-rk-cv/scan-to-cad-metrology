// Tests of the production PLY point-cloud writer (SPEC §6.2, §14, §15.1,
// §15.2, §17). Every test calls write_ply_point_cloud on real files.
//
// Round trip: coordinates are written with the shortest representation that
// reproduces the identical double, so parsed values are compared for exact
// equality (observed residual 0, no tolerance needed).
// Structure checks (header text, vertex count, line count) are exact
// (SPEC §15.1, PLY validity).

#include <gtest/gtest.h>

#include <unistd.h>

#include <charconv>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/point_cloud.hpp"
#include "core/status.hpp"
#include "io/ply_writer.hpp"

namespace {

namespace fs = std::filesystem;
using scan_to_cad::PointCloud;
using Eigen::Vector3d;

const char* const kHeaderPrefix =
    "ply\nformat ascii 1.0\ncomment unit mm\nelement vertex ";
const char* const kHeaderSuffix =
    "\nproperty double x\nproperty double y\nproperty double z\nend_header\n";

PointCloud make_cloud(std::vector<Vector3d> pts) {
    PointCloud c;
    const auto s = PointCloud::from_points(std::move(pts), c);
    EXPECT_TRUE(s.is_ok()) << s.message();
    return c;
}

std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
}

void write_file(const fs::path& p, const std::string& content) {
    std::ofstream out(p, std::ios::binary);
    out << content;
}

// Parses a PLY produced by the writer; returns false on any structural
// deviation from the documented format.
bool parse_ply(const std::string& text, std::vector<Vector3d>& out) {
    const std::string prefix = kHeaderPrefix;
    if (text.compare(0, prefix.size(), prefix) != 0) return false;
    std::size_t pos = prefix.size();
    const std::size_t nl = text.find('\n', pos);
    if (nl == std::string::npos) return false;
    std::size_t count = 0;
    const auto r = std::from_chars(text.data() + pos, text.data() + nl, count);
    if (r.ec != std::errc() || r.ptr != text.data() + nl) return false;
    const std::string suffix = kHeaderSuffix;
    if (text.compare(nl, suffix.size(), suffix) != 0) return false;
    pos = nl + suffix.size();
    out.clear();
    for (std::size_t i = 0; i < count; ++i) {
        const std::size_t end = text.find('\n', pos);
        if (end == std::string::npos) return false;
        Vector3d p;
        const char* cur = text.data() + pos;
        const char* const stop = text.data() + end;
        for (int k = 0; k < 3; ++k) {
            const auto d = std::from_chars(cur, stop, p[k]);
            if (d.ec != std::errc()) return false;
            cur = d.ptr;
            if (k < 2) {
                if (cur == stop || *cur != ' ') return false;
                ++cur;
            }
        }
        if (cur != stop) return false;
        out.push_back(p);
        pos = end + 1;
    }
    return pos == text.size();  // no trailing content
}

std::size_t entry_count(const fs::path& dir) {
    return static_cast<std::size_t>(
        std::distance(fs::directory_iterator(dir), fs::directory_iterator()));
}

class PlyWriterTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = fs::temp_directory_path() / "scan_to_cad_io_tests_ply_writer";
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override { fs::remove_all(dir_); }
    fs::path in_dir(const std::string& n) const { return dir_ / n; }
    fs::path dir_;
};

TEST_F(PlyWriterTest, WritesDocumentedHeaderAndRoundTripsExactly) {
    const double tiny = std::numeric_limits<double>::denorm_min();
    const std::vector<Vector3d> pts = {
        {0.1, 1.0 / 3.0, -0.0},      {1e300, -1e300, tiny},
        {40.0, 25.0, 10.0},          {-123456789.123456789, 2.5e-7, 0.0},
        {std::numeric_limits<double>::max(),
         std::numeric_limits<double>::lowest(),
         std::numeric_limits<double>::min()}};
    const PointCloud cloud = make_cloud(pts);
    const fs::path out = in_dir("rt.ply");
    ASSERT_TRUE(scan_to_cad::write_ply_point_cloud(out.string(), cloud).is_ok());

    const std::string text = read_file(out);
    EXPECT_EQ(text.rfind(std::string(kHeaderPrefix) + "5" + kHeaderSuffix, 0),
              0u);
    std::vector<Vector3d> parsed;
    ASSERT_TRUE(parse_ply(text, parsed));
    ASSERT_EQ(parsed.size(), pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        for (int k = 0; k < 3; ++k) {
            EXPECT_EQ(parsed[i][k], pts[i][k]) << "point " << i << " axis " << k;
            EXPECT_EQ(std::signbit(parsed[i][k]), std::signbit(pts[i][k]));
        }
    }
    EXPECT_EQ(entry_count(dir_), 1u);  // no temporary file left behind
}

TEST_F(PlyWriterTest, OutputIsByteIdenticalForIdenticalInput) {
    std::vector<Vector3d> pts;
    for (int i = 0; i < 3000; ++i) {
        pts.emplace_back(0.1 * i, std::sqrt(static_cast<double>(i)), -1.0 / (i + 1));
    }
    const PointCloud cloud = make_cloud(pts);
    ASSERT_TRUE(
        scan_to_cad::write_ply_point_cloud(in_dir("a.ply").string(), cloud).is_ok());
    ASSERT_TRUE(
        scan_to_cad::write_ply_point_cloud(in_dir("b.ply").string(), cloud).is_ok());
    const std::string a = read_file(in_dir("a.ply"));
    EXPECT_EQ(a, read_file(in_dir("b.ply")));
    EXPECT_GT(a.size(), 64u * 1024u);  // exercises the multi-flush path
    std::vector<Vector3d> parsed;
    ASSERT_TRUE(parse_ply(a, parsed));
    EXPECT_EQ(parsed.size(), pts.size());
}

TEST_F(PlyWriterTest, RejectsEmptyCloud) {
    const PointCloud empty;
    const auto s = scan_to_cad::write_ply_point_cloud(in_dir("e.ply").string(), empty);
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(entry_count(dir_), 0u);
}

TEST_F(PlyWriterTest, RejectsNonFiniteAndPreservesExistingDestination) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const fs::path out = in_dir("nf.ply");
    write_file(out, "existing content");
    for (const double bad : {nan, inf, -inf}) {
        const PointCloud cloud = make_cloud({{0, 0, 0}, {1, bad, 2}});
        const auto s = scan_to_cad::write_ply_point_cloud(out.string(), cloud);
        ASSERT_FALSE(s.is_ok());
        EXPECT_NE(s.message().find("point 1"), std::string::npos) << s.message();
        EXPECT_EQ(read_file(out), "existing content");
        EXPECT_EQ(entry_count(dir_), 1u);
    }
}

TEST_F(PlyWriterTest, RejectsInvalidPaths) {
    const PointCloud cloud = make_cloud({{0, 0, 0}});
    EXPECT_FALSE(scan_to_cad::write_ply_point_cloud("", cloud).is_ok());
    EXPECT_FALSE(
        scan_to_cad::write_ply_point_cloud(in_dir("x.txt").string(), cloud).is_ok());
    EXPECT_FALSE(
        scan_to_cad::write_ply_point_cloud(in_dir("noext").string(), cloud).is_ok());
    EXPECT_FALSE(scan_to_cad::write_ply_point_cloud(
                     in_dir("missing_dir/x.ply").string(), cloud)
                     .is_ok());
    fs::create_directory(in_dir("dir.ply"));
    EXPECT_FALSE(
        scan_to_cad::write_ply_point_cloud(in_dir("dir.ply").string(), cloud).is_ok());
    EXPECT_TRUE(fs::is_directory(in_dir("dir.ply")));
    EXPECT_EQ(entry_count(dir_), 1u);  // only the directory created above
}

TEST_F(PlyWriterTest, ReplacesExistingDestinationOnSuccess) {
    const fs::path out = in_dir("r.ply");
    write_file(out, "old");
    const PointCloud cloud = make_cloud({{1, 2, 3}});
    ASSERT_TRUE(scan_to_cad::write_ply_point_cloud(out.string(), cloud).is_ok());
    std::vector<Vector3d> parsed;
    ASSERT_TRUE(parse_ply(read_file(out), parsed));
    ASSERT_EQ(parsed.size(), 1u);
    EXPECT_EQ(entry_count(dir_), 1u);
}

TEST_F(PlyWriterTest, NeverTouchesAnUnrelatedExistingTemporaryFile) {
    const fs::path out = in_dir("t.ply");
    // The first temporary name the writer tries for this process.
    const fs::path unrelated =
        in_dir("t.ply.tmp." + std::to_string(::getpid()) + ".0");
    write_file(unrelated, "unrelated");
    const PointCloud cloud = make_cloud({{1, 2, 3}});
    ASSERT_TRUE(scan_to_cad::write_ply_point_cloud(out.string(), cloud).is_ok());
    EXPECT_EQ(read_file(unrelated), "unrelated");
    std::vector<Vector3d> parsed;
    ASSERT_TRUE(parse_ply(read_file(out), parsed));
    EXPECT_EQ(entry_count(dir_), 2u);
}

// Colored variant (SPEC §18.3). The uncoloured format is covered above and is
// unchanged; the coloured one differs only by the three uchar properties and
// the trailing decimal bytes. Exact comparisons.
TEST_F(PlyWriterTest, ColoredWriterEmitsColourPropertiesAndBytes) {
    const fs::path out = in_dir("c.ply");
    const PointCloud cloud = make_cloud({{1, 2, 3}, {-0.5, 0.25, 8}});
    const std::vector<scan_to_cad::Rgb8> colors = {{0, 128, 255}, {7, 7, 7}};
    ASSERT_TRUE(scan_to_cad::write_ply_colored_point_cloud(out.string(), cloud, colors).is_ok());
    EXPECT_EQ(read_file(out),
              "ply\nformat ascii 1.0\ncomment unit mm\nelement vertex 2\n"
              "property double x\nproperty double y\nproperty double z\n"
              "property uchar red\nproperty uchar green\nproperty uchar blue\n"
              "end_header\n1 2 3 0 128 255\n-0.5 0.25 8 7 7 7\n");
    EXPECT_EQ(entry_count(dir_), 1u);
}

TEST_F(PlyWriterTest, ColoredWriterRejectsInvalidInputAndPreservesDestination) {
    const fs::path out = in_dir("c.ply");
    write_file(out, "old");
    const PointCloud cloud = make_cloud({{1, 2, 3}, {4, 5, 6}});
    // Colour count mismatch, non-finite point, wrong extension.
    EXPECT_FALSE(scan_to_cad::write_ply_colored_point_cloud(out.string(), cloud, {{1, 2, 3}}).is_ok());
    const PointCloud bad = make_cloud({{1, 2, 3}, {std::nan(""), 0, 0}});
    EXPECT_FALSE(scan_to_cad::write_ply_colored_point_cloud(out.string(), bad, {{0, 0, 0}, {0, 0, 0}}).is_ok());
    EXPECT_FALSE(scan_to_cad::write_ply_colored_point_cloud(in_dir("c.txt").string(), cloud,
                                                            {{0, 0, 0}, {0, 0, 0}})
                     .is_ok());
    EXPECT_EQ(read_file(out), "old");
    EXPECT_EQ(entry_count(dir_), 1u);
}

TEST_F(PlyWriterTest, ColoredWriterIsByteIdenticalForIdenticalInput) {
    const PointCloud cloud = make_cloud({{0.1, 0.2, 0.3}, {1e-9, 1e9, -3}});
    const std::vector<scan_to_cad::Rgb8> colors = {{1, 2, 3}, {250, 251, 252}};
    ASSERT_TRUE(scan_to_cad::write_ply_colored_point_cloud(in_dir("a.ply").string(), cloud, colors).is_ok());
    ASSERT_TRUE(scan_to_cad::write_ply_colored_point_cloud(in_dir("b.ply").string(), cloud, colors).is_ok());
    EXPECT_EQ(read_file(in_dir("a.ply")), read_file(in_dir("b.ply")));
}

}  // namespace
