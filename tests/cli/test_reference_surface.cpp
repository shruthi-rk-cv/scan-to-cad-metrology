// End-to-end test of the CAD reference-surface workflow (SPEC §6.9, §7,
// §14, §15.1): load, validate, sample, write PLY, read the PLY back.
//
// Fixture: data/fixtures/package_box_40x25x10.stl, an axis-aligned box
// 40 x 25 x 10 mm with its minimum corner at the origin. Analytical values:
// area = 2 (40*25 + 40*10 + 25*10) = 3300 mm^2, volume = 40*25*10 = 10000
// mm^3. Bounds (SPEC §15.1): length <= c*eps*s with c = 100 and s = 40 mm,
// area <= c*eps*s^2, volume <= c*eps*s^3. The fixture coordinates are
// integers, so the observed residuals of the geometry quantities are 0; the
// sampled points are barycentric combinations and carry a few roundings, far
// below the bound.

#include <gtest/gtest.h>

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "cli/reference_surface.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"

#ifndef SCAN_TO_CAD_FIXTURE_DIR
#error "SCAN_TO_CAD_FIXTURE_DIR must be defined by the build"
#endif

namespace {

namespace fs = std::filesystem;
using scan_to_cad::CheckResult;
using scan_to_cad::LengthUnit;
using scan_to_cad::ReferenceSurfaceConfig;
using scan_to_cad::ReferenceSurfaceResult;
using Eigen::Vector3d;

constexpr double kC = 100.0;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr std::size_t kSamples = 2000;
constexpr std::uint64_t kSeed = 20240601;

std::string fixture_path() {
    return std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";
}

std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
}

// Reads the body of a writer-produced PLY: skips the header, which ends at
// "end_header\n", and returns the vertex count declared in it.
std::size_t read_points(const std::string& text, std::vector<Vector3d>& pts) {
    const std::string key = "element vertex ";
    const std::size_t k = text.find(key);
    EXPECT_NE(k, std::string::npos);
    std::size_t declared = 0;
    std::from_chars(text.data() + k + key.size(), text.data() + text.size(),
                    declared);
    const std::string end = "end_header\n";
    std::size_t pos = text.find(end);
    EXPECT_NE(pos, std::string::npos);
    pos += end.size();
    pts.clear();
    while (pos < text.size()) {
        const std::size_t nl = text.find('\n', pos);
        Vector3d p;
        const char* cur = text.data() + pos;
        const char* const stop = text.data() + nl;
        for (int a = 0; a < 3; ++a) {
            const auto r = std::from_chars(cur, stop, p[a]);
            EXPECT_EQ(r.ec, std::errc());
            cur = r.ptr + (a < 2 ? 1 : 0);
        }
        pts.push_back(p);
        pos = nl + 1;
    }
    return declared;
}

class ReferenceSurfaceTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = fs::temp_directory_path() / "scan_to_cad_cli_tests_reference";
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override { fs::remove_all(dir_); }

    ReferenceSurfaceConfig config(const std::string& out,
                                  std::uint64_t seed = kSeed) const {
        ReferenceSurfaceConfig c;
        c.cad_path = fixture_path();
        c.unit = LengthUnit::Millimetre;
        c.sample_count = kSamples;
        c.seed = seed;
        c.output_path = (dir_ / out).string();
        return c;
    }
    fs::path dir_;
};

TEST_F(ReferenceSurfaceTest, ExportsReferenceSurfaceOfPackageFixture) {
    ReferenceSurfaceResult r;
    const auto s = scan_to_cad::run_reference_surface(config("a.ply"), r);
    ASSERT_TRUE(s.is_ok()) << s.message();

    // Reported geometry and validation status.
    const double sz = 40.0;
    EXPECT_EQ(r.sample_count, kSamples);
    EXPECT_EQ(r.seed, kSeed);
    EXPECT_NEAR(r.validation.total_area_mm2, 3300.0, kC * kEps * sz * sz);
    EXPECT_NEAR(r.validation.signed_volume_mm3, 10000.0, kC * kEps * sz * sz * sz);
    EXPECT_NEAR(r.validation.bounds.extent_mm.x(), 40.0, kC * kEps * sz);
    EXPECT_NEAR(r.validation.bounds.extent_mm.y(), 25.0, kC * kEps * sz);
    EXPECT_NEAR(r.validation.bounds.extent_mm.z(), 10.0, kC * kEps * sz);
    EXPECT_EQ(r.validation.shell_nesting, CheckResult::NotEvaluated);
    EXPECT_EQ(r.validation.sign_verification, CheckResult::NotEvaluated);
    EXPECT_FALSE(r.validation.signed_distance_eligible);

    // PLY content: count, finiteness, bounds, surface membership.
    std::vector<Vector3d> pts;
    EXPECT_EQ(read_points(read_file(dir_ / "a.ply"), pts), kSamples);
    ASSERT_EQ(pts.size(), kSamples);
    const double tol = kC * kEps * sz;
    const Vector3d hi(40.0, 25.0, 10.0);
    for (const Vector3d& p : pts) {
        ASSERT_TRUE(p.allFinite());
        for (int a = 0; a < 3; ++a) {
            EXPECT_GE(p[a], -tol);
            EXPECT_LE(p[a], hi[a] + tol);
        }
        bool on_face = false;
        for (int a = 0; a < 3; ++a) {
            on_face = on_face || std::abs(p[a]) <= tol ||
                      std::abs(p[a] - hi[a]) <= tol;
        }
        EXPECT_TRUE(on_face) << p.transpose();
    }

    // The file holds exactly the in-memory samples, in draw order.
    scan_to_cad::TriangleMesh mesh;
    ASSERT_TRUE(scan_to_cad::load_stl(fixture_path(), LengthUnit::Millimetre, mesh)
                    .is_ok());
    scan_to_cad::SurfaceSamples samples;
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, kSamples, kSeed, samples).is_ok());
    for (std::size_t i = 0; i < kSamples; ++i) {
        EXPECT_EQ(pts[i], samples.points.point_mm(i)) << i;
    }
}

TEST_F(ReferenceSurfaceTest, IsDeterministicAndSeedDependent) {
    ReferenceSurfaceResult r;
    ASSERT_TRUE(scan_to_cad::run_reference_surface(config("a.ply"), r).is_ok());
    ASSERT_TRUE(scan_to_cad::run_reference_surface(config("b.ply"), r).is_ok());
    ASSERT_TRUE(
        scan_to_cad::run_reference_surface(config("c.ply", kSeed + 1), r).is_ok());
    EXPECT_EQ(read_file(dir_ / "a.ply"), read_file(dir_ / "b.ply"));
    EXPECT_NE(read_file(dir_ / "a.ply"), read_file(dir_ / "c.ply"));
}

TEST_F(ReferenceSurfaceTest, RejectsOutputPathThatIsTheCadFile) {
    const fs::path copy = dir_ / "cad.stl";
    fs::copy_file(fixture_path(), copy);
    const std::string before = read_file(copy);
    ReferenceSurfaceConfig c = config("unused.ply");
    c.cad_path = copy.string();
    for (const std::string& out :
         {copy.string(), (dir_ / "." / "cad.stl").string(),
          (dir_ / "sub" / ".." / "cad.stl").string()}) {
        c.output_path = out;
        ReferenceSurfaceResult r;
        EXPECT_FALSE(scan_to_cad::run_reference_surface(c, r).is_ok()) << out;
        EXPECT_EQ(r.sample_count, 0u);
        EXPECT_EQ(read_file(copy), before);
    }
}

TEST_F(ReferenceSurfaceTest, FailureLeavesResultUnchangedAndWritesNothing) {
    ReferenceSurfaceConfig c = config("never.ply");
    c.cad_path = (dir_ / "missing.stl").string();
    ReferenceSurfaceResult r;
    EXPECT_FALSE(scan_to_cad::run_reference_surface(c, r).is_ok());
    c = config("never.ply");
    c.sample_count = 0;
    EXPECT_FALSE(scan_to_cad::run_reference_surface(c, r).is_ok());
    EXPECT_EQ(r.sample_count, 0u);
    EXPECT_FALSE(fs::exists(dir_ / "never.ply"));
}

}  // namespace
