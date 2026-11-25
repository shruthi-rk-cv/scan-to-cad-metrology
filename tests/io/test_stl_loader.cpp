// Tests of the production STL loader and TriangleMesh (SPEC §4.1, §6.2, §15.1,
// §17). Every loading test calls load_stl on a real file.
//
// Fixture: data/fixtures/package_box_40x25x10.stl, an axis-aligned
// rectangular package, 12 triangles, extents 40 x 25 x 10 mm with its minimum
// corner at the origin, all coordinates integers and therefore exact in the
// single-precision STL format. The binary tests write the same box to a
// temporary file.
//
// Numerical bound (SPEC §15.1): length (mm) <= c * eps * s with c = 100 and
// s the largest coordinate magnitude of the loaded mesh in mm. The observed
// residual for the exactly represented millimetre cases is 0; the conversion
// cases carry one rounding of the double product, far below the bound.

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "cad/mesh_geometry.hpp"
#include "cad/mesh_validation.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"

#ifndef SCAN_TO_CAD_FIXTURE_DIR
#error "SCAN_TO_CAD_FIXTURE_DIR must be defined by the build"
#endif

namespace {

using scan_to_cad::LengthUnit;
using scan_to_cad::Status;
using scan_to_cad::TriangleMesh;
using Tri = TriangleMesh::Triangle;

constexpr double kC = 100.0;
constexpr double kEps = std::numeric_limits<double>::epsilon();

std::string fixture_path() {
    return std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";
}

struct Box {
    std::vector<std::array<float, 3>> v = {
        {0, 0, 0}, {40, 0, 0}, {40, 25, 0}, {0, 25, 0},
        {0, 0, 10}, {40, 0, 10}, {40, 25, 10}, {0, 25, 10}};
    std::vector<Tri> t = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6},  {4, 6, 7},
                          {0, 1, 5}, {0, 5, 4}, {3, 7, 6},  {3, 6, 2},
                          {0, 4, 7}, {0, 7, 3}, {1, 2, 6},  {1, 6, 5}};
};

// Writes binary STL; `triangles_written` limits the records (truncation) and
// `declared_count` is the count field.
void write_binary_stl(const std::filesystem::path& p, const Box& box,
                      std::size_t triangles_written,
                      std::uint32_t declared_count,
                      float nan_at_first_vertex_x = 0.0F,
                      bool inject_nan = false) {
    std::ofstream f(p, std::ios::binary);
    char header[80] = {};
    std::strncpy(header, "binary fixture", sizeof(header) - 1);
    f.write(header, sizeof(header));
    f.write(reinterpret_cast<const char*>(&declared_count), 4);
    for (std::size_t i = 0; i < triangles_written; ++i) {
        const float normal[3] = {0, 0, 0};
        f.write(reinterpret_cast<const char*>(normal), sizeof(normal));
        for (int k = 0; k < 3; ++k) {
            std::array<float, 3> vtx =
                box.v[static_cast<std::size_t>(box.t[i][static_cast<std::size_t>(k)])];
            if (inject_nan && i == 0 && k == 0) {
                vtx[0] = nan_at_first_vertex_x;
            }
            f.write(reinterpret_cast<const char*>(vtx.data()), 12);
        }
        const std::uint16_t attr = 0;
        f.write(reinterpret_cast<const char*>(&attr), 2);
    }
}

// End-to-end check of a loaded package box (SPEC §4.1, §7): exact welding to
// 8 vertices, analytic area, volume, bounds and normals, and a clean
// validation report. Expected normals are analytic (facet order: bottom,
// top, front y=0, back y=1, left x=0, right x=1; two triangles each), not the
// normals stored in the file. Integer coordinates make the inputs exact;
// bounds are SPEC §15.1 with c = 100 and s = 40 mm. Area 2(40*25 + 40*10 +
// 25*10) = 3300 mm^2, volume 40*25*10 = 10000 mm^3.
void expect_package_box(const TriangleMesh& m) {
    using namespace scan_to_cad;
    EXPECT_EQ(m.vertex_count(), 8u);
    ASSERT_EQ(m.triangle_count(), 12u);

    const double s = 40.0;
    double area = 0.0, volume = 0.0;
    ASSERT_TRUE(total_area_mm2(m, area).is_ok());
    ASSERT_TRUE(signed_volume_mm3(m, volume).is_ok());
    EXPECT_NEAR(area, 3300.0, kC * kEps * s * s);
    EXPECT_NEAR(volume, 10000.0, kC * kEps * s * s * s);

    MeshBounds b;
    ASSERT_TRUE(mesh_bounds(m, b).is_ok());
    EXPECT_NEAR(b.min_mm.norm(), 0.0, kC * kEps * s);
    EXPECT_NEAR((b.extent_mm - Eigen::Vector3d(40, 25, 10)).norm(), 0.0,
                kC * kEps * s);

    const std::array<Eigen::Vector3d, 6> face_normals = {
        Eigen::Vector3d(0, 0, -1), Eigen::Vector3d(0, 0, 1),
        Eigen::Vector3d(0, -1, 0), Eigen::Vector3d(0, 1, 0),
        Eigen::Vector3d(-1, 0, 0), Eigen::Vector3d(1, 0, 0)};
    const double face_areas[6] = {1000.0, 1000.0, 400.0, 400.0, 250.0, 250.0};
    for (std::size_t i = 0; i < 12; ++i) {
        std::optional<Eigen::Vector3d> n;
        ASSERT_TRUE(triangle_unit_normal(m, i, n).is_ok());
        ASSERT_TRUE(n.has_value()) << "triangle " << i;
        EXPECT_LE((*n - face_normals[i / 2]).cwiseAbs().maxCoeff(), kC * kEps)
            << "triangle " << i;
        double a = 0.0;
        ASSERT_TRUE(triangle_area_mm2(m, i, a).is_ok());
        EXPECT_NEAR(a, 0.5 * face_areas[i / 2], kC * kEps * s * s);
    }

    MeshValidationReport r;
    ASSERT_TRUE(validate_mesh(m, r).is_ok());
    EXPECT_EQ(r.vertex_count, 8u);
    EXPECT_EQ(r.triangle_count, 12u);
    EXPECT_EQ(r.zero_area_triangle_count, 0u);
    EXPECT_EQ(r.boundary_edge_count, 0u);
    EXPECT_EQ(r.non_manifold_edge_count, 0u);
    EXPECT_EQ(r.inconsistent_edge_count, 0u);
    EXPECT_EQ(r.vertex_manifold, CheckResult::Pass);
    EXPECT_EQ(r.self_intersection, CheckResult::Pass);
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.orientation_consistent);
    EXPECT_EQ(r.component_count, 1u);
    EXPECT_TRUE(r.outward_oriented);
    EXPECT_TRUE(r.topology_prerequisites_met);
    EXPECT_EQ(r.shell_nesting, CheckResult::NotEvaluated);
    EXPECT_EQ(r.sign_verification, CheckResult::NotEvaluated);
    EXPECT_FALSE(r.signed_distance_eligible);
}

class StlLoaderTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = std::filesystem::temp_directory_path() /
               "scan_to_cad_io_tests_stl_loader";
        std::filesystem::remove_all(dir_);
        std::filesystem::create_directories(dir_);
    }
    void TearDown() override { std::filesystem::remove_all(dir_); }

    std::filesystem::path in_dir(const std::string& name) const {
        return dir_ / name;
    }

    // Extents (max - min) of a loaded mesh and its minimum corner.
    static void bounds(const TriangleMesh& m, Eigen::Vector3d& lo,
                       Eigen::Vector3d& hi) {
        lo = m.vertex_mm(0);
        hi = m.vertex_mm(0);
        for (std::size_t i = 1; i < m.vertex_count(); ++i) {
            lo = lo.cwiseMin(m.vertex_mm(i));
            hi = hi.cwiseMax(m.vertex_mm(i));
        }
    }

    static void expect_extents(const TriangleMesh& m, double sx, double sy,
                               double sz) {
        Eigen::Vector3d lo, hi;
        bounds(m, lo, hi);
        const double s = std::max({std::abs(sx), std::abs(sy), std::abs(sz)});
        const double bound = kC * kEps * s;
        EXPECT_NEAR(lo.x(), 0.0, bound);
        EXPECT_NEAR(lo.y(), 0.0, bound);
        EXPECT_NEAR(lo.z(), 0.0, bound);
        EXPECT_NEAR(hi.x(), sx, bound);
        EXPECT_NEAR(hi.y(), sy, bound);
        EXPECT_NEAR(hi.z(), sz, bound);
    }

    // Loads a valid mesh into `out`, then expects the load of `path` to fail
    // and `out` to be unchanged.
    void expect_failure_preserves(const std::string& path, LengthUnit unit) {
        TriangleMesh out;
        ASSERT_TRUE(
            scan_to_cad::load_stl(fixture_path(), LengthUnit::Millimetre, out)
                .is_ok());
        const std::size_t nv = out.vertex_count();
        const std::size_t nt = out.triangle_count();
        const Eigen::Vector3d v0 = out.vertex_mm(0);
        const Tri t0 = out.triangle(0);

        const Status s = scan_to_cad::load_stl(path, unit, out);
        EXPECT_FALSE(s.is_ok()) << path;
        EXPECT_FALSE(s.message().empty());
        EXPECT_EQ(out.vertex_count(), nv);
        EXPECT_EQ(out.triangle_count(), nt);
        EXPECT_EQ(out.vertex_mm(0), v0);
        EXPECT_EQ(out.triangle(0), t0);
    }

    std::filesystem::path dir_;
};

TEST_F(StlLoaderTest, AsciiFixtureIsWeldedAndValid) {
    TriangleMesh m;
    const Status s =
        scan_to_cad::load_stl(fixture_path(), LengthUnit::Millimetre, m);
    ASSERT_TRUE(s.is_ok()) << s.message();
    expect_package_box(m);
}

TEST_F(StlLoaderTest, BinaryStlIsWeldedAndValid) {
    const Box box;
    const auto p = in_dir("box_binary.stl");
    write_binary_stl(p, box, box.t.size(),
                     static_cast<std::uint32_t>(box.t.size()));
    TriangleMesh bin;
    const Status sb =
        scan_to_cad::load_stl(p.string(), LengthUnit::Millimetre, bin);
    ASSERT_TRUE(sb.is_ok()) << sb.message();
    expect_package_box(bin);
}

TEST_F(StlLoaderTest, DeclaredUnitIsConvertedToMillimetres) {
    TriangleMesh cm, in;
    ASSERT_TRUE(
        scan_to_cad::load_stl(fixture_path(), LengthUnit::Centimetre, cm)
            .is_ok());
    ASSERT_TRUE(scan_to_cad::load_stl(fixture_path(), LengthUnit::Inch, in)
                    .is_ok());
    expect_extents(cm, 400.0, 250.0, 100.0);
    expect_extents(in, 40.0 * 25.4, 25.0 * 25.4, 10.0 * 25.4);
    EXPECT_EQ(cm.triangle_count(), 12u);
}

TEST_F(StlLoaderTest, UnsupportedUnitIsRejectedAndOutputPreserved) {
    expect_failure_preserves(fixture_path(), static_cast<LengthUnit>(99));
}

TEST_F(StlLoaderTest, MissingFileIsRejectedAndOutputPreserved) {
    expect_failure_preserves(in_dir("does_not_exist.stl").string(),
                             LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, DirectoryPathIsRejectedAndOutputPreserved) {
    const auto d = in_dir("folder.stl");
    std::filesystem::create_directories(d);
    expect_failure_preserves(d.string(), LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, WrongExtensionIsRejectedAndOutputPreserved) {
    const auto p = in_dir("box.txt");
    std::filesystem::copy_file(fixture_path(), p);
    expect_failure_preserves(p.string(), LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, EmptyFileIsRejectedAndOutputPreserved) {
    const auto p = in_dir("empty.stl");
    std::ofstream(p, std::ios::binary).close();
    expect_failure_preserves(p.string(), LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, GarbageContentIsRejectedAndOutputPreserved) {
    const auto p = in_dir("garbage.stl");
    std::ofstream(p, std::ios::binary) << "this is not an stl file\n";
    expect_failure_preserves(p.string(), LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, TruncatedBinaryIsRejectedAndOutputPreserved) {
    const Box box;
    const auto p = in_dir("truncated.stl");
    // The count field declares 12 triangles; only 5 records follow.
    write_binary_stl(p, box, 5, 12);
    expect_failure_preserves(p.string(), LengthUnit::Millimetre);
}

TEST_F(StlLoaderTest, NonFiniteCoordinateIsRejectedAndOutputPreserved) {
    const Box box;
    const auto p = in_dir("nan.stl");
    write_binary_stl(p, box, box.t.size(),
                     static_cast<std::uint32_t>(box.t.size()),
                     std::numeric_limits<float>::quiet_NaN(), true);
    expect_failure_preserves(p.string(), LengthUnit::Millimetre);
}

TEST(TriangleMeshTest, FromArraysAcceptsValidInputAndRejectsInvalid) {
    const std::vector<Eigen::Vector3d> v = {
        {0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
    TriangleMesh m;
    ASSERT_TRUE(TriangleMesh::from_arrays(v, {{0, 1, 2}}, m).is_ok());
    EXPECT_EQ(m.vertex_count(), 3u);
    EXPECT_EQ(m.triangle_count(), 1u);
    EXPECT_EQ(m.triangle(0), (Tri{0, 1, 2}));

    // Every failure leaves `m` unchanged.
    EXPECT_FALSE(TriangleMesh::from_arrays({}, {{0, 1, 2}}, m).is_ok());
    EXPECT_FALSE(TriangleMesh::from_arrays(v, {}, m).is_ok());
    EXPECT_FALSE(TriangleMesh::from_arrays(v, {{0, 1, 3}}, m).is_ok());
    EXPECT_FALSE(TriangleMesh::from_arrays(v, {{0, -1, 2}}, m).is_ok());
    std::vector<Eigen::Vector3d> bad = v;
    bad[1].y() = std::numeric_limits<double>::infinity();
    EXPECT_FALSE(TriangleMesh::from_arrays(bad, {{0, 1, 2}}, m).is_ok());
    EXPECT_EQ(m.vertex_count(), 3u);
    EXPECT_EQ(m.triangle_count(), 1u);
}

}  // namespace
