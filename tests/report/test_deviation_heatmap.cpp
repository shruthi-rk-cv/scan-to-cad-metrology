// Tests of the colored PLY heatmap (report/deviation_heatmap.hpp; SPEC §11.4,
// §15.1, §17, §18.3, §22 item 11). Colour values are exact (integer RGB
// computed from documented stops, round half up); structure and accounting
// checks are exact. Loading uses the test-only Open3D helper. Fixtures:
// report_fixture.hpp (8 mm cube, dyadic points, deterministic).

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "open3d_ply_loader.hpp"
#include "report/deviation_heatmap.hpp"
#include "inspection_report_fixture.hpp"

namespace {

using namespace report_test;
namespace fs = std::filesystem;

bool operator==(const Rgb8& a, const Rgb8& b) { return a.r == b.r && a.g == b.g && a.b == b.b; }

constexpr Rgb8 kPos{178, 24, 43};
constexpr Rgb8 kNeg{33, 102, 172};
constexpr Rgb8 kZero{247, 247, 247};

class HeatmapTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = fs::temp_directory_path() / "scan_to_cad_report_tests_heatmap";
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override { fs::remove_all(dir_); }
    fs::path dir_;
};

void expect_identities(const HeatmapSummary& h) {
    EXPECT_EQ(h.vertices + h.omitted_non_finite_scan + h.omitted_outside_roi +
                  h.omitted_non_finite_aligned,
              h.input_points);
    EXPECT_EQ(h.colored_valid + h.sign_undetermined + h.no_measurement, h.vertices);
    EXPECT_EQ(h.clipped_low + h.at_low_endpoint + h.strictly_inside +
                  h.at_high_endpoint + h.clipped_high,
              h.colored_valid);
}

TEST_F(HeatmapTest, SignedColorsCategoriesClampingAndAccounting) {
    const Measured m = measure(cube8(), mixed_points());
    ASSERT_EQ(m.decision.mode, DeviationMode::Signed);
    PointCloud verts;
    std::vector<Rgb8> colors;
    HeatmapSummary h;
    ASSERT_TRUE(build_deviation_heatmap(m.input(), HeatmapConfig{2.0}, verts, colors, h).is_ok());
    expect_identities(h);
    EXPECT_EQ(h.color_map, HeatmapColorMap::DivergingSigned);
    EXPECT_STREQ(heatmap_color_map_name(h.color_map), "DIVERGING_RDBU_3STOP");
    EXPECT_EQ(h.input_points, 8u);
    EXPECT_EQ(h.vertices, 7u);                    // the non-finite point is omitted
    EXPECT_EQ(h.omitted_non_finite_scan, 1u);
    EXPECT_EQ(h.omitted_non_finite_aligned, 0u);
    EXPECT_EQ(h.colored_valid, 5u);               // +2, +3, -2, 0, +0.5
    EXPECT_EQ(h.sign_undetermined, 1u);           // Float32 band
    EXPECT_EQ(h.no_measurement, 1u);              // finite point, query failed
    // Exactly at an endpoint is distinct from clipped beyond it.
    EXPECT_EQ(h.at_high_endpoint, 1u);            // +2 == R
    EXPECT_EQ(h.clipped_high, 1u);                // +3 > R
    EXPECT_EQ(h.at_low_endpoint, 1u);             // -2 == -R
    EXPECT_EQ(h.clipped_low, 0u);
    EXPECT_EQ(h.strictly_inside, 2u);             // 0 and +0.5
    // Vertices in input order, finite points only; colours per category.
    ASSERT_EQ(verts.size(), 7u);
    ASSERT_EQ(colors.size(), 7u);
    EXPECT_TRUE(colors[0] == kPos);                          // +2 = +R
    EXPECT_TRUE(colors[1] == kPos);                          // +3 clamped
    EXPECT_TRUE(colors[2] == kNeg);                          // -2 = -R
    EXPECT_TRUE(colors[3] == kHeatmapNoMeasurementColor);    // point 4, query failed
    EXPECT_TRUE(colors[4] == kZero);                         // exact zero deviation
    EXPECT_TRUE(colors[5] == kHeatmapSignUndeterminedColor); // point 6, ambiguous
    // +0.5 / 2 = 0.25: 247 + 0.25 * (178 - 247) = 229.75 -> 230, etc.
    EXPECT_TRUE((colors[6] == Rgb8{230, 191, 196}));
    // Valid-zero, ambiguous and unavailable are three distinct colours.
    EXPECT_FALSE(colors[4] == colors[5]);
    EXPECT_FALSE(colors[4] == colors[3]);
    EXPECT_FALSE(colors[5] == colors[3]);
    // Coordinates are the aligned points, in input order.
    EXPECT_EQ(verts.point_mm(0), Vector3d(4, 2, 10));
    EXPECT_EQ(verts.point_mm(3).x(), 1e39);
}

TEST_F(HeatmapTest, UsesAlignedCoordinates) {
    RigidTransform T;
    ASSERT_TRUE(RigidTransform::from_rotation_translation(
                    Eigen::Matrix3d::Identity(), Vector3d(10, -2, 0.5), 1e-12, T)
                    .is_ok());
    // Scan points chosen so that the aligned points are (4,4,10) and (4,4,-3).
    const Measured m = measure(cube8(), {Vector3d(-6, 6, 9.5), Vector3d(-6, 6, -3.5)}, T);
    PointCloud verts;
    std::vector<Rgb8> colors;
    HeatmapSummary h;
    ASSERT_TRUE(build_deviation_heatmap(m.input(), HeatmapConfig{4.0}, verts, colors, h).is_ok());
    ASSERT_EQ(verts.size(), 2u);
    EXPECT_EQ(verts.point_mm(0), Vector3d(4, 4, 10));
    EXPECT_EQ(verts.point_mm(1), Vector3d(4, 4, -3));
    expect_identities(h);
}

TEST_F(HeatmapTest, UnsignedFallbackUsesTheSequentialMapAndNeverNegativeColors) {
    const Measured m = measure(cad_test::reversed_winding(cube8()),
                               {Vector3d(4, 4, 8), Vector3d(4, 4, 10), Vector3d(4, 4, 12),
                                Vector3d(4, 4, 13), Vector3d(1e39, 0, 0)});
    ASSERT_EQ(m.decision.mode, DeviationMode::UnsignedFallback);
    PointCloud verts;
    std::vector<Rgb8> colors;
    HeatmapSummary h;
    ASSERT_TRUE(build_deviation_heatmap(m.input(), HeatmapConfig{4.0}, verts, colors, h).is_ok());
    expect_identities(h);
    EXPECT_EQ(h.color_map, HeatmapColorMap::SequentialMagnitude);
    EXPECT_STREQ(heatmap_color_map_name(h.color_map), "SEQUENTIAL_VIRIDIS_3STOP");
    EXPECT_EQ(h.sign_undetermined, 0u);
    EXPECT_TRUE((colors[0] == Rgb8{68, 1, 84}));      // 0 mm
    EXPECT_TRUE((colors[1] == Rgb8{33, 145, 140}));   // 2 mm = R/2
    EXPECT_TRUE((colors[2] == Rgb8{253, 231, 37}));   // 4 mm = R
    EXPECT_TRUE((colors[3] == Rgb8{253, 231, 37}));   // 5 mm clipped
    EXPECT_TRUE(colors[4] == kHeatmapNoMeasurementColor);
    EXPECT_EQ(h.at_low_endpoint, 1u);
    EXPECT_EQ(h.at_high_endpoint, 1u);
    EXPECT_EQ(h.clipped_high, 1u);
    EXPECT_EQ(h.clipped_low, 0u);
    EXPECT_EQ(h.no_measurement, 1u);
}

TEST_F(HeatmapTest, RangeMustBeFiniteAndPositiveAndErrorsLeaveOutputsUnchanged) {
    const Measured m = measure(cube8(), mixed_points());
    for (const double bad : {0.0, -1.0, std::nan(""), HUGE_VAL}) {
        PointCloud verts;
        std::vector<Rgb8> colors{kPos};
        HeatmapSummary h;
        h.vertices = 99;
        EXPECT_FALSE(build_deviation_heatmap(m.input(), HeatmapConfig{bad}, verts, colors, h).is_ok());
        EXPECT_EQ(colors.size(), 1u);
        EXPECT_EQ(h.vertices, 99u);
        EXPECT_EQ(verts.size(), 0u);
    }
    // A tampered ledger is rejected before anything is built.
    Measured t = m;
    t.u.counts.query_failed += 1;
    PointCloud verts;
    std::vector<Rgb8> colors;
    HeatmapSummary h;
    EXPECT_FALSE(build_deviation_heatmap(t.input(), HeatmapConfig{1.0}, verts, colors, h).is_ok());
    EXPECT_FALSE(write_deviation_heatmap_ply((dir_ / "x.ply").string(), t.input(),
                                             HeatmapConfig{1.0}, h)
                     .is_ok());
    EXPECT_FALSE(fs::exists(dir_ / "x.ply"));
}

TEST_F(HeatmapTest, WrittenPlyLoadsInOpen3DWithCoordinatesAndColors) {
    const Measured m = measure(cube8(), mixed_points());
    const fs::path path = dir_ / "heatmap.ply";
    HeatmapSummary h;
    ASSERT_TRUE(write_deviation_heatmap_ply(path.string(), m.input(), HeatmapConfig{2.0}, h).is_ok());
    expect_identities(h);

    // Header declares the colour properties and the vertex count.
    std::ifstream in(path, std::ios::binary);
    const std::string text((std::istreambuf_iterator<char>(in)), {});
    EXPECT_NE(text.find("element vertex 7\n"), std::string::npos);
    EXPECT_NE(text.find("property uchar red\nproperty uchar green\nproperty uchar blue\n"),
              std::string::npos);

    std::vector<Eigen::Vector3d> pts, cols;
    ASSERT_TRUE(load_ply_with_open3d(path.string(), pts, cols));
    ASSERT_EQ(pts.size(), h.vertices);
    PointCloud verts;
    std::vector<Rgb8> colors;
    HeatmapSummary h2;
    ASSERT_TRUE(build_deviation_heatmap(m.input(), HeatmapConfig{2.0}, verts, colors, h2).is_ok());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        EXPECT_EQ(pts[i], verts.point_mm(i)) << i;
        EXPECT_NEAR(cols[i].x(), colors[i].r / 255.0, 1e-12) << i;
        EXPECT_NEAR(cols[i].y(), colors[i].g / 255.0, 1e-12) << i;
        EXPECT_NEAR(cols[i].z(), colors[i].b / 255.0, 1e-12) << i;
    }
}

TEST_F(HeatmapTest, WriteIsDeterministicAndPreservesExistingDestinationOnFailure) {
    const Measured m = measure(cube8(), mixed_points());
    HeatmapSummary h;
    const fs::path a = dir_ / "a.ply", b = dir_ / "b.ply";
    ASSERT_TRUE(write_deviation_heatmap_ply(a.string(), m.input(), HeatmapConfig{2.0}, h).is_ok());
    ASSERT_TRUE(write_deviation_heatmap_ply(b.string(), m.input(), HeatmapConfig{2.0}, h).is_ok());
    const auto slurp = [](const fs::path& p) {
        std::ifstream in(p, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(in)), {});
    };
    EXPECT_EQ(slurp(a), slurp(b));

    const std::string before = slurp(a);
    EXPECT_FALSE(write_deviation_heatmap_ply(a.string(), m.input(), HeatmapConfig{-1.0}, h).is_ok());
    EXPECT_EQ(slurp(a), before);
    EXPECT_FALSE(write_deviation_heatmap_ply((dir_ / "x.csv").string(), m.input(),
                                             HeatmapConfig{1.0}, h)
                     .is_ok());
    for (const auto& e : fs::directory_iterator(dir_)) {
        EXPECT_EQ(e.path().string().find(".tmp."), std::string::npos) << e.path();
    }
}

// SPEC §3.2, §10.4, §12: the production deviation and report sources include
// no sim header, no validation header and no Open3D header.
TEST(ReportStructure, ProductionSourcesAreIndependentOfSimAndOpen3D) {
    std::size_t scanned = 0;
    for (const char* dir : {"src/report", "include/report", "src/deviation", "include/deviation"}) {
        for (const auto& e : fs::directory_iterator(fs::path(SCAN_TO_CAD_SOURCE_DIR) / dir)) {
            std::ifstream in(e.path());
            std::string line;
            while (std::getline(in, line)) {
                if (line.rfind("#include", 0) != 0) {
                    continue;
                }
                EXPECT_EQ(line.find("sim/"), std::string::npos) << e.path() << ": " << line;
                EXPECT_EQ(line.find("validation/"), std::string::npos) << e.path() << ": " << line;
                EXPECT_EQ(line.find("open3d"), std::string::npos) << e.path() << ": " << line;
                EXPECT_EQ(line.find("ground_truth"), std::string::npos) << e.path() << ": " << line;
            }
            ++scanned;
        }
    }
    EXPECT_GE(scanned, 10u);
}

TEST_F(HeatmapTest, RoiOmissionAccountingWithInspectionResults) {
    // Points 1 and 7 of mixed_points() have their closest CAD point outside the ROI.
    Pipeline p(cube8(), mixed_points(), band(1.0, 1.0));
    const auto roi = box(Vector3d(0, 0, 5), Vector3d(8, 8, 8));
    const InspectionPopulation pop = p.population(roi);
    const InspectionExportContext ctx{p.band_, p.cls, pop, roi};
    const DeviationExportInput with{p.m.scan, p.m.T, p.m.mesh, p.m.u, p.m.g, p.m.decision,
                                    PointSource::Synthetic, &ctx};
    DeviationExportInput without = with;
    without.inspection = nullptr;

    PointCloud v1, v0;
    std::vector<Rgb8> c1, c0;
    HeatmapSummary h1, h0;
    ASSERT_TRUE(build_deviation_heatmap(with, HeatmapConfig{2.0}, v1, c1, h1).is_ok());
    ASSERT_TRUE(build_deviation_heatmap(without, HeatmapConfig{2.0}, v0, c0, h0).is_ok());
    expect_identities(h1);
    expect_identities(h0);
    EXPECT_EQ(h0.omitted_outside_roi, 0u);  // deviation-only behaviour unchanged
    EXPECT_EQ(h0.vertices, 7u);
    EXPECT_EQ(h1.omitted_outside_roi, pop.ledger.excluded_outside_roi);
    EXPECT_EQ(h1.omitted_outside_roi, 2u);
    EXPECT_EQ(h1.omitted_non_finite_scan, pop.ledger.excluded_non_finite);
    EXPECT_EQ(h1.vertices, pop.ledger.evaluated);  // finite evaluated points
    // Colours and positions of the retained points are those of the deviation-only heatmap
    // (input order, points 1 and 7 dropped from the 7 finite points 0,1,2,4,5,6,7).
    const std::size_t keep[5] = {0, 2, 3, 4, 5};
    ASSERT_EQ(v1.size(), 5u);
    for (std::size_t k = 0; k < 5; ++k) {
        EXPECT_EQ(v1.point_mm(k), v0.point_mm(keep[k]));
        EXPECT_TRUE(c1[k] == c0[keep[k]]);
    }
}

}  // namespace
