// Tests for cli/inspection_provenance.hpp (SPEC §14, §17, §18.1, §18.5):
// effective parameters, the one-sided unit plausibility check and the
// command-line path normalization. Exact comparisons; the unit-check fixtures
// use boxes whose diagonals are exact in double (3-4-12 / 13 mm style).

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>

#include "cli/inspection_config.hpp"
#include "cli/inspection_provenance.hpp"
#include "core/sha256.hpp"

namespace {

using namespace scan_to_cad;

MeshBounds bounds_with_diagonal(double dx, double dy, double dz) {
    MeshBounds b;
    b.min_mm = Eigen::Vector3d::Zero();
    b.max_mm = Eigen::Vector3d(dx, dy, dz);
    b.extent_mm = b.max_mm;
    return b;
}

PointCloud cloud(const std::vector<Eigen::Vector3d>& p) {
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(p, c).is_ok());
    return c;
}

TEST(UnitCheckTest, RatioAtOrBelowTheDerivedBoundIsNotSuspected) {
    // CAD diagonal 13 (3, 4, 12). A scan with the same extent has ratio 1.
    const PointCloud scan = cloud({{0, 0, 0}, {3, 4, 12}});
    const UnitCheckReport u = evaluate_unit_check(bounds_with_diagonal(3, 4, 12), scan,
                                                  LengthUnit::Millimetre, LengthUnit::Millimetre,
                                                  UnitMismatchAction::Warn);
    EXPECT_EQ(u.status, "EVALUATED");
    ASSERT_TRUE(u.extent_ratio.has_value());
    EXPECT_EQ(*u.extent_ratio, 1.0);
    EXPECT_EQ(*u.cad_bbox_diagonal_mm, 13.0);
    EXPECT_EQ(*u.scan_bbox_diagonal_mm, 13.0);
    EXPECT_FALSE(u.suspected_mismatch);
    EXPECT_EQ(u.upper_bound, std::sqrt(3.0));
    EXPECT_EQ(u.action, "WARN");
}

TEST(UnitCheckTest, ScanDeclaredInALargerUnitIsSuspectedAndNothingIsRescaled) {
    // Data in mm declared as cm: the converted scan is 10 times too large.
    const PointCloud scan = cloud({{0, 0, 0}, {30, 40, 120}});
    const UnitCheckReport u = evaluate_unit_check(bounds_with_diagonal(3, 4, 12), scan,
                                                  LengthUnit::Millimetre, LengthUnit::Centimetre,
                                                  UnitMismatchAction::Abort);
    EXPECT_TRUE(u.suspected_mismatch);
    EXPECT_EQ(*u.extent_ratio, 10.0);
    EXPECT_EQ(u.declared_scan_unit, "cm");
    EXPECT_EQ(u.declared_cad_unit, "mm");
    EXPECT_EQ(u.action, "ABORT");
    EXPECT_EQ(*u.scan_bbox_diagonal_mm, 130.0);  // reported as given in mm: no rescaling
}

TEST(UnitCheckTest, ASmallRatioIsNeverASuspectedMismatch) {
    const PointCloud scan = cloud({{0, 0, 0}, {0.003, 0.004, 0.012}});
    const UnitCheckReport u = evaluate_unit_check(bounds_with_diagonal(3, 4, 12), scan,
                                                  LengthUnit::Millimetre, LengthUnit::Millimetre,
                                                  UnitMismatchAction::Abort);
    EXPECT_EQ(u.status, "EVALUATED");
    EXPECT_FALSE(u.suspected_mismatch);
}

TEST(UnitCheckTest, UnavailableInputsGiveNoRatioAndNoNonFiniteValue) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // No finite scan point.
    UnitCheckReport u = evaluate_unit_check(bounds_with_diagonal(3, 4, 12), cloud({{nan, 0, 0}}),
                                            LengthUnit::Millimetre, LengthUnit::Millimetre,
                                            UnitMismatchAction::Abort);
    EXPECT_EQ(u.status, "NOT_AVAILABLE");
    EXPECT_FALSE(u.extent_ratio.has_value());
    EXPECT_FALSE(u.suspected_mismatch);
    // Degenerate CAD extent.
    u = evaluate_unit_check(bounds_with_diagonal(0, 0, 0), cloud({{0, 0, 0}, {1, 1, 1}}),
                            LengthUnit::Millimetre, LengthUnit::Millimetre,
                            UnitMismatchAction::Abort);
    EXPECT_EQ(u.status, "NOT_AVAILABLE");
    EXPECT_FALSE(u.extent_ratio.has_value());
    EXPECT_FALSE(u.suspected_mismatch);
    // A single scan point: zero scan diagonal, ratio 0, not suspected.
    u = evaluate_unit_check(bounds_with_diagonal(3, 4, 12), cloud({{1, 1, 1}}),
                            LengthUnit::Millimetre, LengthUnit::Millimetre,
                            UnitMismatchAction::Warn);
    EXPECT_EQ(u.status, "EVALUATED");
    EXPECT_EQ(*u.extent_ratio, 0.0);
    EXPECT_FALSE(u.suspected_mismatch);
}

TEST(InputHashTest, ModificationBetweenHashingAndPublicationIsDetected) {
    namespace fs = std::filesystem;
    const fs::path d = fs::temp_directory_path() / "provenance_hash";
    fs::remove_all(d);
    fs::create_directories(d);
    const fs::path f = d / "in.bin";
    { std::ofstream(f, std::ios::binary) << "abcdef"; }
    InputFileRecord rec;
    ASSERT_TRUE(hash_input_file(f.string(), rec).is_ok());
    EXPECT_EQ(rec.file_name, "in.bin");
    EXPECT_EQ(rec.size_bytes, 6u);
    EXPECT_EQ(rec.sha256, Sha256::hex_of("abcdef"));
    EXPECT_TRUE(verify_input_unchanged(f.string(), rec).is_ok());
    { std::ofstream(f, std::ios::binary) << "abcdeg"; }  // same size, different content
    EXPECT_FALSE(verify_input_unchanged(f.string(), rec).is_ok());
    { std::ofstream(f, std::ios::binary) << "abcdefg"; }  // different size
    EXPECT_FALSE(verify_input_unchanged(f.string(), rec).is_ok());
    fs::remove(f);
    EXPECT_FALSE(verify_input_unchanged(f.string(), rec).is_ok());  // removed
    fs::remove_all(d);
}

TEST(CommandLineTest, PathValuesAreNormalizedToBaseNames) {
    const std::vector<std::string> n = normalize_command_line(
        {"--cad", "/home/user/data/cad.stl", "--scan", "rel/dir/scan.ply", "--config", "c.json",
         "--out-dir", "/tmp/run1/out"});
    const std::vector<std::string> expected = {"inspect",  "--cad",    "cad.stl", "--scan",
                                               "scan.ply", "--config", "c.json",  "--out-dir",
                                               "out"};
    EXPECT_EQ(n, expected);
    for (const std::string& a : n) EXPECT_EQ(a.find('/'), std::string::npos);
    // A trailing slash keeps the directory's base name.
    EXPECT_EQ(normalize_command_line({"--out-dir", "/tmp/run1/out/"}).back(), "out");
}

TEST(EffectiveParametersTest, ReportsOnlyActiveParametersWithUniqueNames) {
    InspectionConfig c;
    ASSERT_TRUE(load_inspection_config(std::string(SCAN_TO_CAD_SOURCE_DIR) +
                                           "/data/configs/package_demo_candidate.json", c)
                    .is_ok());
    const std::vector<ParameterEntry> p = effective_parameters(c);
    std::set<std::string> names;
    bool trimmed = false, plane = false, radius_enabled = false;
    for (const ParameterEntry& e : p) {
        EXPECT_TRUE(names.insert(e.name).second) << "duplicate " << e.name;
        trimmed = trimmed || e.name.rfind("registration.trimmed.", 0) == 0;
        plane = plane || e.name.rfind("registration.point_to_plane.", 0) == 0;
        if (e.name == "outlier_diagnostics.enabled") radius_enabled = std::get<bool>(e.value);
    }
    EXPECT_EQ(trimmed, c.registration.trimmed.has_value());
    EXPECT_EQ(plane, c.registration.point_to_plane.has_value());
    EXPECT_EQ(radius_enabled, c.outlier_radius_mm.has_value());
    EXPECT_TRUE(names.count("registration.ransac_seed"));
    EXPECT_TRUE(names.count("registration.icp.max_iterations"));
    EXPECT_TRUE(names.count("tolerance.t_plus_mm"));
    EXPECT_EQ(names.count("derived.coordinate_scale_mm"), 0u);  // appended by the command
}

}  // namespace
