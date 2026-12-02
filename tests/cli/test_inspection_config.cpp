// Strict inspection-configuration loader (SPEC §4.3, §17). The base document is
// the committed example data/configs/package_demo_candidate.json; each case
// changes one thing and requires an error naming the field.

#include <fstream>
#include <iterator>
#include <string>

#include <gtest/gtest.h>

#include "cli/inspection_config.hpp"

namespace {

using namespace scan_to_cad;

const std::string kExample = std::string(SCAN_TO_CAD_SOURCE_DIR) + "/data/configs/package_demo_candidate.json";

std::string base_text() {
    std::ifstream f(kExample, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
}

std::string mutate(const std::string& from, const std::string& to) {
    std::string t = base_text();
    const std::size_t p = t.find(from);
    EXPECT_NE(p, std::string::npos) << from;
    EXPECT_EQ(t.find(from, p + 1), std::string::npos) << "pattern is not unique: " << from;
    if (p != std::string::npos) t.replace(p, from.size(), to);
    return t;
}

void expect_error(const std::string& text, const std::string& needle) {
    InspectionConfig c;
    const Status s = parse_inspection_config(text, c);
    ASSERT_FALSE(s.is_ok()) << "accepted; expected an error mentioning " << needle;
    EXPECT_NE(s.message().find(needle), std::string::npos) << s.message();
}

TEST(InspectionConfig, ExampleLoadsEveryFieldExplicitly) {
    InspectionConfig c;
    ASSERT_TRUE(load_inspection_config(kExample, c).is_ok());
    EXPECT_EQ(c.component_id, "package_plcc_like_20x14x4");
    EXPECT_EQ(c.cad_unit, LengthUnit::Millimetre);
    EXPECT_EQ(c.scan_unit, LengthUnit::Millimetre);
    EXPECT_EQ(c.scan_source, PointSource::Synthetic);
    EXPECT_EQ(c.band.t_minus_mm(), 0.1);
    EXPECT_EQ(c.band.t_plus_mm(), 0.1);
    ASSERT_TRUE(c.region.has_value());
    EXPECT_EQ(c.grouping.min_region_points, 25u);
    EXPECT_EQ(c.coverage.min_support_points, 3u);
    EXPECT_EQ(c.coverage.sampling_seed, 7u);
    EXPECT_EQ(c.cad_sample_count, 36000u);
    EXPECT_EQ(c.cad_sample_seed, 91002u);
    EXPECT_EQ(c.heatmap_range_mm, 0.2);
    const auto& r = c.registration;
    EXPECT_EQ(r.method, registration::LocalRefinementMethod::EigenTrimmedPointToPoint);
    EXPECT_EQ(r.preprocessing.voxel_size_mm, r.global.voxel_size_mm);  // one field feeds both
    EXPECT_EQ(r.global.seed, 91007u);
    ASSERT_TRUE(r.trimmed.has_value());
    EXPECT_FALSE(r.point_to_plane.has_value());
    ASSERT_TRUE(r.preprocessing.max_unsupported_exclusion_fraction.has_value());
    EXPECT_FALSE(r.preprocessing.normal_radius_override_mm.has_value());
    // The numerical coordinate scale is derived by the workflow, never configured.
    EXPECT_EQ(r.global.kabsch.coordinate_scale_mm, 0.0);
    EXPECT_EQ(r.icp.kabsch.coordinate_scale_mm, 0.0);
}

TEST(InspectionConfig, SchemaVersionIsRequiredAndMustBeSupported) {
    expect_error(mutate("\"schema_version\": 1", "\"schema_version\": 2"), "schema_version");
    expect_error(mutate("\"schema_version\": 1", "\"schema_version\": 1.0"), "schema_version");
    expect_error(mutate("\"schema_version\": 1,\n", ""), "schema_version");
}

TEST(InspectionConfig, MissingRequiredFieldsAreErrorsThatNameThePath) {
    expect_error(mutate("\"t_plus_mm\": 0.1", "\"t_other\": 0.1"), "tolerance.t_plus_mm");
    expect_error(mutate("\"output\": {\"heatmap_range_mm\": 0.2},\n", ""), "output");
    expect_error(mutate("\"scan\": \"mm\"", "\"x\": \"mm\""), "units.scan");
    expect_error(mutate("\"scan_source\": \"SYNTHETIC\",\n", ""), "scan_source");
    expect_error(mutate("\"fpfh_max_nn\": 300,\n", ""), "registration.preprocessing.fpfh_max_nn");
    expect_error(mutate("\"min_fitness\": 0.5,\n      \"max_inlier_rmse_mm\": 1.2000000000000002", "\"max_inlier_rmse_mm\": 1.2000000000000002"),
                 "registration.global.min_fitness");
    expect_error(mutate("\"component_id\": \"package_plcc_like_20x14x4\",\n", ""), "component_id");
    expect_error(mutate("\"trimmed\": {\"retained_fraction\": 0.9, \"min_retained_correspondences\": 20}", "\"x\": 1"), "registration.trimmed");
}

TEST(InspectionConfig, UnknownFieldsAreErrorsAtEveryLevel) {
    expect_error(mutate("\"schema_version\": 1,", "\"schema_version\": 1, \"extra\": 1,"), "'extra'");
    expect_error(mutate("\"normal_max_nn\": 50,", "\"normal_max_nn\": 50, \"typo\": 1,"), "registration.preprocessing.typo");
    expect_error(mutate("\"tau_rel\": 0.001, \"tau_abs\": 1e-06,", "\"tau_rel\": 0.001, \"tau_abs\": 1e-06, \"s\": 1,"), "registration.global.kabsch.s");
    // The coordinate scale is derived, so supplying it is an unknown field.
    expect_error(mutate("\"tau_abs\": 1e-06,", "\"tau_abs\": 1e-06, \"coordinate_scale_mm\": 20,"), "coordinate_scale_mm");
    expect_error(mutate("\"output\": {", "\"outlier_diagnostics\": {\"radius_mm\": 1, \"x\": 2}, \"output\": {"), "outlier_diagnostics.x");
}

TEST(InspectionConfig, DuplicateKeysAndMalformedJsonAreErrors) {
    expect_error(mutate("\"schema_version\": 1,", "\"schema_version\": 1, \"schema_version\": 1,"), "duplicate key");
    expect_error(mutate("\"min_region_points\": 25}", "\"min_region_points\": 25, \"min_region_points\": 26}"), "duplicate key");
    expect_error(base_text() + "x", "JSON error");
    expect_error("", "JSON error");
    expect_error(mutate("\"t_plus_mm\": 0.1", "\"t_plus_mm\": NaN"), "JSON error");
    expect_error(mutate("\"t_plus_mm\": 0.1", "\"t_plus_mm\": 1e999"), "JSON error");
    expect_error("[]", "must be an object");
}

TEST(InspectionConfig, TypesAndValueRangesAreValidated) {
    expect_error(mutate("\"t_plus_mm\": 0.1", "\"t_plus_mm\": \"0.1\""), "tolerance.t_plus_mm");
    expect_error(mutate("\"t_plus_mm\": 0.1", "\"t_plus_mm\": -0.1"), "tolerance.t_plus_mm");
    expect_error(mutate("\"min_region_points\": 25", "\"min_region_points\": 0"), "defects.min_region_points");
    expect_error(mutate("\"min_region_points\": 25", "\"min_region_points\": 2.5"), "defects.min_region_points");
    expect_error(mutate("\"min_region_points\": 25", "\"min_region_points\": -3"), "defects.min_region_points");
    expect_error(mutate("\"min_region_points\": 25", "\"min_region_points\": 2e1"), "defects.min_region_points");
    expect_error(mutate("\"min_region_points\": 25", "\"min_region_points\": 99999999999999999999999"), "defects.min_region_points");
    expect_error(mutate("\"ransac_seed\": 91007", "\"ransac_seed\": 4294967296"), "registration.ransac_seed");
    expect_error(mutate("\"normal_max_nn\": 50", "\"normal_max_nn\": 2"), "normal_max_nn");
    expect_error(mutate("\"normal_max_nn\": 50", "\"normal_max_nn\": 2147483648"), "normal_max_nn");
    expect_error(mutate("\"min_coverage_fraction\": 0.95", "\"min_coverage_fraction\": 0"), "coverage.min_coverage_fraction");
    expect_error(mutate("\"min_coverage_fraction\": 0.95", "\"min_coverage_fraction\": 1.5"), "coverage.min_coverage_fraction");
    expect_error(mutate("\"support_radius_mm\": 0.375", "\"support_radius_mm\": 0"), "coverage.support_radius_mm");
    expect_error(mutate("\"cluster_radius_mm\": 0.375", "\"cluster_radius_mm\": -1"), "defects.cluster_radius_mm");
    expect_error(mutate("\"heatmap_range_mm\": 0.2", "\"heatmap_range_mm\": 0"), "output.heatmap_range_mm");
    expect_error(mutate("\"sample_count\": 36000", "\"sample_count\": 0"), "cad_sampling.sample_count");
    expect_error(mutate("\"voxel_size_mm\": 1.2000000000000002", "\"voxel_size_mm\": 0"), "registration.voxel_size_mm");
    expect_error(mutate("\"max_unsupported_exclusion_fraction\": 0.1", "\"max_unsupported_exclusion_fraction\": 1"), "max_unsupported_exclusion_fraction");
    expect_error(mutate("\"rank_relative_tolerance\": 0.01,\n      \"rank_absolute_tolerance\": 0.01,\n      \"orientation", "\"rank_relative_tolerance\": 1,\n      \"rank_absolute_tolerance\": 0.01,\n      \"orientation"), "rank_relative_tolerance");
}

TEST(InspectionConfig, UnitsAndScanSourceAreExplicitAndStrict) {
    expect_error(mutate("\"scan\": \"mm\"", "\"scan\": \"ft\""), "units.scan");
    expect_error(mutate("\"scan\": \"mm\"", "\"scan\": \"MM\""), "units.scan");
    expect_error(mutate("\"cad\": \"mm\"", "\"cad\": \"yd\""), "units.cad");
    expect_error(mutate("\"scan_source\": \"SYNTHETIC\"", "\"scan_source\": \"real\""), "scan_source");
    expect_error(mutate("\"scan_source\": \"SYNTHETIC\"", "\"scan_source\": \"UNKNOWN\""), "scan_source");
    InspectionConfig c;
    ASSERT_TRUE(parse_inspection_config(mutate("\"scan_source\": \"SYNTHETIC\"", "\"scan_source\": \"REAL\""), c).is_ok());
    EXPECT_EQ(c.scan_source, PointSource::Real);
    ASSERT_TRUE(parse_inspection_config(mutate("{\"cad\": \"mm\", \"scan\": \"mm\"}", "{\"cad\": \"in\", \"scan\": \"um\"}"), c).is_ok());
    EXPECT_EQ(c.cad_unit, LengthUnit::Inch);
    EXPECT_EQ(c.scan_unit, LengthUnit::Micrometre);
    // SPEC §4.1: an omitted CAD unit is millimetres; the scan unit has no default.
    ASSERT_TRUE(parse_inspection_config(mutate("{\"cad\": \"mm\", \"scan\": \"mm\"}", "{\"scan\": \"cm\"}"), c).is_ok());
    EXPECT_EQ(c.cad_unit, LengthUnit::Millimetre);
    EXPECT_EQ(c.scan_unit, LengthUnit::Centimetre);
    expect_error(mutate("{\"cad\": \"mm\", \"scan\": \"mm\"}", "{\"cad\": \"mm\"}"), "units.scan");
}

TEST(InspectionConfig, OutlierDiagnosticsAreOptionalAndValidated) {
    InspectionConfig c;
    ASSERT_TRUE(parse_inspection_config(base_text(), c).is_ok());
    EXPECT_FALSE(c.outlier_radius_mm.has_value());  // absent: disabled (SPEC §11.5)
    const std::string output = "  \"output\":";
    const auto with = [&](const std::string& block) {
        return mutate(output, "  \"outlier_diagnostics\": " + block + ",\n" + output);
    };
    ASSERT_TRUE(parse_inspection_config(with("{\"radius_mm\": 0.75}"), c).is_ok());
    ASSERT_TRUE(c.outlier_radius_mm.has_value());
    EXPECT_EQ(*c.outlier_radius_mm, 0.75);
    expect_error(with("{\"radius_mm\": 0}"), "outlier_diagnostics.radius_mm");
    expect_error(with("{\"radius_mm\": -1}"), "outlier_diagnostics.radius_mm");
    expect_error(with("{}"), "outlier_diagnostics.radius_mm");
    expect_error(with("{\"radius_mm\": 1, \"other\": 2}"), "outlier_diagnostics.other");
    expect_error(with("{\"radius_mm\": \"1\"}"), "outlier_diagnostics.radius_mm");
}

TEST(InspectionConfig, UnitMismatchActionDefaultsToWarnAndIsStrict) {
    InspectionConfig c;
    ASSERT_TRUE(parse_inspection_config(base_text(), c).is_ok());
    EXPECT_EQ(c.unit_mismatch_action, UnitMismatchAction::Warn);
    const std::string units = "{\"cad\": \"mm\", \"scan\": \"mm\"}";
    ASSERT_TRUE(parse_inspection_config(
                    mutate(units, "{\"cad\": \"mm\", \"scan\": \"mm\", \"on_suspected_mismatch\": \"ABORT\"}"), c)
                    .is_ok());
    EXPECT_EQ(c.unit_mismatch_action, UnitMismatchAction::Abort);
    ASSERT_TRUE(parse_inspection_config(
                    mutate(units, "{\"cad\": \"mm\", \"scan\": \"mm\", \"on_suspected_mismatch\": \"WARN\"}"), c)
                    .is_ok());
    EXPECT_EQ(c.unit_mismatch_action, UnitMismatchAction::Warn);
    expect_error(mutate(units, "{\"cad\": \"mm\", \"scan\": \"mm\", \"on_suspected_mismatch\": \"abort\"}"),
                 "units.on_suspected_mismatch");
}

TEST(InspectionConfig, RoiIsOptionalAndValidated) {
    InspectionConfig c;
    const std::string roi = "  \"roi\": {\"min_mm\": [-1, -1, 0.5], \"max_mm\": [21, 15, 4.5]},\n";
    ASSERT_TRUE(parse_inspection_config(mutate(roi, ""), c).is_ok());
    EXPECT_FALSE(c.region.has_value());  // absent: the whole CAD surface is required (SPEC §9.4)
    expect_error(mutate("\"min_mm\": [-1, -1, 0.5]", "\"min_mm\": [30, -1, 0.5]"), "roi");
    expect_error(mutate("\"min_mm\": [-1, -1, 0.5]", "\"min_mm\": [-1, -1]"), "roi.min_mm");
    expect_error(mutate("\"min_mm\": [-1, -1, 0.5]", "\"min_mm\": [-1, -1, \"a\"]"), "roi.min_mm");
    expect_error(mutate("\"max_mm\": [21, 15, 4.5]", "\"max_mm\": [21, 15, 4.5], \"z\": 1"), "roi.z");
}

TEST(InspectionConfig, MethodSpecificBlocksArePresentIfAndOnlyIfTheMethodUsesThem) {
    expect_error(mutate("\"method\": \"eigen_trimmed_point_to_point\"", "\"method\": \"nonsense\""), "registration.method");
    // trimmed block with a method that does not use it
    expect_error(mutate("\"method\": \"eigen_trimmed_point_to_point\"", "\"method\": \"eigen_point_to_point\""), "registration.trimmed");
    // missing trimmed block for the trimmed method
    expect_error(mutate(",\n    \"trimmed\": {\"retained_fraction\": 0.9, \"min_retained_correspondences\": 20}", ""), "registration.trimmed");
    // point-to-plane needs its block
    expect_error(mutate("\"method\": \"eigen_trimmed_point_to_point\"", "\"method\": \"open3d_point_to_plane\""), "registration.trimmed");
    InspectionConfig c;
    std::string t = mutate("\"method\": \"eigen_trimmed_point_to_point\"", "\"method\": \"open3d_point_to_plane\"");
    const std::size_t p = t.find(",\n    \"trimmed\"");
    t.replace(p, t.find("}", t.find("min_retained", p)) - p + 1,
              ",\n    \"point_to_plane\": {\"target_normals\": {\"radius_mm\": 3, \"max_nn\": 50, "
              "\"rank_relative_tolerance\": 0.01, \"rank_absolute_tolerance\": 0.01}, "
              "\"observability\": {\"tau_rel\": 0.0001, \"tau_abs\": 1e-06}}");
    ASSERT_TRUE(parse_inspection_config(t, c).is_ok()) << parse_inspection_config(t, c).message();
    EXPECT_FALSE(c.registration.trimmed.has_value());
    ASSERT_TRUE(c.registration.point_to_plane.has_value());
    EXPECT_EQ(c.registration.point_to_plane->target_normals.max_nn, 50u);
}

TEST(InspectionConfig, OptionalRegistrationSettingsAreAbsentWhenNotConfigured) {
    InspectionConfig c;
    ASSERT_TRUE(parse_inspection_config(mutate(",\n      \"max_unsupported_exclusion_fraction\": 0.1", ""), c).is_ok());
    EXPECT_FALSE(c.registration.preprocessing.max_unsupported_exclusion_fraction.has_value());
    ASSERT_TRUE(parse_inspection_config(mutate("\"orientation_ambiguity_abs_cos\": 0.05", "\"orientation_ambiguity_abs_cos\": 0.05,\n      \"fpfh_radius_override_mm\": 4.5"), c).is_ok());
    ASSERT_TRUE(c.registration.preprocessing.fpfh_radius_override_mm.has_value());
    EXPECT_EQ(*c.registration.preprocessing.fpfh_radius_override_mm, 4.5);
}

TEST(InspectionConfig, FailedParseLeavesTheOutputUnchanged) {
    InspectionConfig c;
    c.component_id = "keep";
    EXPECT_FALSE(parse_inspection_config("{}", c).is_ok());
    EXPECT_EQ(c.component_id, "keep");
    EXPECT_FALSE(load_inspection_config("/nonexistent/none.json", c).is_ok());
    EXPECT_EQ(c.component_id, "keep");
}

}  // namespace
