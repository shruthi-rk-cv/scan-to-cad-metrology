// Test-only serializer of a registration parameter set into the JSON layout of
// docs/inspection_command.md, and a complete configuration around it. It lets
// the tests compare a configuration loaded by the production loader field by
// field with the parameter sets of the semiconductor demonstration, and it
// generated data/configs/package_demo_candidate.json. Numbers are written with
// the shortest round-trip representation, so a load recovers every double
// exactly. Not production code.

#ifndef SCAN_TO_CAD_TESTS_CLI_INSPECTION_CONFIG_FIXTURE_HPP
#define SCAN_TO_CAD_TESTS_CLI_INSPECTION_CONFIG_FIXTURE_HPP

#include <charconv>
#include <cstdint>
#include <optional>
#include <sstream>
#include <string>

#include "registration/auto_registration.hpp"

namespace scan_to_cad::testfiles {

inline std::string num(double v) {
    char buf[64];
    const auto r = std::to_chars(buf, buf + sizeof buf, v);
    return std::string(buf, r.ptr);
}

inline std::string kabsch_json(const registration::KabschParameters& k) {
    return "{\"tau_rel\": " + num(k.tau_rel) + ", \"tau_abs\": " + num(k.tau_abs) +
           ", \"rotation_tolerance\": " + num(k.rotation_tolerance) + "}";
}

inline std::string opt_field(const char* name, const std::optional<double>& v) {
    return v ? std::string(",\n      \"") + name + "\": " + num(*v) : std::string();
}

// The "registration" object of the configuration.
inline std::string registration_json(const registration::AutoRegistrationParameters& p) {
    std::ostringstream o;
    const auto& q = p.preprocessing;
    const auto& g = p.global;
    const auto& i = p.icp;
    o << "{\n"
      << "    \"method\": \"" << registration::local_refinement_method_name(p.method) << "\",\n"
      << "    \"voxel_size_mm\": " << num(q.voxel_size_mm) << ",\n"
      << "    \"ransac_seed\": " << g.seed << ",\n"
      << "    \"preprocessing\": {\n"
      << "      \"normal_radius_factor\": " << num(q.normal_radius_factor) << ",\n"
      << "      \"normal_max_nn\": " << q.normal_max_nn << ",\n"
      << "      \"fpfh_radius_factor\": " << num(q.fpfh_radius_factor) << ",\n"
      << "      \"fpfh_max_nn\": " << q.fpfh_max_nn << ",\n"
      << "      \"min_downsampled_points\": " << q.min_downsampled_points << ",\n"
      << "      \"rank_relative_tolerance\": " << num(q.rank_relative_tolerance) << ",\n"
      << "      \"rank_absolute_tolerance\": " << num(q.rank_absolute_tolerance) << ",\n"
      << "      \"orientation_ambiguity_abs_cos\": " << num(q.orientation_ambiguity_abs_cos)
      << opt_field("normal_radius_override_mm", q.normal_radius_override_mm)
      << opt_field("fpfh_radius_override_mm", q.fpfh_radius_override_mm)
      << opt_field("max_unsupported_exclusion_fraction", q.max_unsupported_exclusion_fraction)
      << "\n    },\n"
      << "    \"global\": {\n"
      << "      \"ransac_distance_factor\": " << num(g.ransac_distance_factor) << ",\n"
      << "      \"evaluation_distance_factor\": " << num(g.evaluation_distance_factor) << ",\n"
      << "      \"edge_length_similarity\": " << num(g.edge_length_similarity) << ",\n"
      << "      \"sample_size\": " << g.sample_size << ",\n"
      << "      \"max_iterations\": " << g.max_iterations << ",\n"
      << "      \"confidence\": " << num(g.confidence) << ",\n"
      << "      \"min_mutual_correspondences\": " << g.min_mutual_correspondences << ",\n"
      << "      \"min_geometric_correspondences\": " << g.min_geometric_correspondences << ",\n"
      << "      \"min_fitness\": " << num(g.min_fitness) << ",\n"
      << "      \"max_inlier_rmse_mm\": " << num(g.max_inlier_rmse_mm) << ",\n"
      << "      \"kabsch\": " << kabsch_json(g.kabsch)
      << opt_field("ransac_distance_override_mm", g.ransac_distance_override_mm)
      << opt_field("evaluation_distance_override_mm", g.evaluation_distance_override_mm)
      << "\n    },\n"
      << "    \"icp\": {\n"
      << "      \"correspondence\": {\"max_distance_mm\": " << num(i.correspondence.max_distance_mm)
      << ", \"min_correspondences\": " << i.correspondence.min_correspondences << "},\n"
      << "      \"kabsch\": " << kabsch_json(i.kabsch) << ",\n"
      << "      \"max_iterations\": " << i.max_iterations << ",\n"
      << "      \"rotation_threshold_rad\": " << num(i.rotation_threshold_rad) << ",\n"
      << "      \"translation_threshold_mm\": " << num(i.translation_threshold_mm) << ",\n"
      << "      \"min_fitness\": " << num(i.min_fitness) << ",\n"
      << "      \"max_inlier_rmse_mm\": " << num(i.max_inlier_rmse_mm) << ",\n"
      << "      \"rmse_increase_tolerance_mm\": " << num(i.rmse_increase_tolerance_mm) << ",\n"
      << "      \"max_translation_from_initial_mm\": " << num(i.max_translation_from_initial_mm)
      << ",\n"
      << "      \"max_rotation_from_initial_rad\": " << num(i.max_rotation_from_initial_rad)
      << "\n    }";
    if (p.trimmed) {
        o << ",\n    \"trimmed\": {\"retained_fraction\": " << num(p.trimmed->retained_fraction)
          << ", \"min_retained_correspondences\": " << p.trimmed->min_retained_correspondences
          << "}";
    }
    if (p.point_to_plane) {
        const auto& n = p.point_to_plane->target_normals;
        const auto& b = p.point_to_plane->observability;
        o << ",\n    \"point_to_plane\": {\"target_normals\": {\"radius_mm\": " << num(n.radius_mm)
          << ", \"max_nn\": " << n.max_nn << ", \"rank_relative_tolerance\": "
          << num(n.rank_relative_tolerance) << ", \"rank_absolute_tolerance\": "
          << num(n.rank_absolute_tolerance) << "}, \"observability\": {\"tau_rel\": "
          << num(b.tau_rel) << ", \"tau_abs\": " << num(b.tau_abs) << "}}";
    }
    o << "\n  }";
    return o.str();
}

// Everything except registration is the declared configuration of the package
// demonstration (validation/package_demo.hpp), with the scan declared SYNTHETIC.
struct ConfigText {
    std::string registration;                 // registration_json(...)
    std::string schema_version = "1";
    std::string units = "{\"cad\": \"mm\", \"scan\": \"mm\"}";
    std::string tolerance = "{\"t_minus_mm\": 0.1, \"t_plus_mm\": 0.1}";
    std::string roi =
        "  \"roi\": {\"min_mm\": [-1, -1, 0.5], \"max_mm\": [21, 15, 4.5]},\n";
};

inline std::string config_json(const ConfigText& c) {
    return "{\n  \"schema_version\": " + c.schema_version +
           ",\n  \"component_id\": \"package_plcc_like_20x14x4\",\n  \"units\": " + c.units +
           ",\n  \"scan_source\": \"SYNTHETIC\",\n  \"tolerance\": " + c.tolerance + ",\n" +
           c.roi +
           "  \"defects\": {\"cluster_radius_mm\": 0.375, \"min_region_points\": 25},\n"
           "  \"coverage\": {\"reference_sample_count\": 5000, \"sampling_seed\": 7, "
           "\"support_radius_mm\": 0.375, \"min_support_points\": 3, "
           "\"min_coverage_fraction\": 0.95},\n"
           "  \"cad_sampling\": {\"sample_count\": 36000, \"seed\": 91002},\n"
           "  \"output\": {\"heatmap_range_mm\": 0.2},\n"
           "  \"registration\": " + c.registration + "\n}\n";
}

}  // namespace scan_to_cad::testfiles

#endif  // SCAN_TO_CAD_TESTS_CLI_INSPECTION_CONFIG_FIXTURE_HPP
