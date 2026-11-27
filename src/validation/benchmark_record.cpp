#include "validation/benchmark_record.hpp"

#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

namespace scan_to_cad::validation {

namespace {

std::vector<std::string> make_columns() {
    return {
        // identity
        "run_id", "case_id", "protocol", "split", "fixture", "condition_id", "replicate",
        "method", "config_id", "coarse_config",
        // build and thread configuration
        "code_revision", "omp_num_threads_env", "backend_max_threads",
        // seeds
        "cad_seed", "scan_seed", "noise_seed", "outlier_seed", "pose_seed", "init_seed",
        "ransac_seed",
        // method configuration actually used
        "icp_correspondence_distance_mm", "icp_max_iterations", "icp_min_fitness",
        "icp_max_inlier_rmse_mm", "icp_rmse_increase_tolerance_mm", "kabsch_scale_mm",
        "coarse_max_inlier_rmse_mm",
        // requested scan conditions
        "nominal_sample_count", "cad_sample_count", "noise_sigma_requested_mm",
        "outlier_fraction_requested", "view_kind", "coverage_area_fraction",
        "pose_theta_max_rad", "pose_t_max_mm", "view_direction_frame",
        "view_direction_cad_x", "view_direction_cad_y", "view_direction_cad_z",
        "view_direction_scan_x", "view_direction_scan_y", "view_direction_scan_z",
        "grazing_tolerance",
        // actual scan pose (ground truth, harness side)
        "true_rotation_angle_rad", "true_rotation_axis_x", "true_rotation_axis_y",
        "true_rotation_axis_z", "true_translation_x_mm_origin_dependent",
        "true_translation_y_mm_origin_dependent", "true_translation_z_mm_origin_dependent",
        // controlled initialisation (Protocol A)
        "init_level", "init_rotation_requested_rad", "init_centroid_translation_requested_mm",
        "init_rotation_axis_x", "init_rotation_axis_y", "init_rotation_axis_z",
        "init_translation_direction_x", "init_translation_direction_y",
        "init_translation_direction_z", "init_target_centroid_x_mm",
        "init_target_centroid_y_mm", "init_target_centroid_z_mm",
        "init_homogeneous_translation_norm_mm_origin_dependent",
        "init_measured_rotation_error_rad", "init_measured_centroid_displacement_mm",
        "init_disp_rms_whole_mm", "init_disp_max_whole_mm",
        // realized scan conditions
        "visible_sample_count", "removed_by_visibility_count", "outlier_count",
        "scan_input_count", "visible_fraction_by_count", "facing_area_fraction",
        "outlier_fraction_realized", "noise_std_axis_x_mm", "noise_std_axis_y_mm",
        "noise_std_axis_z_mm", "noise_vector_rms_mm", "mesh_surface_area_mm2",
        "accuracy_scale_fixed_ref_mm", "accuracy_scale_sampling_relative_mm",
        "bbox_diagonal_mm", "symmetry_count",
        // input digests (equality across methods of one case)
        "scan_input_hash", "cad_input_hash", "local_init_hash",
        // outcome
        "outcome", "failed_component", "component_outcome", "message", "coarse_accepted",
        "stopping_rule_met", "quality_gate_accepted", "pose_label_fixed_ref",
        "pose_label_sampling_relative", "result_class", "symmetry_best_index",
        // stage states
        "stage_scan_preprocessing", "stage_cad_preprocessing", "stage_global_registration",
        "stage_target_normals", "stage_local_refinement", "stage_final_assessment",
        // counts and fit metrics
        "downsampled_scan_count", "downsampled_cad_count", "coarse_evaluation_distance_mm",
        "coarse_fitness", "coarse_inlier_rmse_mm", "local_initial_fitness",
        "iteration_count", "final_accepted_correspondence_count", "final_fitness",
        "final_inlier_rmse_mm", "final_plane_rms_mm", "max_rmse_increase_mm",
        // scan registration working cloud (SPEC 8.1) and feature matching
        "scan_exclusion_cap_fraction", "scan_excluded_unsupported_count",
        "scan_retained_count", "scan_exclusion_fraction", "scan_exclusion_passes",
        "mutual_correspondence_count", "one_way_correspondence_count",
        // pose accuracy, accepted results only
        "coarse_rotation_error_rad", "coarse_translation_error_mm_origin_dependent",
        "coarse_disp_rms_whole_mm", "coarse_disp_max_whole_mm",
        "final_rotation_error_rad", "final_translation_error_mm_origin_dependent",
        "final_disp_rms_whole_mm", "final_disp_max_whole_mm", "final_disp_rms_visible_mm",
        "final_disp_max_visible_mm", "sym_adjusted_rotation_error_rad",
        "sym_adjusted_translation_error_mm_origin_dependent", "sym_adjusted_disp_rms_whole_mm",
        "sym_adjusted_disp_max_whole_mm", "sym_adjusted_disp_rms_visible_mm",
        "sym_adjusted_disp_max_visible_mm",
        // diagnostics of rejected local results (never counted as recovery)
        "diag_pose_source", "diag_rotation_error_rad",
        "diag_translation_error_mm_origin_dependent", "diag_disp_rms_whole_mm",
        "diag_disp_max_whole_mm", "diag_symmetry_best_index",
        "diag_sym_adjusted_disp_rms_whole_mm", "diag_sym_adjusted_disp_max_whole_mm",
        // wall-clock times
        "t_scan_preprocessing_s", "t_cad_preprocessing_s", "t_global_registration_s",
        "t_target_normals_s", "t_local_optimizer_s", "t_local_total_s",
        "t_final_assessment_s", "t_run_total_s",
        // trimmed-method configuration and diagnostics (empty for other methods)
        "robust_retained_fraction_requested", "robust_min_retained_correspondences",
        "trim_rejection_stage", "trim_final_retained_count",
        "trim_final_retained_fraction_of_accepted", "trim_final_retained_fraction_of_source",
        "trim_final_retained_rmse_mm", "trim_max_common_count_rmse_increase_mm",
        // result integrity: accepted transformations are finite, orthonormal and
        // proper; a rejected run leaves the caller's result untouched
        "transform_finite", "transform_orthonormality_error", "transform_determinant_error",
        "failure_result_unchanged"};
}

const std::unordered_map<std::string, std::size_t>& column_index() {
    static const std::unordered_map<std::string, std::size_t> m = [] {
        std::unordered_map<std::string, std::size_t> r;
        const auto& c = benchmark_columns();
        for (std::size_t i = 0; i < c.size(); ++i) r.emplace(c[i], i);
        return r;
    }();
    return m;
}

}  // namespace

const std::vector<std::string>& benchmark_columns() {
    static const std::vector<std::string> c = make_columns();
    return c;
}

RunRecord::RunRecord() : cells_(benchmark_columns().size(), kNotAvailable) {}

std::size_t RunRecord::index_of(const std::string& column) {
    const auto it = column_index().find(column);
    if (it == column_index().end()) {
        if (status_.is_ok()) status_ = Status::error("undeclared column: " + column);
        return benchmark_columns().size();
    }
    return it->second;
}

void RunRecord::set_text(const std::string& column, const std::string& value) {
    const std::size_t i = index_of(column);
    if (i >= cells_.size()) return;
    std::string v = value;
    for (char& c : v) {
        if (c == '\n' || c == '\r') c = ' ';
    }
    cells_[i] = v.empty() ? std::string(kNotAvailable) : v;
}

void RunRecord::set_real(const std::string& column, double value) {
    const std::size_t i = index_of(column);
    if (i >= cells_.size()) return;
    if (!std::isfinite(value)) {
        if (status_.is_ok()) status_ = Status::error("non-finite value for column " + column);
        return;
    }
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.12g", value);
    cells_[i] = buf;
}

void RunRecord::set_real(const std::string& column, const std::optional<double>& value) {
    if (value) set_real(column, *value);
}

void RunRecord::set_count(const std::string& column, std::uint64_t value) {
    const std::size_t i = index_of(column);
    if (i >= cells_.size()) return;
    cells_[i] = std::to_string(value);
}

void RunRecord::set_bool(const std::string& column, bool value) {
    set_text(column, value ? "1" : "0");
}

void RunRecord::set_bool(const std::string& column, const std::optional<bool>& value) {
    if (value) set_bool(column, *value);
}

const std::string& RunRecord::get(const std::string& column) const {
    const auto it = column_index().find(column);
    if (it == column_index().end()) throw std::out_of_range("undeclared column: " + column);
    return cells_[it->second];
}

bool RunRecord::is_na(const std::string& column) const { return get(column) == kNotAvailable; }

std::string csv_quote(const std::string& field) {
    if (field.find_first_of(",\"\r\n") == std::string::npos) return field;
    std::string r = "\"";
    for (char c : field) {
        if (c == '"') r += '"';
        r += c;
    }
    r += '"';
    return r;
}

std::string serialize_csv_header() {
    std::string s;
    const auto& c = benchmark_columns();
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (i) s += ',';
        s += c[i];
    }
    s += '\n';
    return s;
}

Status serialize_csv_row(const RunRecord& record, std::string& out) {
    if (!record.status().is_ok()) return record.status();
    std::string s;
    const auto& cells = record.cells();
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (i) s += ',';
        s += csv_quote(cells[i]);
    }
    s += '\n';
    out = std::move(s);
    return Status::ok();
}

Status serialize_summary_csv(const std::vector<RunRecord>& records, std::string& out) {
    struct Counts {
        std::uint64_t attempted = 0, accurate = 0, equivalent = 0, inaccurate = 0,
                      rejected = 0, stopping = 0, gate = 0;
    };
    using Key = std::tuple<std::string, std::string, std::string, std::string, std::string,
                           std::string>;
    std::map<Key, Counts> groups;  // ordered: deterministic output
    for (const RunRecord& r : records) {
        const Key k{r.get("protocol"), r.get("config_id"), r.get("coarse_config"),
                    r.get("fixture"), r.get("condition_id"), r.get("method")};
        Counts& c = groups[k];
        ++c.attempted;
        const std::string& rc = r.get("result_class");
        if (rc == "ACCEPTED_ACCURATE") ++c.accurate;
        else if (rc == "ACCEPTED_SYMMETRY_EQUIVALENT") ++c.equivalent;
        else if (rc == "ACCEPTED_INACCURATE") ++c.inaccurate;
        else if (rc == "REJECTED") ++c.rejected;
        else return Status::error("unknown result_class: " + rc);
        if (r.get("stopping_rule_met") == "1") ++c.stopping;
        if (r.get("quality_gate_accepted") == "1") ++c.gate;
    }
    std::string s =
        "protocol,config_id,coarse_config,fixture,condition_id,method,n_attempted,"
        "n_true_pose_recovery,n_symmetry_equivalent_recovery,n_geometrically_correct,"
        "n_false_acceptance,n_rejected,n_stopping_rule_met,n_quality_gate_accepted\n";
    for (const auto& kv : groups) {
        const Counts& c = kv.second;
        s += csv_quote(std::get<0>(kv.first)) + ',' + csv_quote(std::get<1>(kv.first)) + ',' +
             csv_quote(std::get<2>(kv.first)) + ',' + csv_quote(std::get<3>(kv.first)) + ',' +
             csv_quote(std::get<4>(kv.first)) + ',' + csv_quote(std::get<5>(kv.first)) + ',' +
             std::to_string(c.attempted) + ',' + std::to_string(c.accurate) + ',' +
             std::to_string(c.equivalent) + ',' + std::to_string(c.accurate + c.equivalent) +
             ',' + std::to_string(c.inaccurate) + ',' + std::to_string(c.rejected) + ',' +
             std::to_string(c.stopping) + ',' + std::to_string(c.gate) + '\n';
    }
    out = std::move(s);
    return Status::ok();
}

}  // namespace scan_to_cad::validation
