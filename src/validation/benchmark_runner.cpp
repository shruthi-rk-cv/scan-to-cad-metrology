#include "validation/benchmark_runner.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <utility>

#include <Eigen/Geometry>

#include "adapters/local_registration.hpp"
#include "registration/auto_registration.hpp"
#include "registration/icp_open3d.hpp"
#include "registration/preprocessing.hpp"
#include "validation/icp_export.hpp"
#include "validation/validation_helpers.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#error "SCAN_TO_CAD_OPEN3D_VERSION must be defined by the build (SPEC §14)"
#endif

namespace scan_to_cad::validation {

using Eigen::Vector3d;
using registration::AutoRegistrationDiagnostics;
using registration::AutoRegistrationOutcome;
using registration::AutoRegistrationParameters;
using registration::AutoRegistrationResult;
using registration::FailedComponent;
using registration::IcpOutcome;
using registration::LocalRefinementMethod;

namespace {

using Clock = std::chrono::steady_clock;
double seconds_since(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

const char* kSucceeded = "SUCCEEDED";
const char* kFailed = "FAILED";
const char* kNotRun = "NOT_RUN";

std::string omp_threads_env() {
    const char* v = std::getenv("OMP_NUM_THREADS");
    return v ? v : "unset";
}

// Identifier of the one registration configuration of every run.
const char* kConfigId = "frozen";

std::string run_id_of(const CaseSpec& c, const RunSpec& r) {
    return c.case_id + "/" + std::string(1, r.coarse_config) + "/" +
           registration::local_refinement_method_name(r.method) + "/" + kConfigId;
}

AutoRegistrationParameters build_parameters(const CaseSpec& c, const RunSpec& r,
                                            double kabsch_scale_mm) {
    const bool a = c.protocol == BenchmarkProtocol::LocalOptimizer;
    return make_frozen_auto_parameters(r.method, a ? 0u : c.seeds.ransac, kabsch_scale_mm);
}

std::optional<double> max_rmse_increase(const registration::IcpDiagnostics& d) {
    std::optional<double> best;
    for (const registration::IcpIterationRecord& it : d.iterations) {
        if (!it.post_update || !it.post_update->inlier_rmse_mm || !it.pre_update.inlier_rmse_mm) {
            continue;
        }
        const double inc = *it.post_update->inlier_rmse_mm - *it.pre_update.inlier_rmse_mm;
        if (!best || inc > *best) best = inc;
    }
    return best;
}

void describe_case(RunRecord& rec, const FixtureGeometry& fx, const GeneratedCase& gc,
                   const CaseSpec& cs, const RunSpec& rs, const RunContext& ctx,
                   const AutoRegistrationParameters& params) {
    const HarnessTruth& t = gc.truth;
    rec.set_text("run_id", run_id_of(cs, rs));
    rec.set_text("case_id", cs.case_id);
    rec.set_text("protocol", protocol_name(cs.protocol));
    rec.set_text("split", split_name(cs.split));
    rec.set_text("fixture", fixture_name(cs.fixture));
    rec.set_text("condition_id", cs.condition_id);
    rec.set_count("replicate", cs.replicate);
    rec.set_text("method", registration::local_refinement_method_name(rs.method));
    rec.set_text("config_id", kConfigId);
    if (rs.coarse_config != '-') rec.set_text("coarse_config", std::string(1, rs.coarse_config));
    rec.set_text("code_revision", ctx.code_revision);
    rec.set_text("omp_num_threads_env", omp_threads_env());
    // Configured upper limit of the Open3D backend, recorded for every run of
    // either protocol, including runs rejected before local refinement. It is
    // not a measurement of the worker threads that executed work.
    rec.set_count("backend_max_threads",
                  static_cast<std::uint64_t>(std::max(0, scan_to_cad::configured_backend_max_threads())));

    rec.set_count("cad_seed", cs.seeds.cad);
    rec.set_count("scan_seed", cs.seeds.scan);
    rec.set_count("noise_seed", cs.seeds.noise);
    rec.set_count("outlier_seed", cs.seeds.outlier);
    rec.set_count("pose_seed", cs.seeds.pose);
    if (cs.protocol == BenchmarkProtocol::LocalOptimizer) rec.set_count("init_seed", cs.seeds.init);
    else rec.set_count("ransac_seed", cs.seeds.ransac);

    rec.set_real("icp_correspondence_distance_mm", params.icp.correspondence.max_distance_mm);
    rec.set_count("icp_max_iterations", params.icp.max_iterations);
    rec.set_real("icp_min_fitness", params.icp.min_fitness);
    rec.set_real("icp_max_inlier_rmse_mm", params.icp.max_inlier_rmse_mm);
    rec.set_real("icp_rmse_increase_tolerance_mm", params.icp.rmse_increase_tolerance_mm);
    rec.set_real("kabsch_scale_mm", t.kabsch_scale_mm);
    if (params.trimmed) {
        rec.set_real("robust_retained_fraction_requested", params.trimmed->retained_fraction);
        rec.set_count("robust_min_retained_correspondences",
                      params.trimmed->min_retained_correspondences);
    }
    if (cs.protocol == BenchmarkProtocol::AutomaticPipeline) {
        rec.set_real("coarse_max_inlier_rmse_mm", params.global.max_inlier_rmse_mm);
    }

    rec.set_count("nominal_sample_count", cs.nominal_count);
    rec.set_count("cad_sample_count", cs.nominal_count);
    rec.set_real("noise_sigma_requested_mm", cs.noise_sigma_mm);
    rec.set_real("outlier_fraction_requested", cs.outlier_fraction);
    rec.set_text("view_kind", view_kind_name(cs.view));
    rec.set_real("coverage_area_fraction", t.coverage_area_fraction);
    rec.set_real("pose_theta_max_rad", cs.pose_theta_max_rad);
    rec.set_real("pose_t_max_mm", cs.pose_t_max_mm);
    if (cs.view == ViewKind::CadOblique) {
        rec.set_text("view_direction_frame", "direction_cad in CAD frame; direction_scan in scan frame; scanner towards surface");
        for (int k = 0; k < 3; ++k) {
            const char ax = "xyz"[k];
            rec.set_real(std::string("view_direction_cad_") + ax, t.view_direction_cad[k]);
            rec.set_real(std::string("view_direction_scan_") + ax, t.view_direction_scan[k]);
        }
        rec.set_real("grazing_tolerance", kGrazingTolerance);
    }

    const Eigen::AngleAxisd aa(t.T_scan_to_cad_true.rotation());
    rec.set_real("true_rotation_angle_rad", aa.angle());
    for (int k = 0; k < 3; ++k) {
        const char ax = "xyz"[k];
        rec.set_real(std::string("true_rotation_axis_") + ax, aa.axis()[k]);
        rec.set_real(std::string("true_translation_") + ax + "_mm_origin_dependent",
                     t.T_scan_to_cad_true.translation_mm()[k]);
    }

    if (t.init) {
        const InitDescription& d = *t.init;
        rec.set_text("init_level", cs.init_level);
        rec.set_real("init_rotation_requested_rad", cs.init_rotation_rad);
        rec.set_real("init_centroid_translation_requested_mm", cs.init_centroid_translation_mm);
        for (int k = 0; k < 3; ++k) {
            const char ax = "xyz"[k];
            rec.set_real(std::string("init_rotation_axis_") + ax, d.rotation_axis[k]);
            rec.set_real(std::string("init_translation_direction_") + ax,
                         d.translation_direction[k]);
            rec.set_real(std::string("init_target_centroid_") + ax + "_mm",
                         d.target_centroid_mm[k]);
        }
        rec.set_real("init_homogeneous_translation_norm_mm_origin_dependent",
                     d.homogeneous_translation_norm_mm);
        rec.set_real("init_measured_rotation_error_rad", d.measured_rotation_error_rad);
        rec.set_real("init_measured_centroid_displacement_mm", d.measured_centroid_displacement_mm);
        rec.set_real("init_disp_rms_whole_mm", d.disp_whole.disp_rms_mm);
        rec.set_real("init_disp_max_whole_mm", d.disp_whole.disp_max_mm);
    }

    const ScannerRealization& re = t.realization;
    rec.set_count("visible_sample_count", re.visible_count);
    rec.set_count("removed_by_visibility_count", re.removed_by_visibility);
    rec.set_count("outlier_count", re.outlier_count);
    rec.set_count("scan_input_count", gc.inputs.scan_mm.size());
    rec.set_real("visible_fraction_by_count", re.visible_fraction_by_count);
    rec.set_real("facing_area_fraction", re.nominal_facing_area_fraction);
    rec.set_real("outlier_fraction_realized", re.realized_outlier_fraction);
    rec.set_real("noise_std_axis_x_mm", t.noise_std_axis_mm[0]);
    rec.set_real("noise_std_axis_y_mm", t.noise_std_axis_mm[1]);
    rec.set_real("noise_std_axis_z_mm", t.noise_std_axis_mm[2]);
    rec.set_real("noise_vector_rms_mm", t.noise_vector_rms_mm);
    rec.set_real("mesh_surface_area_mm2", fx.surface_area_mm2);
    rec.set_real("accuracy_scale_fixed_ref_mm", t.scales.h_fixed_ref_mm);
    rec.set_real("accuracy_scale_sampling_relative_mm", t.scales.h_sampling_relative_mm);
    rec.set_real("bbox_diagonal_mm", t.scales.bbox_diagonal_mm);
    rec.set_count("symmetry_count", fx.symmetry.poses.size());

    rec.set_text("scan_input_hash", gc.scan_hash);
    rec.set_text("cad_input_hash", gc.cad_hash);
    if (gc.local_init) rec.set_text("local_init_hash", gc.init_hash);
}

// Sentinel written into the caller's result object before a call: a rejected
// run must leave it untouched (no usable transformation is delivered).
RigidTransform sentinel_transform() {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(
        Eigen::Matrix3d::Identity(), Vector3d(1.0e3, 2.0e3, 3.0e3), 1e-12, T);
    (void)st;
    return T;
}

bool is_sentinel(const RigidTransform& T) {
    const RigidTransform s = sentinel_transform();
    return T.rotation() == s.rotation() && T.translation_mm() == s.translation_mm();
}

void fill_integrity_accepted(RunRecord& rec, const RigidTransform& T) {
    const Eigen::Matrix3d& R = T.rotation();
    const bool finite = R.allFinite() && T.translation_mm().allFinite();
    rec.set_bool("transform_finite", finite);
    if (!finite) return;
    rec.set_real("transform_orthonormality_error",
                 (R.transpose() * R - Eigen::Matrix3d::Identity()).cwiseAbs().maxCoeff());
    rec.set_real("transform_determinant_error", std::abs(R.determinant() - 1.0));
}

// Pose columns of an accepted result.
void fill_accepted_pose(RunRecord& rec, const FixtureGeometry& fx, const HarnessTruth& t,
                        const RigidTransform& T_est) {
    const PoseAssessment a = assess_pose(T_est, t.T_scan_to_cad_true, fx.symmetry.poses,
                                         t.eval_whole_part, t.eval_visible, t.scales);
    rec.set_real("final_rotation_error_rad", a.raw_whole.rotation_error_rad);
    rec.set_real("final_translation_error_mm_origin_dependent",
                 a.raw_whole.translation_error_mm_origin_dependent);
    rec.set_real("final_disp_rms_whole_mm", a.raw_whole.disp_rms_mm);
    rec.set_real("final_disp_max_whole_mm", a.raw_whole.disp_max_mm);
    rec.set_real("final_disp_rms_visible_mm", a.raw_visible.disp_rms_mm);
    rec.set_real("final_disp_max_visible_mm", a.raw_visible.disp_max_mm);
    rec.set_real("sym_adjusted_rotation_error_rad", a.adjusted_whole.rotation_error_rad);
    rec.set_real("sym_adjusted_translation_error_mm_origin_dependent",
                 a.adjusted_whole.translation_error_mm_origin_dependent);
    rec.set_real("sym_adjusted_disp_rms_whole_mm", a.adjusted_whole.disp_rms_mm);
    rec.set_real("sym_adjusted_disp_max_whole_mm", a.adjusted_whole.disp_max_mm);
    rec.set_real("sym_adjusted_disp_rms_visible_mm", a.adjusted_visible.disp_rms_mm);
    rec.set_real("sym_adjusted_disp_max_visible_mm", a.adjusted_visible.disp_max_mm);
    rec.set_count("symmetry_best_index", a.best_symmetry_index);
    rec.set_text("pose_label_fixed_ref", pose_label_name(a.label_fixed_ref));
    rec.set_text("pose_label_sampling_relative", pose_label_name(a.label_sampling_relative));
    rec.set_text("result_class", result_class_name(classify_result(true, a.label_fixed_ref)));
}

void fill_rejected(RunRecord& rec, const FixtureGeometry& fx, const HarnessTruth& t,
                   const RigidTransform* diag_T, const char* diag_source) {
    rec.set_text("result_class", result_class_name(ResultClass::Rejected));
    if (diag_T == nullptr) return;
    const PoseAssessment a = assess_pose(*diag_T, t.T_scan_to_cad_true, fx.symmetry.poses,
                                         t.eval_whole_part, t.eval_visible, t.scales);
    rec.set_text("diag_pose_source", diag_source);
    rec.set_real("diag_rotation_error_rad", a.raw_whole.rotation_error_rad);
    rec.set_real("diag_translation_error_mm_origin_dependent",
                 a.raw_whole.translation_error_mm_origin_dependent);
    rec.set_real("diag_disp_rms_whole_mm", a.raw_whole.disp_rms_mm);
    rec.set_real("diag_disp_max_whole_mm", a.raw_whole.disp_max_mm);
    rec.set_count("diag_symmetry_best_index", a.best_symmetry_index);
    rec.set_real("diag_sym_adjusted_disp_rms_whole_mm", a.adjusted_whole.disp_rms_mm);
    rec.set_real("diag_sym_adjusted_disp_max_whole_mm", a.adjusted_whole.disp_max_mm);
}

void fill_icp_metrics(RunRecord& rec, const registration::IcpDiagnostics& ic) {
    rec.set_count("iteration_count", ic.iterations.size());
    if (ic.initial_evaluation) rec.set_real("local_initial_fitness", ic.initial_evaluation->fitness);
    rec.set_real("max_rmse_increase_mm", max_rmse_increase(ic));
    rec.set_bool("stopping_rule_met",
                 ic.outcome == IcpOutcome::Success || ic.outcome == IcpOutcome::QualityFailed);
}

const char* rejection_stage_name(registration::RejectionStage s) {
    switch (s) {
        case registration::RejectionStage::None: return "none";
        case registration::RejectionStage::Distance: return "distance";
        case registration::RejectionStage::Trimming: return "trimming";
        case registration::RejectionStage::TrimmingDegenerate: return "trimming_degenerate";
        case registration::RejectionStage::Geometry: return "geometry";
    }
    return "unknown";
}

void fill_trimmed_metrics(RunRecord& rec, const registration::TrimmedIcpDiagnostics& td) {
    rec.set_text("trim_rejection_stage", rejection_stage_name(td.rejection_stage));
    if (td.final_summary) {
        rec.set_count("trim_final_retained_count", td.final_summary->retained_count);
        rec.set_real("trim_final_retained_fraction_of_accepted",
                     td.final_summary->retained_fraction_of_accepted);
        rec.set_real("trim_final_retained_fraction_of_source",
                     td.final_summary->retained_fraction_of_source);
        rec.set_real("trim_final_retained_rmse_mm", td.final_summary->retained_rmse_mm);
    }
    std::optional<double> best;
    for (const registration::TrimmedIterationDetail& d : td.details) {
        if (!d.common_count_rmse_pre_mm || !d.common_count_rmse_post_mm) continue;
        const double inc = *d.common_count_rmse_post_mm - *d.common_count_rmse_pre_mm;
        if (!best || inc > *best) best = inc;
    }
    rec.set_real("trim_max_common_count_rmse_increase_mm", best);
}

Status run_protocol_a(const FixtureGeometry& fx, const GeneratedCase& gc, const CaseSpec& cs,
                      const RunSpec& rs, const AutoRegistrationParameters& params,
                      RunRecord& rec) {
    (void)cs;
    const HarnessTruth& t = gc.truth;
    if (!gc.local_init) return Status::error("Protocol A case without a controlled initialisation");
    const bool plane = rs.method == LocalRefinementMethod::Open3dPointToPlane;

    std::vector<Vector3d> normals;
    registration::NormalEstimationDiagnostics nd;
    double t_norm = 0.0;
    bool normals_ok = true;
    std::string message;
    if (plane) {
        const Clock::time_point t0 = Clock::now();
        const Status st = registration::estimate_cloud_normals(
            gc.inputs.cad_mm, params.point_to_plane->target_normals, normals, nd);
        t_norm = seconds_since(t0);
        normals_ok = st.is_ok() && normals.size() == gc.inputs.cad_mm.size();
        rec.set_text("stage_target_normals", normals_ok ? kSucceeded : kFailed);
        rec.set_real("t_target_normals_s", t_norm);
        if (!normals_ok) message = st.is_ok() ? "normal count differs from the CAD point count" : st.message();
    }

    if (!normals_ok) {
        rec.set_text("outcome", registration::auto_registration_outcome_name(
                                    AutoRegistrationOutcome::TargetNormalsFailed));
        rec.set_text("failed_component", registration::failed_component_name(FailedComponent::TargetNormals));
        rec.set_text("component_outcome", "InvalidNormals");
        rec.set_text("message", message);
        rec.set_text("stage_local_refinement", kNotRun);
        rec.set_bool("quality_gate_accepted", false);
        rec.set_real("t_local_total_s", t_norm);
        rec.set_real("t_run_total_s", t_norm);
        fill_rejected(rec, fx, t, nullptr, "");
        return Status::ok();
    }

    registration::IcpResult out;
    out.T_scan_to_cad_est = sentinel_transform();
    registration::IcpDiagnostics eigen_diag;
    registration::Open3dIcpDiagnostics o3d_diag;
    registration::TrimmedIcpDiagnostics trimmed_diag;
    const bool trimmed_method = rs.method == LocalRefinementMethod::EigenTrimmedPointToPoint;
    Status st;
    const Clock::time_point t0 = Clock::now();
    if (rs.method == LocalRefinementMethod::EigenPointToPoint) {
        st = registration::run_icp_point_to_point(gc.inputs.scan_mm, gc.inputs.cad_mm, *gc.local_init,
                                                  params.icp, out, eigen_diag);
    } else if (trimmed_method) {
        if (!params.trimmed) return Status::error("trimmed run without trimmed settings");
        registration::TrimmedIcpParameters tp{};
        tp.icp = params.icp;
        tp.retained_fraction = params.trimmed->retained_fraction;
        tp.min_retained_correspondences = params.trimmed->min_retained_correspondences;
        st = registration::run_icp_trimmed_point_to_point(gc.inputs.scan_mm, gc.inputs.cad_mm,
                                                          *gc.local_init, tp, out, trimmed_diag);
    } else {
        registration::Open3dIcpParameters op{};
        op.icp = params.icp;
        op.method = plane ? registration::IcpEstimationMethod::PointToPlane
                          : registration::IcpEstimationMethod::PointToPoint;
        op.observability = plane ? params.point_to_plane->observability
                                 : registration::PointToPlaneObservability{0.0, 0.0};
        st = registration::run_icp_open3d(gc.inputs.scan_mm, gc.inputs.cad_mm, normals,
                                          *gc.local_init, op, out, o3d_diag);
    }
    const double t_opt = seconds_since(t0);
    const registration::IcpDiagnostics& ic =
        rs.method == LocalRefinementMethod::EigenPointToPoint
            ? eigen_diag
            : (trimmed_method ? trimmed_diag.icp : o3d_diag.icp);
    const bool accepted = st.is_ok() && ic.outcome == IcpOutcome::Success;

    rec.set_text("stage_local_refinement", accepted ? kSucceeded : kFailed);
    rec.set_real("t_local_optimizer_s", t_opt);
    rec.set_real("t_local_total_s", t_norm + t_opt);
    rec.set_real("t_run_total_s", t_norm + t_opt);
    rec.set_text("component_outcome", icp_outcome_name(ic.outcome));
    rec.set_bool("quality_gate_accepted", accepted);
    fill_icp_metrics(rec, ic);
    if (trimmed_method) fill_trimmed_metrics(rec, trimmed_diag);
    if (accepted) {
        rec.set_text("outcome", registration::auto_registration_outcome_name(AutoRegistrationOutcome::Success));
        rec.set_text("failed_component", registration::failed_component_name(FailedComponent::None));
        rec.set_count("final_accepted_correspondence_count", out.final_evaluation.accepted_count);
        rec.set_real("final_fitness", out.final_evaluation.fitness);
        rec.set_real("final_inlier_rmse_mm", out.final_evaluation.inlier_rmse_mm);
        if (plane && o3d_diag.final_system) {
            rec.set_real("final_plane_rms_mm", o3d_diag.final_system->plane_rms_mm);
        }
        fill_accepted_pose(rec, fx, t, out.T_scan_to_cad_est);
        fill_integrity_accepted(rec, out.T_scan_to_cad_est);
    } else {
        rec.set_bool("failure_result_unchanged", is_sentinel(out.T_scan_to_cad_est));
        rec.set_text("outcome", registration::auto_registration_outcome_name(
                                    AutoRegistrationOutcome::LocalRefinementFailed));
        rec.set_text("failed_component", registration::failed_component_name(FailedComponent::LocalRefinement));
        rec.set_text("message", st.message());
        fill_rejected(rec, fx, t,
                      ic.has_last_evaluated_transform ? &ic.last_evaluated_transform : nullptr,
                      "local_last_evaluated");
    }
    return Status::ok();
}

const char* stage_state(bool ran, bool ok) { return !ran ? kNotRun : ok ? kSucceeded : kFailed; }

Status run_protocol_b(const FixtureGeometry& fx, const GeneratedCase& gc, const CaseSpec& cs,
                      const RunSpec& rs, const AutoRegistrationParameters& params,
                      RunRecord& rec) {
    (void)cs;
    const HarnessTruth& t = gc.truth;
    const bool plane = rs.method == LocalRefinementMethod::Open3dPointToPlane;
    AutoRegistrationResult result;
    result.T_scan_to_cad_est = sentinel_transform();
    AutoRegistrationDiagnostics d;
    // Only the two clouds and the configuration are passed: no initial
    // transformation, no ground truth.
    const Status st = registration::run_auto_registration(gc.inputs.scan_mm, gc.inputs.cad_mm,
                                                          params, result, d);
    (void)st;  // the outcome and the diagnostics carry every detail
    const bool accepted = d.outcome == AutoRegistrationOutcome::Success;

    rec.set_text("outcome", registration::auto_registration_outcome_name(d.outcome));
    rec.set_text("failed_component", registration::failed_component_name(d.failed_component));
    rec.set_text("component_outcome", auto_component_outcome_name(d));
    rec.set_text("message", d.message);
    rec.set_bool("coarse_accepted", d.coarse_transform_valid);
    rec.set_bool("quality_gate_accepted", accepted);

    rec.set_text("stage_scan_preprocessing",
                 stage_state(d.scan_preprocessing_ran,
                             d.scan_preprocessing.outcome == registration::PreprocessingOutcome::Success));
    rec.set_text("stage_cad_preprocessing",
                 stage_state(d.cad_preprocessing_ran,
                             d.cad_preprocessing.outcome == registration::PreprocessingOutcome::Success));
    rec.set_text("stage_global_registration",
                 stage_state(d.global_ran, d.global.outcome ==
                                               registration::GlobalRegistrationOutcome::Success));
    if (plane) {
        rec.set_text("stage_target_normals",
                     stage_state(d.target_normals_ran,
                                 d.target_normals.outcome == registration::PreprocessingOutcome::Success));
    }
    rec.set_text("stage_local_refinement",
                 stage_state(d.local_ran, d.local_ran && d.icp().outcome == IcpOutcome::Success));
    rec.set_text("stage_final_assessment",
                 d.final_assessment.outcome == registration::FinalAssessmentOutcome::NotRun
                     ? kNotRun
                     : stage_state(true, d.final_assessment.outcome ==
                                             registration::FinalAssessmentOutcome::Success));

    if (d.scan_preprocessing_ran) {
        rec.set_count("downsampled_scan_count", d.scan_preprocessing.downsampled_point_count);
        if (params.preprocessing.max_unsupported_exclusion_fraction) {
            rec.set_real("scan_exclusion_cap_fraction",
                         *params.preprocessing.max_unsupported_exclusion_fraction);
        }
        if (d.scan_preprocessing.downsampled_point_count > 0) {
            rec.set_count("scan_excluded_unsupported_count",
                          d.scan_preprocessing.excluded_unsupported_count);
            rec.set_count("scan_retained_count", d.scan_preprocessing.retained_point_count);
            rec.set_real("scan_exclusion_fraction",
                         d.scan_preprocessing.unsupported_exclusion_fraction);
            rec.set_count("scan_exclusion_passes", d.scan_preprocessing.exclusion_passes);
        }
        rec.set_real("t_scan_preprocessing_s", d.times.scan_preprocessing_s);
    }
    if (d.cad_preprocessing_ran) {
        rec.set_count("downsampled_cad_count", d.cad_preprocessing.downsampled_point_count);
        rec.set_real("t_cad_preprocessing_s", d.times.cad_preprocessing_s);
    }
    if (d.global_ran) {
        rec.set_real("t_global_registration_s", d.times.global_registration_s);
        rec.set_real("coarse_evaluation_distance_mm", d.global.evaluation_distance_mm);
        if (d.global.mutual_enforced || d.global.one_way_count > 0) {
            rec.set_count("mutual_correspondence_count", d.global.mutual_count);
            rec.set_count("one_way_correspondence_count", d.global.one_way_count);
        }
        if (d.global.evaluation) {
            rec.set_real("coarse_fitness", d.global.evaluation->fitness);
            rec.set_real("coarse_inlier_rmse_mm", d.global.evaluation->inlier_rmse_mm);
        }
    }
    if (d.target_normals_ran) rec.set_real("t_target_normals_s", d.times.target_normals_s);
    if (d.local_ran) {
        rec.set_real("t_local_optimizer_s", d.times.local_refinement_s);
        fill_icp_metrics(rec, d.icp());
        if (rs.method == LocalRefinementMethod::EigenTrimmedPointToPoint) {
            fill_trimmed_metrics(rec, d.icp_trimmed);
        }
    }
    if (d.target_normals_ran || d.local_ran) {
        rec.set_real("t_local_total_s", (d.target_normals_ran ? d.times.target_normals_s : 0.0) +
                                            (d.local_ran ? d.times.local_refinement_s : 0.0));
    }
    if (d.final_assessment.outcome != registration::FinalAssessmentOutcome::NotRun) {
        rec.set_real("t_final_assessment_s", d.times.final_assessment_s);
    }
    rec.set_real("t_run_total_s", d.times.total_s);

    if (d.coarse_transform_valid) {
        const PoseError c = evaluate_pose(d.T_scan_to_cad_coarse, t.T_scan_to_cad_true,
                                          t.eval_whole_part);
        rec.set_real("coarse_rotation_error_rad", c.rotation_error_rad);
        rec.set_real("coarse_translation_error_mm_origin_dependent",
                     c.translation_error_mm_origin_dependent);
        rec.set_real("coarse_disp_rms_whole_mm", c.disp_rms_mm);
        rec.set_real("coarse_disp_max_whole_mm", c.disp_max_mm);
    }

    if (accepted) {
        rec.set_count("final_accepted_correspondence_count", result.final_evaluation.accepted_count);
        rec.set_real("final_fitness", result.final_evaluation.fitness);
        rec.set_real("final_inlier_rmse_mm", result.final_evaluation.inlier_rmse_mm);
        if (plane && d.icp_open3d.final_system) {
            rec.set_real("final_plane_rms_mm", d.icp_open3d.final_system->plane_rms_mm);
        }
        fill_accepted_pose(rec, fx, t, result.T_scan_to_cad_est);
        fill_integrity_accepted(rec, result.T_scan_to_cad_est);
    } else {
        rec.set_bool("failure_result_unchanged", is_sentinel(result.T_scan_to_cad_est));
        // Diagnostics of the LOCAL stage only. A rejected global transformation
        // is never evaluated here and is never an initialiser.
        const RigidTransform* diag = nullptr;
        const char* source = "";
        if (d.refined_transform_valid) {
            diag = &d.T_scan_to_cad_refined;
            source = "refined_rejected_by_final_assessment";
        } else if (d.local_ran && d.icp().has_last_evaluated_transform) {
            diag = &d.icp().last_evaluated_transform;
            source = "local_last_evaluated";
        }
        fill_rejected(rec, fx, t, diag, source);
    }
    return Status::ok();
}

}  // namespace

Status run_single(const FixtureGeometry& fx, const GeneratedCase& gc, const CaseSpec& cs,
                  const RunSpec& rs, const RunContext& ctx, RunRecord& record) {
    return run_single_with(fx, gc, cs, rs, build_parameters(cs, rs, gc.truth.kabsch_scale_mm),
                           ctx, record);
}

Status run_single_with(const FixtureGeometry& fx, const GeneratedCase& gc, const CaseSpec& cs,
                       const RunSpec& rs, const AutoRegistrationParameters& params,
                       const RunContext& ctx, RunRecord& record) {
    RunRecord rec;
    describe_case(rec, fx, gc, cs, rs, ctx, params);
    const Status st = cs.protocol == BenchmarkProtocol::LocalOptimizer
                          ? run_protocol_a(fx, gc, cs, rs, params, rec)
                          : run_protocol_b(fx, gc, cs, rs, params, rec);
    if (!st.is_ok()) return st;
    if (!rec.status().is_ok()) {
        return Status::error("run " + run_id_of(cs, rs) + ": " + rec.status().message());
    }
    record = std::move(rec);
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Manifest

namespace {

std::string jstr(const std::string& s) {
    std::string r = "\"";
    for (char c : s) {
        switch (c) {
            case '"': r += "\\\""; break;
            case '\\': r += "\\\\"; break;
            case '\n': r += "\\n"; break;
            case '\r': r += "\\r"; break;
            case '\t': r += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) r += ' ';
                else r += c;
        }
    }
    return r + "\"";
}

std::string fmt(double v) {
    char b[48];
    std::snprintf(b, sizeof b, "%.12g", v);
    return b;
}

std::string fmt(const std::optional<double>& v) { return v ? fmt(*v) : "none"; }

using KeyValues = std::vector<std::pair<std::string, std::string>>;

KeyValues describe_parameters(const AutoRegistrationParameters& p) {
    KeyValues kv;
    const auto add = [&](const std::string& k, const std::string& v) { kv.emplace_back(k, v); };
    const registration::PreprocessingParameters& pre = p.preprocessing;
    add("preprocessing.voxel_size_mm", fmt(pre.voxel_size_mm));
    add("preprocessing.normal_radius_factor", fmt(pre.normal_radius_factor));
    add("preprocessing.normal_max_nn", std::to_string(pre.normal_max_nn));
    add("preprocessing.fpfh_radius_factor", fmt(pre.fpfh_radius_factor));
    add("preprocessing.fpfh_max_nn", std::to_string(pre.fpfh_max_nn));
    add("preprocessing.normal_radius_override_mm", fmt(pre.normal_radius_override_mm));
    add("preprocessing.fpfh_radius_override_mm", fmt(pre.fpfh_radius_override_mm));
    add("preprocessing.min_downsampled_points", std::to_string(pre.min_downsampled_points));
    add("preprocessing.rank_relative_tolerance", fmt(pre.rank_relative_tolerance));
    add("preprocessing.rank_absolute_tolerance", fmt(pre.rank_absolute_tolerance));
    add("preprocessing.orientation_ambiguity_abs_cos", fmt(pre.orientation_ambiguity_abs_cos));
    add("preprocessing.max_unsupported_exclusion_fraction",
        fmt(pre.max_unsupported_exclusion_fraction));
    const registration::GlobalRegistrationParameters& g = p.global;
    add("global.voxel_size_mm", fmt(g.voxel_size_mm));
    add("global.ransac_distance_factor", fmt(g.ransac_distance_factor));
    add("global.evaluation_distance_factor", fmt(g.evaluation_distance_factor));
    add("global.ransac_distance_override_mm", fmt(g.ransac_distance_override_mm));
    add("global.evaluation_distance_override_mm", fmt(g.evaluation_distance_override_mm));
    add("global.edge_length_similarity", fmt(g.edge_length_similarity));
    add("global.sample_size", std::to_string(g.sample_size));
    add("global.max_iterations", std::to_string(g.max_iterations));
    add("global.confidence", fmt(g.confidence));
    add("global.seed", "per case (ransac_seed)");
    add("global.min_mutual_correspondences", std::to_string(g.min_mutual_correspondences));
    add("global.kabsch.tau_rel", fmt(g.kabsch.tau_rel));
    add("global.kabsch.tau_abs", fmt(g.kabsch.tau_abs));
    add("global.kabsch.coordinate_scale_mm", fmt(g.kabsch.coordinate_scale_mm));
    add("global.kabsch.rotation_tolerance", fmt(g.kabsch.rotation_tolerance));
    add("global.min_geometric_correspondences", std::to_string(g.min_geometric_correspondences));
    add("global.min_fitness", fmt(g.min_fitness));
    add("global.max_inlier_rmse_mm", fmt(g.max_inlier_rmse_mm));
    const registration::IcpParameters& i = p.icp;
    add("icp.correspondence.max_distance_mm", fmt(i.correspondence.max_distance_mm));
    add("icp.correspondence.min_correspondences", std::to_string(i.correspondence.min_correspondences));
    add("icp.kabsch.tau_rel", fmt(i.kabsch.tau_rel));
    add("icp.kabsch.tau_abs", fmt(i.kabsch.tau_abs));
    add("icp.kabsch.coordinate_scale_mm", "per case: max |coordinate| over scan and CAD (kabsch_scale_mm)");
    add("icp.kabsch.rotation_tolerance", fmt(i.kabsch.rotation_tolerance));
    add("icp.max_iterations", std::to_string(i.max_iterations));
    add("icp.rotation_threshold_rad", fmt(i.rotation_threshold_rad));
    add("icp.translation_threshold_mm", fmt(i.translation_threshold_mm));
    add("icp.min_fitness", fmt(i.min_fitness));
    add("icp.max_inlier_rmse_mm", fmt(i.max_inlier_rmse_mm));
    add("icp.rmse_increase_tolerance_mm",
        (p.method == LocalRefinementMethod::Open3dPointToPlane ||
         p.method == LocalRefinementMethod::EigenTrimmedPointToPoint)
            ? fmt(i.rmse_increase_tolerance_mm)
            : "100 * eps * s (s = kabsch_scale_mm of the case)");
    add("icp.max_translation_from_initial_mm", fmt(i.max_translation_from_initial_mm));
    add("icp.max_rotation_from_initial_rad", fmt(i.max_rotation_from_initial_rad));
    if (p.trimmed) {
        add("trimmed.retained_fraction", fmt(p.trimmed->retained_fraction));
        add("trimmed.min_retained_correspondences",
            std::to_string(p.trimmed->min_retained_correspondences));
    }
    if (p.point_to_plane) {
        const registration::PointToPlaneSettings& s = *p.point_to_plane;
        add("point_to_plane.target_normals.radius_mm", fmt(s.target_normals.radius_mm));
        add("point_to_plane.target_normals.max_nn", std::to_string(s.target_normals.max_nn));
        add("point_to_plane.target_normals.rank_relative_tolerance", fmt(s.target_normals.rank_relative_tolerance));
        add("point_to_plane.target_normals.rank_absolute_tolerance", fmt(s.target_normals.rank_absolute_tolerance));
        add("point_to_plane.observability.tau_rel", fmt(s.observability.tau_rel));
        add("point_to_plane.observability.tau_abs", fmt(s.observability.tau_abs));
    }
    return kv;
}

}  // namespace

Status serialize_manifest(const BenchmarkPlan& plan, const FixtureSet& fixtures,
                          const RunContext& ctx, const std::string& set_name,
                          std::string& json_out) {
    std::string j = "{\n";
    const auto kvs = [&](const std::string& key, const std::string& value, bool last = false) {
        j += "  " + jstr(key) + ": " + value + (last ? "\n" : ",\n");
    };
    const PlanCounts n = count_plan(plan);
    kvs("tool", jstr("registration_benchmark"));
    kvs("set", jstr(set_name));
    kvs("code_revision", jstr(ctx.code_revision));
    kvs("omp_num_threads_env", jstr(omp_threads_env()));
    kvs("open3d_version", jstr(SCAN_TO_CAD_OPEN3D_VERSION));
    kvs("open3d_version_provenance",
        jstr("Open3D package version detected by find_package(Open3D) at configure time "
             "(Open3D_VERSION, passed as SCAN_TO_CAD_OPEN3D_VERSION). It identifies the package "
             "the build was configured against; it is not a query of the loaded library at "
             "runtime."));
    kvs("backend_max_threads_configured",
        std::to_string(std::max(0, scan_to_cad::configured_backend_max_threads())));
    kvs("backend_thread_policy",
        jstr("backend_max_threads (runs.csv, every run of both protocols) and "
             "backend_max_threads_configured (this manifest) are the configured upper limit "
             "reported by Open3D's utility::EstimateMaxThreads(), which follows "
             "OMP_NUM_THREADS; the benchmark script sets OMP_NUM_THREADS=1. They are not "
             "measurements of the threads that executed work."));
    kvs("observed_worker_threads",
        jstr("not measured: Open3D exposes no per-call worker-thread count, and process-wide "
             "thread snapshots do not establish registration worker-thread usage"));
    kvs("units", jstr("lengths in mm, angles in rad, times in s"));
    kvs("unavailable_value_token", jstr(kNotAvailable));
    kvs("plan", "{\"cases_protocol_a\": " + std::to_string(n.cases_a) + ", \"cases_protocol_b\": " +
                    std::to_string(n.cases_b) + ", \"runs_protocol_a\": " + std::to_string(n.runs_a) +
                    ", \"runs_protocol_b\": " + std::to_string(n.runs_b) + "}");
    kvs("seed_scheme", jstr("seed = split_base + 1000 * replicate + stream_id; split_base smoke 90000, "
                            "development 10000; stream_id cad 1, scan 2, "
                            "noise 3, outlier 4, pose 5, init 6, ransac 7; RNG engine "
                            "std::mt19937_64 (SeededRng); no std::random_device. Cases of one "
                            "replicate share their streams across conditions, methods and "
                            "fixtures (common random numbers, matched inputs)."));
    kvs("scan_pose_sampling", jstr("rotation Haar-uniform on SO(3) conditioned on the angle being at "
                                   "most theta_max = 90 degrees, translation uniform in [-25, 25] mm "
                                   "per axis (SPEC 10.2); the limits are recorded per run "
                                   "(pose_theta_max_rad, pose_t_max_mm). Nothing of the pose is "
                                   "passed to the registration."));
    kvs("coverage", jstr("Synthetic surface filtering, not ray-cast occlusion. CAD_OBLIQUE: facing-only "
                         "model of the simulator, VIEW_DIRECTION, grazing tolerance " +
                         fmt(kGrazingTolerance) + ", direction (-0.5,-0.35,-1) normalised in the CAD "
                         "frame, rotated into the scan frame with the true rotation; on non-convex "
                         "geometry front-facing but physically hidden samples are retained. "
                         "SUPPORT_FACE_REMOVED: the triangles of the CAD-frame minimum-z plane are "
                         "removed from the sampled surface and the sample count is scaled by the "
                         "retained area fraction (same sampling density). The realized area-weighted "
                         "fraction of the CAD surface is recorded per run (coverage_area_fraction)."));
    kvs("stress_levels", jstr("noise, outlier and visibility settings are synthetic stress-test "
                              "levels, not validated industrial scanner specifications"));
    kvs("accuracy_labels",
        jstr("accurate = whole-part maximum displacement <= h and rotation error <= h / L (L = "
             "bounding-box diagonal). Fixed reference h_ref = sqrt(area / 6000) is primary; "
             "sampling-relative h_case = sqrt(area / nominal CAD sample count) is reported "
             "separately. The geometric nearest-neighbour RMSE is not part of the label. These are "
             "experimental reporting conventions, not SPEC acceptance thresholds or manufacturing "
             "tolerances."));
    kvs("evaluation_sets", jstr("whole-part: all nominal CAD samples of the case, noise-free, scan "
                                "frame (primary); visible: nominal positions of retained inlier "
                                "samples only (observed region). Outliers and noise never enter."));
    kvs("timing_policy", jstr("Target normals for point-to-plane are computed in every run that "
                              "needs them (no caching). t_local_total_s = t_target_normals_s + "
                              "t_local_optimizer_s; t_local_optimizer_s isolates the optimizer. "
                              "Wall-clock steady_clock; the t_* columns are the only "
                              "non-reproducible columns."));
    kvs("rejected_diagnostics", jstr("diag_* columns: pose error of a rejected local result "
                                     "(last evaluated or refined-but-rejected transformation), "
                                     "never counted as success or accurate recovery; rejected "
                                     "global transformations are not evaluated or used."));
    kvs("integrity_checks", jstr("transform_* columns: finiteness, orthonormality and determinant "
                                 "error of an accepted transformation; failure_result_unchanged: a "
                                 "rejected run left the caller's result object, set to a sentinel "
                                 "before the call, untouched (no usable transformation)."));

    j += "  \"fixtures\": [\n";
    const BenchmarkFixture fl[] = {BenchmarkFixture::LPrism, BenchmarkFixture::Box};
    for (int fi = 0; fi < 2; ++fi) {
        const FixtureGeometry& f = fixtures.get(fl[fi]);
        j += "    {\"name\": " + jstr(fixture_name(fl[fi])) + ", \"file\": " +
             jstr(fixture_file_name(fl[fi])) + ", \"surface_area_mm2\": " + fmt(f.surface_area_mm2) +
             ", \"bbox_diagonal_mm\": " + fmt(f.bbox_diagonal_mm) + ", \"verified_symmetries\": [";
        for (std::size_t k = 0; k < f.symmetry.names.size(); ++k) {
            j += (k ? ", " : "") + jstr(f.symmetry.names[k]);
        }
        j += "], \"symmetry_candidates\": [";
        for (std::size_t k = 0; k < f.symmetry.candidate_names.size(); ++k) {
            j += std::string(k ? ", " : "") + "{\"name\": " + jstr(f.symmetry.candidate_names[k]) +
                 ", \"max_surface_deviation_mm\": " + fmt(f.symmetry.candidate_max_surface_deviation_mm[k]) +
                 ", \"verified\": " + (f.symmetry.candidate_verified[k] ? "true" : "false") + "}";
        }
        j += std::string("], \"symmetry_verification\": ") +
             jstr("candidates: 180-degree rotations about the bounding-box axes through the "
                  "bounding-box centre; verified against the triangle surface (mesh vertices and " +
                  std::to_string(kSymmetrySurfaceSamples) + " surface samples), tolerance " +
                  fmt(kSymmetryToleranceMm) + " mm") +
             "}" + (fi == 0 ? ",\n" : "\n");
    }
    j += "  ],\n";

    // The frozen configuration for each retained method.
    j += "  \"configurations\": [\n";
    bool first = true;
    for (LocalRefinementMethod m : {LocalRefinementMethod::EigenPointToPoint,
                                    LocalRefinementMethod::Open3dPointToPoint,
                                    LocalRefinementMethod::Open3dPointToPlane,
                                    LocalRefinementMethod::EigenTrimmedPointToPoint}) {
        if (!first) j += ",\n";
        first = false;
        j += "    {\"id\": " + jstr(std::string(kConfigId) + "/" +
                                   registration::local_refinement_method_name(m)) +
             ", \"values\": {";
        const KeyValues kv = describe_parameters(make_frozen_auto_parameters(m, 0, 1.0));
        for (std::size_t k = 0; k < kv.size(); ++k) {
            j += std::string(k ? ", " : "") + jstr(kv[k].first) + ": " + jstr(kv[k].second);
        }
        j += "}}";
    }
    j += "\n  ],\n";
    j += "  \"configuration_note\": " +
         jstr("Frozen configuration (make_frozen_auto_parameters): baseline values of "
              "make_baseline_auto_parameters with coarse configuration A, a 6 mm ICP correspondence "
              "distance and scan-only unsupported-voxel exclusion (cap 0.10); the selected method "
              "is the trimmed point-to-point ICP (retained fraction 0.90, minimum 20 correspondences, "
              "0.15 mm RMSE-increase tolerance).") +
         "\n}\n";
    json_out = std::move(j);
    return Status::ok();
}

// ---------------------------------------------------------------------------

Status run_plan(const BenchmarkPlan& plan, const FixtureSet& fixtures, const RunContext& ctx,
                const std::string& out_root, std::vector<RunRecord>& records) {
    namespace fs = std::filesystem;
    Status st = check_plan(plan);
    if (!st.is_ok()) return st;
    records.clear();
    std::ofstream csv;
    if (!out_root.empty()) {
        if (fs::exists(out_root)) return Status::error("output root already exists: " + out_root);
        std::error_code ec;
        fs::create_directories(out_root, ec);
        if (ec) return Status::error("cannot create output root: " + ec.message());
        std::string manifest;
        st = serialize_manifest(plan, fixtures, ctx, ctx.set_name, manifest);
        if (!st.is_ok()) return st;
        std::ofstream m(out_root + "/manifest.json", std::ios::binary);
        m << manifest;
        if (!m.good()) return Status::error("cannot write manifest.json");
        csv.open(out_root + "/runs.csv", std::ios::binary);
        csv << serialize_csv_header();
        csv.flush();
        if (!csv.good()) return Status::error("cannot write runs.csv");
    }
    std::size_t generated_for = static_cast<std::size_t>(-1);
    GeneratedCase gc;
    for (std::size_t k = 0; k < plan.runs.size(); ++k) {
        const RunSpec& rs = plan.runs[k];
        const CaseSpec& cs = plan.cases[rs.case_index];
        if (generated_for != rs.case_index) {
            st = generate_case(fixtures.get(cs.fixture), cs, gc);
            if (!st.is_ok()) return Status::error("case " + cs.case_id + ": " + st.message());
            generated_for = rs.case_index;
        }
        RunRecord rec;
        st = run_single(fixtures.get(cs.fixture), gc, cs, rs, ctx, rec);
        if (!st.is_ok()) return st;
        if (csv.is_open()) {
            std::string row;
            st = serialize_csv_row(rec, row);
            if (!st.is_ok()) return st;
            csv << row;
            csv.flush();
            if (!csv.good()) return Status::error("cannot write runs.csv");
        }
        if (ctx.progress) {
            std::cerr << "[" << (k + 1) << "/" << plan.runs.size() << "] " << rec.get("run_id")
                      << " -> " << rec.get("result_class") << " (" << rec.get("outcome") << ")\n";
        }
        records.push_back(std::move(rec));
    }
    if (!out_root.empty()) {
        std::string summary;
        st = serialize_summary_csv(records, summary);
        if (!st.is_ok()) return st;
        std::ofstream s(out_root + "/summary.csv", std::ios::binary);
        s << summary;
        if (!s.good()) return Status::error("cannot write summary.csv");
        std::ofstream done(out_root + "/COMPLETE", std::ios::binary);
        done << records.size() << " runs\n";
        if (!done.good()) return Status::error("cannot write COMPLETE");
    }
    return Status::ok();
}

const char* benchmark_set_name(BenchmarkSet set) {
    switch (set) {
        case BenchmarkSet::Smoke: return "smoke";
        case BenchmarkSet::Nominal: return "nominal";
        case BenchmarkSet::Comparative: return "comparative";
        case BenchmarkSet::Boundary: return "boundary";
    }
    return "unknown";
}

Status run_benchmark(const BenchmarkOptions& options, BenchmarkReport& report) {
    report = BenchmarkReport{};
    BenchmarkPlan plan = filter_plan(make_benchmark_plan(options.set), options.case_filter);
    if (plan.runs.empty()) return Status::error("the plan contains no runs");
    report.planned_runs = plan.runs.size();
    FixtureSet fixtures;
    Status st = load_fixtures(options.cad_dir, fixtures);
    if (!st.is_ok()) return st;
    RunContext ctx = options.context;
    ctx.set_name = benchmark_set_name(options.set);
    st = run_plan(plan, fixtures, ctx, options.out_root, report.records);
    if (!st.is_ok()) return st;
    return serialize_summary_csv(report.records, report.summary_csv);
}

}  // namespace scan_to_cad::validation
