// Integrated automatic global-to-local registration (SPEC §8.1, §8.5, §17).
// Contracts are documented in registration/auto_registration.hpp. This file
// only sequences existing components; it has no Open3D dependency and uses no
// simulator data (SPEC §3.2, §10.4).

#include "registration/auto_registration.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include "adapters/nearest_neighbor_index.hpp"

namespace scan_to_cad::registration {

namespace {

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

Status stage_fail(AutoRegistrationDiagnostics& d, AutoRegistrationOutcome outcome,
                  FailedComponent component, const std::string& message) {
    d.outcome = outcome;
    d.failed_component = component;
    d.message = message;
    return Status::error("auto registration: " + message);
}

bool cloud_is_finite(const PointCloud& c, std::size_t& first_bad) {
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (!c.is_finite(i)) {
            first_bad = i;
            return false;
        }
    }
    return true;
}

// |a - b| <= tol * max(|a|, |b|); equal values (including 0 == 0) agree.
bool agree_relative(double a, double b) {
    if (a == b) return true;
    return std::abs(a - b) <=
           kAgreementRelativeTolerance * std::max(std::abs(a), std::abs(b));
}

Status run(const PointCloud& scan_mm, const PointCloud& cad_mm,
           const AutoRegistrationParameters& params, AutoRegistrationResult& out,
           AutoRegistrationDiagnostics& d) {
    const Clock::time_point t_start = Clock::now();
    struct TotalTimer {
        AutoRegistrationDiagnostics& d;
        Clock::time_point t0;
        ~TotalTimer() { d.times.total_s = seconds_since(t0); }
    } total_timer{d, t_start};

    d.scan_input_count = scan_mm.size();
    d.cad_input_count = cad_mm.size();

    // 1. Parameters.
    const bool method_valid =
        params.method == LocalRefinementMethod::EigenPointToPoint ||
        params.method == LocalRefinementMethod::Open3dPointToPoint ||
        params.method == LocalRefinementMethod::Open3dPointToPlane ||
        params.method == LocalRefinementMethod::EigenTrimmedPointToPoint;
    if (!method_valid) {
        return stage_fail(d, AutoRegistrationOutcome::InvalidParameters,
                          FailedComponent::Parameters,
                          "refinement method is not a valid enumerator");
    }
    d.method = params.method;
    d.method_recorded = true;
    if (!(params.preprocessing.voxel_size_mm == params.global.voxel_size_mm)) {
        return stage_fail(d, AutoRegistrationOutcome::InvalidParameters,
                          FailedComponent::Parameters,
                          "preprocessing and global registration voxel sizes "
                          "must be equal (and finite)");
    }
    const bool plane = params.method == LocalRefinementMethod::Open3dPointToPlane;
    if (plane != params.point_to_plane.has_value()) {
        return stage_fail(d, AutoRegistrationOutcome::InvalidParameters,
                          FailedComponent::Parameters,
                          plane ? "point-to-plane settings are required for "
                                  "the point-to-plane method"
                                : "point-to-plane settings are only accepted "
                                  "for the point-to-plane method");
    }

    const bool trimmed = params.method == LocalRefinementMethod::EigenTrimmedPointToPoint;
    if (trimmed != params.trimmed.has_value()) {
        return stage_fail(d, AutoRegistrationOutcome::InvalidParameters,
                          FailedComponent::Parameters,
                          trimmed ? "trimming settings are required for the "
                                    "trimmed method"
                                  : "trimming settings are only accepted for "
                                    "the trimmed method");
    }

    // Inputs.
    if (scan_mm.size() == 0 || cad_mm.size() == 0) {
        return stage_fail(d, AutoRegistrationOutcome::InvalidInput,
                          FailedComponent::Input, "scan or CAD cloud is empty");
    }
    std::size_t bad = 0;
    if (!cloud_is_finite(scan_mm, bad)) {
        return stage_fail(d, AutoRegistrationOutcome::NonFiniteInput,
                          FailedComponent::Input,
                          "non-finite scan coordinate at index " + std::to_string(bad));
    }
    if (!cloud_is_finite(cad_mm, bad)) {
        return stage_fail(d, AutoRegistrationOutcome::NonFiniteInput,
                          FailedComponent::Input,
                          "non-finite CAD coordinate at index " + std::to_string(bad));
    }

    // 2-3. Global stage on downsampled clouds (scoped: released afterwards).
    {
        RegistrationCloud scan_reg;
        RegistrationCloud cad_reg;

        Clock::time_point t0 = Clock::now();
        d.scan_preprocessing_ran = true;
        Status st = prepare_registration_cloud(scan_mm, params.preprocessing,
                                               scan_reg, d.scan_preprocessing);
        d.times.scan_preprocessing_s = seconds_since(t0);
        if (!st.is_ok()) {
            return stage_fail(d, AutoRegistrationOutcome::ScanPreprocessingFailed,
                              FailedComponent::ScanPreprocessing, st.message());
        }

        t0 = Clock::now();
        d.cad_preprocessing_ran = true;
        // Unsupported-point exclusion applies to the scan only; the CAD cloud
        // always uses the strict policy.
        PreprocessingParameters cad_pre = params.preprocessing;
        cad_pre.max_unsupported_exclusion_fraction = std::nullopt;
        st = prepare_registration_cloud(cad_mm, cad_pre, cad_reg,
                                        d.cad_preprocessing);
        d.times.cad_preprocessing_s = seconds_since(t0);
        if (!st.is_ok()) {
            return stage_fail(d, AutoRegistrationOutcome::CadPreprocessingFailed,
                              FailedComponent::CadPreprocessing, st.message());
        }

        t0 = Clock::now();
        d.global_ran = true;
        GlobalRegistrationResult coarse;
        st = run_ransac_global(scan_reg, cad_reg, params.global, coarse, d.global);
        d.times.global_registration_s = seconds_since(t0);
        if (!st.is_ok()) {
            return stage_fail(d, AutoRegistrationOutcome::GlobalRegistrationFailed,
                              FailedComponent::GlobalRegistration, st.message());
        }
        if (d.global.outcome != GlobalRegistrationOutcome::Success) {
            return stage_fail(d, AutoRegistrationOutcome::InternalFailure,
                              FailedComponent::GlobalRegistration,
                              "global stage returned ok without Success outcome");
        }
        d.coarse_transform_valid = true;
        d.T_scan_to_cad_coarse = coarse.T_scan_to_cad_coarse;
    }

    // 4. Point-to-plane target normals on the original CAD cloud.
    std::vector<Eigen::Vector3d> target_normals;
    if (plane) {
        const Clock::time_point t0 = Clock::now();
        d.target_normals_ran = true;
        const Status st = estimate_cloud_normals(
            cad_mm, params.point_to_plane->target_normals, target_normals,
            d.target_normals);
        d.times.target_normals_s = seconds_since(t0);
        if (!st.is_ok()) {
            return stage_fail(d, AutoRegistrationOutcome::TargetNormalsFailed,
                              FailedComponent::TargetNormals, st.message());
        }
        if (target_normals.size() != cad_mm.size()) {
            return stage_fail(d, AutoRegistrationOutcome::InternalFailure,
                              FailedComponent::TargetNormals,
                              "normal count differs from the CAD point count");
        }
    }

    // 5. Local refinement, initialised exclusively with the accepted coarse
    //    transformation, on the original full-resolution clouds.
    d.local_source_count = scan_mm.size();
    d.local_target_count = cad_mm.size();
    IcpResult icp_out;
    {
        const Clock::time_point t0 = Clock::now();
        d.local_ran = true;
        Status st;
        if (params.method == LocalRefinementMethod::EigenPointToPoint) {
            st = run_icp_point_to_point(scan_mm, cad_mm, d.T_scan_to_cad_coarse,
                                        params.icp, icp_out, d.icp_eigen);
        } else if (trimmed) {
            TrimmedIcpParameters tp{};
            tp.icp = params.icp;
            tp.retained_fraction = params.trimmed->retained_fraction;
            tp.min_retained_correspondences =
                params.trimmed->min_retained_correspondences;
            st = run_icp_trimmed_point_to_point(scan_mm, cad_mm,
                                                d.T_scan_to_cad_coarse, tp,
                                                icp_out, d.icp_trimmed);
        } else {
            Open3dIcpParameters op{};
            op.icp = params.icp;
            op.method = plane ? IcpEstimationMethod::PointToPlane
                              : IcpEstimationMethod::PointToPoint;
            if (plane) {
                op.observability = params.point_to_plane->observability;
            } else {
                op.observability = PointToPlaneObservability{0.0, 0.0};
            }
            st = run_icp_open3d(scan_mm, cad_mm, target_normals,
                                d.T_scan_to_cad_coarse, op, icp_out, d.icp_open3d);
        }
        d.times.local_refinement_s = seconds_since(t0);
        if (!st.is_ok()) {
            return stage_fail(d, AutoRegistrationOutcome::LocalRefinementFailed,
                              FailedComponent::LocalRefinement, st.message());
        }
        if (d.icp().outcome != IcpOutcome::Success) {
            return stage_fail(d, AutoRegistrationOutcome::InternalFailure,
                              FailedComponent::LocalRefinement,
                              "local stage returned ok without Success outcome");
        }
        d.refined_transform_valid = true;
        d.T_scan_to_cad_refined = icp_out.T_scan_to_cad_est;
        d.local_final_evaluation = icp_out.final_evaluation;
    }

    // 6. Independent final assessment on the original input clouds.
    {
        const Clock::time_point t0 = Clock::now();
        FinalAssessmentDiagnostics& fa = d.final_assessment;
        fa.outcome = FinalAssessmentOutcome::InternalFailure;
        fa.max_distance_mm = params.icp.correspondence.max_distance_mm;
        fa.scan_point_count = scan_mm.size();
        fa.cad_point_count = cad_mm.size();

        auto finish = [&](FinalAssessmentOutcome o, const std::string& message) {
            fa.outcome = o;
            d.times.final_assessment_s = seconds_since(t0);
            return stage_fail(d, AutoRegistrationOutcome::FinalAssessmentFailed,
                              FailedComponent::FinalAssessment, message);
        };

        NearestNeighborIndex index;
        NearestNeighborOutcome nn_outcome = NearestNeighborOutcome::BackendFailure;
        Status st = NearestNeighborIndex::build(cad_mm, index, nn_outcome);
        if (!st.is_ok()) {
            return finish(FinalAssessmentOutcome::InternalFailure, st.message());
        }

        std::vector<Eigen::Vector3d> moved;
        moved.reserve(scan_mm.size());
        for (std::size_t i = 0; i < scan_mm.size(); ++i) {
            moved.push_back(d.T_scan_to_cad_refined.apply(scan_mm.point_mm(i)));
        }
        PointCloud moved_cloud;
        st = PointCloud::from_points(std::move(moved), moved_cloud);
        if (!st.is_ok()) {
            return finish(FinalAssessmentOutcome::InternalFailure, st.message());
        }

        CorrespondenceSet set;
        CorrespondenceDiagnostics cd;
        st = build_correspondences(moved_cloud, index, params.icp.correspondence,
                                   set, cd);
        fa.correspondence_outcome = cd.outcome;
        if (cd.search_completed) {
            IcpEvaluation e;
            e.source_count = cd.source_count;
            e.accepted_count = cd.accepted_count;
            e.rejected_by_distance_count = cd.rejected_by_distance_count;
            e.fitness = cd.fitness();
            e.inlier_rmse_mm = cd.rmse_mm();
            fa.evaluation = e;
        }
        if (!st.is_ok()) {
            return finish(FinalAssessmentOutcome::CorrespondenceFailed, st.message());
        }
        if (!fa.evaluation || !fa.evaluation->fitness ||
            !fa.evaluation->inlier_rmse_mm) {
            return finish(FinalAssessmentOutcome::InternalFailure,
                          "final evaluation is incomplete");
        }
        const double fitness = *fa.evaluation->fitness;
        const double rmse = *fa.evaluation->inlier_rmse_mm;
        if (!std::isfinite(fitness) || !std::isfinite(rmse)) {
            return finish(FinalAssessmentOutcome::InternalFailure,
                          "non-finite final evaluation");
        }
        if (!(fitness >= params.icp.min_fitness)) {
            return finish(FinalAssessmentOutcome::FitnessBelowFloor,
                          "final fitness is below the configured floor");
        }
        if (!(rmse <= params.icp.max_inlier_rmse_mm)) {
            return finish(FinalAssessmentOutcome::RmseAboveBound,
                          "final inlier RMSE exceeds the configured bound");
        }
        fa.compared_with_local = true;
        if (!evaluations_agree(*fa.evaluation, d.local_final_evaluation)) {
            return finish(FinalAssessmentOutcome::InconsistentWithLocal,
                          "final assessment disagrees with the local "
                          "method's final evaluation");
        }
        fa.outcome = FinalAssessmentOutcome::Success;
        d.times.final_assessment_s = seconds_since(t0);
    }

    // `out` is touched only here.
    out.T_scan_to_cad_est = d.T_scan_to_cad_refined;
    out.final_evaluation = *d.final_assessment.evaluation;
    d.outcome = AutoRegistrationOutcome::Success;
    d.failed_component = FailedComponent::None;
    d.message.clear();
    return Status::ok();
}

}  // namespace

bool evaluations_agree(const IcpEvaluation& a, const IcpEvaluation& b) {
    if (a.source_count != b.source_count || a.accepted_count != b.accepted_count ||
        a.rejected_by_distance_count != b.rejected_by_distance_count ||
        a.fitness.has_value() != b.fitness.has_value() ||
        a.inlier_rmse_mm.has_value() != b.inlier_rmse_mm.has_value()) {
        return false;
    }
    if (a.fitness && !agree_relative(*a.fitness, *b.fitness)) return false;
    if (a.inlier_rmse_mm && !agree_relative(*a.inlier_rmse_mm, *b.inlier_rmse_mm)) {
        return false;
    }
    return true;
}

Status run_auto_registration(const PointCloud& scan_mm, const PointCloud& cad_mm,
                             const AutoRegistrationParameters& params,
                             AutoRegistrationResult& out,
                             AutoRegistrationDiagnostics& diagnostics) {
    diagnostics = AutoRegistrationDiagnostics{};
    try {
        return run(scan_mm, cad_mm, params, out, diagnostics);
    } catch (const std::exception& e) {
        return stage_fail(diagnostics, AutoRegistrationOutcome::InternalFailure,
                          diagnostics.failed_component,
                          std::string("exception: ") + e.what());
    } catch (...) {
        return stage_fail(diagnostics, AutoRegistrationOutcome::InternalFailure,
                          diagnostics.failed_component, "unknown exception");
    }
}

const char* auto_registration_outcome_name(AutoRegistrationOutcome o) {
    switch (o) {
        case AutoRegistrationOutcome::Success: return "Success";
        case AutoRegistrationOutcome::InvalidParameters: return "InvalidParameters";
        case AutoRegistrationOutcome::InvalidInput: return "InvalidInput";
        case AutoRegistrationOutcome::NonFiniteInput: return "NonFiniteInput";
        case AutoRegistrationOutcome::ScanPreprocessingFailed:
            return "ScanPreprocessingFailed";
        case AutoRegistrationOutcome::CadPreprocessingFailed:
            return "CadPreprocessingFailed";
        case AutoRegistrationOutcome::GlobalRegistrationFailed:
            return "GlobalRegistrationFailed";
        case AutoRegistrationOutcome::TargetNormalsFailed: return "TargetNormalsFailed";
        case AutoRegistrationOutcome::LocalRefinementFailed:
            return "LocalRefinementFailed";
        case AutoRegistrationOutcome::FinalAssessmentFailed:
            return "FinalAssessmentFailed";
        case AutoRegistrationOutcome::InternalFailure: return "InternalFailure";
    }
    return "Unknown";
}

const char* failed_component_name(FailedComponent c) {
    switch (c) {
        case FailedComponent::None: return "None";
        case FailedComponent::Parameters: return "Parameters";
        case FailedComponent::Input: return "Input";
        case FailedComponent::ScanPreprocessing: return "ScanPreprocessing";
        case FailedComponent::CadPreprocessing: return "CadPreprocessing";
        case FailedComponent::GlobalRegistration: return "GlobalRegistration";
        case FailedComponent::TargetNormals: return "TargetNormals";
        case FailedComponent::LocalRefinement: return "LocalRefinement";
        case FailedComponent::FinalAssessment: return "FinalAssessment";
    }
    return "Unknown";
}

const char* local_refinement_method_name(LocalRefinementMethod m) {
    switch (m) {
        case LocalRefinementMethod::EigenPointToPoint: return "eigen_point_to_point";
        case LocalRefinementMethod::Open3dPointToPoint: return "open3d_point_to_point";
        case LocalRefinementMethod::Open3dPointToPlane: return "open3d_point_to_plane";
        case LocalRefinementMethod::EigenTrimmedPointToPoint:
            return "eigen_trimmed_point_to_point";
    }
    return "unknown";
}

}  // namespace scan_to_cad::registration
