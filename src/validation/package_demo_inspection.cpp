// Operational inspection of the package demonstration. This translation unit
// includes no simulator header and receives no ground truth (SPEC §10.4): it
// composes the existing production registration, deviation, inspection and
// report APIs through the shared production workflow (cli/inspection_workflow.hpp);
// this file keeps only the demonstration policies and their parameters. See
// include/validation/package_demo.hpp.

#include "validation/package_demo.hpp"

#include <algorithm>
#include <cmath>

#include "cad/surface_sampling.hpp"
#include "cli/inspection_workflow.hpp"
#include "inspection/tolerance_band.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation::package_demo {

namespace {

// Everything of the operational configuration except the registration policy.
// The demonstration scans are synthetic and are declared as such.
Status make_settings(const OperationalConfig& cfg, InspectionSettings& out) {
    InspectionSettings st;
    Status s = ToleranceBand::create_symmetric(cfg.tolerance_mm, st.band);
    if (!s.is_ok()) return s;
    st.id = cfg.id;
    st.point_source = PointSource::Synthetic;
    st.region = cfg.roi;
    st.grouping = cfg.grouping;
    st.coverage = cfg.coverage;
    st.heatmap = HeatmapConfig{cfg.heatmap_range_mm};
    st.artifacts = cfg.artifacts;
    out = std::move(st);
    return Status::ok();
}

CadReferenceView view_of_context(const ExperimentContext& cad) {
    return CadReferenceView{cad.mesh, cad.index, cad.pseudonormals, cad.decision};
}

}  // namespace

registration::AutoRegistrationParameters make_package_registration_parameters(
    std::uint32_t ransac_seed, double coordinate_scale_mm) {
    registration::AutoRegistrationParameters p = make_frozen_auto_parameters(
        registration::LocalRefinementMethod::EigenTrimmedPointToPoint, ransac_seed,
        coordinate_scale_mm);
    const double L = kLengthScale;
    // Physical distance parameters (scaled).
    p.preprocessing.voxel_size_mm *= L;
    p.global.voxel_size_mm = p.preprocessing.voxel_size_mm;
    p.global.max_inlier_rmse_mm *= L;
    p.icp.correspondence.max_distance_mm *= L;
    p.icp.max_inlier_rmse_mm *= L;
    p.icp.rmse_increase_tolerance_mm *= L;
    p.icp.max_translation_from_initial_mm *= L;
    // Numerical coordinate scale of SPEC §8.3 (not a physical acceptance distance).
    p.global.kabsch.coordinate_scale_mm = coordinate_scale_mm;
    p.icp.kabsch.coordinate_scale_mm = coordinate_scale_mm;
    return p;
}

const char* registration_policy_name(RegistrationPolicy p) {
    return p == RegistrationPolicy::SamplingAwareCandidate ? "sampling_aware_candidate"
                                                           : "original_scaled";
}

double sampling_aware_final_rmse_bound_mm(double reference_sample_count, double cad_area_mm2,
                                          double noise_sigma_mm, double tolerance_mm) {
    const double pi = 3.14159265358979323846;
    const double rho = reference_sample_count / cad_area_mm2;
    return std::sqrt(1.0 / (pi * rho) + noise_sigma_mm * noise_sigma_mm +
                     tolerance_mm * tolerance_mm);
}

registration::AutoRegistrationParameters make_candidate_registration_parameters(
    std::uint32_t ransac_seed, double coordinate_scale_mm, double final_rmse_bound_mm) {
    registration::AutoRegistrationParameters p =
        make_package_registration_parameters(ransac_seed, coordinate_scale_mm);
    const double evaluation_distance_mm =
        p.global.evaluation_distance_override_mm
            ? *p.global.evaluation_distance_override_mm
            : p.global.evaluation_distance_factor * p.global.voxel_size_mm;
    p.global.max_inlier_rmse_mm = evaluation_distance_mm;  // cannot reject; RMSE still recorded
    p.icp.max_inlier_rmse_mm = final_rmse_bound_mm;
    return p;
}

Status make_operational_config(const std::string& scan_id, OperationalConfig& out) {
    OperationalConfig c;
    InspectionRegion roi;
    const Status s = InspectionRegion::create(Eigen::Vector3d(kRoiMinX, kRoiMinY, kRoiMinZ),
                                              Eigen::Vector3d(kRoiMaxX, kRoiMaxY, kRoiMaxZ), roi);
    if (!s.is_ok()) return s;
    c.roi = roi;
    c.id = {"package_plcc_like_20x14x4", scan_id, kFixtureName};
    out = std::move(c);
    return Status::ok();
}

Status run_operational_inspection(const ExperimentContext& cad, const PointCloud& scan,
                                  const OperationalConfig& config, OperationalOutcome& out) {
    OperationalOutcome o;

    // CAD reference cloud: area-weighted samples of the CAD mesh.
    SurfaceSamples samples;
    Status s = sample_surface(cad.mesh, config.cad_sample_count, config.cad_sample_seed, samples);
    if (!s.is_ok()) return s;
    const PointCloud& cad_cloud = samples.points;

    o.coordinate_scale_mm = max_abs_coordinate_mm(scan, cad_cloud);
    o.policy = config.policy;
    registration::AutoRegistrationParameters params;
    if (config.policy == RegistrationPolicy::SamplingAwareCandidate) {
        // Actual CAD reference sampling: sample count and the total area of the sampler.
        if (!(samples.total_area_mm2 > 0.0) || cad_cloud.size() == 0) {
            return Status::error("package demo: invalid CAD reference sampling");
        }
        o.reference_density_per_mm2 =
            static_cast<double>(cad_cloud.size()) / samples.total_area_mm2;
        o.final_rmse_bound_mm = sampling_aware_final_rmse_bound_mm(
            static_cast<double>(cad_cloud.size()), samples.total_area_mm2, config.noise_sigma_mm,
            config.tolerance_mm);
        params = make_candidate_registration_parameters(config.ransac_seed,
                                                        o.coordinate_scale_mm,
                                                        o.final_rmse_bound_mm);
    } else {
        params = make_package_registration_parameters(config.ransac_seed, o.coordinate_scale_mm);
    }

    InspectionSettings settings;
    s = make_settings(config, settings);
    if (!s.is_ok()) return s;
    WorkflowOutcome w;
    s = run_inspection_workflow(view_of_context(cad), scan, cad_cloud, params, settings, w);
    if (!s.is_ok()) {
        if (w.outcome == registration::AutoRegistrationOutcome::InvalidParameters &&
            !w.diagnostics.message.empty()) {
            return Status::error("package demo: invalid registration parameters: " +
                                 w.diagnostics.message);
        }
        return s;
    }
    o.outcome = w.outcome;
    o.diagnostics = std::move(w.diagnostics);
    o.coarse_rmse_mm = w.coarse_rmse_mm;
    o.registration_accepted = w.registration_accepted;
    o.result = std::move(w.result);
    o.model = std::move(w.model);
    out = std::move(o);
    return Status::ok();
}

Status run_supplied_alignment_reference(const ExperimentContext& cad, const PointCloud& scan,
                                        const RigidTransform& T_supplied,
                                        const OperationalConfig& config,
                                        InspectionReportModel& out) {
    RegistrationReport rr;
    rr.succeeded = true;
    rr.source = RegistrationSource::SuppliedAlignment;
    rr.component_outcome = "SUPPLIED_VALIDATION_GROUND_TRUTH_ALIGNMENT";
    rr.T_scan_to_cad_est = T_supplied;
    InspectionSettings settings;
    Status s = make_settings(config, settings);
    if (!s.is_ok()) return s;
    InspectionReportModel model;
    s = build_inspection_model(view_of_context(cad), scan, &T_supplied, rr, settings, model);
    if (!s.is_ok()) return s;
    out = std::move(model);
    return Status::ok();
}

}  // namespace scan_to_cad::validation::package_demo
