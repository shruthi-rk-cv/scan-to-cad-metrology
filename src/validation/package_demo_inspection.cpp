// Operational inspection of the package demonstration. This translation unit
// includes no simulator header and receives no ground truth (SPEC §10.4): it
// composes the existing production registration, deviation, inspection and
// report APIs. See include/validation/package_demo.hpp.

#include "validation/package_demo.hpp"

#include <algorithm>
#include <cmath>

#include "cad/surface_sampling.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/inspection_verdict.hpp"
#include "inspection/tolerance_band.hpp"
#include "inspection/tolerance_classification.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation::package_demo {

namespace {

double coordinate_scale(const PointCloud& a, const PointCloud& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        s = std::max(s, a.point_mm(i).cwiseAbs().maxCoeff());
    }
    for (std::size_t i = 0; i < b.size(); ++i) {
        s = std::max(s, b.point_mm(i).cwiseAbs().maxCoeff());
    }
    return s;
}

// The measurement and inspection chain for one alignment, or the failure
// model when `T` is null. `registration` is the already decided descriptor.
Status build_model(const ExperimentContext& cad, const PointCloud& scan, const RigidTransform* T,
                   const RegistrationReport& registration, const OperationalConfig& cfg,
                   InspectionReportModel& model) {
    ToleranceBand band;
    Status s = ToleranceBand::create_symmetric(cfg.tolerance_mm, band);
    if (!s.is_ok()) return s;

    InspectionReportInput in;
    in.id = cfg.id;
    in.registration = registration;
    in.band = band;
    in.region = cfg.roi;
    in.grouping = cfg.grouping;
    in.coverage = cfg.coverage;
    in.heatmap = HeatmapConfig{cfg.heatmap_range_mm};
    in.artifacts = cfg.artifacts;

    if (T == nullptr) {
        return build_inspection_report_model(in, model);
    }

    UnsignedDeviationResult u;
    DeviationOutcome uo = DeviationOutcome::InvalidInput;
    s = compute_unsigned_deviation(scan, *T, cad.mesh, cad.index, u, uo);
    if (!s.is_ok()) return s;
    SignedDeviationResult g;
    SignedOutcome so = SignedOutcome::InvalidInput;
    s = compute_signed_deviation(u, cad.mesh, cad.pseudonormals, cad.decision, g, so);
    if (!s.is_ok()) return s;
    ToleranceClassificationResult cls;
    s = classify_tolerance(u, g, cad.mesh, cad.decision, band, cls);
    if (!s.is_ok()) return s;

    const InspectionInputs inputs{cad.mesh, u, g, cad.decision, band, cls,
                                  cfg.roi,  cfg.grouping, cfg.coverage};
    InspectionResult result;
    s = run_inspection(RegistrationGate::Succeeded, &inputs, result);
    if (!s.is_ok()) return s;

    const DeviationExportInput export_in{scan, *T, cad.mesh, u, g, cad.decision,
                                         PointSource::Synthetic};
    in.export_input = &export_in;
    in.classification = &cls;
    in.result = &result;
    return build_inspection_report_model(in, model);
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

    o.coordinate_scale_mm = coordinate_scale(scan, cad_cloud);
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

    registration::AutoRegistrationResult reg;
    const Status rs = registration::run_auto_registration(scan, cad_cloud, params, reg,
                                                          o.diagnostics);
    o.outcome = o.diagnostics.outcome;
    if (o.diagnostics.global.evaluation) {
        o.coarse_rmse_mm = o.diagnostics.global.evaluation->inlier_rmse_mm;
    }
    if (o.outcome == registration::AutoRegistrationOutcome::InvalidParameters) {
        return Status::error("package demo: invalid registration parameters: " +
                             o.diagnostics.message);
    }
    o.registration_accepted =
        rs.is_ok() && o.outcome == registration::AutoRegistrationOutcome::Success;

    RegistrationReport rr;
    rr.source = RegistrationSource::Automatic;
    rr.component_outcome = registration::auto_registration_outcome_name(o.outcome);
    if (o.registration_accepted) {
        o.result = reg;
        rr.succeeded = true;
        rr.T_scan_to_cad_est = reg.T_scan_to_cad_est;
        rr.final_fitness = reg.final_evaluation.fitness;
        rr.final_inlier_rmse_mm = reg.final_evaluation.inlier_rmse_mm;
        s = build_model(cad, scan, &reg.T_scan_to_cad_est, rr, config, o.model);
    } else {
        rr.succeeded = false;
        rr.failed_component = registration::failed_component_name(o.diagnostics.failed_component);
        rr.message = o.diagnostics.message.empty() ? rs.message() : o.diagnostics.message;
        s = build_model(cad, scan, nullptr, rr, config, o.model);
    }
    if (!s.is_ok()) return s;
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
    InspectionReportModel model;
    const Status s = build_model(cad, scan, &T_supplied, rr, config, model);
    if (!s.is_ok()) return s;
    out = std::move(model);
    return Status::ok();
}

}  // namespace scan_to_cad::validation::package_demo
