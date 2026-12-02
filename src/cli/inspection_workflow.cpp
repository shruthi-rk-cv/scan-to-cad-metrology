#include "cli/inspection_workflow.hpp"

#include <algorithm>
#include <utility>
#include <vector>

#include "deviation/point_to_mesh_deviation.hpp"
#include "inspection/inspection_verdict.hpp"
#include "inspection/outlier_diagnostics.hpp"
#include "inspection/tolerance_classification.hpp"
#include "io/stl_loader.hpp"

namespace scan_to_cad {

namespace {

// Largest absolute value of a finite coordinate of either cloud (0 when there
// is none). With only finite points this equals the maximum of the validation
// helper of the demonstrations.
double max_abs_finite_coordinate_mm(const PointCloud& a, const PointCloud& b) {
    double s = 0.0;
    for (const PointCloud* c : {&a, &b}) {
        for (std::size_t i = 0; i < c->size(); ++i) {
            if (c->is_finite(i)) s = std::max(s, c->point_mm(i).cwiseAbs().maxCoeff());
        }
    }
    return s;
}

}  // namespace

Status load_cad_reference(const std::string& path, LengthUnit declared_unit, CadReference& out) {
    Status s = load_stl(path, declared_unit, out.mesh);
    if (!s.is_ok()) return s;
    s = validate_mesh(out.mesh, out.validation);
    if (!s.is_ok()) return s;
    MeshDistanceOutcome mo = MeshDistanceOutcome::InvalidInput;
    s = MeshDistanceIndex::build(out.mesh, 1, out.index, mo);
    if (!s.is_ok()) return s;
    // The pseudonormal cache requires an established outward orientation. Without
    // it the cache stays unbuilt and select_deviation_mode records the reason and
    // selects UNSIGNED_FALLBACK (SPEC §7, §17); a failed build is handled the same way.
    if (out.validation.outward_oriented) {
        MeshPseudonormals built;
        if (MeshPseudonormals::build(out.mesh, out.validation, built).is_ok()) {
            out.pseudonormals = std::move(built);
        }
    }
    return select_deviation_mode(out.validation, out.mesh, out.index, out.pseudonormals,
                                 out.decision);
}

Status build_inspection_model(const CadReferenceView& cad, const PointCloud& scan,
                              const RigidTransform* T, const RegistrationReport& registration,
                              const InspectionSettings& cfg, InspectionReportModel& model) {
    InspectionReportInput in;
    in.id = cfg.id;
    in.registration = registration;
    in.band = cfg.band;
    in.region = cfg.region;
    in.grouping = cfg.grouping;
    in.coverage = cfg.coverage;
    in.heatmap = cfg.heatmap;
    in.artifacts = cfg.artifacts;
    in.inputs = cfg.inputs;
    in.versions = cfg.versions;
    in.parameters = cfg.parameters;
    in.unit_check = cfg.unit_check;
    in.working_cloud = cfg.working_cloud;
    in.support_exclusion = cfg.support_exclusion;
    in.outlier_radius_mm = cfg.outlier_radius_mm;
    if (cad.validation != nullptr) in.cad_validation = CadValidationInfo{*cad.validation, cad.decision};

    const auto finish = [&](InspectionReportInput& input) -> Status {
        const Status st = build_inspection_report_model(input, model);
        if (st.is_ok()) {
            model.warnings.insert(model.warnings.end(), cfg.warnings.begin(), cfg.warnings.end());
        }
        return st;
    };

    if (T == nullptr) {
        return finish(in);
    }

    UnsignedDeviationResult u;
    DeviationOutcome uo = DeviationOutcome::InvalidInput;
    Status s = compute_unsigned_deviation(scan, *T, cad.mesh, cad.index, u, uo);
    if (!s.is_ok()) return s;
    SignedDeviationResult g;
    SignedOutcome so = SignedOutcome::InvalidInput;
    s = compute_signed_deviation(u, cad.mesh, cad.pseudonormals, cad.decision, g, so);
    if (!s.is_ok()) return s;
    ToleranceClassificationResult cls;
    s = classify_tolerance(u, g, cad.mesh, cad.decision, cfg.band, cls);
    if (!s.is_ok()) return s;

    const InspectionInputs inputs{cad.mesh, u,        g,           cad.decision, cfg.band,
                                  cls,      cfg.region, cfg.grouping, cfg.coverage};
    InspectionResult result;
    s = run_inspection(RegistrationGate::Succeeded, &inputs, result);
    if (!s.is_ok()) return s;

    const DeviationExportInput export_in{scan, *T, cad.mesh, u, g, cad.decision, cfg.point_source};
    in.export_input = &export_in;
    in.classification = &cls;
    in.result = &result;
    // Non-authoritative diagnostics: computed from the verified results and
    // never fed back into them (SPEC §11.5).
    OutlierDiagnostics outlier;
    if (cfg.outlier_radius_mm) {
        s = compute_outlier_diagnostics(u, cls, result.population, result.defects,
                                        *cfg.outlier_radius_mm, outlier);
        if (!s.is_ok()) return s;
        in.outlier_result = &outlier;
    }
    return finish(in);
}

Status run_inspection_workflow(const CadReferenceView& cad, const PointCloud& scan,
                               const PointCloud& cad_reference_cloud,
                               registration::AutoRegistrationParameters params,
                               const InspectionSettings& settings, WorkflowOutcome& out) {
    WorkflowOutcome o;

    // Registration-only copy: the finite scan points in original order.
    std::vector<Eigen::Vector3d> finite;
    finite.reserve(scan.size());
    for (std::size_t i = 0; i < scan.size(); ++i) {
        if (scan.is_finite(i)) finite.push_back(scan.point_mm(i));
    }
    o.scan_point_count = scan.size();
    o.registration_point_count = finite.size();
    o.registration_excluded_non_finite = scan.size() - finite.size();
    PointCloud registration_scan;  // stays empty when no finite point exists
    if (!finite.empty()) {
        const Status fs = PointCloud::from_points(std::move(finite), registration_scan);
        if (!fs.is_ok()) return fs;
    }

    o.coordinate_scale_mm = max_abs_finite_coordinate_mm(registration_scan, cad_reference_cloud);
    params.global.kabsch.coordinate_scale_mm = o.coordinate_scale_mm;
    params.icp.kabsch.coordinate_scale_mm = o.coordinate_scale_mm;

    registration::AutoRegistrationResult reg;
    const Status rs = registration::run_auto_registration(registration_scan, cad_reference_cloud,
                                                          params, reg, o.diagnostics);
    o.outcome = o.diagnostics.outcome;
    if (o.diagnostics.global.evaluation) {
        o.coarse_rmse_mm = o.diagnostics.global.evaluation->inlier_rmse_mm;
    }
    o.classification = registration::classify_registration(o.diagnostics);
    if (o.classification.category == registration::FailureCategory::ConfigError ||
        o.classification.category == registration::FailureCategory::InternalError) {
        // Neither is a registration failure: no failure report is built.
        out.outcome = o.outcome;
        out.diagnostics = o.diagnostics;
        out.classification = o.classification;
        const bool config = o.classification.category == registration::FailureCategory::ConfigError;
        return Status::error(std::string(config ? "invalid registration parameters: "
                                               : "internal registration error: ") +
                             o.diagnostics.message);
    }
    o.registration_accepted =
        rs.is_ok() && o.outcome == registration::AutoRegistrationOutcome::Success;

    InspectionSettings cfg = settings;
    WorkingCloudAccounting wc;
    wc.original_scan_points = o.scan_point_count;
    wc.finite_points_used = o.registration_point_count;
    wc.excluded_non_finite = o.registration_excluded_non_finite;
    cfg.working_cloud = wc;
    if (params.preprocessing.max_unsupported_exclusion_fraction && o.diagnostics.scan_preprocessing_ran) {
        const registration::PreprocessingDiagnostics& pd = o.diagnostics.scan_preprocessing;
        SupportExclusionReport se;
        se.downsampled_count = pd.downsampled_point_count;
        se.excluded_count = pd.excluded_unsupported_count;
        se.retained_count = pd.retained_point_count;
        se.exclusion_fraction = pd.unsupported_exclusion_fraction;
        se.cap = *params.preprocessing.max_unsupported_exclusion_fraction;
        se.passes = pd.exclusion_passes;
        cfg.support_exclusion = se;
    }

    RegistrationReport rr;
    rr.source = RegistrationSource::Automatic;
    rr.component_outcome = registration::auto_registration_outcome_name(o.outcome);
    rr.failure_category = registration::failure_category_name(o.classification.category);
    if (o.classification.status) {
        rr.spec_status = registration::registration_status_name(*o.classification.status);
    }
    rr.stage_outcome = o.classification.component_outcome;
    rr.status_reason = o.classification.reason;
    rr.coarse_inlier_rmse_mm = o.coarse_rmse_mm;
    if (o.diagnostics.local_ran) rr.icp_iterations = o.diagnostics.icp().iterations.size();
    Status s;
    if (o.registration_accepted) {
        o.result = reg;
        rr.succeeded = true;
        rr.T_scan_to_cad_est = reg.T_scan_to_cad_est;
        rr.final_fitness = reg.final_evaluation.fitness;
        rr.final_inlier_rmse_mm = reg.final_evaluation.inlier_rmse_mm;
        s = build_inspection_model(cad, scan, &reg.T_scan_to_cad_est, rr, cfg, o.model);
    } else {
        rr.succeeded = false;
        rr.failed_component = registration::failed_component_name(o.diagnostics.failed_component);
        rr.message = o.diagnostics.message.empty() ? rs.message() : o.diagnostics.message;
        s = build_inspection_model(cad, scan, nullptr, rr, cfg, o.model);
    }
    if (!s.is_ok()) return s;

    if (o.registration_excluded_non_finite > 0) {
        o.model.warnings.push_back(
            "Registration used " + std::to_string(o.registration_point_count) + " of " +
            std::to_string(o.scan_point_count) + " scan points: " +
            std::to_string(o.registration_excluded_non_finite) +
            " points with non-finite coordinates were excluded from the registration working "
            "cloud only. They remain in the point ledger and in deviations.csv.");
    }
    out = std::move(o);
    return Status::ok();
}

}  // namespace scan_to_cad
