#include "report/inspection_report.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cctype>
#include <utility>

#include "report/deviation_csv.hpp"
#include "report/json_writer.hpp"

namespace scan_to_cad {

namespace {

constexpr std::size_t kMaxNameLength = 128;

std::string lower(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

bool ends_with_ci(const std::string& s, const std::string& suffix) {
    return s.size() >= suffix.size() &&
           lower(s.substr(s.size() - suffix.size())) == suffix;
}

std::string hex64(std::uint64_t v) {
    static const char* const digits = "0123456789abcdef";
    std::string s(16, '0');
    for (int i = 15; i >= 0; --i) {
        s[static_cast<std::size_t>(i)] = digits[v & 0xF];
        v >>= 4;
    }
    return s;
}

// ---------------------------------------------------------------- equality

bool vec_eq(const Eigen::Vector3d& a, const Eigen::Vector3d& b) { return a == b; }

bool same_region(const DefectRegion& a, const DefectRegion& b) {
    return a.region_id == b.region_id && a.point_indices == b.point_indices &&
           a.point_count == b.point_count && vec_eq(a.centroid_cad_mm, b.centroid_cad_mm) &&
           vec_eq(a.bbox_min_cad_mm, b.bbox_min_cad_mm) &&
           vec_eq(a.bbox_max_cad_mm, b.bbox_max_cad_mm) &&
           a.peak_abs_deviation_mm == b.peak_abs_deviation_mm &&
           a.peak_point_index == b.peak_point_index &&
           a.mean_abs_deviation_mm == b.mean_abs_deviation_mm &&
           a.n_sign_determined == b.n_sign_determined &&
           a.n_sign_ambiguous == b.n_sign_ambiguous &&
           a.n_sign_not_attempted == b.n_sign_not_attempted &&
           a.n_positive == b.n_positive && a.n_negative == b.n_negative &&
           a.max_signed_mm == b.max_signed_mm && a.min_signed_mm == b.min_signed_mm &&
           a.direction == b.direction;
}

// Empty string when equal, otherwise the name of the first difference.
std::string result_difference(const InspectionResult& a, const InspectionResult& b) {
    if (a.population.mesh_fingerprint != b.population.mesh_fingerprint ||
        a.population.dispositions != b.population.dispositions ||
        !inspection_ledgers_equal(a.population.ledger, b.population.ledger)) {
        return "population";
    }
    const DefectRegionAnalysis& da = a.defects;
    const DefectRegionAnalysis& db = b.defects;
    if (da.mesh_fingerprint != db.mesh_fingerprint || da.input_points != db.input_points ||
        da.parameters.cluster_radius_mm != db.parameters.cluster_radius_mm ||
        da.parameters.min_region_points != db.parameters.min_region_points ||
        da.candidate_points != db.candidate_points ||
        da.candidate_components != db.candidate_components ||
        da.points_in_regions != db.points_in_regions ||
        da.isolated_point_indices != db.isolated_point_indices ||
        da.undersupported_point_indices != db.undersupported_point_indices ||
        da.regions.size() != db.regions.size()) {
        return "defect regions";
    }
    for (std::size_t i = 0; i < da.regions.size(); ++i) {
        if (!same_region(da.regions[i], db.regions[i])) {
            return "defect region " + std::to_string(i);
        }
    }
    const CoverageResult& ca = a.coverage;
    const CoverageResult& cb = b.coverage;
    if (ca.mesh_fingerprint != cb.mesh_fingerprint || ca.input_points != cb.input_points ||
        ca.parameters.reference_sample_count != cb.parameters.reference_sample_count ||
        ca.parameters.sampling_seed != cb.parameters.sampling_seed ||
        ca.parameters.support_radius_mm != cb.parameters.support_radius_mm ||
        ca.parameters.min_support_points != cb.parameters.min_support_points ||
        ca.parameters.min_coverage_fraction != cb.parameters.min_coverage_fraction ||
        ca.reference_samples != cb.reference_samples || ca.samples_in_roi != cb.samples_in_roi ||
        ca.supported_samples != cb.supported_samples || ca.support_points != cb.support_points ||
        ca.coverage_fraction != cb.coverage_fraction || ca.status != cb.status ||
        ca.unobserved.size() != cb.unobserved.size()) {
        return "coverage";
    }
    for (std::size_t i = 0; i < ca.unobserved.size(); ++i) {
        const UnobservedSample& x = ca.unobserved[i];
        const UnobservedSample& y = cb.unobserved[i];
        if (x.sample_index != y.sample_index || x.face != y.face ||
            !vec_eq(x.position_mm, y.position_mm) || x.support_count != y.support_count) {
            return "coverage unobserved sample " + std::to_string(i);
        }
    }
    if (a.decision.verdict != b.decision.verdict || a.decision.reasons != b.decision.reasons) {
        return "verdict";
    }
    return "";
}

// ------------------------------------------------------------ configuration

Status check_configuration(const InspectionReportInput& in) {
    if (!in.band.is_set()) {
        return Status::error("report: the tolerance band is not set");
    }
    if (!std::isfinite(in.grouping.cluster_radius_mm) || !(in.grouping.cluster_radius_mm > 0.0) ||
        in.grouping.min_region_points < 1) {
        return Status::error("report: invalid defect grouping parameters");
    }
    const CoverageParameters& c = in.coverage;
    if (c.reference_sample_count < 1 || !std::isfinite(c.support_radius_mm) ||
        !(c.support_radius_mm > 0.0) || c.min_support_points < 1 ||
        !std::isfinite(c.min_coverage_fraction) || !(c.min_coverage_fraction > 0.0) ||
        c.min_coverage_fraction > 1.0) {
        return Status::error("report: invalid coverage parameters");
    }
    if (!std::isfinite(in.heatmap.range_mm) || !(in.heatmap.range_mm > 0.0)) {
        return Status::error("report: the heatmap visualization range must be finite and positive");
    }
    return Status::ok();
}

Status check_registration_descriptor(const InspectionReportInput& in) {
    const RegistrationReport& r = in.registration;
    const bool pointers = in.export_input != nullptr || in.classification != nullptr ||
                          in.result != nullptr;
    const bool all_pointers = in.export_input != nullptr && in.classification != nullptr &&
                              in.result != nullptr;
    if (r.succeeded) {
        if (!all_pointers) {
            return Status::error(
                "report: a successful registration requires the export input, the "
                "classification and the inspection result");
        }
        if (!r.failed_component.empty()) {
            return Status::error("report: a successful registration names a failed component");
        }
        if (r.source == RegistrationSource::Automatic && r.component_outcome.empty()) {
            return Status::error("report: an automatic registration needs its component outcome");
        }
        if (!r.T_scan_to_cad_est.has_value()) {
            return Status::error("report: a successful registration needs its transform");
        }
        if (r.T_scan_to_cad_est->homogeneous() != in.export_input->T_scan_to_cad.homogeneous()) {
            return Status::error(
                "report: the reported registration transform differs from the transform "
                "used by the deviation export");
        }
        if (r.source == RegistrationSource::SuppliedAlignment &&
            (r.final_fitness || r.final_inlier_rmse_mm)) {
            return Status::error("report: a supplied alignment has no registration metrics");
        }
        for (const std::optional<double>& v : {r.final_fitness, r.final_inlier_rmse_mm}) {
            if (v.has_value() && !std::isfinite(*v)) {
                return Status::error("report: a registration metric is not finite");
            }
        }
        return Status::ok();
    }
    if (pointers) {
        return Status::error(
            "report: a failed registration must not carry measurement or inspection results");
    }
    if (r.T_scan_to_cad_est || r.final_fitness || r.final_inlier_rmse_mm) {
        return Status::error(
            "report: a failed registration must not carry a transform or registration metrics");
    }
    if (r.component_outcome.empty()) {
        return Status::error("report: a failed registration needs its component outcome");
    }
    return Status::ok();
}

bool finite_opt(const std::optional<double>& v) { return !v || std::isfinite(*v); }

Status check_metadata(const InspectionReportInput& in) {
    if (in.working_cloud) {
        const WorkingCloudAccounting& w = *in.working_cloud;
        if (w.original_scan_points != w.finite_points_used + w.excluded_non_finite) {
            return Status::error(
                "report: working cloud accounting violated (original_scan_points != "
                "finite_points_used + excluded_non_finite)");
        }
    }
    if (in.support_exclusion && !std::isfinite(in.support_exclusion->exclusion_fraction)) {
        return Status::error("report: support exclusion fraction is not finite");
    }
    if (in.unit_check) {
        const UnitCheckReport& u = *in.unit_check;
        if (!finite_opt(u.cad_bbox_diagonal_mm) || !finite_opt(u.scan_bbox_diagonal_mm) ||
            !finite_opt(u.extent_ratio) || !std::isfinite(u.upper_bound)) {
            return Status::error("report: unit check carries a non-finite value");
        }
    }
    if (in.parameters) {
        std::vector<std::string> names;
        for (const ParameterEntry& p : *in.parameters) {
            if (p.name.empty()) return Status::error("report: empty parameter name");
            if (const double* d = std::get_if<double>(&p.value); d && !std::isfinite(*d)) {
                return Status::error("report: parameter '" + p.name + "' is not finite");
            }
            names.push_back(p.name);
        }
        std::sort(names.begin(), names.end());
        if (std::adjacent_find(names.begin(), names.end()) != names.end()) {
            return Status::error("report: duplicate parameter name");
        }
    }
    if (in.inputs) {
        for (const InputFileRecord* f : {&in.inputs->cad, &in.inputs->scan, &in.inputs->config}) {
            if (f->sha256.size() != 64) return Status::error("report: malformed input SHA-256");
        }
    }
    if (in.outlier_radius_mm) {
        if (!std::isfinite(*in.outlier_radius_mm) || !(*in.outlier_radius_mm > 0.0)) {
            return Status::error("report: invalid outlier diagnostic radius");
        }
        if (in.registration.succeeded != (in.outlier_result != nullptr)) {
            return Status::error(
                "report: outlier diagnostics must be supplied exactly when the radius is "
                "configured and the registration succeeded");
        }
    } else if (in.outlier_result != nullptr) {
        return Status::error("report: outlier diagnostics supplied without a configured radius");
    }
    if (in.cad_validation) {
        const MeshValidationReport& v = in.cad_validation->validation;
        if (!std::isfinite(v.total_area_mm2) || !std::isfinite(v.signed_volume_mm3)) {
            return Status::error("report: CAD validation carries a non-finite value");
        }
    }
    return Status::ok();
}

Status check_artifact_names(const InspectionReportInput& in) {
    Status s = validate_artifact_name(in.artifacts.html, "html");
    if (!s.is_ok()) return s;
    s = validate_artifact_name(in.artifacts.json, "json");
    if (!s.is_ok()) return s;
    s = validate_artifact_name(in.artifacts.manifest, "json");
    if (!s.is_ok()) return s;
    std::vector<std::string> used = {lower(in.artifacts.html), lower(in.artifacts.json),
                                     lower(in.artifacts.manifest)};
    if (in.registration.succeeded) {
        s = validate_artifact_name(in.artifacts.csv, "csv");
        if (!s.is_ok()) return s;
        s = validate_artifact_name(in.artifacts.ply, "ply");
        if (!s.is_ok()) return s;
        used.push_back(lower(in.artifacts.csv));
        used.push_back(lower(in.artifacts.ply));
    }
    std::vector<std::string> sorted = used;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) {
        return Status::error("report: artifact names must be distinct");
    }
    return Status::ok();
}

}  // namespace

Status validate_artifact_name(const std::string& name, const char* extension) {
    if (name.empty()) {
        return Status::error("report: empty artifact name");
    }
    if (name.size() > kMaxNameLength) {
        return Status::error("report: artifact name too long");
    }
    if (name == "." || name == ".." || name.front() == '.') {
        return Status::error("report: artifact name must not start with '.'");
    }
    for (const char ch : name) {
        const auto c = static_cast<unsigned char>(ch);
        const bool ok = std::isalnum(c) != 0 || ch == '.' || ch == '_' || ch == '-';
        if (!ok) {
            return Status::error(
                "report: artifact name must be a plain file name of [A-Za-z0-9._-]: '" +
                html_escape(name) + "'");
        }
    }
    if (!ends_with_ci(name, std::string(".") + extension)) {
        return Status::error("report: artifact name '" + name + "' must end in ." + extension);
    }
    return Status::ok();
}

const char* deviation_mode_name(DeviationMode mode) {
    return mode == DeviationMode::Signed ? "SIGNED" : "UNSIGNED_FALLBACK";
}

const char* region_direction_name(RegionDirection d) {
    switch (d) {
        case RegionDirection::Positive: return "POSITIVE";
        case RegionDirection::Negative: return "NEGATIVE";
        case RegionDirection::Mixed: return "MIXED";
        case RegionDirection::Undetermined: return "UNDETERMINED";
    }
    return "";
}

const char* coverage_status_name(CoverageStatus s) {
    switch (s) {
        case CoverageStatus::Sufficient: return "SUFFICIENT";
        case CoverageStatus::BelowMinimum: return "BELOW_MINIMUM";
        case CoverageStatus::NoValidMeasurements: return "NO_VALID_MEASUREMENTS";
        case CoverageStatus::EmptyRequiredSurface: return "EMPTY_REQUIRED_SURFACE";
    }
    return "";
}

std::string html_escape(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (const char c : text) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            case '\'': out += "&#39;"; break;
            default: out.push_back(c);
        }
    }
    return out;
}

// ------------------------------------------------------------------- model

Status build_inspection_report_model(const InspectionReportInput& in,
                                     InspectionReportModel& out) {
    Status s = check_configuration(in);
    if (!s.is_ok()) return s;
    s = check_registration_descriptor(in);
    if (!s.is_ok()) return s;
    s = check_artifact_names(in);
    if (!s.is_ok()) return s;
    s = check_metadata(in);
    if (!s.is_ok()) return s;

    InspectionReportModel m;
    m.id = in.id;
    m.registration = in.registration;
    m.band = in.band;
    m.region = in.region;
    m.grouping = in.grouping;
    m.coverage = in.coverage;
    m.heatmap_config = in.heatmap;
    m.artifacts = in.artifacts;
    m.inputs = in.inputs;
    m.cad_validation = in.cad_validation;
    m.versions = in.versions;
    m.parameters = in.parameters;
    m.working_cloud = in.working_cloud;
    m.support_exclusion = in.support_exclusion;
    m.unit_check = in.unit_check;
    if (in.outlier_radius_mm) {
        m.outlier_radius_mm = in.outlier_radius_mm;
        if (in.outlier_result != nullptr) {
            m.outlier = *in.outlier_result;
            m.outlier_status = OutlierDiagnosticsStatus::Computed;
        } else {
            m.outlier_status = OutlierDiagnosticsStatus::UnavailableRegistrationFailed;
        }
    }

    if (!in.registration.succeeded) {
        // No deviation stage runs on a failed registration (SPEC §8.5, §9.5).
        s = run_inspection(RegistrationGate::Failed, nullptr, m.result);
        if (!s.is_ok()) return s;
        m.has_results = false;
        m.artifacts.csv.clear();
        m.artifacts.ply.clear();
        m.warnings.push_back(
            "Registration failed: no verdict, transform, deviation, coverage or defect result "
            "exists, and no CSV or heatmap is produced.");
        out = std::move(m);
        return Status::ok();
    }

    const DeviationExportInput& ex = *in.export_input;
    // The supported entry point verifies the classification against the
    // measurements by recomputation, then derives population, defect regions,
    // coverage and the decision from the same records.
    const InspectionInputs inputs{ex.cad_mesh_mm, ex.unsigned_result, ex.signed_result,
                                  ex.decision,    in.band,           *in.classification,
                                  in.region,      in.grouping,       in.coverage};
    InspectionResult recomputed;
    s = run_inspection(RegistrationGate::Succeeded, &inputs, recomputed);
    if (!s.is_ok()) {
        return Status::error("report: inspection: " + s.message());
    }
    const std::string diff = result_difference(*in.result, recomputed);
    if (!diff.empty()) {
        return Status::error("report: the supplied inspection result differs from the "
                             "recomputed result (" + diff + ")");
    }

    // Export input with the verified inspection context.
    const InspectionExportContext context{in.band, *in.classification, recomputed.population,
                                          in.region};
    DeviationExportInput export_in{ex.scan_mm,        ex.T_scan_to_cad, ex.cad_mesh_mm,
                                   ex.unsigned_result, ex.signed_result, ex.decision,
                                   ex.point_source,   &context};
    RecordLedger record_ledger;
    s = validate_deviation_export_input(export_in, record_ledger);
    if (!s.is_ok()) return s;

    s = summarize_deviation_statistics(ex.unsigned_result, ex.signed_result, ex.cad_mesh_mm,
                                       ex.decision, m.statistics);
    if (!s.is_ok()) return s;
    s = serialize_deviation_csv(export_in, m.csv_text);
    if (!s.is_ok()) return s;
    m.csv_rows = record_ledger.input_points;
    HeatmapConfig heatmap_config = in.heatmap;
    heatmap_config.allow_empty = true;  // an empty heatmap is reported, not an error
    s = build_deviation_heatmap(export_in, heatmap_config, m.heatmap_vertices, m.heatmap_colors,
                                m.heatmap);
    if (!s.is_ok()) return s;
    m.heatmap_available = m.heatmap.vertices > 0;

    // Accounting identities across the artifacts' populations.
    const InspectionLedger& l = recomputed.population.ledger;
    if (l.input_points != record_ledger.input_points || l.input_points != m.csv_rows ||
        m.heatmap.input_points != l.input_points ||
        m.heatmap.omitted_non_finite_scan != l.excluded_non_finite ||
        m.heatmap.omitted_outside_roi != l.excluded_outside_roi ||
        l.input_points != l.excluded_non_finite + l.excluded_outside_roi + l.evaluated ||
        l.evaluated != l.query_failed + l.in_tolerance + l.out_of_tolerance + l.indeterminate) {
        return Status::error("report: accounting identity violated across the artifacts "
                             "(internal error)");
    }

    m.has_results = true;
    m.result = std::move(recomputed);
    m.point_source = ex.point_source;
    m.mesh_fingerprint = m.result.population.mesh_fingerprint;
    m.mode_decision = ex.decision;
    m.tolerance_ledger = in.classification->ledger;
    m.out_of_tolerance_fraction = in.classification->out_of_tolerance_fraction;
    if (ex.decision.mode == DeviationMode::UnsignedFallback) {
        m.warnings.push_back(
            "UNSIGNED_FALLBACK: signed deviation is not available; direction of defects is "
            "undetermined.");
    }
    if (m.result.decision.verdict == Verdict::InsufficientCoverage) {
        m.warnings.push_back(
            "Coverage is insufficient: deviation statistics are reported but are not "
            "representative of the component.");
    }
    if (!m.heatmap_available) {
        m.warnings.push_back(
            "No point is eligible for the heatmap: the PLY heatmap is not produced. The "
            "verdict and the CSV are unaffected.");
    }
    if (m.heatmap.omitted_non_finite_aligned != 0) {
        m.warnings.push_back("Some aligned positions are not finite and are absent from the heatmap.");
    }
    out = std::move(m);
    return Status::ok();
}

// ------------------------------------------------------- shared wording

namespace {

std::vector<std::string> limitations(const InspectionReportModel& m) {
    std::vector<std::string> v;
    v.push_back(
        "Coverage is a sampling-based correspondence-support estimate (SPEC 9.4). It is not "
        "verified scanner visibility and not a guarantee of complete physical surface coverage; "
        "its sampling error is not modelled.");
    v.push_back(
        "Defect regions group out-of-tolerance measurements by Euclidean proximity of their CAD "
        "correspondences (single linkage, SPEC 9.3). Nearby distinct surfaces can merge, sparse "
        "chains can link, and a defect sampled by fewer points than the minimum is not accepted. "
        "No physical defect area is estimated.");
    v.push_back(
        "Tolerance decisions compare double-precision distances exactly with the configured "
        "limits. No guard band or measurement-uncertainty model is applied, and candidate "
        "triangle selection uses Float32 (SPEC 6.10).");
    v.push_back(
        "Deviation statistics are descriptive, computed over all valid measurements before ROI "
        "exclusion, and no statistical acceptance limit is applied (SPEC 9.5).");
    v.push_back(
        "The heatmap display range is a visualization setting and is not the manufacturing "
        "tolerance.");
    v.push_back(
        "No industrial measurement accuracy, scanner calibration or physical traceability is "
        "claimed.");
    if (m.registration.source == RegistrationSource::SuppliedAlignment) {
        v.push_back(
            "The scan-to-CAD alignment was supplied, not estimated: the report says nothing "
            "about registration quality.");
    }
    return v;
}

const char* check_result_name(CheckResult r) {
    switch (r) {
        case CheckResult::Pass: return "PASS";
        case CheckResult::Fail: return "FAIL";
        case CheckResult::NotEvaluated: return "NOT_EVALUATED";
    }
    return "";
}

const char* registration_source_name(RegistrationSource s) {
    return s == RegistrationSource::Automatic ? "AUTOMATIC" : "SUPPLIED_ALIGNMENT";
}

const char* point_source_name(PointSource s) {
    return s == PointSource::Real ? "REAL" : "SYNTHETIC";
}

const char* population_name(StatisticsPopulation p) {
    switch (p) {
        case StatisticsPopulation::UnsignedMagnitude: return "UNSIGNED_MAGNITUDE";
        case StatisticsPopulation::SignedDetermined: return "SIGNED_DETERMINED";
        case StatisticsPopulation::NormalProjectedMagnitude: return "NORMAL_PROJECTED_MAGNITUDE";
        case StatisticsPopulation::NormalProjectedDirectional:
            return "NORMAL_PROJECTED_DIRECTIONAL";
    }
    return "";
}

}  // namespace

// -------------------------------------------------------------------- JSON

namespace {

void write_stats(JsonWriter& w, const char* key, const DeviationStatistics& s) {
    w.begin_object(key);
    w.field_string("population", population_name(s.population));
    w.field_u64("count", s.count);
    w.field_optional_double("mean_signed_mm", s.mean_signed_mm);
    w.field_optional_double("mean_abs_mm", s.mean_abs_mm);
    w.field_optional_double("std_dev_mm", s.std_dev_mm);
    w.field_optional_double("rms_mm", s.rms_mm);
    w.field_optional_double("max_abs_mm", s.max_abs_mm);
    w.field_optional_double("p95_abs_mm", s.p95_abs_mm);
    w.end_object();
}

void write_vec3(JsonWriter& w, const char* key, const Eigen::Vector3d& v) {
    const double a[3] = {v.x(), v.y(), v.z()};
    w.field_double_array(key, a, 3);
}

void write_registration(JsonWriter& w, const InspectionReportModel& m) {
    const RegistrationReport& r = m.registration;
    w.begin_object("registration");
    w.field_bool("succeeded", r.succeeded);
    w.field_string("source", registration_source_name(r.source));
    // SPEC §8.5 status as classified by the caller; null when none applies
    // (unmapped failure, not classified, or a supplied alignment).
    w.field_optional_string("spec_status", r.spec_status);
    if (r.failure_category.empty()) {
        w.field_null("failure_category");
    } else {
        w.field_string("failure_category", r.failure_category);
    }
    w.field_string("component_outcome", r.component_outcome);
    if (r.stage_outcome.empty()) {
        w.field_null("stage_outcome");
    } else {
        w.field_string("stage_outcome", r.stage_outcome);
    }
    if (r.status_reason.empty()) {
        w.field_null("status_reason");
    } else {
        w.field_string("status_reason", r.status_reason);
    }
    if (r.spec_status) {
        w.field_bool("estimator_degenerate", *r.spec_status == "ESTIMATOR_DEGENERATE");
    } else {
        w.field_null("estimator_degenerate");
    }
    if (r.icp_iterations) {
        w.field_u64("icp_iterations", *r.icp_iterations);
    } else {
        w.field_null("icp_iterations");
    }
    w.field_optional_double("coarse_inlier_rmse_mm", r.coarse_inlier_rmse_mm);
    if (m.working_cloud) {
        w.begin_object("working_cloud");
        w.field_u64("original_scan_points", m.working_cloud->original_scan_points);
        w.field_u64("finite_points_used", m.working_cloud->finite_points_used);
        w.field_u64("excluded_non_finite", m.working_cloud->excluded_non_finite);
        w.field_bool("is_ledger_disposition", false);
        w.field_string("note",
                       "registration-only copy of the scan (SPEC 8.1); every original point keeps "
                       "its ledger disposition (SPEC 11.2)");
        w.end_object();
    } else {
        w.field_null("working_cloud");
    }
    if (m.support_exclusion) {
        w.begin_object("support_exclusion");
        w.field_u64("downsampled_count", m.support_exclusion->downsampled_count);
        w.field_u64("excluded_count", m.support_exclusion->excluded_count);
        w.field_u64("retained_count", m.support_exclusion->retained_count);
        w.field_double("exclusion_fraction", m.support_exclusion->exclusion_fraction);
        w.field_double("cap", m.support_exclusion->cap);
        w.field_u64("passes", m.support_exclusion->passes);
        w.field_bool("is_ledger_disposition", false);
        w.end_object();
    } else {
        w.field_null("support_exclusion");
    }
    if (r.failed_component.empty()) {
        w.field_null("failed_component");
    } else {
        w.field_string("failed_component", r.failed_component);
    }
    if (r.message.empty()) {
        w.field_null("message");
    } else {
        w.field_string("message", r.message);
    }
    if (r.final_fitness || r.final_inlier_rmse_mm) {
        w.begin_object("metrics");
        w.field_optional_double("final_fitness", r.final_fitness);
        w.field_optional_double("final_inlier_rmse_mm", r.final_inlier_rmse_mm);
        w.end_object();
    } else {
        w.field_null("metrics");
    }
    if (r.T_scan_to_cad_est) {
        const Eigen::Matrix4d T = r.T_scan_to_cad_est->homogeneous();
        w.begin_array("T_scan_to_cad_est");
        for (int row = 0; row < 4; ++row) {
            const double v[4] = {T(row, 0), T(row, 1), T(row, 2), T(row, 3)};
            w.field_double_array(nullptr, v, 4);
        }
        w.end_array();
    } else {
        w.field_null("T_scan_to_cad_est");
    }
    w.end_object();
}

}  // namespace

namespace {

void write_input_file(JsonWriter& w, const char* key, const InputFileRecord& f) {
    w.begin_object(key);
    w.field_string("file_name", f.file_name);
    w.field_u64("size_bytes", f.size_bytes);
    w.field_string("sha256", f.sha256);
    w.end_object();
}

const char* outlier_status_name(OutlierDiagnosticsStatus s) {
    switch (s) {
        case OutlierDiagnosticsStatus::NotConfigured: return "NOT_CONFIGURED";
        case OutlierDiagnosticsStatus::Computed: return "COMPUTED";
        case OutlierDiagnosticsStatus::UnavailableRegistrationFailed:
            return "UNAVAILABLE_REGISTRATION_FAILED";
    }
    return "";
}

void write_vec3_array(JsonWriter& w, const char* key, const Eigen::Vector3d& v) {
    const double a[3] = {v.x(), v.y(), v.z()};
    w.field_double_array(key, a, 3);
}

void write_cad_validation(JsonWriter& w, const InspectionReportModel& m) {
    if (!m.cad_validation) {
        w.field_null("cad_validation");
        return;
    }
    const MeshValidationReport& v = m.cad_validation->validation;
    const DeviationModeDecision& d = m.cad_validation->decision;
    w.begin_object("cad_validation");
    w.field_u64("vertex_count", v.vertex_count);
    w.field_u64("triangle_count", v.triangle_count);
    w.field_string("mesh_fingerprint_fnv1a64", hex64(v.mesh_fingerprint));
    w.field_u64("zero_area_triangle_count", v.zero_area_triangle_count);
    w.field_u64("boundary_edge_count", v.boundary_edge_count);
    w.field_u64("non_manifold_edge_count", v.non_manifold_edge_count);
    w.field_u64("inconsistent_edge_count", v.inconsistent_edge_count);
    w.field_string("vertex_manifold", check_result_name(v.vertex_manifold));
    w.field_string("self_intersection", check_result_name(v.self_intersection));
    w.field_string("shell_nesting", check_result_name(v.shell_nesting));
    w.field_bool("watertight", v.watertight);
    w.field_bool("orientation_consistent", v.orientation_consistent);
    w.field_bool("outward_oriented", v.outward_oriented);
    w.field_u64("component_count", v.component_count);
    w.field_double("total_area_mm2", v.total_area_mm2);
    w.field_double("signed_volume_mm3", v.signed_volume_mm3);
    write_vec3_array(w, "bounds_min_mm", v.bounds.min_mm);
    write_vec3_array(w, "bounds_max_mm", v.bounds.max_mm);
    w.begin_object("signed_distance_eligibility");
    w.field_bool("eligible", d.mode == DeviationMode::Signed);
    w.field_string("selected_mode", deviation_mode_name(d.mode));
    w.field_bool("topology_prerequisites_met", d.topology_prerequisites_met);
    w.field_bool("shell_nesting_inapplicable", d.shell_nesting_inapplicable);
    w.field_string("sign_verification", check_result_name(d.sign_verification));
    w.field_string_array("failed_checks", d.reasons);
    w.end_object();
    w.field_string_array("validation_warnings", v.warnings);
    w.end_object();
}

void write_parameters(JsonWriter& w, const InspectionReportModel& m) {
    if (!m.parameters) {
        w.field_null("parameters");
        return;
    }
    w.begin_object("parameters");
    for (const ParameterEntry& p : *m.parameters) {
        if (const double* d = std::get_if<double>(&p.value)) {
            w.field_double(p.name.c_str(), *d);
        } else if (const std::uint64_t* u = std::get_if<std::uint64_t>(&p.value)) {
            w.field_u64(p.name.c_str(), *u);
        } else if (const bool* b = std::get_if<bool>(&p.value)) {
            w.field_bool(p.name.c_str(), *b);
        } else {
            w.field_string(p.name.c_str(), std::get<std::string>(p.value));
        }
    }
    w.end_object();
}

void write_unit_check(JsonWriter& w, const InspectionReportModel& m) {
    if (!m.unit_check) {
        w.field_null("unit_check");
        return;
    }
    const UnitCheckReport& u = *m.unit_check;
    w.begin_object("unit_check");
    w.field_string("kind", "ONE_SIDED_GEOMETRIC_PLAUSIBILITY");
    w.field_string("status", u.status);
    w.field_string("declared_cad_unit", u.declared_cad_unit);
    w.field_string("declared_scan_unit", u.declared_scan_unit);
    w.field_optional_double("cad_bbox_diagonal_mm", u.cad_bbox_diagonal_mm);
    w.field_optional_double("scan_bbox_diagonal_mm", u.scan_bbox_diagonal_mm);
    w.field_optional_double("extent_ratio", u.extent_ratio);
    w.field_double("upper_bound", u.upper_bound);
    w.field_bool("suspected_mismatch", u.suspected_mismatch);
    w.field_string("action", u.action);
    w.field_string("note", u.note);
    w.end_object();
}

void write_outlier_diagnostics(JsonWriter& w, const InspectionReportModel& m) {
    w.field_string("outlier_diagnostics_status", outlier_status_name(m.outlier_status));
    if (!m.outlier) {
        w.field_null("outlier_diagnostics");
        return;
    }
    const OutlierDiagnostics& o = *m.outlier;
    w.begin_object("outlier_diagnostics");
    w.field_bool("authoritative", false);
    w.field_string("note",
                   "non-authoritative diagnostic; no point is removed, reclassified or repaired and "
                   "no ledger count, statistic, tolerance classification, defect, coverage or "
                   "verdict depends on it. Beyond-radius points are suspected outliers only.");
    w.field_string("metric", "unsigned point-to-CAD distance");
    w.field_string("comparison", "distance_mm > radius_mm (strict)");
    w.field_double("radius_mm", o.radius_mm);
    w.field_u64("evaluated_points", o.evaluated_points);
    w.field_u64("evaluated_with_valid_measurement", o.evaluated_valid);
    w.field_u64("query_failed", o.query_failed);
    w.field_u64("beyond_radius_count", o.beyond_count);
    w.field_optional_double("beyond_radius_fraction", o.beyond_fraction);
    w.begin_object("beyond_radius_distance_mm");
    w.field_optional_double("min", o.min_mm);
    w.field_optional_double("median", o.median_mm);
    w.field_optional_double("p95", o.p95_mm);
    w.field_optional_double("max", o.max_mm);
    w.field_string("percentile_convention", "nearest rank, k = ceil(p N)");
    w.end_object();
    w.begin_object("beyond_radius_by_tolerance_state");
    w.field_u64("in_tolerance", o.beyond_in_tolerance);
    w.field_u64("out_of_tolerance", o.beyond_out_of_tolerance);
    w.field_u64("indeterminate", o.beyond_indeterminate);
    w.end_object();
    w.begin_object("beyond_radius_by_region_membership");
    w.field_u64("in_accepted_algorithmic_regions", o.beyond_in_accepted_regions);
    w.field_u64("in_unsupported_exceedances", o.beyond_in_unsupported_exceedances);
    w.field_u64("in_no_region", o.beyond_in_no_region);
    w.end_object();
    w.end_object();
}

}  // namespace

Status serialize_inspection_json(const InspectionReportModel& m, std::string& out) {
    JsonWriter w;
    const InspectionLedger& L = m.result.population.ledger;
    w.begin_object();
    w.field_u64("schema_version", 1);
    w.begin_object("units");
    w.field_string("length", "mm");
    w.field_string("angle_in_files", "rad");
    w.end_object();
    w.field_string("transform_convention", "p_cad = T_scan_to_cad * p_scan; column vectors");

    w.begin_object("identity");
    w.field_string("component_id", m.id.component_id);
    w.field_string("scan_id", m.id.scan_id);
    w.field_string("cad_id", m.id.cad_id);
    if (m.has_results) {
        w.field_string("cad_mesh_fingerprint", hex64(m.mesh_fingerprint));
        w.field_string("point_source", point_source_name(m.point_source));
    } else {
        w.field_null("cad_mesh_fingerprint");
        w.field_null("point_source");
    }
    w.end_object();

    if (m.inputs) {
        w.begin_object("input");
        write_input_file(w, "cad", m.inputs->cad);
        write_input_file(w, "scan", m.inputs->scan);
        write_input_file(w, "config", m.inputs->config);
        w.field_string("hash_algorithm", "SHA-256");
        w.end_object();
    } else {
        w.field_null("input");
    }
    write_cad_validation(w, m);
    if (m.versions) {
        w.begin_object("versions");
        w.field_string("project", m.versions->project);
        w.field_string("open3d", m.versions->open3d);
        w.field_string("eigen", m.versions->eigen);
        w.end_object();
    } else {
        w.field_null("versions");
    }
    write_parameters(w, m);
    write_unit_check(w, m);

    write_registration(w, m);

    if (m.has_results) {
        w.begin_object("deviation_mode");
        w.field_string("mode", deviation_mode_name(m.mode_decision.mode));
        w.field_string_array("fallback_reasons", m.mode_decision.reasons);
        w.field_bool("topology_prerequisites_met", m.mode_decision.topology_prerequisites_met);
        w.field_bool("shell_nesting_inapplicable", m.mode_decision.shell_nesting_inapplicable);
        w.field_string("sign_verification", check_result_name(m.mode_decision.sign_verification));
        w.end_object();
    } else {
        w.field_null("deviation_mode");
    }

    // Configuration (reported also after a registration failure).
    w.begin_object("tolerance");
    w.field_double("t_minus_mm", m.band.t_minus_mm());
    w.field_double("t_plus_mm", m.band.t_plus_mm());
    w.field_bool("symmetric", m.band.is_symmetric());
    w.field_string("boundary_rule", "inclusive: -t_minus <= d <= +t_plus; exact double comparison");
    if (m.has_results) {
        const ToleranceLedger& t = m.tolerance_ledger;
        w.begin_object("classification");
        w.field_string("population",
                       "PRE_ROI: every finite input point with a classification outcome");
        w.field_u64("input_points", t.input_points);
        w.field_u64("excluded_non_finite", t.excluded_non_finite);
        w.field_u64("query_failed", t.query_failed);
        w.field_u64("valid_measurements", t.measured);
        w.field_u64("classified", t.classified);
        w.field_u64("in_tolerance", t.in_tolerance);
        w.field_u64("out_of_tolerance", t.out_of_tolerance);
        w.field_u64("indeterminate", t.indeterminate);
        w.field_u64("classified_by_signed", t.classified_by_signed);
        w.field_u64("classified_by_magnitude", t.classified_by_magnitude);
        w.field_optional_double("out_of_tolerance_fraction", m.out_of_tolerance_fraction);
        w.field_string("out_of_tolerance_fraction_definition",
                       "out_of_tolerance / classified (classified = in_tolerance + "
                       "out_of_tolerance), pre-ROI; absent when classified = 0; not a "
                       "fraction of defective surface area");
        w.end_object();
    } else {
        w.field_null("classification");
    }
    w.end_object();

    w.begin_object("roi");
    w.field_bool("present", m.region.has_value());
    if (m.region) {
        write_vec3(w, "min_mm", m.region->min_mm());
        write_vec3(w, "max_mm", m.region->max_mm());
    } else {
        w.field_null("min_mm");
        w.field_null("max_mm");
    }
    w.field_string("membership_rule",
                   "closest CAD correspondence inside the closed axis-aligned box (SPEC 9.4); "
                   "absent ROI: whole CAD surface");
    w.end_object();

    if (m.has_results) {
        w.begin_object("point_accounting");
        w.begin_object("input_population");
        w.field_u64("input_points", L.input_points);
        w.field_u64("excluded_non_finite", L.excluded_non_finite);
        w.field_u64("excluded_outside_roi", L.excluded_outside_roi);
        w.field_u64("evaluated", L.evaluated);
        w.end_object();
        w.begin_object("evaluated_required_region");
        w.field_u64("evaluated", L.evaluated);
        w.field_u64("valid_measurements_in_roi", L.measured_in_roi());
        w.field_u64("in_tolerance", L.in_tolerance);
        w.field_u64("out_of_tolerance", L.out_of_tolerance);
        w.field_u64("indeterminate", L.indeterminate);
        w.field_u64("query_failed", L.query_failed);
        w.end_object();
        w.begin_object("outside_roi_valid_measurements");
        w.field_u64("total", L.outside_roi_in_tolerance + L.outside_roi_out_of_tolerance +
                                 L.outside_roi_indeterminate);
        w.field_u64("in_tolerance", L.outside_roi_in_tolerance);
        w.field_u64("out_of_tolerance", L.outside_roi_out_of_tolerance);
        w.field_u64("indeterminate", L.outside_roi_indeterminate);
        w.field_string("note", "retained in the CSV with their pre-ROI classification; they "
                               "do not contribute to the verdict");
        w.end_object();
        w.field_string("identity",
                       "input_points = excluded_non_finite + excluded_outside_roi + evaluated; "
                       "evaluated = in_tolerance + out_of_tolerance + indeterminate + query_failed");
        w.end_object();

        const DeviationStatisticsSummary& st = m.statistics;
        w.begin_object("deviation_statistics");
        w.field_string("population_scope",
                       "PRE_ROI: all valid unsigned measurements before ROI exclusion");
        w.field_bool("representative",
                     m.result.decision.verdict != Verdict::InsufficientCoverage);
        w.begin_object("record_counts");
        w.field_u64("input_points", st.ledger.input_points);
        w.field_u64("excluded_non_finite", st.ledger.excluded_non_finite);
        w.field_u64("query_failed", st.ledger.query_failed);
        w.field_u64("measured", st.ledger.measured);
        w.field_u64("sign_determined", st.ledger.determined);
        w.field_u64("sign_ambiguous", st.ledger.ambiguous);
        w.field_u64("sign_not_attempted", st.ledger.not_attempted);
        w.end_object();
        write_stats(w, "unsigned_magnitude", st.unsigned_magnitude);
        if (st.signed_determined) {
            write_stats(w, "signed_determined", *st.signed_determined);
        } else {
            w.field_null("signed_determined");
        }
        write_stats(w, "normal_projected_magnitude", st.normal_projected_magnitude);
        write_stats(w, "normal_projected_directional", st.normal_projected_directional);
        w.end_object();

        const DefectRegionAnalysis& d = m.result.defects;
        w.begin_object("defects");
        w.begin_object("parameters");
        w.field_double("cluster_radius_mm", m.grouping.cluster_radius_mm);
        w.field_u64("min_region_points", m.grouping.min_region_points);
        w.end_object();
        w.field_u64("candidate_points", d.candidate_points);
        w.field_u64("candidate_components", d.candidate_components);
        w.field_u64("accepted_regions", d.regions.size());
        w.field_u64("points_in_regions", d.points_in_regions);
        w.field_u64("isolated_count", d.isolated_point_indices.size());
        w.field_u64("undersupported_count", d.undersupported_point_indices.size());
        w.field_u64_array("isolated_point_indices", d.isolated_point_indices);
        w.field_u64_array("undersupported_point_indices", d.undersupported_point_indices);
        w.begin_array("regions");
        for (const DefectRegion& r : d.regions) {
            w.begin_object();
            w.field_u64("region_id", r.region_id);
            w.field_u64("point_count", r.point_count);
            w.field_u64_array("point_indices", r.point_indices);
            write_vec3(w, "centroid_cad_mm", r.centroid_cad_mm);
            write_vec3(w, "bbox_min_cad_mm", r.bbox_min_cad_mm);
            write_vec3(w, "bbox_max_cad_mm", r.bbox_max_cad_mm);
            w.field_double("peak_abs_deviation_mm", r.peak_abs_deviation_mm);
            w.field_u64("peak_point_index", r.peak_point_index);
            w.field_double("mean_abs_deviation_mm", r.mean_abs_deviation_mm);
            w.field_optional_double("max_signed_mm", r.max_signed_mm);
            w.field_optional_double("min_signed_mm", r.min_signed_mm);
            w.field_string("direction", region_direction_name(r.direction));
            w.field_u64("n_sign_determined", r.n_sign_determined);
            w.field_u64("n_sign_ambiguous", r.n_sign_ambiguous);
            w.field_u64("n_sign_not_attempted", r.n_sign_not_attempted);
            w.field_u64("n_positive", r.n_positive);
            w.field_u64("n_negative", r.n_negative);
            w.end_object();
        }
        w.end_array();
        w.end_object();

        const CoverageResult& c = m.result.coverage;
        w.begin_object("coverage");
        w.begin_object("parameters");
        w.field_u64("reference_sample_count", m.coverage.reference_sample_count);
        w.field_u64("sampling_seed", m.coverage.sampling_seed);
        w.field_double("support_radius_mm", m.coverage.support_radius_mm);
        w.field_u64("min_support_points", m.coverage.min_support_points);
        w.field_double("min_coverage_fraction", m.coverage.min_coverage_fraction);
        w.end_object();
        w.field_u64("reference_samples", c.reference_samples);
        w.field_u64("samples_in_roi", c.samples_in_roi);
        w.field_u64("supported_samples", c.supported_samples);
        w.field_u64("support_points", c.support_points);
        w.field_optional_double("coverage_fraction", c.coverage_fraction);
        w.field_string("status", coverage_status_name(c.status));
        w.field_bool("sufficient", c.sufficient());
        w.field_u64("unobserved_count", c.unobserved.size());
        w.field_string("unobserved_columns",
                       "sample_index, cad_face, x_mm, y_mm, z_mm, support_count");
        w.begin_array("unobserved");
        for (const UnobservedSample& u : c.unobserved) {
            const double row[6] = {static_cast<double>(u.sample_index),
                                   static_cast<double>(u.face),
                                   u.position_mm.x(),
                                   u.position_mm.y(),
                                   u.position_mm.z(),
                                   static_cast<double>(u.support_count)};
            w.field_double_array(nullptr, row, 6);
        }
        w.end_array();
        w.field_string("limitation",
                       "sampling-based correspondence-support estimate; not verified scanner "
                       "visibility and not a guarantee of complete physical surface coverage");
        w.end_object();

        const HeatmapSummary& h = m.heatmap;
        w.begin_object("heatmap");
        w.field_bool("available", m.heatmap_available);
        if (m.heatmap_available) {
            w.field_null("unavailable_reason");
        } else {
            w.field_string("unavailable_reason", "NO_ELIGIBLE_HEATMAP_VERTICES");
        }
        w.field_string("color_map", heatmap_color_map_name(h.color_map));
        w.field_double("range_mm", h.range_mm);
        w.field_bool("range_is_manufacturing_tolerance", false);
        w.field_u64("input_points", h.input_points);
        w.field_u64("vertices", h.vertices);
        w.field_u64("omitted_non_finite_scan", h.omitted_non_finite_scan);
        w.field_u64("omitted_outside_roi", h.omitted_outside_roi);
        w.field_u64("omitted_non_finite_aligned", h.omitted_non_finite_aligned);
        w.field_u64("colored_valid", h.colored_valid);
        w.field_u64("sign_undetermined", h.sign_undetermined);
        w.field_u64("no_measurement", h.no_measurement);
        w.field_u64("clipped_low", h.clipped_low);
        w.field_u64("at_low_endpoint", h.at_low_endpoint);
        w.field_u64("strictly_inside", h.strictly_inside);
        w.field_u64("at_high_endpoint", h.at_high_endpoint);
        w.field_u64("clipped_high", h.clipped_high);
        w.end_object();
    } else {
        w.field_null("point_accounting");
        w.field_null("deviation_statistics");
        w.begin_object("defects");  // configuration only: no result exists
        w.begin_object("parameters");
        w.field_double("cluster_radius_mm", m.grouping.cluster_radius_mm);
        w.field_u64("min_region_points", m.grouping.min_region_points);
        w.end_object();
        w.field_null("result");
        w.end_object();
        w.begin_object("coverage");
        w.begin_object("parameters");
        w.field_u64("reference_sample_count", m.coverage.reference_sample_count);
        w.field_u64("sampling_seed", m.coverage.sampling_seed);
        w.field_double("support_radius_mm", m.coverage.support_radius_mm);
        w.field_u64("min_support_points", m.coverage.min_support_points);
        w.field_double("min_coverage_fraction", m.coverage.min_coverage_fraction);
        w.end_object();
        w.field_null("result");
        w.end_object();
        w.begin_object("heatmap");
        w.field_double("range_mm", m.heatmap_config.range_mm);
        w.field_bool("range_is_manufacturing_tolerance", false);
        w.field_null("result");
        w.end_object();
    }

    if (m.result.decision.verdict) {
        w.field_string("verdict", to_string(*m.result.decision.verdict));
    } else {
        w.field_null("verdict");
    }
    std::vector<std::string> reasons;
    for (const VerdictReason r : m.result.decision.reasons) {
        reasons.emplace_back(to_string(r));
    }
    w.field_string_array("verdict_reasons", reasons);

    w.begin_object("artifacts");
    w.field_string("completion_marker", "json");
    {
        std::vector<std::string> order;
        if (m.has_results) {
            order.push_back("csv");
            if (m.heatmap_available) order.push_back("ply");
        }
        order.push_back("html");
        if (m.manifest_text) order.push_back("manifest");
        order.push_back("json");
        w.field_string_array("publication_order", order);
    }
    if (m.has_results) {
        w.begin_object("csv");
        w.field_string("file", m.artifacts.csv);
        w.field_u64("rows", m.csv_rows);
        w.end_object();
        w.begin_object("ply");
        if (m.heatmap_available) {
            w.field_string("file", m.artifacts.ply);
        } else {
            w.field_null("file");
            w.field_string("reason", "NO_ELIGIBLE_HEATMAP_VERTICES: not produced");
        }
        w.field_u64("vertices", m.heatmap.vertices);
        w.end_object();
    } else {
        w.begin_object("csv");
        w.field_null("file");
        w.field_string("reason", "REGISTRATION_FAILED: not produced");
        w.end_object();
        w.begin_object("ply");
        w.field_null("file");
        w.field_string("reason", "REGISTRATION_FAILED: not produced");
        w.end_object();
    }
    w.begin_object("html");
    w.field_string("file", m.artifacts.html);
    w.end_object();
    if (m.manifest_text) {
        w.begin_object("manifest");
        w.field_string("file", m.artifacts.manifest);
        w.end_object();
    } else {
        w.begin_object("manifest");
        w.field_null("file");
        w.field_string("reason", "NOT_PROVIDED: the caller supplied no file-backed inputs");
        w.end_object();
    }
    w.begin_object("json");
    w.field_string("file", m.artifacts.json);
    w.end_object();
    w.end_object();

    write_outlier_diagnostics(w, m);
    {
        std::vector<std::string> na;
        if (!m.inputs) na.push_back("input");
        if (!m.cad_validation) na.push_back("cad_validation");
        if (!m.versions) na.push_back("versions");
        if (!m.parameters) na.push_back("parameters");
        if (!m.manifest_text) na.push_back("manifest.json");
        w.field_string_array("sections_not_provided", na);
    }
    w.field_string_array("limitations", limitations(m));
    w.field_string_array("warnings", m.warnings);
    w.end_object();

    if (!w.ok()) {
        return Status::error("report: JSON: " + w.error());
    }
    out = w.finish();
    return Status::ok();
}

// -------------------------------------------------------------------- HTML

namespace {

std::string num(double v) {
    std::array<char, 64> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v);
    return std::string(buf.data(), r.ptr);
}
std::string num(const std::optional<double>& v) {
    return v ? num(*v) : std::string();
}

// A value cell. `id` (may be null) is a stable hook for tests and readers.
void cell(std::string& o, const std::string& value, const char* id = nullptr) {
    o += "<td class=\"num\"";
    if (id != nullptr && *id != '\0') {
        o += std::string(" id=\"") + id + "\"";
    }
    o += ">";
    if (value.empty()) {
        o += "<span class=\"na\">unavailable</span>";
    } else {
        o += html_escape(value);
    }
    o += "</td>";
}

void row(std::string& o, const std::string& label, const std::string& value,
         const char* id = nullptr) {
    o += "<tr><th scope=\"row\">" + html_escape(label) + "</th>";
    cell(o, value, id);
    o += "</tr>\n";
}

void row_count(std::string& o, const std::string& label, std::size_t v, const char* id) {
    row(o, label, std::to_string(v), id);
}

std::string vec(const Eigen::Vector3d& v) {
    return num(v.x()) + ", " + num(v.y()) + ", " + num(v.z());
}

const char* kCss =
    "body{font-family:system-ui,Arial,sans-serif;margin:1.5rem auto;max-width:62rem;"
    "padding:0 1rem;color:#1b1b1b;line-height:1.4}"
    "h1{font-size:1.5rem}h2{font-size:1.15rem;margin-top:1.6rem;border-bottom:1px solid #bbb}"
    "table{border-collapse:collapse;margin:.5rem 0}"
    "th,td{border:1px solid #bbb;padding:.25rem .6rem;text-align:left;vertical-align:top}"
    "thead th{background:#eee}td.num{font-variant-numeric:tabular-nums}"
    ".banner{padding:.7rem 1rem;border:2px solid #444;margin:.8rem 0;font-weight:bold}"
    ".verdict{font-size:1.3rem}.warn{border-color:#a05a00;background:#fff3df}"
    ".fail{border-color:#a00;background:#fde8e8}.ok{border-color:#1a6b1a;background:#e8f5e8}"
    ".na{color:#666;font-style:italic}.note{color:#444;font-size:.92rem}";

}  // namespace

Status serialize_inspection_html(const InspectionReportModel& m, std::string& out) {
    std::string o;
    o += "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n";
    o += "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n";
    o += "<title>Inspection report: " + html_escape(m.id.component_id) + "</title>\n";
    o += std::string("<style>") + kCss + "</style>\n</head>\n<body>\n";
    o += "<header>\n<h1>Scan-to-CAD inspection report</h1>\n";
    o += "<p>Component <strong id=\"component-id\">" + html_escape(m.id.component_id) +
         "</strong>; scan <span id=\"scan-id\">" + html_escape(m.id.scan_id) + "</span>; CAD "
         "<span id=\"cad-id\">" + html_escape(m.id.cad_id) + "</span>. Units: millimetres.</p>\n";
    o += "</header>\n<main>\n";

    // Banners.
    const std::optional<Verdict>& verdict = m.result.decision.verdict;
    if (verdict) {
        const char* cls = *verdict == Verdict::Pass ? "ok"
                          : *verdict == Verdict::Fail ? "fail" : "warn";
        o += std::string("<section class=\"banner ") + cls + "\"><span class=\"verdict\">Verdict: "
             "<span id=\"verdict\">" + html_escape(to_string(*verdict)) + "</span></span></section>\n";
    } else {
        o += "<section class=\"banner fail\"><span class=\"verdict\">No verdict: "
             "<span id=\"verdict\">NONE</span> (registration failed; no PASS or FAIL can be "
             "derived)</span></section>\n";
    }
    if (m.has_results) {
        const bool fallback = m.mode_decision.mode == DeviationMode::UnsignedFallback;
        o += std::string("<section class=\"banner ") + (fallback ? "warn" : "ok") +
             "\">Deviation mode: <span id=\"deviation-mode\">" +
             deviation_mode_name(m.mode_decision.mode) + "</span>" +
             (fallback ? " &mdash; UNSIGNED FALLBACK: signed deviation is NOT available" : "") +
             "</section>\n";
    } else {
        o += "<section class=\"banner warn\">Deviation mode: <span id=\"deviation-mode\">"
             "UNAVAILABLE</span> &mdash; no measurement was made</section>\n";
    }
    for (const std::string& w : m.warnings) {
        o += "<p class=\"note\">Warning: " + html_escape(w) + "</p>\n";
    }

    // Reasons.
    o += "<section id=\"reasons\">\n<h2>Verdict reasons</h2>\n<ul>\n";
    for (const VerdictReason r : m.result.decision.reasons) {
        o += std::string("<li>") + html_escape(to_string(r)) + "</li>\n";
    }
    o += "</ul>\n</section>\n";

    // Registration.
    const RegistrationReport& r = m.registration;
    o += "<section id=\"registration\">\n<h2>Registration</h2>\n<table>\n";
    o += "<thead><tr><th>Item</th><th>Value</th></tr></thead>\n<tbody>\n";
    row(o, "Source", registration_source_name(r.source), "registration-source");
    row(o, "Succeeded", r.succeeded ? "true" : "false", "registration-succeeded");
    row(o, "Component outcome", r.component_outcome, "registration-outcome");
    row(o, "SPEC 8.5 status", r.spec_status ? *r.spec_status : std::string(),
        "registration-spec-status");
    row(o, "Failure category", r.failure_category, "registration-category");
    row(o, "Deciding stage outcome", r.stage_outcome);
    row(o, "Status reason", r.status_reason);
    row(o, "Failed component", r.failed_component);
    row(o, "Diagnostic message", r.message);
    row(o, "Final fitness (dimensionless)", num(r.final_fitness));
    row(o, "Final inlier RMSE (mm)", num(r.final_inlier_rmse_mm));
    if (m.working_cloud) {
        row(o, "Scan points (original)", std::to_string(m.working_cloud->original_scan_points),
            "wc-original");
        row(o, "Finite points used by registration",
            std::to_string(m.working_cloud->finite_points_used), "wc-used");
        row(o, "Non-finite points excluded from the registration copy only",
            std::to_string(m.working_cloud->excluded_non_finite), "wc-excluded");
    }
    if (m.support_exclusion) {
        row(o, "Support exclusion (registration only): excluded / downsampled",
            std::to_string(m.support_exclusion->excluded_count) + " / " +
                std::to_string(m.support_exclusion->downsampled_count));
    }
    o += "</tbody>\n</table>\n";
    if (m.working_cloud) {
        o += "<p class=\"note\">Working-cloud exclusions are not point-ledger dispositions; every "
             "original point keeps its ledger disposition.</p>\n";
    }
    if (r.T_scan_to_cad_est) {
        const Eigen::Matrix4d T = r.T_scan_to_cad_est->homogeneous();
        o += "<p>T_scan_to_cad (p_cad = T &middot; p_scan; translation in mm):</p>\n"
             "<table id=\"transform\"><tbody>\n";
        for (int i = 0; i < 4; ++i) {
            o += "<tr>";
            for (int j = 0; j < 4; ++j) {
                cell(o, num(T(i, j)));
            }
            o += "</tr>\n";
        }
        o += "</tbody></table>\n";
    } else {
        o += "<p class=\"na\">No transform is available.</p>\n";
    }
    if (r.source == RegistrationSource::SuppliedAlignment) {
        o += "<p class=\"note\">The alignment was supplied, not estimated; this report says "
             "nothing about registration quality.</p>\n";
    }
    o += "</section>\n";

    // Tolerance.
    o += "<section id=\"tolerance\">\n<h2>Configured tolerance and region</h2>\n<table>\n";
    o += "<thead><tr><th>Item</th><th>Value</th></tr></thead>\n<tbody>\n";
    row(o, "Lower limit t_minus (mm)", num(m.band.t_minus_mm()), "tol-t-minus");
    row(o, "Upper limit t_plus (mm)", num(m.band.t_plus_mm()), "tol-t-plus");
    row(o, "Region of interest", m.region
            ? "min (" + vec(m.region->min_mm()) + ") mm; max (" + vec(m.region->max_mm()) + ") mm"
            : "none: the whole CAD surface is required");
    o += "</tbody>\n</table>\n<p class=\"note\">Limits are inclusive and compared exactly; no "
         "guard band or measurement uncertainty is applied.</p>\n</section>\n";

    if (m.has_results) {
        const InspectionLedger& L = m.result.population.ledger;
        const ToleranceLedger& T = m.tolerance_ledger;
        o += "<section id=\"accounting\">\n<h2>Point accounting</h2>\n";
        o += "<table>\n<thead><tr><th>Population</th><th>Points</th></tr></thead>\n<tbody>\n";
        row_count(o, "Input points", L.input_points, "ledger-input");
        row_count(o, "Excluded: non-finite", L.excluded_non_finite, "ledger-excluded-non-finite");
        row_count(o, "Excluded: outside ROI", L.excluded_outside_roi, "ledger-excluded-outside-roi");
        row_count(o, "Evaluated (required region)", L.evaluated, "ledger-evaluated");
        row_count(o, "of which in tolerance", L.in_tolerance, "eval-in-tolerance");
        row_count(o, "of which out of tolerance", L.out_of_tolerance, "eval-out-of-tolerance");
        row_count(o, "of which indeterminate", L.indeterminate, "eval-indeterminate");
        row_count(o, "of which query failed", L.query_failed, "eval-query-failed");
        row_count(o, "Valid measurements outside ROI (retained, not in verdict)",
                  L.outside_roi_in_tolerance + L.outside_roi_out_of_tolerance +
                      L.outside_roi_indeterminate,
                  "outside-roi-valid");
        o += "</tbody>\n</table>\n";
        o += "<h3>Tolerance classification (before ROI exclusion)</h3>\n<table>\n";
        o += "<thead><tr><th>Population</th><th>Points</th></tr></thead>\n<tbody>\n";
        row_count(o, "Valid measurements", T.measured, "cls-valid");
        row_count(o, "Classified", T.classified, "cls-classified");
        row_count(o, "In tolerance", T.in_tolerance, "cls-in-tolerance");
        row_count(o, "Out of tolerance", T.out_of_tolerance, "cls-out-of-tolerance");
        row_count(o, "Indeterminate", T.indeterminate, "cls-indeterminate");
        row_count(o, "Query failed", T.query_failed, "cls-query-failed");
        row(o, "Out-of-tolerance fraction (out / classified)", num(m.out_of_tolerance_fraction),
            "cls-fraction");
        o += "</tbody>\n</table>\n<p class=\"note\">The fraction describes classified scan points "
             "only; it is not a fraction of defective surface area.</p>\n</section>\n";

        // Coverage.
        const CoverageResult& c = m.result.coverage;
        o += "<section id=\"coverage\">\n<h2>Estimated coverage</h2>\n<table>\n";
        o += "<thead><tr><th>Item</th><th>Value</th></tr></thead>\n<tbody>\n";
        row(o, "Estimated coverage (fraction of reference samples)", num(c.coverage_fraction),
            "coverage-fraction");
        row(o, "Status", coverage_status_name(c.status), "coverage-status");
        row(o, "Minimum coverage fraction", num(m.coverage.min_coverage_fraction));
        row_count(o, "Reference samples drawn", c.reference_samples, "coverage-reference-samples");
        row_count(o, "Reference samples in ROI", c.samples_in_roi, "coverage-samples-in-roi");
        row_count(o, "Supported samples", c.supported_samples, "coverage-supported");
        row_count(o, "Unobserved samples", c.unobserved.size(), "coverage-unobserved");
        row_count(o, "Support points", c.support_points, "coverage-support-points");
        row(o, "Support radius (mm)", num(m.coverage.support_radius_mm));
        row_count(o, "Minimum support points per sample", m.coverage.min_support_points, "");
        row_count(o, "Reference sample seed", m.coverage.sampling_seed, "");
        o += "</tbody>\n</table>\n<p class=\"note\">A sampling-based correspondence-support "
             "estimate. It is not verified scanner visibility and not a guarantee of complete "
             "physical surface coverage.</p>\n</section>\n";

        // Statistics.
        const DeviationStatisticsSummary& st = m.statistics;
        o += "<section id=\"statistics\">\n<h2>Deviation statistics (pre-ROI)</h2>\n";
        o += "<p class=\"note\">Computed over all valid measurements before ROI exclusion; "
             "descriptive only.";
        if (m.result.decision.verdict == Verdict::InsufficientCoverage) {
            o += " <strong>Not representative: coverage is insufficient.</strong>";
        }
        o += "</p>\n<table>\n<thead><tr><th>Population</th><th>N</th><th>Mean signed (mm)</th>"
             "<th>Mean abs (mm)</th><th>Std dev (mm)</th><th>RMS (mm)</th><th>Max abs (mm)</th>"
             "<th>P95 abs (mm)</th></tr></thead>\n<tbody>\n";
        const auto stat_row = [&o](const DeviationStatistics& s, const char* id) {
            o += std::string("<tr><th scope=\"row\">") + population_name(s.population) + "</th>";
            cell(o, std::to_string(s.count), id);
            cell(o, num(s.mean_signed_mm));
            cell(o, num(s.mean_abs_mm));
            cell(o, num(s.std_dev_mm));
            cell(o, num(s.rms_mm));
            cell(o, num(s.max_abs_mm));
            cell(o, num(s.p95_abs_mm));
            o += "</tr>\n";
        };
        stat_row(st.unsigned_magnitude, "stat-unsigned-count");
        if (st.signed_determined) {
            stat_row(*st.signed_determined, "stat-signed-count");
        }
        stat_row(st.normal_projected_magnitude, "stat-np-magnitude-count");
        stat_row(st.normal_projected_directional, "stat-np-directional-count");
        o += "</tbody>\n</table>\n</section>\n";

        // Defects.
        const DefectRegionAnalysis& d = m.result.defects;
        o += "<section id=\"defects\">\n<h2>Defect regions</h2>\n<table>\n";
        o += "<thead><tr><th>Item</th><th>Value</th></tr></thead>\n<tbody>\n";
        row(o, "Cluster radius (mm)", num(m.grouping.cluster_radius_mm));
        row_count(o, "Minimum points per region", m.grouping.min_region_points, "");
        row_count(o, "Accepted regions", d.regions.size(), "regions-count");
        row_count(o, "Points in accepted regions", d.points_in_regions, "regions-points");
        row_count(o, "Isolated exceedances (1 point)", d.isolated_point_indices.size(),
                  "isolated-count");
        row_count(o, "Undersupported exceedances (2 or more points)",
                  d.undersupported_point_indices.size(), "undersupported-count");
        row_count(o, "Indeterminate measurements", L.indeterminate, "unresolved-indeterminate");
        row_count(o, "Query-failed measurements", L.query_failed, "unresolved-query-failed");
        o += "</tbody>\n</table>\n";
        if (d.regions.empty()) {
            o += "<p>No defect region was accepted.</p>\n";
        } else {
            o += "<table id=\"region-table\">\n<thead><tr><th>Region</th><th>Points</th>"
                 "<th>Direction</th><th>Centroid on CAD (mm)</th><th>Bounding box min (mm)</th>"
                 "<th>Bounding box max (mm)</th><th>Peak |deviation| (mm)</th>"
                 "<th>Mean |deviation| (mm)</th></tr></thead>\n<tbody>\n";
            for (const DefectRegion& g : d.regions) {
                o += "<tr><th scope=\"row\">" + std::to_string(g.region_id) + "</th>";
                cell(o, std::to_string(g.point_count));
                o += std::string("<td>") + region_direction_name(g.direction) + "</td>";
                cell(o, vec(g.centroid_cad_mm));
                cell(o, vec(g.bbox_min_cad_mm));
                cell(o, vec(g.bbox_max_cad_mm));
                cell(o, num(g.peak_abs_deviation_mm));
                cell(o, num(g.mean_abs_deviation_mm));
                o += "</tr>\n";
            }
            o += "</tbody>\n</table>\n";
        }
        o += "<p class=\"note\">Regions group measurements by proximity; no physical defect area "
             "is estimated.</p>\n</section>\n";

        // Heatmap.
        o += "<section id=\"heatmap\">\n<h2>Heatmap</h2>\n<p>Color map ";
        o += html_escape(heatmap_color_map_name(m.heatmap.color_map)) + ", display range &plusmn;/0&ndash;" +
             html_escape(num(m.heatmap.range_mm)) + " mm. The display range is a visualization "
             "setting and is not the manufacturing tolerance. Vertices: <span id=\"heatmap-vertices\">" +
             std::to_string(m.heatmap.vertices) + "</span>; omitted outside ROI: " +
             std::to_string(m.heatmap.omitted_outside_roi) + "; omitted non-finite: " +
             std::to_string(m.heatmap.omitted_non_finite_scan + m.heatmap.omitted_non_finite_aligned) +
             ".</p>\n";
        if (!m.heatmap_available) {
            o += "<p class=\"na\" id=\"heatmap-unavailable\">The PLY heatmap is unavailable: "
                 "no point is eligible for it (NO_ELIGIBLE_HEATMAP_VERTICES).</p>\n";
        }
        o += "</section>\n";
    } else {
        o += "<section id=\"unavailable\">\n<h2>Inspection results</h2>\n<p class=\"na\">"
             "Point accounting, deviation statistics, coverage and defect regions are "
             "unavailable because registration failed.</p>\n</section>\n";
    }

    // Provenance, CAD validation, unit check, outlier diagnostics.
    o += "<section id=\"provenance\">\n<h2>Inputs, parameters and versions</h2>\n";
    if (m.inputs) {
        o += "<table id=\"inputs\">\n<thead><tr><th>Input</th><th>File</th><th>Bytes</th>"
             "<th>SHA-256</th></tr></thead>\n<tbody>\n";
        for (const auto& pr : {std::make_pair("CAD", &m.inputs->cad),
                               std::make_pair("Scan", &m.inputs->scan),
                               std::make_pair("Configuration", &m.inputs->config)}) {
            o += std::string("<tr><td>") + pr.first + "</td>";
            cell(o, html_escape(pr.second->file_name));
            cell(o, std::to_string(pr.second->size_bytes));
            cell(o, html_escape(pr.second->sha256));
            o += "</tr>\n";
        }
        o += "</tbody></table>\n";
    } else {
        o += "<p class=\"na\">Input file identities are not available for this run.</p>\n";
    }
    if (m.versions) {
        o += "<p>Versions: project " + html_escape(m.versions->project) + "; Open3D " +
             html_escape(m.versions->open3d) + "; Eigen " + html_escape(m.versions->eigen) +
             ".</p>\n";
    }
    if (m.parameters) {
        o += "<p>Effective parameters: " + std::to_string(m.parameters->size()) +
             " entries, listed in result.json.</p>\n";
    }
    if (m.cad_validation) {
        const MeshValidationReport& v = m.cad_validation->validation;
        o += "<p id=\"cad-validation\">CAD validation: " + std::to_string(v.vertex_count) +
             " vertices, " + std::to_string(v.triangle_count) + " triangles; watertight " +
             (v.watertight ? "yes" : "no") + "; orientation consistent " +
             (v.orientation_consistent ? "yes" : "no") + "; shells " +
             std::to_string(v.component_count) + "; signed-distance eligible " +
             (m.cad_validation->decision.mode == DeviationMode::Signed ? "yes" : "no") + ".</p>\n";
        for (const std::string& f : m.cad_validation->decision.reasons) {
            o += "<p class=\"note\">Failed check: " + html_escape(f) + "</p>\n";
        }
    }
    if (m.unit_check) {
        const UnitCheckReport& u = *m.unit_check;
        o += "<p id=\"unit-check\">Unit plausibility check (one-sided geometric diagnostic): "
             "declared CAD unit " + html_escape(u.declared_cad_unit) + ", scan unit " +
             html_escape(u.declared_scan_unit) + "; extent ratio " + html_escape(num(u.extent_ratio)) +
             "; upper bound " + html_escape(num(u.upper_bound)) + "; suspected mismatch " +
             (u.suspected_mismatch ? "YES" : "no") + ". " + html_escape(u.note) + "</p>\n";
    }
    o += "</section>\n";

    o += "<section id=\"outliers\">\n<h2>Outlier diagnostics (non-authoritative)</h2>\n";
    switch (m.outlier_status) {
        case OutlierDiagnosticsStatus::NotConfigured:
            o += "<p class=\"na\" id=\"outlier-status\">NOT_CONFIGURED: no diagnostic radius was "
                 "configured.</p>\n";
            break;
        case OutlierDiagnosticsStatus::UnavailableRegistrationFailed:
            o += "<p class=\"na\" id=\"outlier-status\">UNAVAILABLE_REGISTRATION_FAILED: no "
                 "measurement exists.</p>\n";
            break;
        case OutlierDiagnosticsStatus::Computed: {
            const OutlierDiagnostics& d = *m.outlier;
            o += "<p id=\"outlier-status\">COMPUTED. Diagnostic only: no point is removed, "
                 "reclassified or repaired, and the ledger, statistics, tolerance, defects, "
                 "coverage and verdict do not depend on it. Beyond-radius points are suspected "
                 "outliers, not confirmed spurious measurements.</p>\n<table>\n<tbody>\n";
            row(o, "Radius (mm), unsigned distance, strict comparison", num(d.radius_mm));
            row(o, "Evaluated points with a valid measurement", std::to_string(d.evaluated_valid),
                "outlier-denominator");
            row(o, "Query failed (not in the distribution)", std::to_string(d.query_failed));
            row(o, "Beyond radius", std::to_string(d.beyond_count), "outlier-beyond");
            row(o, "Beyond fraction", num(d.beyond_fraction));
            row(o, "Beyond distance min / median / p95 / max (mm)",
                num(d.min_mm) + " / " + num(d.median_mm) + " / " + num(d.p95_mm) + " / " +
                    num(d.max_mm));
            row(o, "Beyond by tolerance state (in / out / indeterminate)",
                std::to_string(d.beyond_in_tolerance) + " / " +
                    std::to_string(d.beyond_out_of_tolerance) + " / " +
                    std::to_string(d.beyond_indeterminate));
            row(o, "Beyond by membership (accepted algorithmic region / unsupported / none)",
                std::to_string(d.beyond_in_accepted_regions) + " / " +
                    std::to_string(d.beyond_in_unsupported_exceedances) + " / " +
                    std::to_string(d.beyond_in_no_region));
            o += "</tbody>\n</table>\n";
            break;
        }
    }
    o += "</section>\n\n";

    // Artifacts.
    o += "<section id=\"artifacts\">\n<h2>Artifacts</h2>\n<ul>\n";
    const auto link = [&o](const std::string& name, const char* label, const char* id) {
        o += std::string("<li>") + label + ": <a id=\"" + id + "\" href=\"" + html_escape(name) +
             "\">" + html_escape(name) + "</a></li>\n";
    };
    if (m.has_results) {
        link(m.artifacts.csv, "Per-point deviations (CSV)", "link-csv");
        if (m.heatmap_available) {
            link(m.artifacts.ply, "Colored heatmap (PLY)", "link-ply");
        } else {
            o += "<li>Colored heatmap (PLY): <span class=\"na\" id=\"ply-unavailable\">not produced "
                 "(no eligible heatmap vertex)</span></li>\n";
        }
    } else {
        o += "<li>CSV and heatmap: <span class=\"na\">not produced (registration failed)</span></li>\n";
    }
    if (m.manifest_text) link(m.artifacts.manifest, "Run manifest (JSON)", "link-manifest");
    link(m.artifacts.json, "Structured report (JSON, completion marker)", "link-json");
    o += "</ul>\n</section>\n";

    // Limitations.
    o += "<section id=\"limitations\">\n<h2>Limitations</h2>\n<ul>\n";
    for (const std::string& l : limitations(m)) {
        o += "<li>" + html_escape(l) + "</li>\n";
    }
    o += "<li>Outlier diagnostics, when configured, are non-authoritative and cannot confirm a "
         "measurement as spurious.</li>\n";
    o += "</ul>\n</section>\n</main>\n</body>\n</html>\n";
    out = std::move(o);
    return Status::ok();
}

}  // namespace scan_to_cad
