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
//
// Presentation only. The HTML serializer reads the validated report model and
// formats it for people; it computes nothing that reaches a decision, and the
// JSON, CSV, PLY and manifest serializers do not use anything in this section.
//
// Machine-readable contract (consumed by scripts/check_inspection_artifacts.py
// and the validation code): every element id, the exact text of each id'd
// element (verdict, deviation mode, coverage status, boolean "true"/"false",
// unformatted integer counts, exact configured limits), every artifact href and
// the conditional artifact availability are unchanged. Human-readable wording
// and rounded values are written to separate display elements; where the id'd
// text differs from the display text, the id'd element is a `hidden` sibling of
// the displayed value. Each id'd element carries `id` as its last attribute.
// Rounded display values are never used for a decision.

namespace {

std::string num(double v) {
    std::array<char, 64> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v);
    return std::string(buf.data(), r.ptr);
}
std::string num(const std::optional<double>& v) {
    return v ? num(*v) : std::string();
}

// Why a value is not shown. The model distinguishes these situations.
enum class Absent { Unavailable, NotApplicable, NotConfigured };

const char* absent_label(Absent a) {
    switch (a) {
        case Absent::Unavailable: return "unavailable";
        case Absent::NotApplicable: return "not applicable";
        case Absent::NotConfigured: return "not configured";
    }
    return "unavailable";
}

std::string absent_span(Absent a) {
    return std::string("<span class=\"na\">") + absent_label(a) + "</span>";
}

std::string id_attr(const char* id) {
    return (id != nullptr && *id != '\0') ? std::string(" id=\"") + id + "\"" : std::string();
}

const char* const kNbsp = "\xC2\xA0";

// ---- display formatting (HTML only; never used for a decision)

std::string fixed_str(double v, int decimals) {
    std::array<char, 80> buf{};
    const auto r =
        std::to_chars(buf.data(), buf.data() + buf.size(), v, std::chars_format::fixed, decimals);
    return std::string(buf.data(), r.ptr);
}

std::string sci_str(double v, int sig_digits) {
    std::array<char, 80> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v,
                                 std::chars_format::scientific, sig_digits - 1);
    return std::string(buf.data(), r.ptr);
}

// `digits` significant digits in fixed notation, at least `min_decimals` decimals.
// A nonzero value never displays as zero: magnitudes below 1e-4 (and at or above
// 1e9) use scientific notation. The sign is preserved; `plus` marks positives.
std::string sig(double v, int digits, int min_decimals, bool plus = false) {
    if (!std::isfinite(v)) return std::string();
    if (v == 0.0) return "0";
    const double a = std::fabs(v);
    std::string s;
    if (a < 1e-4 || a >= 1e9) {
        s = sci_str(v, digits);
    } else {
        const int mag = static_cast<int>(std::floor(std::log10(a)));
        const int decimals = std::min(9, std::max(digits - 1 - mag, min_decimals));
        s = fixed_str(v, decimals);
    }
    if (plus && v > 0.0) s.insert(0, "+");
    return s;
}

std::string mm_str(double v, bool plus = false) { return sig(v, 4, 3, plus); }
std::string mm_str(const std::optional<double>& v, bool plus = false) {
    return v ? mm_str(*v, plus) : std::string();
}
std::string plain_str(const std::optional<double>& v) {  // dimensionless
    return v ? sig(*v, 4, 0) : std::string();
}
std::string pct_str(double fraction) {
    const std::string s = sig(fraction * 100.0, 4, 2);
    return s.empty() ? s : s + kNbsp + "%";
}
std::string pct_str(const std::optional<double>& fraction) {
    return fraction ? pct_str(*fraction) : std::string();
}
std::string or_unavailable(const std::string& s) { return s.empty() ? "unavailable" : s; }
std::string count_str(std::size_t v) {
    const std::string s = std::to_string(v);
    std::string out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        out.push_back(s[i]);
        const std::size_t rest = s.size() - 1 - i;
        if (rest > 0 && rest % 3 == 0) out.push_back(',');
    }
    return out;
}
std::string vec_mm(const Eigen::Vector3d& v) {
    return "(" + mm_str(v.x()) + ", " + mm_str(v.y()) + ", " + mm_str(v.z()) + ")";
}
std::string vec_exact(const Eigen::Vector3d& v) {
    return num(v.x()) + ", " + num(v.y()) + ", " + num(v.z());
}

// Readable wording of a machine token such as "GlobalRegistrationFailed" or
// "NO_RANSAC_CONSENSUS". Empty when the text is not a plain identifier. The token
// itself is always shown beside it.
std::string humanize(const std::string& token) {
    static const char* const kAcronyms[] = {"RANSAC", "ICP", "CAD", "ROI", "PLY", "CSV",
                                            "JSON",   "SPEC", "RMSE", "FPFH", "STL"};
    if (token.empty()) return std::string();
    for (const char c : token) {
        const unsigned char u = static_cast<unsigned char>(c);
        if (!(std::isalnum(u) || c == '_' || c == '.')) return std::string();
    }
    std::vector<std::string> words;
    std::string cur;
    for (std::size_t i = 0; i < token.size(); ++i) {
        const unsigned char c = static_cast<unsigned char>(token[i]);
        if (c == '_') {
            if (!cur.empty()) words.push_back(cur);
            cur.clear();
            continue;
        }
        if (std::isupper(c) && !cur.empty() &&
            std::islower(static_cast<unsigned char>(cur.back()))) {
            words.push_back(cur);
            cur.clear();
        }
        cur.push_back(static_cast<char>(c));
    }
    if (!cur.empty()) words.push_back(cur);
    std::string out;
    for (std::size_t i = 0; i < words.size(); ++i) {
        std::string w = words[i];
        std::string up = w;
        for (char& ch : up) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        bool acronym = false;
        for (const char* a : kAcronyms) acronym = acronym || up == a;
        if (acronym) {
            w = up;
        } else {
            for (char& ch : w) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
            if (i == 0 && !w.empty()) w[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(w[0])));
        }
        if (!out.empty()) out += ' ';
        out += w;
    }
    return out;
}

const char* registration_source_label(RegistrationSource s) {
    return s == RegistrationSource::Automatic ? "Automatic registration" : "Supplied alignment";
}

const char* coverage_status_label(CoverageStatus s) {
    switch (s) {
        case CoverageStatus::Sufficient: return "Sufficient";
        case CoverageStatus::BelowMinimum: return "Below the configured minimum";
        case CoverageStatus::NoValidMeasurements: return "No valid measurements";
        case CoverageStatus::EmptyRequiredSurface: return "Required surface is empty";
    }
    return "";
}

const char* direction_label(RegionDirection d) {
    switch (d) {
        case RegionDirection::Positive: return "Positive";
        case RegionDirection::Negative: return "Negative";
        case RegionDirection::Mixed: return "Mixed signs";
        case RegionDirection::Undetermined: return "Undetermined";
    }
    return "";
}

const char* population_label(StatisticsPopulation p) {
    switch (p) {
        case StatisticsPopulation::UnsignedMagnitude: return "Unsigned magnitude";
        case StatisticsPopulation::SignedDetermined: return "Signed (sign determined)";
        case StatisticsPopulation::NormalProjectedMagnitude: return "Normal-projected magnitude";
        case StatisticsPopulation::NormalProjectedDirectional: return "Normal-projected directional";
    }
    return "";
}

const char* reason_label(VerdictReason r) {
    switch (r) {
        case VerdictReason::RegistrationFailed:
            return "Registration failed; no inspection verdict was produced.";
        case VerdictReason::EmptyRequiredSurface:
            return "The required surface (region of interest) is empty.";
        case VerdictReason::EmptyEvaluatedPopulation:
            return "No scan point was evaluated in the required region.";
        case VerdictReason::NoValidMeasurements:
            return "No evaluated point has a valid deviation measurement.";
        case VerdictReason::CoverageBelowMinimum:
            return "Estimated surface coverage is below the configured minimum.";
        case VerdictReason::ConfirmedDefectRegion:
            return "At least one defect region of out-of-tolerance points was confirmed.";
        case VerdictReason::UnsupportedExceedances:
            return "Out-of-tolerance points exist that do not form a confirmed defect region.";
        case VerdictReason::IndeterminateClassifications:
            return "Some points could not be resolved as inside or outside the tolerance.";
        case VerdictReason::QueryFailures:
            return "Some points have no valid distance measurement (query failed).";
        case VerdictReason::AllResolvedInTolerance:
            return "Every evaluated point was resolved as within the configured tolerance.";
    }
    return "";
}

// ---- cells and rows. The id, when given, is always the last attribute.

std::string td_absent(Absent a, const char* id) {
    return std::string("<td class=\"num\"") + id_attr(id) + ">" + absent_span(a) + "</td>";
}

// Exact text (configured values, identifiers): the id'd element holds `raw`.
std::string td_exact(const std::string& raw, const char* unit, const char* id,
                     Absent a = Absent::Unavailable) {
    if (raw.empty()) return td_absent(a, id);
    std::string s = std::string("<td class=\"num\"><span") + id_attr(id) + ">" + html_escape(raw) +
                    "</span>";
    if (unit != nullptr && *unit != '\0') s += std::string(kNbsp) + unit;
    return s + "</td>";
}

// Formatted display text. With an id, `raw` is the machine text in a hidden sibling.
std::string td_disp(const std::string& display, const std::string& raw, const char* id,
                    Absent a = Absent::Unavailable) {
    if (display.empty()) return td_absent(a, id);
    std::string s = "<td class=\"num\"><span>" + html_escape(display) + "</span>";
    if (id != nullptr && *id != '\0') {
        s += std::string("<span hidden") + id_attr(id) + ">" + html_escape(raw) + "</span>";
    }
    return s + "</td>";
}

std::string td_count(std::size_t v, const char* id = nullptr) {
    return td_disp(count_str(v), std::to_string(v), id);
}

// Plain text cell.
std::string td_text(const std::string& text, Absent a = Absent::Unavailable) {
    if (text.empty()) return std::string("<td>") + absent_span(a) + "</td>";
    return "<td>" + html_escape(text) + "</td>";
}

// Readable label plus the machine token; the id'd element holds exactly the token.
std::string td_token(const std::string& label, const std::string& token, const char* id,
                     Absent a = Absent::Unavailable) {
    if (token.empty()) return td_absent(a, id);
    std::string s = "<td>";
    if (!label.empty()) s += "<span>" + html_escape(label) + "</span> ";
    s += "<code class=\"tok\"" + id_attr(id) + ">" + html_escape(token) + "</code></td>";
    return s;
}

void row(std::string& o, const std::string& label, const std::string& td, bool sub = false) {
    o += std::string(sub ? "<tr class=\"sub\">" : "<tr>") + "<th scope=\"row\">" +
         html_escape(label) + "</th>" + td + "</tr>\n";
}

const char* const kKvHead =
    "<thead><tr><th scope=\"col\">Item</th><th scope=\"col\">Value</th></tr></thead>\n<tbody>\n";

void table_open(std::string& o, const char* caption, const char* head, const char* tid = nullptr) {
    o += std::string("<div class=\"scroll\" role=\"region\" tabindex=\"0\" aria-label=\"") +
         caption + "\">\n<table" + id_attr(tid) + ">\n<caption class=\"sr\">" + caption +
         "</caption>\n" + head;
}

void table_close(std::string& o) { o += "</tbody>\n</table>\n</div>\n"; }

// A rotation-matrix entry (dimensionless). Exact integers are shown as integers;
// other entries to six decimals; a nonzero entry below 5e-7 is qualified as "≈0"
// and flagged (its exact value is in the cell title).
std::string rot_cell(double v, bool& flagged) {
    if (v == std::trunc(v) && std::fabs(v) < 1e6) {
        return "<td class=\"num\">" + std::to_string(static_cast<long long>(v)) + "</td>";
    }
    if (std::fabs(v) < 5e-7) {
        flagged = true;
        return "<td class=\"num\" title=\"exact value " + html_escape(num(v)) +
               "\">\xE2\x89\x88" "0</td>";
    }
    return "<td class=\"num\">" + fixed_str(v, 6) + "</td>";
}

const char* const kCss =
    ":root{--ink:#1f2933;--muted:#52606d;--line:#cbd2d9;--wash:#f5f7fa;--blue:#1f4e79;"
    "--blue-wash:#e8eff6;--link:#1b5e9b}"
    "*{box-sizing:border-box}[hidden]{display:none!important}"
    "body{font-family:system-ui,-apple-system,\"Segoe UI\",Roboto,Arial,sans-serif;margin:0 auto;"
    "max-width:66rem;padding:1.25rem 1rem 3rem;color:var(--ink);line-height:1.45;background:#fff}"
    "h1{font-size:1.6rem;margin:0 0 .25rem;color:var(--blue)}"
    "h2{font-size:1.15rem;margin:2rem 0 .6rem;padding-bottom:.25rem;color:var(--blue);"
    "border-bottom:2px solid var(--blue-wash)}"
    "h3{font-size:1rem;margin:1.1rem 0 .4rem}"
    "a{color:var(--link)}a:focus-visible,[tabindex]:focus-visible{outline:3px solid #7aa7d1;"
    "outline-offset:2px}"
    "code,.tok{font-family:ui-monospace,SFMono-Regular,Consolas,Menlo,monospace;font-size:.85em;"
    "background:var(--wash);border:1px solid var(--line);border-radius:3px;padding:0 .3em;"
    "overflow-wrap:anywhere}"
    ".ident{margin:.2rem 0 .8rem;color:var(--muted)}"
    "nav ul{list-style:none;margin:0;padding:.5rem .75rem;display:flex;flex-wrap:wrap;gap:.25rem 1rem;"
    "background:var(--blue-wash);border-radius:4px}"
    "nav a{text-decoration:none;font-size:.92rem}nav a:hover{text-decoration:underline}"
    ".scroll{overflow-x:auto;margin:.5rem 0 1rem;max-width:100%}"
    "table{border-collapse:collapse;min-width:20rem;font-size:.93rem}"
    "th,td{border:1px solid var(--line);padding:.3rem .65rem;text-align:left;vertical-align:top}"
    "thead th{background:var(--blue-wash);color:var(--blue)}"
    "tbody th{font-weight:600;background:var(--wash)}"
    "td.num{text-align:right;font-variant-numeric:tabular-nums}"
    "tr.sub th{padding-left:1.6rem;font-weight:400}"
    ".sr{position:absolute;width:1px;height:1px;margin:-1px;overflow:hidden;clip:rect(0 0 0 0);"
    "white-space:nowrap}"
    ".verdict{border:3px solid var(--muted);border-radius:6px;padding:.9rem 1.1rem;margin:.6rem 0 1rem;"
    "background:var(--wash)}"
    ".verdict p{margin:.2rem 0}.vkind{font-size:.85rem;text-transform:uppercase;letter-spacing:.05em;"
    "color:var(--muted)}"
    ".vmain{font-size:1.9rem;font-weight:700;line-height:1.2}"
    ".mark{display:inline-block;min-width:1.6em;margin-right:.3rem}"
    ".v-pass{border-color:#1e6b34;background:#e9f5ec}.v-pass .vmain{color:#14522a}"
    ".v-fail{border-color:#a61b1b;background:#fdecec}.v-fail .vmain{color:#8a1212}"
    ".v-cov{border-color:#8a5a00;background:#fff5dc}.v-cov .vmain{color:#6b4500}"
    ".v-inc{border:3px dashed #8a5a00;background:#fffaf0}.v-inc .vmain{color:#6b4500}"
    ".v-none{border:3px dashed #3e4c59;background:#eef1f5}.v-none .vmain{color:#323f4b}"
    ".mode{border-left:5px solid var(--blue);background:var(--blue-wash);padding:.5rem .8rem;"
    "margin:.6rem 0}"
    ".mode.warn{border-left-color:#8a5a00;background:#fff5dc;font-weight:600}"
    ".warnings{border-left:5px solid #8a5a00;background:#fffaf0;padding:.3rem .8rem;margin:.6rem 0}"
    ".warnings p{margin:.2rem 0}"
    "dl.facts{display:grid;grid-template-columns:repeat(auto-fit,minmax(15rem,1fr));gap:0 1.5rem;"
    "margin:.5rem 0}"
    "dl.facts div{border-top:1px solid var(--line);padding:.45rem 0}"
    "dl.facts dt{font-size:.82rem;color:var(--muted)}dl.facts dd{margin:0;font-weight:600;"
    "font-variant-numeric:tabular-nums}"
    "dl.facts dd small{display:block;font-weight:400;color:var(--muted)}"
    ".na{color:var(--muted);font-style:italic;font-weight:400}"
    ".note{color:var(--muted);font-size:.9rem}"
    "@media (max-width:40rem){body{padding:.75rem .6rem 2rem}h1{font-size:1.35rem}"
    ".vmain{font-size:1.5rem}th,td{padding:.25rem .45rem}}"
    "@media print{body{max-width:none;padding:0;font-size:10pt}nav{display:none}"
    ".scroll{overflow:visible}table{font-size:9pt;break-inside:avoid}"
    "section{break-inside:auto}h2{break-after:avoid}"
    ".verdict,.mode,.warnings{-webkit-print-color-adjust:exact;print-color-adjust:exact;"
    "break-inside:avoid}a{color:inherit}}";

}  // namespace

Status serialize_inspection_html(const InspectionReportModel& m, std::string& out) {
    std::string o;  // body sections
    std::vector<std::pair<std::string, std::string>> nav;
    const auto open = [&](const char* id, const char* nav_label, const char* title) {
        nav.emplace_back(id, nav_label);
        o += std::string("<section id=\"") + id + "\">\n<h2>" + title + "</h2>\n";
    };
    const auto close = [&o]() { o += "</section>\n\n"; };

    const std::optional<Verdict>& verdict = m.result.decision.verdict;
    const RegistrationReport& r = m.registration;
    const InspectionLedger& L = m.result.population.ledger;

    // ------------------------------------------------------------ summary
    open("summary", "Summary", "Inspection summary");
    {
        const char* cls = "v-none";
        const char* mark = "&ndash;";
        const char* kind = "No inspection verdict";
        const char* meaning =
            "Registration failed, so no inspection verdict was produced. This is not an "
            "inspection FAIL, and no PASS or FAIL can be derived.";
        if (verdict) {
            switch (*verdict) {
                case Verdict::Pass:
                    cls = "v-pass"; mark = "&#10003;"; kind = "Inspection decision";
                    meaning = "Inspection decision: every evaluated point was resolved as within the "
                              "configured tolerance, and the estimated coverage met the configured "
                              "minimum.";
                    break;
                case Verdict::Fail:
                    cls = "v-fail"; mark = "&#10007;"; kind = "Inspection decision";
                    meaning = "Inspection decision: at least one defect region outside the "
                              "configured tolerance was confirmed, with the estimated coverage at or "
                              "above the configured minimum.";
                    break;
                case Verdict::InsufficientCoverage:
                    cls = "v-cov"; mark = "&#9888;"; kind = "No PASS or FAIL decision";
                    meaning = "Coverage of the required surface is insufficient, so neither a PASS "
                              "nor a FAIL is decided. This is not a registration failure and not a "
                              "conformity statement.";
                    break;
                case Verdict::Inconclusive:
                    cls = "v-inc"; mark = "?"; kind = "No PASS or FAIL decision";
                    meaning = "Coverage was sufficient, but some points could not be resolved into a "
                              "confirmed defect region or an in-tolerance result, so neither a PASS "
                              "nor a FAIL is supported.";
                    break;
            }
        }
        o += std::string("<div class=\"verdict ") + cls + "\">\n<p class=\"vkind\">" + kind + "</p>\n";
        if (verdict) {
            o += std::string("<p class=\"vmain\"><span class=\"mark\" aria-hidden=\"true\">") + mark +
                 "</span><span id=\"verdict\">" + html_escape(to_string(*verdict)) + "</span></p>\n";
        } else {
            o += std::string("<p class=\"vmain\"><span class=\"mark\" aria-hidden=\"true\">") + mark +
                 "</span>No verdict produced</p>\n<p>Verdict token: <code class=\"tok\" "
                 "id=\"verdict\">NONE</code></p>\n";
        }
        o += std::string("<p>") + meaning + "</p>\n";
        if (!m.result.decision.reasons.empty() && verdict) {
            o += "<p>Reason:";
            for (const VerdictReason rs : m.result.decision.reasons) {
                o += std::string(" ") + html_escape(reason_label(rs));
            }
            o += "</p>\n";
        }
        o += "</div>\n";

        // Deviation mode banner (SPEC 18.4).
        if (m.has_results) {
            const bool fallback = m.mode_decision.mode == DeviationMode::UnsignedFallback;
            o += std::string("<p class=\"mode") + (fallback ? " warn" : "") +
                 "\">Deviation mode: <strong id=\"deviation-mode\">" +
                 deviation_mode_name(m.mode_decision.mode) + "</strong>" +
                 (fallback ? " &mdash; UNSIGNED FALLBACK: signed deviation is NOT available"
                           : " &mdash; signed deviation is available") +
                 "</p>\n";
        } else {
            o += "<p class=\"mode\">Deviation mode: <strong id=\"deviation-mode\">UNAVAILABLE"
                 "</strong> &mdash; no measurement was made</p>\n";
        }
        if (!m.warnings.empty()) {
            o += "<div class=\"warnings\">\n";
            for (const std::string& w : m.warnings) {
                o += "<p>Warning: " + html_escape(w) + "</p>\n";
            }
            o += "</div>\n";
        }

        // Key figures: display only, no ids (the machine-readable values are in
        // the detail tables below). Every percentage names its denominator.
        o += "<dl class=\"facts\">\n";
        const auto fact = [&o](const char* label, const std::string& dd) {
            o += std::string("<div><dt>") + label + "</dt><dd>" + dd + "</dd></div>\n";
        };
        const std::string na = absent_span(Absent::Unavailable);
        if (m.has_results) {
            fact("Input points", count_str(L.input_points));
            fact("Evaluated points (required region)", count_str(L.evaluated));
            if (L.evaluated > 0) {
                fact("Out of tolerance",
                     count_str(L.out_of_tolerance) + " of " + count_str(L.evaluated) +
                         " evaluated points<small>" +
                         pct_str(static_cast<double>(L.out_of_tolerance) /
                                 static_cast<double>(L.evaluated)) +
                         " of evaluated points</small>");
            } else {
                fact("Out of tolerance", na + "<small>no point was evaluated</small>");
            }
            const CoverageResult& c = m.result.coverage;
            if (c.coverage_fraction) {
                fact("Estimated surface coverage",
                     html_escape(pct_str(*c.coverage_fraction)) + "<small>" +
                         count_str(c.supported_samples) + " of " + count_str(c.samples_in_roi) +
                         " reference samples in the region of interest; configured minimum " +
                         html_escape(pct_str(m.coverage.min_coverage_fraction)) + "</small>");
            } else {
                fact("Estimated surface coverage", na + "<small>" +
                         html_escape(coverage_status_label(c.status)) + "</small>");
            }
            fact("Deviation mode",
                 m.mode_decision.mode == DeviationMode::Signed ? "Signed"
                                                               : "Unsigned fallback");
        } else {
            fact("Input points", na);
            fact("Evaluated points (required region)", na);
            fact("Out of tolerance", na);
            fact("Estimated surface coverage", na);
            fact("Deviation mode", na);
        }
        const std::string outcome_label = humanize(r.component_outcome);
        fact("Registration",
             std::string(r.succeeded ? (r.source == RegistrationSource::SuppliedAlignment
                                            ? "Alignment supplied (not estimated)"
                                            : "Succeeded")
                                     : "Failed") +
                 "<small>" + html_escape(outcome_label.empty() ? r.component_outcome : outcome_label) +
                 "</small>");
        o += "</dl>\n";
        o += "<p class=\"note\">Distances, statistics and percentages on this page are rounded for "
             "display. Tolerance decisions use the unrounded double-precision values; exact "
             "values are in the structured JSON report.</p>\n";
    }
    close();

    // ------------------------------------------------------------ reasons
    o += "<section id=\"reasons\">\n<h2>Verdict reasons</h2>\n<ul>\n";
    for (const VerdictReason rs : m.result.decision.reasons) {
        o += std::string("<li>") + html_escape(reason_label(rs)) + " <code class=\"tok\">" +
             html_escape(to_string(rs)) + "</code></li>\n";
    }
    o += "</ul>\n</section>\n\n";

    // ------------------------------------------------------------ registration
    open("registration", "Registration", "Registration");
    {
        const Absent na_unsel = (r.succeeded || r.source == RegistrationSource::SuppliedAlignment)
                                    ? Absent::NotApplicable
                                    : Absent::Unavailable;
        const Absent na_metric = r.source == RegistrationSource::SuppliedAlignment
                                     ? Absent::NotApplicable
                                     : Absent::Unavailable;
        table_open(o, "Registration status and diagnostics", kKvHead);
        row(o, "Source",
            td_token(registration_source_label(r.source), registration_source_name(r.source),
                     "registration-source"));
        row(o, "Succeeded",
            td_disp(r.succeeded ? "Yes" : "No", r.succeeded ? "true" : "false",
                    "registration-succeeded"));
        row(o, "Component outcome",
            td_token(humanize(r.component_outcome), r.component_outcome, "registration-outcome"));
        row(o, "SPEC 8.5 registration status",
            td_token(r.spec_status ? humanize(*r.spec_status) : std::string(),
                     r.spec_status ? *r.spec_status : std::string(), "registration-spec-status",
                     na_unsel));
        row(o, "Failure category",
            td_token(humanize(r.failure_category), r.failure_category, "registration-category",
                     na_unsel));
        row(o, "Deciding stage outcome", td_text(r.stage_outcome, na_unsel));
        row(o, "Status reason", td_text(r.status_reason, na_unsel));
        row(o, "Failed component", td_text(r.failed_component, na_unsel));
        row(o, "Diagnostic message", td_text(r.message, na_unsel));
        row(o, "Final fitness (dimensionless)",
            td_disp(plain_str(r.final_fitness), num(r.final_fitness), nullptr, na_metric));
        row(o, "Final inlier RMSE (mm)",
            td_disp(mm_str(r.final_inlier_rmse_mm), num(r.final_inlier_rmse_mm), nullptr, na_metric));
        if (m.working_cloud) {
            row(o, "Scan points (original)", td_count(m.working_cloud->original_scan_points, "wc-original"));
            row(o, "Finite points used by registration",
                td_count(m.working_cloud->finite_points_used, "wc-used"));
            row(o, "Non-finite points excluded from the registration copy only",
                td_count(m.working_cloud->excluded_non_finite, "wc-excluded"));
        }
        if (m.support_exclusion) {
            row(o, "Support exclusion (registration only): excluded / downsampled",
                "<td class=\"num\">" + count_str(m.support_exclusion->excluded_count) + " / " +
                    count_str(m.support_exclusion->downsampled_count) + "</td>");
        }
        table_close(o);
        if (m.working_cloud) {
            o += "<p class=\"note\">Working-cloud exclusions are not point-ledger dispositions; every "
                 "original point keeps its ledger disposition.</p>\n";
        }
        if (r.T_scan_to_cad_est) {
            const Eigen::Matrix4d T = r.T_scan_to_cad_est->homogeneous();
            o += "<p>T_scan_to_cad (p_cad = T &middot; p_scan; translation in mm):</p>\n";
            table_open(o, "Homogeneous transform from scan to CAD coordinates",
                       "<thead><tr><th scope=\"col\" colspan=\"3\">Rotation R (dimensionless)</th>"
                       "<th scope=\"col\">Translation t (mm)</th></tr></thead>\n<tbody>\n",
                       "transform");
            bool flagged = false;
            for (int i = 0; i < 4; ++i) {
                o += "<tr>";
                for (int j = 0; j < 4; ++j) {
                    if (i < 3 && j == 3) {
                        o += td_disp(mm_str(T(i, j)), std::string(), nullptr);
                    } else {
                        o += rot_cell(T(i, j), flagged);
                    }
                }
                o += "</tr>\n";
            }
            table_close(o);
            o += "<p class=\"note\">Rotation entries are shown to six decimals";
            if (flagged) {
                o += "; entries shown as &asymp;0 have a magnitude below 5e-7 and are not exactly "
                     "zero (the exact value is in the cell title)";
            }
            o += ". The last row is the homogeneous row.</p>\n";
        } else {
            o += "<p class=\"na\">No transform is available.</p>\n";
        }
        if (r.source == RegistrationSource::SuppliedAlignment) {
            o += "<p class=\"note\">The alignment was supplied, not estimated; this report says "
                 "nothing about registration quality.</p>\n";
        }
    }
    close();

    // ------------------------------------------------------------ tolerance
    open("tolerance", "Tolerance", "Configured tolerance and region");
    table_open(o, "Configured tolerance limits and region of interest", kKvHead);
    row(o, "Lower limit t_minus (mm)", td_exact(num(m.band.t_minus_mm()), "mm", "tol-t-minus"));
    row(o, "Upper limit t_plus (mm)", td_exact(num(m.band.t_plus_mm()), "mm", "tol-t-plus"));
    row(o, "Region of interest",
        m.region ? "<td>min (" + html_escape(vec_exact(m.region->min_mm())) + ") mm; max (" +
                       html_escape(vec_exact(m.region->max_mm())) + ") mm</td>"
                 : std::string("<td>none: the whole CAD surface is required</td>"));
    table_close(o);
    o += "<p class=\"note\">Limits are inclusive and compared exactly; no guard band or "
         "measurement uncertainty is applied.</p>\n";
    close();

    if (m.has_results) {
        const ToleranceLedger& T = m.tolerance_ledger;
        // -------------------------------------------------------- accounting
        open("accounting", "Point accounting", "Point accounting");
        table_open(o, "Point ledger", "<thead><tr><th scope=\"col\">Population</th>"
                                      "<th scope=\"col\">Points</th></tr></thead>\n<tbody>\n");
        row(o, "Input points", td_count(L.input_points, "ledger-input"));
        row(o, "Excluded: non-finite", td_count(L.excluded_non_finite, "ledger-excluded-non-finite"));
        row(o, "Excluded: outside ROI", td_count(L.excluded_outside_roi, "ledger-excluded-outside-roi"));
        row(o, "Evaluated (required region)", td_count(L.evaluated, "ledger-evaluated"));
        row(o, "of which in tolerance", td_count(L.in_tolerance, "eval-in-tolerance"), true);
        row(o, "of which out of tolerance", td_count(L.out_of_tolerance, "eval-out-of-tolerance"), true);
        row(o, "of which indeterminate", td_count(L.indeterminate, "eval-indeterminate"), true);
        row(o, "of which query failed", td_count(L.query_failed, "eval-query-failed"), true);
        row(o, "Valid measurements outside ROI (retained, not in verdict)",
            td_count(L.outside_roi_in_tolerance + L.outside_roi_out_of_tolerance +
                         L.outside_roi_indeterminate,
                     "outside-roi-valid"));
        table_close(o);
        o += "<h3>Tolerance classification (before ROI exclusion)</h3>\n";
        table_open(o, "Tolerance classification before ROI exclusion",
                   "<thead><tr><th scope=\"col\">Population</th><th scope=\"col\">Points</th>"
                   "</tr></thead>\n<tbody>\n");
        row(o, "Valid measurements", td_count(T.measured, "cls-valid"));
        row(o, "Classified", td_count(T.classified, "cls-classified"));
        row(o, "In tolerance", td_count(T.in_tolerance, "cls-in-tolerance"));
        row(o, "Out of tolerance", td_count(T.out_of_tolerance, "cls-out-of-tolerance"));
        row(o, "Indeterminate", td_count(T.indeterminate, "cls-indeterminate"));
        row(o, "Query failed", td_count(T.query_failed, "cls-query-failed"));
        row(o, "Out-of-tolerance fraction (out of tolerance / classified)",
            m.out_of_tolerance_fraction
                ? td_disp(pct_str(*m.out_of_tolerance_fraction), num(m.out_of_tolerance_fraction),
                          "cls-fraction")
                : td_absent(Absent::Unavailable, "cls-fraction"));
        table_close(o);
        o += "<p class=\"note\">The fraction describes classified scan points only (denominator: "
             "classified points before ROI exclusion); it is not a fraction of defective surface "
             "area.</p>\n";
        close();

        // -------------------------------------------------------- coverage
        const CoverageResult& c = m.result.coverage;
        open("coverage", "Coverage", "Estimated coverage");
        table_open(o, "Estimated surface coverage", kKvHead);
        row(o, "Estimated coverage (supported / reference samples in the region of interest)",
            c.coverage_fraction
                ? td_disp(pct_str(*c.coverage_fraction), num(c.coverage_fraction), "coverage-fraction")
                : td_absent(Absent::Unavailable, "coverage-fraction"));
        row(o, "Status",
            td_token(coverage_status_label(c.status), coverage_status_name(c.status),
                     "coverage-status"));
        row(o, "Minimum coverage fraction",
            "<td class=\"num\">" + html_escape(num(m.coverage.min_coverage_fraction)) + " (" +
                html_escape(pct_str(m.coverage.min_coverage_fraction)) + ")</td>");
        row(o, "Reference samples drawn", td_count(c.reference_samples, "coverage-reference-samples"));
        row(o, "Reference samples in ROI", td_count(c.samples_in_roi, "coverage-samples-in-roi"));
        row(o, "Supported samples", td_count(c.supported_samples, "coverage-supported"));
        row(o, "Unobserved samples", td_count(c.unobserved.size(), "coverage-unobserved"));
        row(o, "Support points", td_count(c.support_points, "coverage-support-points"));
        row(o, "Support radius (mm)", td_exact(num(m.coverage.support_radius_mm), "mm", nullptr));
        row(o, "Minimum support points per sample", td_count(m.coverage.min_support_points));
        row(o, "Reference sample seed",
            td_exact(std::to_string(m.coverage.sampling_seed), nullptr, nullptr));
        table_close(o);
        o += "<p class=\"note\">A sampling-based correspondence-support estimate. It is not "
             "verified scanner visibility and not a guarantee of complete physical surface "
             "coverage.</p>\n";
        close();

        // -------------------------------------------------------- statistics
        const DeviationStatisticsSummary& st = m.statistics;
        open("statistics", "Statistics", "Deviation statistics (pre-ROI)");
        o += "<p class=\"note\">Computed over all valid measurements before ROI exclusion; "
             "descriptive only.";
        if (m.result.decision.verdict == Verdict::InsufficientCoverage) {
            o += " <strong>Not representative: coverage is insufficient.</strong>";
        }
        o += "</p>\n";
        table_open(o, "Deviation statistics by population",
                   "<thead><tr><th scope=\"col\">Population</th><th scope=\"col\">N</th>"
                   "<th scope=\"col\">Mean signed (mm)</th><th scope=\"col\">Mean abs (mm)</th>"
                   "<th scope=\"col\">Std dev (mm)</th><th scope=\"col\">RMS (mm)</th>"
                   "<th scope=\"col\">Max abs (mm)</th><th scope=\"col\">P95 abs (mm)</th></tr>"
                   "</thead>\n<tbody>\n");
        const auto stat_row = [&o](const DeviationStatistics& s, const char* id) {
            o += std::string("<tr><th scope=\"row\">") + population_label(s.population) +
                 " <code class=\"tok\">" + population_name(s.population) + "</code></th>";
            o += td_count(s.count, id);
            const Absent signed_na = s.count > 0 ? Absent::NotApplicable : Absent::Unavailable;
            o += td_disp(mm_str(s.mean_signed_mm, true), std::string(), nullptr, signed_na);
            o += td_disp(mm_str(s.mean_abs_mm), std::string(), nullptr);
            o += td_disp(mm_str(s.std_dev_mm), std::string(), nullptr);
            o += td_disp(mm_str(s.rms_mm), std::string(), nullptr);
            o += td_disp(mm_str(s.max_abs_mm), std::string(), nullptr);
            o += td_disp(mm_str(s.p95_abs_mm), std::string(), nullptr);
            o += "</tr>\n";
        };
        stat_row(st.unsigned_magnitude, "stat-unsigned-count");
        if (st.signed_determined) {
            stat_row(*st.signed_determined, "stat-signed-count");
        }
        stat_row(st.normal_projected_magnitude, "stat-np-magnitude-count");
        stat_row(st.normal_projected_directional, "stat-np-directional-count");
        table_close(o);
        close();

        // -------------------------------------------------------- defects
        const DefectRegionAnalysis& d = m.result.defects;
        open("defects", "Defect regions", "Defect regions");
        table_open(o, "Defect grouping and exceedance counts", kKvHead);
        row(o, "Cluster radius (mm)", td_exact(num(m.grouping.cluster_radius_mm), "mm", nullptr));
        row(o, "Minimum points per region", td_count(m.grouping.min_region_points));
        row(o, "Accepted regions", td_count(d.regions.size(), "regions-count"));
        row(o, "Points in accepted regions", td_count(d.points_in_regions, "regions-points"));
        row(o, "Isolated exceedances (1 point)", td_count(d.isolated_point_indices.size(), "isolated-count"));
        row(o, "Undersupported exceedances (2 or more points)",
            td_count(d.undersupported_point_indices.size(), "undersupported-count"));
        row(o, "Indeterminate measurements", td_count(L.indeterminate, "unresolved-indeterminate"));
        row(o, "Query-failed measurements", td_count(L.query_failed, "unresolved-query-failed"));
        table_close(o);
        if (d.regions.empty()) {
            o += "<p>No defect region was accepted.</p>\n";
        } else {
            table_open(o, "Accepted defect regions",
                       "<thead><tr><th scope=\"col\">Region</th><th scope=\"col\">Points</th>"
                       "<th scope=\"col\">Direction</th><th scope=\"col\">Centroid on CAD (mm)</th>"
                       "<th scope=\"col\">Bounding box min (mm)</th>"
                       "<th scope=\"col\">Bounding box max (mm)</th>"
                       "<th scope=\"col\">Peak |deviation| (mm)</th>"
                       "<th scope=\"col\">Mean |deviation| (mm)</th></tr></thead>\n<tbody>\n",
                       "region-table");
            for (const DefectRegion& g : d.regions) {
                o += "<tr><th scope=\"row\">" + std::to_string(g.region_id) + "</th>";
                o += td_count(g.point_count);
                o += std::string("<td>") + direction_label(g.direction) + " <code class=\"tok\">" +
                     region_direction_name(g.direction) + "</code></td>";
                o += td_disp(vec_mm(g.centroid_cad_mm), std::string(), nullptr);
                o += td_disp(vec_mm(g.bbox_min_cad_mm), std::string(), nullptr);
                o += td_disp(vec_mm(g.bbox_max_cad_mm), std::string(), nullptr);
                o += td_disp(mm_str(g.peak_abs_deviation_mm), std::string(), nullptr);
                o += td_disp(mm_str(g.mean_abs_deviation_mm), std::string(), nullptr);
                o += "</tr>\n";
            }
            table_close(o);
        }
        o += "<p class=\"note\">Regions group measurements by proximity; no physical defect area "
             "is estimated.</p>\n";
        close();

        // -------------------------------------------------------- heatmap
        open("heatmap", "Heatmap", "Heatmap");
        o += "<p>Color map ";
        o += html_escape(heatmap_color_map_name(m.heatmap.color_map)) +
             ", display range &plusmn;/0&ndash;" + html_escape(num(m.heatmap.range_mm)) +
             "&nbsp;mm. The display range is a visualization setting and is not the manufacturing "
             "tolerance. Vertices: <span>" + count_str(m.heatmap.vertices) +
             "</span><span hidden id=\"heatmap-vertices\">" + std::to_string(m.heatmap.vertices) +
             "</span>; omitted outside ROI: " + count_str(m.heatmap.omitted_outside_roi) +
             "; omitted non-finite: " +
             count_str(m.heatmap.omitted_non_finite_scan + m.heatmap.omitted_non_finite_aligned) +
             ".</p>\n";
        if (!m.heatmap_available) {
            o += "<p class=\"na\" id=\"heatmap-unavailable\">The PLY heatmap is unavailable: "
                 "no point is eligible for it (NO_ELIGIBLE_HEATMAP_VERTICES).</p>\n";
        }
        close();
    } else {
        open("unavailable", "Results", "Inspection results");
        o += "<p class=\"na\">Point accounting, deviation statistics, coverage and defect regions "
             "are unavailable because registration failed.</p>\n";
        close();
    }

    // ------------------------------------------------------------ outliers
    open("outliers", "Outlier diagnostics", "Outlier diagnostics (non-authoritative)");
    switch (m.outlier_status) {
        case OutlierDiagnosticsStatus::NotConfigured:
            o += "<p>Status: <strong>Not configured</strong></p>\n"
                 "<p class=\"na\" id=\"outlier-status\">NOT_CONFIGURED: no diagnostic radius was "
                 "configured.</p>\n";
            break;
        case OutlierDiagnosticsStatus::UnavailableRegistrationFailed:
            o += "<p>Status: <strong>Unavailable</strong></p>\n"
                 "<p class=\"na\" id=\"outlier-status\">UNAVAILABLE_REGISTRATION_FAILED: no "
                 "measurement exists.</p>\n";
            break;
        case OutlierDiagnosticsStatus::Computed: {
            const OutlierDiagnostics& od = *m.outlier;
            o += "<p>Status: <strong>Computed</strong></p>\n"
                 "<p id=\"outlier-status\">COMPUTED. Diagnostic only: no point is removed, "
                 "reclassified or repaired, and the ledger, statistics, tolerance, defects, "
                 "coverage and verdict do not depend on it. Beyond-radius points are suspected "
                 "outliers, not confirmed spurious measurements.</p>\n";
            table_open(o, "Outlier diagnostics", kKvHead);
            row(o, "Radius (mm), unsigned distance, strict comparison",
                td_exact(num(od.radius_mm), "mm", nullptr));
            row(o, "Evaluated points with a valid measurement",
                td_count(od.evaluated_valid, "outlier-denominator"));
            row(o, "Query failed (not in the distribution)", td_count(od.query_failed));
            row(o, "Beyond radius", td_count(od.beyond_count, "outlier-beyond"));
            row(o, "Beyond fraction (beyond radius / evaluated points with a valid measurement)",
                td_disp(pct_str(od.beyond_fraction), std::string(), nullptr));
            row(o, "Beyond distance min / median / p95 / max (mm)",
                "<td class=\"num\">" + html_escape(or_unavailable(mm_str(od.min_mm)) + " / " +
                                                  or_unavailable(mm_str(od.median_mm)) + " / " +
                                                  or_unavailable(mm_str(od.p95_mm)) + " / " +
                                                  or_unavailable(mm_str(od.max_mm))) + "</td>");
            row(o, "Beyond by tolerance state (in / out / indeterminate)",
                "<td class=\"num\">" + count_str(od.beyond_in_tolerance) + " / " +
                    count_str(od.beyond_out_of_tolerance) + " / " +
                    count_str(od.beyond_indeterminate) + "</td>");
            row(o, "Beyond by membership (accepted algorithmic region / unsupported / none)",
                "<td class=\"num\">" + count_str(od.beyond_in_accepted_regions) + " / " +
                    count_str(od.beyond_in_unsupported_exceedances) + " / " +
                    count_str(od.beyond_in_no_region) + "</td>");
            table_close(o);
            break;
        }
    }
    close();

    // ------------------------------------------------------------ artifacts
    open("artifacts", "Artifacts", "Artifacts");
    o += "<p class=\"note\">This report summarises one inspection run. The files below are separate "
         "artifacts; they are not contained in this page.</p>\n";
    table_open(o, "Artifacts of this run",
               "<thead><tr><th scope=\"col\">Artifact</th><th scope=\"col\">File</th>"
               "<th scope=\"col\">Purpose</th></tr></thead>\n<tbody>\n");
    const auto link_row = [&o](const char* label, const std::string& name, const char* id,
                               const char* purpose) {
        o += std::string("<tr><th scope=\"row\">") + label + "</th><td><a id=\"" + id +
             "\" href=\"" + html_escape(name) + "\">" + html_escape(name) + "</a></td><td>" +
             purpose + "</td></tr>\n";
    };
    const auto missing_row = [&o](const char* label, const char* html_cell) {
        o += std::string("<tr><th scope=\"row\">") + label + "</th>" + html_cell + "</tr>\n";
    };
    if (m.has_results) {
        link_row("Per-point deviations (CSV)", m.artifacts.csv, "link-csv",
                 "One row per input point with its disposition and deviation measurements.");
        if (m.heatmap_available) {
            link_row("Colored heatmap (PLY)", m.artifacts.ply, "link-ply",
                     "Colored point cloud of the deviation for visual review in a 3D viewer; its "
                     "display range is not the tolerance.");
        } else {
            missing_row("Colored heatmap (PLY)",
                        "<td colspan=\"2\"><span class=\"na\" id=\"ply-unavailable\">not produced "
                        "(no eligible heatmap vertex)</span></td>");
        }
    } else {
        missing_row("CSV and heatmap",
                    "<td colspan=\"2\"><span class=\"na\">not produced (registration failed)"
                    "</span></td>");
    }
    if (m.manifest_text) {
        link_row("Run manifest (JSON)", m.artifacts.manifest, "link-manifest",
                 "Provenance of the run: input identities, parameters and versions.");
    }
    link_row("Structured report (JSON, completion marker)", m.artifacts.json, "link-json",
             "Machine-readable results of this run; written last, so its presence marks the "
             "artifact set as complete.");
    table_close(o);
    close();

    // ------------------------------------------------------------ limitations
    open("limitations", "Limitations", "Limitations");
    o += "<ul>\n";
    for (const std::string& l : limitations(m)) {
        o += "<li>" + html_escape(l) + "</li>\n";
    }
    o += "<li>Outlier diagnostics, when configured, are non-authoritative and cannot confirm a "
         "measurement as spurious.</li>\n";
    o += "</ul>\n";
    close();

    // ------------------------------------------------------------ provenance
    open("provenance", "Inputs and versions", "Inputs, parameters and versions");
    if (m.inputs) {
        table_open(o, "Input files",
                   "<thead><tr><th scope=\"col\">Input</th><th scope=\"col\">File</th>"
                   "<th scope=\"col\">Size (bytes)</th><th scope=\"col\">SHA-256</th></tr></thead>\n"
                   "<tbody>\n",
                   "inputs");
        const std::array<std::pair<const char*, const InputFileRecord*>, 3> files = {
            {{"CAD", &m.inputs->cad}, {"Scan", &m.inputs->scan}, {"Configuration", &m.inputs->config}}};
        for (const auto& pr : files) {
            o += std::string("<tr><th scope=\"row\">") + pr.first + "</th>";
            o += td_text(pr.second->file_name);
            o += td_count(static_cast<std::size_t>(pr.second->size_bytes));
            o += "<td><code class=\"tok\">" + html_escape(pr.second->sha256) + "</code></td></tr>\n";
        }
        table_close(o);
    } else {
        o += "<p class=\"na\">Input file identities are not available for this run.</p>\n";
    }
    if (m.versions) {
        o += "<p>Versions: project " + html_escape(m.versions->project) + "; Open3D " +
             html_escape(m.versions->open3d) + "; Eigen " + html_escape(m.versions->eigen) +
             ".</p>\n";
    }
    if (m.parameters) {
        o += "<p>Effective parameters: " + count_str(m.parameters->size()) +
             " entries, listed in result.json.</p>\n";
    }
    if (m.cad_validation) {
        const MeshValidationReport& v = m.cad_validation->validation;
        o += "<p id=\"cad-validation\">CAD validation: " + count_str(v.vertex_count) +
             " vertices, " + count_str(v.triangle_count) + " triangles; watertight " +
             (v.watertight ? "yes" : "no") + "; orientation consistent " +
             (v.orientation_consistent ? "yes" : "no") + "; shells " +
             count_str(v.component_count) + "; signed-distance eligible " +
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
    close();

    // ------------------------------------------------------------ assemble
    std::string h;
    h += "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n";
    h += "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n";
    h += "<title>Inspection report: " + html_escape(m.id.component_id) + "</title>\n";
    h += std::string("<style>") + kCss + "</style>\n</head>\n<body>\n";
    h += "<header>\n<h1>Scan-to-CAD inspection report</h1>\n";
    h += "<p class=\"ident\">Component <strong id=\"component-id\">" + html_escape(m.id.component_id) +
         "</strong>; scan <span id=\"scan-id\">" + html_escape(m.id.scan_id) + "</span>; CAD "
         "<span id=\"cad-id\">" + html_escape(m.id.cad_id) + "</span>. Units: millimetres.</p>\n";
    h += "<nav aria-label=\"Report sections\">\n<ul>\n";
    for (const auto& n : nav) {
        h += "<li><a href=\"#" + n.first + "\">" + n.second + "</a></li>\n";
    }
    h += "</ul>\n</nav>\n</header>\n<main>\n";
    h += o;
    h += "</main>\n</body>\n</html>\n";
    out = std::move(h);
    return Status::ok();
}

}  // namespace scan_to_cad
