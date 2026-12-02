#ifndef SCAN_TO_CAD_REPORT_INSPECTION_REPORT_HPP
#define SCAN_TO_CAD_REPORT_INSPECTION_REPORT_HPP

// Validated inspection report model and its JSON and HTML serializations
// (SPEC §5.1, §9.5, §11.4, §17, §18.1, §18.4). The report module includes no
// `sim` header, reads no simulator-owned file and never receives ground truth
// (SPEC §10.4). Millimetres, double precision.
//
// One model, three artifacts
// --------------------------
// build_inspection_report_model() validates the inputs ONCE and builds
// everything the artifacts show: the CSV text, the colored heatmap point cloud
// and its summary, the deviation statistics and the inspection result. The
// JSON and HTML serializers are pure functions of the model, so the artifacts
// cannot disagree on classifications, ROI dispositions, counts, regions,
// coverage or verdict. The serializers perform no validation loops of their own.
//
// Validation (all must pass; the model is left unchanged on error)
//   * artifact names: plain, distinct, safe (see below);
//   * configuration echo (tolerance band, defect grouping, coverage, heatmap
//     range) is set and in range, also for a failed registration;
//   * registration descriptor consistent with the gate: a successful
//     registration supplies the measurement inputs, the classification and
//     the inspection result and its transform equals the export transform
//     bitwise; a failed registration supplies none of them and no transform
//     or metrics;
//   * the deviation export input (records, scan, transform, mesh);
//   * the supplied InspectionResult equals the result recomputed by the
//     supported entry point run_inspection(), which first verifies the
//     classification against the measurements by recomputation
//     (verify_tolerance_classification). Stored counts alone are never trusted;
//   * the export context built from them (population recomputed and compared);
//   * the accounting identities across CSV rows, heatmap summary and ledger.
//
// Registration. `source` distinguishes an AUTOMATIC registration from a
// SUPPLIED_ALIGNMENT (controlled validation with a known transform, which says
// nothing about registration quality). SPEC §8.5 statuses cannot be mapped
// from the component outcomes yet, so the report carries the component
// outcome and `spec_status` is null (no mapping is invented). A failed
// registration yields verdict null, no transform, no deviation, coverage or
// defect result; the configured tolerance and ROI are still reported.
//
// Artifact names. Each name is 1..128 characters of [A-Za-z0-9._-], does not
// start with '.', ends in the extension of its kind (.csv, .ply, .html,
// .json, case-insensitive) and is distinct (case-insensitive) from the others.
// After a failed registration only the HTML and JSON names are used (CSV and
// PLY are not produced) and the other two are ignored.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "cad/mesh_validation.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "deviation/deviation_statistics.hpp"
#include "inspection/inspection_verdict.hpp"
#include "inspection/outlier_diagnostics.hpp"
#include "io/ply_writer.hpp"
#include "report/deviation_export.hpp"
#include "report/deviation_heatmap.hpp"

namespace scan_to_cad {

enum class RegistrationSource { Automatic, SuppliedAlignment };

struct RegistrationReport {
    bool succeeded = false;  // must equal the inspection gate
    RegistrationSource source = RegistrationSource::Automatic;
    // Name of the component outcome (for example "Success",
    // "GlobalRegistrationFailed"); required for AUTOMATIC. Not a SPEC §8.5 status.
    std::string component_outcome;
    std::string failed_component;  // empty iff succeeded
    std::string message;           // diagnostic text of the failing stage, if any
    // Present iff succeeded; must equal the transform of the export input.
    std::optional<RigidTransform> T_scan_to_cad_est;
    // Final assessment metrics, only for a successful AUTOMATIC registration.
    std::optional<double> final_fitness;
    std::optional<double> final_inlier_rmse_mm;

    // SPEC §8.5 classification (registration/registration_status.hpp), filled
    // by the caller as plain text because the report module does not depend on
    // `registration`. All empty/absent for a supplied alignment and for callers
    // that do not classify. `spec_status` is null for an unmapped failure.
    std::string failure_category;               // e.g. "SPEC_STATUS_FAILURE"; empty: not provided
    std::optional<std::string> spec_status;     // "SUCCESS", "NO_RANSAC_CONSENSUS", ...
    std::string stage_outcome;                  // exact outcome of the deciding stage
    std::string status_reason;                  // explicit reason
    // Registration details (automatic registration only).
    std::optional<std::size_t> icp_iterations;
    std::optional<double> coarse_inlier_rmse_mm;
};

// Registration working cloud (SPEC §8.1, §11.2): registration-only copy of the
// scan. It is NOT a ledger disposition. original = used + excluded_non_finite.
struct WorkingCloudAccounting {
    std::size_t original_scan_points = 0;
    std::size_t finite_points_used = 0;
    std::size_t excluded_non_finite = 0;
};

// Optional registration-only support exclusion (SPEC §8.1), reported only when
// the configuration enabled it.
struct SupportExclusionReport {
    std::size_t downsampled_count = 0;
    std::size_t excluded_count = 0;
    std::size_t retained_count = 0;
    double exclusion_fraction = 0.0;
    double cap = 0.0;
    std::size_t passes = 0;
};

// Identity of one input file (SPEC §18.1 `input`).
struct InputFileRecord {
    std::string file_name;
    std::uint64_t size_bytes = 0;
    std::string sha256;
};

struct InputProvenance {
    InputFileRecord cad;
    InputFileRecord scan;
    InputFileRecord config;
};

struct VersionInfo {
    std::string project;
    std::string open3d;
    std::string eigen;
};

// Effective parameter (SPEC §18.1 `parameters`): a dotted name and a value.
struct ParameterEntry {
    std::string name;
    std::variant<double, std::uint64_t, bool, std::string> value;
};

// Result of the one-sided unit plausibility check (SPEC §17).
struct UnitCheckReport {
    std::string declared_cad_unit;
    std::string declared_scan_unit;
    std::optional<double> cad_bbox_diagonal_mm;
    std::optional<double> scan_bbox_diagonal_mm;
    std::optional<double> extent_ratio;
    double upper_bound = 0.0;  // sqrt(3)
    bool suspected_mismatch = false;
    std::string action;  // "WARN" or "ABORT"
    std::string status;  // "EVALUATED" or "NOT_AVAILABLE" (reason in `note`)
    std::string note;
};

// CAD facts (SPEC §7, §18.1 `cad_validation`); independent of registration.
struct CadValidationInfo {
    MeshValidationReport validation;
    DeviationModeDecision decision;
};

enum class OutlierDiagnosticsStatus { NotConfigured, Computed, UnavailableRegistrationFailed };

struct ReportIdentity {
    std::string component_id;
    std::string scan_id;
    std::string cad_id;
};

struct ArtifactNames {
    std::string csv;
    std::string ply;
    std::string html;
    std::string json;
    // Inspection manifest (SPEC §18.5). Published only when the model carries
    // manifest text.
    std::string manifest = "manifest.json";
};

// Safe plain artifact name of the given kind ("csv", "ply", "html", "json").
[[nodiscard]] Status validate_artifact_name(const std::string& name, const char* extension);

struct InspectionReportInput {
    ReportIdentity id;
    RegistrationReport registration;
    // Configuration (always required, also after a registration failure).
    ToleranceBand band;
    std::optional<InspectionRegion> region;
    DefectGroupingParameters grouping;
    CoverageParameters coverage;
    HeatmapConfig heatmap;
    ArtifactNames artifacts;
    // Successful registration only; null after a failure. The `inspection`
    // member of *export_input is ignored: the context is built from
    // `classification` and `result`.
    const DeviationExportInput* export_input = nullptr;
    const ToleranceClassificationResult* classification = nullptr;
    const InspectionResult* result = nullptr;

    // Optional provenance and metadata. Absent members are reported as
    // unavailable (null); nothing is fabricated for callers without
    // file-backed inputs (controlled validation, demonstrations).
    std::optional<InputProvenance> inputs;
    std::optional<CadValidationInfo> cad_validation;
    std::optional<VersionInfo> versions;
    std::optional<std::vector<ParameterEntry>> parameters;
    std::optional<WorkingCloudAccounting> working_cloud;
    std::optional<SupportExclusionReport> support_exclusion;
    std::optional<UnitCheckReport> unit_check;
    // Outlier diagnostics (SPEC §11.5). `outlier_radius_mm` is the configured
    // radius (absent: NOT_CONFIGURED). Non-authoritative; never read by the
    // inspection. `outlier_result` must be set iff the radius is set and the
    // registration succeeded.
    std::optional<double> outlier_radius_mm;
    const OutlierDiagnostics* outlier_result = nullptr;
};

struct InspectionReportModel {
    ReportIdentity id;
    RegistrationReport registration;
    ToleranceBand band;
    std::optional<InspectionRegion> region;
    DefectGroupingParameters grouping;
    CoverageParameters coverage;
    HeatmapConfig heatmap_config;
    ArtifactNames artifacts;
    bool has_results = false;  // false after a registration failure

    // Verdict decision (registration_failure_decision() after a failure).
    InspectionResult result;

    // Results below are meaningful only when has_results.
    PointSource point_source = PointSource::Real;
    std::uint64_t mesh_fingerprint = 0;
    DeviationModeDecision mode_decision;
    ToleranceLedger tolerance_ledger;  // pre-ROI
    std::optional<double> out_of_tolerance_fraction;
    DeviationStatisticsSummary statistics;  // pre-ROI
    std::string csv_text;
    std::size_t csv_rows = 0;
    PointCloud heatmap_vertices;
    std::vector<Rgb8> heatmap_colors;
    HeatmapSummary heatmap;
    // False when the inspection has no eligible heatmap vertex (for example
    // every point excluded): the PLY is then intentionally not produced and
    // every artifact reference says so. The summary keeps the full accounting.
    bool heatmap_available = false;

    std::optional<InputProvenance> inputs;
    std::optional<CadValidationInfo> cad_validation;
    std::optional<VersionInfo> versions;
    std::optional<std::vector<ParameterEntry>> parameters;
    std::optional<WorkingCloudAccounting> working_cloud;
    std::optional<SupportExclusionReport> support_exclusion;
    std::optional<UnitCheckReport> unit_check;
    OutlierDiagnosticsStatus outlier_status = OutlierDiagnosticsStatus::NotConfigured;
    std::optional<double> outlier_radius_mm;
    std::optional<OutlierDiagnostics> outlier;

    // Serialized manifest.json (SPEC §18.5), set by the caller after the model
    // is built. Present: it is validated by the publisher and published before
    // result.json. Absent: no manifest is published (no provenance fabricated).
    std::optional<std::string> manifest_text;

    std::vector<std::string> warnings;
};

[[nodiscard]] Status build_inspection_report_model(const InspectionReportInput& input,
                                                   InspectionReportModel& out);

// Deterministic result.json (schema_version 1). Fails on a non-finite number
// or invalid UTF-8; `out` is unchanged on error.
[[nodiscard]] Status serialize_inspection_json(const InspectionReportModel& model,
                                               std::string& out);

// Standalone report.html: semantic HTML, inline CSS, no script, no external
// resource. All externally supplied text is escaped.
[[nodiscard]] Status serialize_inspection_html(const InspectionReportModel& model,
                                               std::string& out);

// Escapes & < > " ' for HTML text and attribute values.
[[nodiscard]] std::string html_escape(const std::string& text);

[[nodiscard]] const char* deviation_mode_name(DeviationMode mode);
[[nodiscard]] const char* region_direction_name(RegionDirection d);
[[nodiscard]] const char* coverage_status_name(CoverageStatus s);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_INSPECTION_REPORT_HPP
