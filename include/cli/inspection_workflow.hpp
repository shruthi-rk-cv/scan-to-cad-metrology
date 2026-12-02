#ifndef SCAN_TO_CAD_CLI_INSPECTION_WORKFLOW_HPP
#define SCAN_TO_CAD_CLI_INSPECTION_WORKFLOW_HPP

// Reusable inspection workflow (SPEC §3.1, §6.9, §8.5, §9, §11, §18). It
// composes the existing production components and contains no algorithm of
// its own:
//
//   CAD reference  load_cad_reference: STL load, mesh validation, distance
//                  index, pseudonormals (only when outward orientation is
//                  established) and deviation-mode selection (SPEC §7).
//                  Ineligibility for SIGNED mode is not an error: the mode is
//                  the explicitly labelled UNSIGNED_FALLBACK with its reasons.
//   Inspection     run_inspection_workflow: automatic registration, unsigned
//                  and signed deviation, tolerance classification, defect
//                  grouping, coverage, verdict and the validated report model.
//                  A registration failure yields the failure model (verdict
//                  null, no measurement); no alignment is supplied or
//                  substituted.
//
// The workflow is independent of argument parsing, of `sim`, of the
// validation modules and of any ground truth (SPEC §10.4). Registration
// parameters are explicit input (SPEC §8.5); the workflow holds no default and
// no policy. The demonstration policies stay with their callers.
//
// Registration working cloud (SPEC §8.1, §11.2). The registration stage
// rejects non-finite coordinates. The workflow therefore passes it a
// registration-only copy that holds the finite scan points in their original
// order. The original scan, its point count and its point indices are the
// input of the deviation, classification, inspection and report stages, so the
// ledger of SPEC §11 accounts for every input point. The number of scan points
// excluded from the registration copy is reported in the outcome and, when
// positive, as a report warning. It is not a ledger disposition. An empty
// finite population is passed to registration as an empty cloud and yields the
// existing InvalidInput failure; it never yields a successful inspection.
//
// The numerical coordinate scale of SPEC §8.3 (kabsch.coordinate_scale_mm of
// the global and ICP stages) is derived here from the registration inputs
// (largest finite coordinate magnitude of the registration scan and the CAD
// reference cloud) and overwrites the value in `params`.

#include <cstddef>
#include <optional>
#include <string>

#include "adapters/mesh_distance_query.hpp"
#include "cad/mesh_pseudonormals.hpp"
#include "cad/mesh_validation.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/defect_regions.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/surface_coverage.hpp"
#include "inspection/tolerance_band.hpp"
#include "registration/auto_registration.hpp"
#include "registration/registration_status.hpp"
#include "report/deviation_export.hpp"
#include "report/deviation_heatmap.hpp"
#include "report/inspection_report.hpp"

namespace scan_to_cad {

// Owned CAD reference of one inspection.
struct CadReference {
    TriangleMesh mesh;
    MeshDistanceIndex index;
    MeshPseudonormals pseudonormals;
    DeviationModeDecision decision;
    MeshValidationReport validation;  // retained for the cad_validation block (SPEC §18.1)
};

// Loads and validates the STL (declared unit converted to mm), builds the
// distance index (single-threaded, SPEC §14) and pseudonormals and selects the
// deviation mode. Errors: any load, validation or index failure; `out` is
// unspecified on error.
[[nodiscard]] Status load_cad_reference(const std::string& path, LengthUnit declared_unit,
                                        CadReference& out);

// Non-owning view of the parts of a CAD reference that the measurement chain
// reads. The members refer to objects that must outlive the view.
struct CadReferenceView {
    const TriangleMesh& mesh;
    const MeshDistanceIndex& index;
    const MeshPseudonormals& pseudonormals;
    const DeviationModeDecision& decision;
    // Optional CAD validation evidence for the report's cad_validation block
    // (SPEC §18.1). Null for callers without it: the block is then reported
    // as unavailable, never fabricated.
    const MeshValidationReport* validation = nullptr;
};

[[nodiscard]] inline CadReferenceView view_of(const CadReference& c) {
    return CadReferenceView{c.mesh, c.index, c.pseudonormals, c.decision, &c.validation};
}

// Everything of an inspection except the registration parameters.
struct InspectionSettings {
    ReportIdentity id;
    PointSource point_source = PointSource::Real;  // declared by the caller, never inferred
    ToleranceBand band;
    std::optional<InspectionRegion> region;
    DefectGroupingParameters grouping;
    CoverageParameters coverage;
    HeatmapConfig heatmap;
    ArtifactNames artifacts;
    // Optional report metadata (absent: reported as unavailable; nothing is
    // fabricated for callers without file-backed inputs).
    std::optional<InputProvenance> inputs;
    std::optional<VersionInfo> versions;
    std::optional<std::vector<ParameterEntry>> parameters;
    std::optional<UnitCheckReport> unit_check;
    // Optional outlier diagnostics (SPEC §11.5): the configured radius.
    std::optional<double> outlier_radius_mm;
    // Report warnings determined before the workflow (for example the unit check).
    std::vector<std::string> warnings;
    // Set by run_inspection_workflow from the registration working cloud.
    std::optional<WorkingCloudAccounting> working_cloud;
    std::optional<SupportExclusionReport> support_exclusion;
};

// Measurement and inspection chain for one alignment, or the failure model when
// `T` is null (`registration` is the already decided descriptor). Used by the
// workflow and, with a supplied alignment, by controlled validation.
[[nodiscard]] Status build_inspection_model(const CadReferenceView& cad, const PointCloud& scan,
                                            const RigidTransform* T,
                                            const RegistrationReport& registration,
                                            const InspectionSettings& settings,
                                            InspectionReportModel& model);

struct WorkflowOutcome {
    bool registration_accepted = false;
    registration::AutoRegistrationOutcome outcome =
        registration::AutoRegistrationOutcome::InvalidParameters;
    registration::AutoRegistrationDiagnostics diagnostics;
    std::optional<registration::AutoRegistrationResult> result;  // accepted only
    double coordinate_scale_mm = 0.0;
    // Registration working cloud: original scan points, finite points used and
    // points excluded from registration only (non-finite coordinates).
    std::size_t scan_point_count = 0;
    std::size_t registration_point_count = 0;
    std::size_t registration_excluded_non_finite = 0;
    std::optional<double> coarse_rmse_mm;  // recorded whenever the coarse evaluation ran
    // SPEC §8.5 / §17 classification of the registration (set whenever the
    // registration ran, also when the workflow returns an error Status).
    registration::RegistrationClassification classification;
    InspectionReportModel model;           // failure model when not accepted
};

// A registration failure (classification category SpecStatus or UnmappedFailure)
// is not an error: the Status is OK and `out.model` is the failure model. A
// non-OK Status is a configuration error (category ConfigError, for example
// AutoRegistrationOutcome::InvalidParameters) or an internal error (category
// InternalError); in both cases no report model is built, `out.outcome`,
// `out.diagnostics` and `out.classification` are set, and the caller must not
// publish a registration-failure report. Other errors leave `out` unchanged.
[[nodiscard]] Status run_inspection_workflow(const CadReferenceView& cad, const PointCloud& scan,
                                             const PointCloud& cad_reference_cloud,
                                             registration::AutoRegistrationParameters params,
                                             const InspectionSettings& settings,
                                             WorkflowOutcome& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_INSPECTION_WORKFLOW_HPP
