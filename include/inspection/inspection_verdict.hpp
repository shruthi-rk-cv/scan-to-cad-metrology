#ifndef SCAN_TO_CAD_INSPECTION_INSPECTION_VERDICT_HPP
#define SCAN_TO_CAD_INSPECTION_INSPECTION_VERDICT_HPP

// Part-level verdict and the inspection execution path (SPEC §8.5, §9.2,
// §9.4, §9.5, §11.1). No serialization is performed here.
//
// Decision table (first matching row wins; the reasons of every applicable
// row are retained whatever the verdict)
// -------------------------------------------------------------------------
//   registration not successful      no verdict (`verdict` absent)
//   structural / configuration error error Status; no decision
//   coverage not Sufficient          INSUFFICIENT COVERAGE
//   >= 1 accepted defect region      FAIL
//   unsupported exceedance, query failure or indeterminate classification
//                                    INCONCLUSIVE
//   otherwise                        PASS
// PASS requires: coverage Sufficient, at least one valid measurement inside
// the ROI, and no out-of-tolerance, indeterminate or query-failed point
// inside the ROI. Unresolved points are never counted as compliant, and
// raising min_region_points can turn FAIL into INCONCLUSIVE but never an
// unresolved exceedance into PASS (an unsupported exceedance blocks PASS).
//
// A confirmed defect region found while coverage is insufficient yields
// INSUFFICIENT COVERAGE (SPEC §9.5 precedence) and keeps the reason
// ConfirmedDefectRegion, so the defect is reported explicitly.
//
// UnsignedFallback mode can yield PASS or FAIL: the symmetric-band restriction
// of SPEC §9.2 excludes Indeterminate classifications there.
//
// No statistical acceptance limit and no measurement-uncertainty guard band is
// applied. Optional deviation-statistics limits of SPEC §9.5 are deferred
// (no concrete limits are defined).
//
// Registration. This module has no registration mapping of its own. The
// caller reports whether registration reached SUCCESS (SPEC §8.5; for the
// automatic pipeline: AutoRegistrationOutcome::Success). Any other result is
// RegistrationGate::Failed and gives no verdict; the caller must not run the
// deviation stages on a failed registration.

#include <optional>
#include <vector>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/defect_regions.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/surface_coverage.hpp"
#include "inspection/tolerance_band.hpp"
#include "inspection/tolerance_classification.hpp"

namespace scan_to_cad {

enum class RegistrationGate { Succeeded, Failed };

enum class Verdict { Pass, Fail, InsufficientCoverage, Inconclusive };

// Declaration order is the stable reporting order.
enum class VerdictReason {
    RegistrationFailed,
    EmptyRequiredSurface,
    EmptyEvaluatedPopulation,
    NoValidMeasurements,
    CoverageBelowMinimum,
    ConfirmedDefectRegion,
    UnsupportedExceedances,
    IndeterminateClassifications,
    QueryFailures,
    AllResolvedInTolerance
};

struct VerdictDecision {
    std::optional<Verdict> verdict;  // absent: no verdict
    std::vector<VerdictReason> reasons;

    [[nodiscard]] bool has_reason(VerdictReason r) const;
};

[[nodiscard]] VerdictDecision registration_failure_decision();

// Applies the table above to mutually consistent stage results. Error Status
// (with `out` unchanged) when the results do not describe the same inspection
// (fingerprint, input size, candidate / support counts, coverage status).
[[nodiscard]] Status decide_verdict(const InspectionPopulation& population,
                                    const DefectRegionAnalysis& defects,
                                    const CoverageResult& coverage,
                                    VerdictDecision& out);

struct InspectionInputs {
    const TriangleMesh& mesh;
    const UnsignedDeviationResult& unsigned_result;
    const SignedDeviationResult& signed_result;
    const DeviationModeDecision& mode_decision;
    const ToleranceBand& band;
    const ToleranceClassificationResult& classification;  // verified, see below
    std::optional<InspectionRegion> region;
    DefectGroupingParameters grouping;
    CoverageParameters coverage;
};

struct InspectionResult {
    InspectionPopulation population;
    DefectRegionAnalysis defects;
    CoverageResult coverage;
    VerdictDecision decision;
};

// The supported entry point. With RegistrationGate::Failed, `inputs` may be
// null and is ignored: the result carries no verdict and no analysis. With
// Succeeded, `inputs` is required, and the supplied classification is first
// verified against the measurements, mode and band by recomputation
// (verify_tolerance_classification); then the population, defect regions,
// coverage and decision are derived from the same records. On any error `out`
// is unchanged.
[[nodiscard]] Status run_inspection(RegistrationGate gate, const InspectionInputs* inputs,
                                    InspectionResult& out);

[[nodiscard]] const char* to_string(Verdict v);
[[nodiscard]] const char* to_string(VerdictReason r);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_INSPECTION_VERDICT_HPP
