#include "inspection/inspection_verdict.hpp"

#include <algorithm>
#include <string>
#include <utility>

namespace scan_to_cad {

bool VerdictDecision::has_reason(VerdictReason r) const {
    return std::find(reasons.begin(), reasons.end(), r) != reasons.end();
}

VerdictDecision registration_failure_decision() {
    VerdictDecision d;
    d.reasons.push_back(VerdictReason::RegistrationFailed);
    return d;
}

Status decide_verdict(const InspectionPopulation& population,
                      const DefectRegionAnalysis& defects,
                      const CoverageResult& coverage, VerdictDecision& out) {
    const InspectionLedger& l = population.ledger;
    const auto inconsistent = [](const char* what) {
        return Status::error(std::string("verdict: inconsistent stage results: ") + what);
    };
    if (population.mesh_fingerprint != defects.mesh_fingerprint ||
        population.mesh_fingerprint != coverage.mesh_fingerprint) {
        return inconsistent("different meshes");
    }
    if (l.input_points != defects.input_points || l.input_points != coverage.input_points ||
        l.input_points != population.dispositions.size()) {
        return inconsistent("different input sizes");
    }
    if (defects.candidate_points != l.out_of_tolerance ||
        defects.candidate_points != defects.points_in_regions + defects.unsupported_points()) {
        return inconsistent("defect accounting differs from the population");
    }
    if (coverage.support_points != l.measured_in_roi()) {
        return inconsistent("coverage support differs from the population");
    }
    const bool fraction_ok = coverage.coverage_fraction.has_value() &&
                             *coverage.coverage_fraction >= coverage.parameters.min_coverage_fraction;
    if (coverage.sufficient() != (fraction_ok && coverage.support_points > 0)) {
        return inconsistent("coverage status differs from its fraction");
    }

    const bool empty_population = l.evaluated == 0;
    const bool no_valid = l.evaluated > 0 && l.measured_in_roi() == 0;
    const bool defect = !defects.regions.empty();
    const bool unsupported = defects.unsupported_points() > 0;
    const bool indeterminate = l.indeterminate > 0;
    const bool query_failed = l.query_failed > 0;

    VerdictDecision d;
    const auto add = [&d](VerdictReason r) { d.reasons.push_back(r); };
    if (coverage.status == CoverageStatus::EmptyRequiredSurface) add(VerdictReason::EmptyRequiredSurface);
    if (empty_population) add(VerdictReason::EmptyEvaluatedPopulation);
    if (no_valid) add(VerdictReason::NoValidMeasurements);
    if (coverage.status == CoverageStatus::BelowMinimum) add(VerdictReason::CoverageBelowMinimum);
    if (defect) add(VerdictReason::ConfirmedDefectRegion);
    if (unsupported) add(VerdictReason::UnsupportedExceedances);
    if (indeterminate) add(VerdictReason::IndeterminateClassifications);
    if (query_failed) add(VerdictReason::QueryFailures);

    if (!coverage.sufficient()) {
        d.verdict = Verdict::InsufficientCoverage;
    } else if (defect) {
        d.verdict = Verdict::Fail;
    } else if (unsupported || indeterminate || query_failed) {
        d.verdict = Verdict::Inconclusive;
    } else if (l.measured_in_roi() > 0 && l.out_of_tolerance == 0) {
        d.verdict = Verdict::Pass;
        add(VerdictReason::AllResolvedInTolerance);
    } else {
        // Unreachable for consistent inputs; never a PASS.
        d.verdict = Verdict::Inconclusive;
    }
    out = std::move(d);
    return Status::ok();
}

Status run_inspection(RegistrationGate gate, const InspectionInputs* in, InspectionResult& out) {
    if (gate == RegistrationGate::Failed) {
        InspectionResult r;
        r.decision = registration_failure_decision();
        out = std::move(r);
        return Status::ok();
    }
    if (in == nullptr) {
        return Status::error("inspection: inputs are required after a successful registration");
    }
    Status st = verify_tolerance_classification(in->unsigned_result, in->signed_result, in->mesh,
                                                in->mode_decision, in->band, in->classification);
    if (!st.is_ok()) return st;

    InspectionResult r;
    st = classify_inspection_population(in->unsigned_result, in->classification, in->region,
                                        r.population);
    if (!st.is_ok()) return st;
    st = group_defect_regions(in->unsigned_result, in->signed_result, in->classification,
                              r.population, in->grouping, r.defects);
    if (!st.is_ok()) return st;
    st = estimate_surface_coverage(in->mesh, in->unsigned_result, r.population, in->region,
                                   in->coverage, r.coverage);
    if (!st.is_ok()) return st;
    st = decide_verdict(r.population, r.defects, r.coverage, r.decision);
    if (!st.is_ok()) return st;
    out = std::move(r);
    return Status::ok();
}

const char* to_string(Verdict v) {
    switch (v) {
        case Verdict::Pass: return "PASS";
        case Verdict::Fail: return "FAIL";
        case Verdict::InsufficientCoverage: return "INSUFFICIENT COVERAGE";
        case Verdict::Inconclusive: return "INCONCLUSIVE";
    }
    return "";
}

const char* to_string(VerdictReason r) {
    switch (r) {
        case VerdictReason::RegistrationFailed: return "REGISTRATION_FAILED";
        case VerdictReason::EmptyRequiredSurface: return "EMPTY_REQUIRED_SURFACE";
        case VerdictReason::EmptyEvaluatedPopulation: return "EMPTY_EVALUATED_POPULATION";
        case VerdictReason::NoValidMeasurements: return "NO_VALID_MEASUREMENTS";
        case VerdictReason::CoverageBelowMinimum: return "COVERAGE_BELOW_MINIMUM";
        case VerdictReason::ConfirmedDefectRegion: return "CONFIRMED_DEFECT_REGION";
        case VerdictReason::UnsupportedExceedances: return "UNSUPPORTED_EXCEEDANCES";
        case VerdictReason::IndeterminateClassifications: return "INDETERMINATE_CLASSIFICATIONS";
        case VerdictReason::QueryFailures: return "QUERY_FAILURES";
        case VerdictReason::AllResolvedInTolerance: return "ALL_RESOLVED_IN_TOLERANCE";
    }
    return "";
}

}  // namespace scan_to_cad
