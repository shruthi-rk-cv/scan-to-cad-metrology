#include "inspection/tolerance_classification.hpp"

#include <algorithm>
#include <string>
#include <utility>

namespace scan_to_cad {

namespace {

// Signed rule: closed band [-t_minus, +t_plus], exact comparisons.
ToleranceState classify_signed_value(const ToleranceBand& band, double d_mm) {
    if (d_mm < -band.t_minus_mm() || d_mm > band.t_plus_mm()) {
        return ToleranceState::OutOfTolerance;
    }
    return ToleranceState::InTolerance;
}

// Magnitude-only rule: the signed value is +a or -a, with a >= 0 and unknown
// sign. m = min limit, M = max limit.
ToleranceState classify_magnitude(const ToleranceBand& band, double abs_mm) {
    const double m = std::min(band.t_minus_mm(), band.t_plus_mm());
    const double big = std::max(band.t_minus_mm(), band.t_plus_mm());
    if (abs_mm <= m) {
        return ToleranceState::InTolerance;
    }
    if (abs_mm > big) {
        return ToleranceState::OutOfTolerance;
    }
    return ToleranceState::Indeterminate;
}

Status failure(const std::string& what) {
    return Status::error("tolerance classification: " + what);
}

}  // namespace

Status classify_tolerance(const UnsignedDeviationResult& unsigned_result,
                          const SignedDeviationResult& signed_result,
                          const TriangleMesh& mesh,
                          const DeviationModeDecision& decision,
                          const ToleranceBand& band,
                          ToleranceClassificationResult& out) {
    if (!band.is_set()) {
        return failure("the tolerance band is not set");
    }
    if (decision.mode == DeviationMode::UnsignedFallback && !band.is_symmetric()) {
        return failure(
            "an asymmetric band is not accepted in UNSIGNED_FALLBACK mode (SPEC §9.2)");
    }
    RecordLedger records;
    const Status valid = validate_deviation_records(unsigned_result, signed_result,
                                                    mesh, decision, records);
    if (!valid.is_ok()) {
        return valid;
    }

    ToleranceClassificationResult r;
    r.mode = decision.mode;
    r.t_minus_mm = band.t_minus_mm();
    r.t_plus_mm = band.t_plus_mm();
    r.mesh_fingerprint = unsigned_result.mesh_fingerprint;
    r.points.reserve(unsigned_result.points.size());
    ToleranceLedger& l = r.ledger;
    l.input_points = unsigned_result.points.size();

    for (std::size_t i = 0; i < unsigned_result.points.size(); ++i) {
        const PointDeviation& u = unsigned_result.points[i];
        const PointSignedDeviation& g = signed_result.points[i];
        PointToleranceClassification c;
        c.index = u.index;

        if (u.validity == DeviationValidity::NonFinitePoint) {
            c.reason = ToleranceReason::ExcludedNonFinite;
            ++l.excluded_non_finite;
        } else if (u.validity == DeviationValidity::QueryFailed) {
            c.reason = ToleranceReason::QueryFailed;
            ++l.query_failed;
        } else {
            ++l.measured;
            if (g.sign_state == SignState::Determined) {
                if (!g.signed_measurement) {
                    return failure("a Determined record has no signed value (record " +
                                   std::to_string(i) + ")");
                }
                c.state = classify_signed_value(band, g.signed_measurement->signed_distance_mm);
                c.basis = ToleranceBasis::SignedDistance;
            } else {
                // Ambiguous (Signed mode) or NotAttempted (UnsignedFallback):
                // the unsigned magnitude is the only usable quantity.
                c.state = classify_magnitude(band, u.measurement->distance_mm);
                c.basis = ToleranceBasis::UnsignedMagnitude;
            }
            if (c.state == ToleranceState::Indeterminate) {
                // Retained, not classified, never counted as compliant.
                c.basis = ToleranceBasis::None;
                c.reason = ToleranceReason::SignDependentOutcome;
                ++l.indeterminate;
            } else {
                ++l.classified;
                ++(c.state == ToleranceState::InTolerance ? l.in_tolerance
                                                          : l.out_of_tolerance);
                ++(c.basis == ToleranceBasis::SignedDistance ? l.classified_by_signed
                                                             : l.classified_by_magnitude);
            }
        }
        r.points.push_back(c);
    }

    const bool identities =
        l.input_points == l.excluded_non_finite + l.query_failed + l.measured &&
        l.measured == l.classified + l.indeterminate &&
        l.classified == l.in_tolerance + l.out_of_tolerance &&
        l.classified == l.classified_by_signed + l.classified_by_magnitude &&
        l.excluded_non_finite == records.excluded_non_finite &&
        l.query_failed == records.query_failed && l.measured == records.measured &&
        l.input_points == records.input_points;
    if (!identities) {
        return failure("an accounting identity does not hold");
    }
    if (l.classified > 0) {
        r.out_of_tolerance_fraction = static_cast<double>(l.out_of_tolerance) /
                                      static_cast<double>(l.classified);
    }
    out = std::move(r);
    return Status::ok();
}

}  // namespace scan_to_cad
