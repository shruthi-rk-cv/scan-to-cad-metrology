#ifndef SCAN_TO_CAD_INSPECTION_TOLERANCE_CLASSIFICATION_HPP
#define SCAN_TO_CAD_INSPECTION_TOLERANCE_CLASSIFICATION_HPP

// Per-point manufacturing-tolerance classification (SPEC §9.2, §11.1, §11.2,
// §12). Millimetres, double precision. The module depends on `deviation`,
// `cad` and `core` only; it includes no `sim` header and no test header and
// reads no simulator-owned data (SPEC §3.2, §10.4).
//
// Rules (d = signed deviation, a = |d| = unsigned magnitude)
// ----------------------------------------------------------
// Boundaries are inclusive and compared exactly in double: no epsilon is
// added to a manufacturing limit.
//   Determined sign (signed value d):
//       InTolerance      iff  -t_minus <= d <= t_plus
//       OutOfTolerance   iff  d < -t_minus or d > t_plus
//   Valid unsigned measurement without a usable sign (sign Ambiguous in
//   Signed mode, NotAttempted in UnsignedFallback mode). The signed value is
//   one of {+a, -a}; no sign is fabricated. With m = min(t_minus, t_plus) and
//   M = max(t_minus, t_plus):
//       a <= m           InTolerance     (both candidates inside)
//       a >  M           OutOfTolerance  (both candidates outside)
//       m < a <= M       Indeterminate   (the outcome depends on the sign)
//   For a symmetric band m = M, the result is never Indeterminate and the
//   rule is |d| <= t (the only rule of UnsignedFallback mode, SPEC §9.2).
//   No valid measurement (query failed, non-finite point): Unavailable. No
//   zero is substituted.
// An asymmetric band with UnsignedFallback mode is an error (SPEC §9.2, §17).
//
// The tolerance quantity is the validated double-precision unsigned distance
// of the selected triangle or its signed counterpart (SPEC §9.1). The
// approximate normal-projected deviation is never read. No record is
// discarded or reclassified because of the size of its deviation (SPEC §11.1).
// The classification inherits the Float32 candidate-triangle selection caveat
// of SPEC §6.10; no guard band or uncertainty allowance is applied.
//
// Accounting (recomputed from the records, never copied)
// ------------------------------------------------------
//   input_points = excluded_non_finite + query_failed + measured
//   measured     = classified + indeterminate
//   classified   = in_tolerance + out_of_tolerance
//   classified   = classified_by_signed + classified_by_magnitude
//   input_points = excluded_non_finite + query_failed + in_tolerance
//                  + out_of_tolerance + indeterminate
// The counts precede ROI exclusion, which is a later disposition (SPEC §11.2).
// Unavailable and Indeterminate points are retained and are never counted as
// compliant.
//
// out_of_tolerance_fraction = out_of_tolerance / classified, absent when
// classified == 0 (never NaN, Inf or zero). It describes the classified scan
// points only. It is not a fraction of defective CAD surface area and not a
// statement about the entire physical component. Points that are Unavailable
// or Indeterminate are in neither numerator nor denominator; consumers must
// report them (ledger) alongside the fraction.
//
// No part-level verdict, defect, coverage or ROI logic is implemented here.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/deviation_statistics.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/tolerance_band.hpp"

namespace scan_to_cad {

enum class ToleranceState {
    InTolerance,
    OutOfTolerance,
    // Valid measurement, sign not usable, outcome depends on the sign.
    Indeterminate,
    // No valid measurement.
    Unavailable
};

enum class ToleranceBasis {
    SignedDistance,     // Determined signed value
    UnsignedMagnitude,  // magnitude-only rule
    None                // Indeterminate or Unavailable
};

enum class ToleranceReason {
    None,  // classified
    SignDependentOutcome,
    QueryFailed,
    ExcludedNonFinite
};

struct PointToleranceClassification {
    std::size_t index = 0;  // original scan index
    ToleranceState state = ToleranceState::Unavailable;
    ToleranceBasis basis = ToleranceBasis::None;
    ToleranceReason reason = ToleranceReason::None;

    // true / false for InTolerance / OutOfTolerance; absent otherwise.
    [[nodiscard]] std::optional<bool> in_tolerance() const {
        if (state == ToleranceState::InTolerance) {
            return true;
        }
        if (state == ToleranceState::OutOfTolerance) {
            return false;
        }
        return std::nullopt;
    }
};

struct ToleranceLedger {
    std::size_t input_points = 0;
    std::size_t excluded_non_finite = 0;
    std::size_t query_failed = 0;
    std::size_t measured = 0;  // valid unsigned measurements
    std::size_t classified = 0;
    std::size_t in_tolerance = 0;
    std::size_t out_of_tolerance = 0;
    std::size_t indeterminate = 0;
    std::size_t classified_by_signed = 0;
    std::size_t classified_by_magnitude = 0;
};

struct ToleranceClassificationResult {
    DeviationMode mode = DeviationMode::UnsignedFallback;
    double t_minus_mm = 0.0;  // the band used
    double t_plus_mm = 0.0;
    std::vector<PointToleranceClassification> points;  // one per scan point, input order
    ToleranceLedger ledger;
    std::optional<double> out_of_tolerance_fraction;  // see header comment
    // mesh_fingerprint() of the CAD mesh the records refer to.
    std::uint64_t mesh_fingerprint = 0;
};

// Classifies every record. Runs validate_deviation_records() first (record
// consistency, accounting and mesh identity through mesh_fingerprint()).
// Error Status, with `out` unchanged, for an unset band, an asymmetric band in
// UnsignedFallback mode, any record or geometry inconsistency, or a violated
// accounting identity.
[[nodiscard]] Status classify_tolerance(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result, const TriangleMesh& mesh,
    const DeviationModeDecision& decision, const ToleranceBand& band,
    ToleranceClassificationResult& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_TOLERANCE_CLASSIFICATION_HPP
