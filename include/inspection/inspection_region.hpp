#ifndef SCAN_TO_CAD_INSPECTION_INSPECTION_REGION_HPP
#define SCAN_TO_CAD_INSPECTION_INSPECTION_REGION_HPP

// Inspection region (ROI) and the inspection point population (SPEC §4.3,
// §6.7, §9.2, §11.1, §11.2). Millimetres, CAD frame, double precision.
//
// ROI model
// ---------
// The ROI is optional. When absent, the entire CAD surface is the required
// inspection surface. When present it is a closed axis-aligned box in the CAD
// frame with finite, ordered bounds (min <= max on every axis); bounds are
// inclusive. Per-region tolerance overrides are not supported.
//
// ROI membership describes the NOMINAL CAD surface, so it is evaluated at the
// closest CAD correspondence (`closest_cad_mm`) of a valid measurement, not at
// the aligned scan position. A defect displaces the aligned scan position away
// from the nominal surface; using that position could exclude a defect solely
// because of its displacement.
//
// Dispositions (single reason, fixed order, SPEC §11.2)
//   1. non-finite original scan point            -> ExcludedNonFinite
//   2. valid measurement, closest point outside  -> ExcludedOutsideRoi
//   3. everything else                           -> Evaluated
// A point whose measurement query failed has no verified correspondence, so
// its nominal-surface membership cannot be established. It is conservatively
// retained as an unresolved Evaluated point (never excluded because of its
// aligned position). Consequence: a failed query whose true correspondence
// would have been outside the ROI still counts as unresolved and blocks PASS.
//
// No deviation-based exclusion is made. The tolerance classification of a
// point is read, never changed.
//
// Ledger identities (recomputed from the records)
//   input_points = excluded_non_finite + excluded_outside_roi + evaluated
//   evaluated    = query_failed + in_tolerance + out_of_tolerance
//                  + indeterminate                       (inside the ROI)
//   For each classification state, the pre-ROI count of the tolerance ledger
//   equals the inside-ROI count plus the outside-ROI count.
//
// Classification consistency (SPEC §9.2, §12)
// -------------------------------------------
// A classification result is not accepted because its fingerprint, size and
// counts match. verify_tolerance_classification() recomputes the
// classification from the supplied measurements, mode decision and band with
// the existing classifier and requires the supplied result to be identical.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/tolerance_band.hpp"
#include "inspection/tolerance_classification.hpp"

namespace scan_to_cad {

class InspectionRegion {
public:
    InspectionRegion() = default;

    // Error Status unless every bound is finite and min <= max per axis.
    // `out` is unchanged on error.
    [[nodiscard]] static Status create(const Eigen::Vector3d& min_mm,
                                       const Eigen::Vector3d& max_mm,
                                       InspectionRegion& out);

    // Inclusive containment; false for a non-finite point.
    [[nodiscard]] bool contains(const Eigen::Vector3d& point_mm) const;

    [[nodiscard]] const Eigen::Vector3d& min_mm() const { return min_mm_; }
    [[nodiscard]] const Eigen::Vector3d& max_mm() const { return max_mm_; }

private:
    Eigen::Vector3d min_mm_ = Eigen::Vector3d::Zero();
    Eigen::Vector3d max_mm_ = Eigen::Vector3d::Zero();
};

enum class PointDisposition { ExcludedNonFinite, ExcludedOutsideRoi, Evaluated };

struct InspectionLedger {
    std::size_t input_points = 0;
    std::size_t excluded_non_finite = 0;
    std::size_t excluded_outside_roi = 0;
    std::size_t evaluated = 0;
    // Evaluated points by state (inside the ROI).
    std::size_t query_failed = 0;
    std::size_t in_tolerance = 0;
    std::size_t out_of_tolerance = 0;
    std::size_t indeterminate = 0;
    // Valid measurements outside the ROI, by state.
    std::size_t outside_roi_in_tolerance = 0;
    std::size_t outside_roi_out_of_tolerance = 0;
    std::size_t outside_roi_indeterminate = 0;

    // Evaluated points with a valid measurement.
    [[nodiscard]] std::size_t measured_in_roi() const {
        return in_tolerance + out_of_tolerance + indeterminate;
    }
};

struct InspectionPopulation {
    std::vector<PointDisposition> dispositions;  // one per scan point, input order
    InspectionLedger ledger;
    std::uint64_t mesh_fingerprint = 0;
};

// Recomputes the classification with classify_tolerance() and requires `supplied`
// to be identical: mode, band, fingerprint, ordering, per-point state, basis and
// reason, every ledger count and the out-of-tolerance fraction. Also runs the
// record validation of classify_tolerance (including mesh identity). Error
// Status for any mismatch or inconsistency.
[[nodiscard]] Status verify_tolerance_classification(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result, const TriangleMesh& mesh,
    const DeviationModeDecision& decision, const ToleranceBand& band,
    const ToleranceClassificationResult& supplied);

// Cheap structural check used by the stage functions: equal sizes, record
// index == position, equal fingerprints, each state consistent with the
// measurement validity, and the stored ledger equal to the recount. It does
// not prove the classification was produced from these measurements; use
// verify_tolerance_classification() at the entry boundary for that.
[[nodiscard]] Status check_classification_structure(
    const UnsignedDeviationResult& unsigned_result,
    const ToleranceClassificationResult& classification);

// Applies the ROI and builds the population. Error Status (with `out`
// unchanged) for structural inconsistency or a violated identity.
[[nodiscard]] Status classify_inspection_population(
    const UnsignedDeviationResult& unsigned_result,
    const ToleranceClassificationResult& classification,
    const std::optional<InspectionRegion>& region, InspectionPopulation& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_INSPECTION_REGION_HPP
