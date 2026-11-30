#include "inspection/inspection_region.hpp"

#include <string>
#include <utility>

namespace scan_to_cad {

namespace {

Status failure(const std::string& what) {
    return Status::error("inspection population: " + what);
}

bool same_point(const PointToleranceClassification& a,
                const PointToleranceClassification& b) {
    return a.index == b.index && a.state == b.state && a.basis == b.basis &&
           a.reason == b.reason;
}

bool same_ledger(const ToleranceLedger& a, const ToleranceLedger& b) {
    return a.input_points == b.input_points &&
           a.excluded_non_finite == b.excluded_non_finite &&
           a.query_failed == b.query_failed && a.measured == b.measured &&
           a.classified == b.classified && a.in_tolerance == b.in_tolerance &&
           a.out_of_tolerance == b.out_of_tolerance &&
           a.indeterminate == b.indeterminate &&
           a.classified_by_signed == b.classified_by_signed &&
           a.classified_by_magnitude == b.classified_by_magnitude;
}

}  // namespace

Status InspectionRegion::create(const Eigen::Vector3d& min_mm,
                                const Eigen::Vector3d& max_mm,
                                InspectionRegion& out) {
    if (!min_mm.allFinite() || !max_mm.allFinite()) {
        return Status::error("inspection region: bounds must be finite");
    }
    for (int k = 0; k < 3; ++k) {
        if (min_mm[k] > max_mm[k]) {
            return Status::error("inspection region: min exceeds max on axis " +
                                 std::to_string(k));
        }
    }
    out.min_mm_ = min_mm;
    out.max_mm_ = max_mm;
    return Status::ok();
}

bool InspectionRegion::contains(const Eigen::Vector3d& p) const {
    if (!p.allFinite()) {
        return false;
    }
    for (int k = 0; k < 3; ++k) {
        if (p[k] < min_mm_[k] || p[k] > max_mm_[k]) {
            return false;
        }
    }
    return true;
}

Status verify_tolerance_classification(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result, const TriangleMesh& mesh,
    const DeviationModeDecision& decision, const ToleranceBand& band,
    const ToleranceClassificationResult& supplied) {
    ToleranceClassificationResult expected;
    Status st = classify_tolerance(unsigned_result, signed_result, mesh, decision,
                                   band, expected);
    if (!st.is_ok()) {
        return st;
    }
    const auto mismatch = [](const std::string& what) {
        return Status::error("classification verification: " + what +
                             " differs from the recomputed classification");
    };
    if (supplied.mode != expected.mode) return mismatch("deviation mode");
    if (supplied.t_minus_mm != expected.t_minus_mm ||
        supplied.t_plus_mm != expected.t_plus_mm) {
        return mismatch("tolerance band");
    }
    if (supplied.mesh_fingerprint != expected.mesh_fingerprint) {
        return mismatch("mesh fingerprint");
    }
    if (supplied.points.size() != expected.points.size()) {
        return mismatch("point count");
    }
    for (std::size_t i = 0; i < expected.points.size(); ++i) {
        if (!same_point(supplied.points[i], expected.points[i])) {
            return mismatch("state, basis, reason or index of record " +
                            std::to_string(i));
        }
    }
    if (!same_ledger(supplied.ledger, expected.ledger)) return mismatch("ledger");
    if (supplied.out_of_tolerance_fraction != expected.out_of_tolerance_fraction) {
        return mismatch("out-of-tolerance fraction");
    }
    return Status::ok();
}

Status check_classification_structure(
    const UnsignedDeviationResult& unsigned_result,
    const ToleranceClassificationResult& classification) {
    const std::size_t n = unsigned_result.points.size();
    if (n == 0) {
        return failure("the measurement set is empty");
    }
    if (classification.points.size() != n) {
        return failure("classification and measurement sizes differ");
    }
    if (classification.mesh_fingerprint != unsigned_result.mesh_fingerprint) {
        return failure("classification and measurements refer to different meshes");
    }
    ToleranceLedger l;
    l.input_points = n;
    for (std::size_t i = 0; i < n; ++i) {
        const PointDeviation& u = unsigned_result.points[i];
        const PointToleranceClassification& c = classification.points[i];
        if (u.index != i || c.index != i) {
            return failure("record index differs from position at " + std::to_string(i));
        }
        switch (u.validity) {
            case DeviationValidity::NonFinitePoint:
                if (c.state != ToleranceState::Unavailable ||
                    c.reason != ToleranceReason::ExcludedNonFinite) {
                    return failure("non-finite record " + std::to_string(i) +
                                   " has an inconsistent classification");
                }
                ++l.excluded_non_finite;
                break;
            case DeviationValidity::QueryFailed:
                if (c.state != ToleranceState::Unavailable ||
                    c.reason != ToleranceReason::QueryFailed) {
                    return failure("query-failed record " + std::to_string(i) +
                                   " has an inconsistent classification");
                }
                ++l.query_failed;
                break;
            case DeviationValidity::Valid:
                if (!u.measurement) {
                    return failure("valid record " + std::to_string(i) +
                                   " has no measurement");
                }
                ++l.measured;
                if (c.state == ToleranceState::InTolerance) {
                    ++l.in_tolerance;
                } else if (c.state == ToleranceState::OutOfTolerance) {
                    ++l.out_of_tolerance;
                } else if (c.state == ToleranceState::Indeterminate) {
                    ++l.indeterminate;
                } else {
                    return failure("valid record " + std::to_string(i) +
                                   " is classified Unavailable");
                }
                break;
        }
    }
    const ToleranceLedger& s = classification.ledger;
    if (s.input_points != l.input_points || s.excluded_non_finite != l.excluded_non_finite ||
        s.query_failed != l.query_failed || s.measured != l.measured ||
        s.in_tolerance != l.in_tolerance || s.out_of_tolerance != l.out_of_tolerance ||
        s.indeterminate != l.indeterminate) {
        return failure("the classification ledger differs from the recount");
    }
    return Status::ok();
}

Status classify_inspection_population(
    const UnsignedDeviationResult& unsigned_result,
    const ToleranceClassificationResult& classification,
    const std::optional<InspectionRegion>& region, InspectionPopulation& out) {
    Status st = check_classification_structure(unsigned_result, classification);
    if (!st.is_ok()) {
        return st;
    }
    InspectionPopulation p;
    p.mesh_fingerprint = unsigned_result.mesh_fingerprint;
    p.dispositions.reserve(unsigned_result.points.size());
    InspectionLedger& l = p.ledger;
    l.input_points = unsigned_result.points.size();

    for (std::size_t i = 0; i < unsigned_result.points.size(); ++i) {
        const PointDeviation& u = unsigned_result.points[i];
        const ToleranceState state = classification.points[i].state;
        if (u.validity == DeviationValidity::NonFinitePoint) {
            p.dispositions.push_back(PointDisposition::ExcludedNonFinite);
            ++l.excluded_non_finite;
            continue;
        }
        if (u.validity == DeviationValidity::QueryFailed) {
            // Membership cannot be established: retained as unresolved.
            p.dispositions.push_back(PointDisposition::Evaluated);
            ++l.evaluated;
            ++l.query_failed;
            continue;
        }
        const bool inside = !region || region->contains(u.measurement->closest_cad_mm);
        if (!inside) {
            p.dispositions.push_back(PointDisposition::ExcludedOutsideRoi);
            ++l.excluded_outside_roi;
            if (state == ToleranceState::InTolerance) ++l.outside_roi_in_tolerance;
            if (state == ToleranceState::OutOfTolerance) ++l.outside_roi_out_of_tolerance;
            if (state == ToleranceState::Indeterminate) ++l.outside_roi_indeterminate;
            continue;
        }
        p.dispositions.push_back(PointDisposition::Evaluated);
        ++l.evaluated;
        if (state == ToleranceState::InTolerance) ++l.in_tolerance;
        if (state == ToleranceState::OutOfTolerance) ++l.out_of_tolerance;
        if (state == ToleranceState::Indeterminate) ++l.indeterminate;
    }

    const ToleranceLedger& t = classification.ledger;
    const bool identities =
        l.input_points == l.excluded_non_finite + l.excluded_outside_roi + l.evaluated &&
        l.evaluated == l.query_failed + l.in_tolerance + l.out_of_tolerance +
                           l.indeterminate &&
        t.in_tolerance == l.in_tolerance + l.outside_roi_in_tolerance &&
        t.out_of_tolerance == l.out_of_tolerance + l.outside_roi_out_of_tolerance &&
        t.indeterminate == l.indeterminate + l.outside_roi_indeterminate &&
        t.query_failed == l.query_failed &&
        t.excluded_non_finite == l.excluded_non_finite;
    if (!identities) {
        return failure("an accounting identity does not hold");
    }
    out = std::move(p);
    return Status::ok();
}

}  // namespace scan_to_cad
