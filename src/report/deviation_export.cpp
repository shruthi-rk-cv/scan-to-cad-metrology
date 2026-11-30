#include "report/deviation_export.hpp"

#include <string>

namespace scan_to_cad {

bool inspection_ledgers_equal(const InspectionLedger& a, const InspectionLedger& b) {
    return a.input_points == b.input_points &&
           a.excluded_non_finite == b.excluded_non_finite &&
           a.excluded_outside_roi == b.excluded_outside_roi &&
           a.evaluated == b.evaluated && a.query_failed == b.query_failed &&
           a.in_tolerance == b.in_tolerance &&
           a.out_of_tolerance == b.out_of_tolerance &&
           a.indeterminate == b.indeterminate &&
           a.outside_roi_in_tolerance == b.outside_roi_in_tolerance &&
           a.outside_roi_out_of_tolerance == b.outside_roi_out_of_tolerance &&
           a.outside_roi_indeterminate == b.outside_roi_indeterminate;
}

Status validate_deviation_export_input(const DeviationExportInput& in,
                                       RecordLedger& ledger) {
    RecordLedger l;
    Status s = validate_deviation_records(in.unsigned_result, in.signed_result,
                                          in.cad_mesh_mm, in.decision, l);
    if (!s.is_ok()) {
        return s;
    }
    if (in.scan_mm.size() != l.input_points) {
        return Status::error("deviation export: scan size " +
                             std::to_string(in.scan_mm.size()) +
                             " differs from the record count " +
                             std::to_string(l.input_points));
    }
    if (!in.T_scan_to_cad.homogeneous().allFinite()) {
        return Status::error("deviation export: transform is not finite");
    }
    for (std::size_t i = 0; i < l.input_points; ++i) {
        const PointDeviation& r = in.unsigned_result.points[i];
        const bool finite = in.scan_mm.is_finite(i);
        if (finite != (r.validity != DeviationValidity::NonFinitePoint)) {
            return Status::error("deviation export: record " + std::to_string(i) +
                                 " disagrees with the finiteness of the scan point");
        }
        if (r.is_valid() &&
            r.measurement->point_cad_mm != in.T_scan_to_cad.apply(in.scan_mm.point_mm(i))) {
            return Status::error("deviation export: aligned point of record " +
                                 std::to_string(i) +
                                 " differs from transform applied to the scan point");
        }
    }
    if (in.inspection != nullptr) {
        const InspectionExportContext& c = *in.inspection;
        s = verify_tolerance_classification(in.unsigned_result, in.signed_result,
                                            in.cad_mesh_mm, in.decision, c.band,
                                            c.classification);
        if (!s.is_ok()) {
            return Status::error("deviation export: inspection classification: " +
                                 s.message());
        }
        InspectionPopulation recomputed;
        s = classify_inspection_population(in.unsigned_result, c.classification,
                                           c.region, recomputed);
        if (!s.is_ok()) {
            return Status::error("deviation export: inspection population: " +
                                 s.message());
        }
        if (recomputed.mesh_fingerprint != c.population.mesh_fingerprint) {
            return Status::error("deviation export: population mesh fingerprint differs "
                                 "from the recomputed population");
        }
        if (recomputed.dispositions != c.population.dispositions) {
            return Status::error("deviation export: population dispositions differ from "
                                 "the recomputed population (ROI or classification mismatch)");
        }
        if (!inspection_ledgers_equal(recomputed.ledger, c.population.ledger)) {
            return Status::error("deviation export: population ledger differs from the "
                                 "recomputed population");
        }
    }
    ledger = l;
    return Status::ok();
}

}  // namespace scan_to_cad
