#include "report/deviation_export.hpp"

#include <string>

namespace scan_to_cad {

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
    ledger = l;
    return Status::ok();
}

}  // namespace scan_to_cad
