#ifndef SCAN_TO_CAD_REPORT_DEVIATION_EXPORT_HPP
#define SCAN_TO_CAD_REPORT_DEVIATION_EXPORT_HPP

// Input of the per-point deviation exports and its pre-export validation
// (SPEC §6.8, §11, §17, §18.2, §18.3). The report module depends on
// `deviation`, `io`, `cad` and `core` only; it includes no `sim` header and
// reads no simulator-owned file (SPEC §10.4).
//
// The validation first applies validate_deviation_records()
// (deviation/deviation_statistics.hpp): stored counts against the records,
// signed/unsigned consistency and mesh identity through mesh_fingerprint().
// It then checks the supplied scan and transform against the records:
//   - the scan size equals the record count;
//   - a scan point is non-finite if and only if its record is NonFinitePoint;
//   - for every Valid record the stored aligned point equals
//     T_scan_to_cad.apply(scan point) bitwise.
// The last comparison is a consistency check of the supplied scan and
// transform against the stored records. It is not proof that the scan and
// transform are those from which the records were originally computed (the
// records do not retain the scan), and it says nothing about registration
// quality.

#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "deviation/deviation_statistics.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"

namespace scan_to_cad {

// Taken from the run configuration (synthetic or real input), never from a
// ground-truth label (SPEC §11.3).
enum class PointSource { Real, Synthetic };

struct DeviationExportInput {
    const PointCloud& scan_mm;
    const RigidTransform& T_scan_to_cad;
    const TriangleMesh& cad_mesh_mm;
    const UnsignedDeviationResult& unsigned_result;
    const SignedDeviationResult& signed_result;
    const DeviationModeDecision& decision;
    PointSource point_source = PointSource::Real;
};

// Error Status describing the first violation; `ledger` is unchanged on error.
[[nodiscard]] Status validate_deviation_export_input(
    const DeviationExportInput& input, RecordLedger& ledger);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_DEVIATION_EXPORT_HPP
