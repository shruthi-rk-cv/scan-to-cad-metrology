#ifndef SCAN_TO_CAD_REPORT_DEVIATION_CSV_HPP
#define SCAN_TO_CAD_REPORT_DEVIATION_CSV_HPP

// Per-point deviation CSV (SPEC §5.2, §11.3, §11.4, §17, §18.2).
//
// One row per original input point, in input order, including points
// excluded as non-finite and finite points whose query failed. `index` is the
// original scan index. The header is the schema:
//
//   index,point_source,x_scan,y_scan,z_scan,x_cad_aligned,y_cad_aligned,
//   z_cad_aligned,cad_face,signed_dev_mm,abs_dev_mm,in_tolerance,
//   deviation_mode,point_disposition,measurement_status,x_cad_closest,
//   y_cad_closest,z_cad_closest,sign_state,sign_ambiguity,
//   normal_projected_dev_mm,normal_source,normal_projected_sign_reliable
//
// Conventions
//  - Columns 1 to 12 are those of SPEC §11.3 in SPEC order.
//  - An unavailable value is an empty field. It is never NaN, Inf or a
//    fabricated zero. signed_dev_mm is present only for a Determined sign;
//    in_tolerance is empty without inspection results (no point is classified
//    by the deviation-only export). With an InspectionExportContext it is
//    "true" (InTolerance) or "false" (OutOfTolerance, including isolated and
//    undersupported exceedances and members of defect regions), and empty for
//    Indeterminate, query-failed and non-finite points; the other columns
//    (measurement_status, sign_state, point_disposition) tell the empty cases
//    apart. A valid measurement whose closest point lies outside the ROI keeps
//    its original pre-ROI classification and measurement values; only its
//    point_disposition is EXCLUDED_OUTSIDE_ROI, and it does not contribute to
//    the verdict (SPEC §9.5).
//  - deviation_mode is SIGNED or UNSIGNED_FALLBACK on every row.
//  - point_disposition: EVALUATED, EXCLUDED_NON_FINITE; with inspection results
//    also EXCLUDED_OUTSIDE_ROI.
//  - measurement_status: VALID, QUERY_FAILED (evaluated, no measurement),
//    NOT_EVALUATED (non-finite point).
//  - sign_state: NOT_ATTEMPTED, NO_UNSIGNED_MEASUREMENT, DETERMINED,
//    AMBIGUOUS; sign_ambiguity (only when AMBIGUOUS): WITHIN_FLOAT32_BAND,
//    REFERENCE_NORMAL_UNDEFINED, DOT_PRODUCT_NOT_DETERMINED.
//  - normal_projected_dev_mm is the approximate (p - c) . n of SPEC §2 with
//    normal_source FACE, EDGE or VERTEX; normal_projected_sign_reliable is
//    true if and only if sign_state is DETERMINED (a conservative
//    eligibility flag, see deviation/deviation_statistics.hpp).
//  - Reals use fixed notation with the shortest round-trip digits and at
//    least nine decimals; LF line endings; no comment or metadata lines. The
//    output is deterministic.
//
// The input is validated first (report/deviation_export.hpp); nothing is
// produced on error.

#include <string>

#include "core/status.hpp"
#include "report/deviation_export.hpp"

namespace scan_to_cad {

[[nodiscard]] Status serialize_deviation_csv(const DeviationExportInput& input,
                                             std::string& csv_out);

// Serializes and writes `path` (must end in ".csv") with write_file_atomic
// (io/atomic_file.hpp): exclusive temporary file, then rename; an existing
// destination is unchanged on failure.
[[nodiscard]] Status write_deviation_csv(const std::string& path,
                                         const DeviationExportInput& input);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_DEVIATION_CSV_HPP
