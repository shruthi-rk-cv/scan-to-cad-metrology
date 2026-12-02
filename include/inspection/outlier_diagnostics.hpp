#ifndef SCAN_TO_CAD_INSPECTION_OUTLIER_DIAGNOSTICS_HPP
#define SCAN_TO_CAD_INSPECTION_OUTLIER_DIAGNOSTICS_HPP

// Outlier diagnostics (SPEC §11.5): non-authoritative, non-interventional.
//
// The function reads the verified measurement, classification, population and
// defect results and returns a separate description. It does not modify them,
// removes, reclassifies or repairs no point, and its output is read by no
// ledger, statistic, tolerance, defect, coverage or verdict computation
// (SPEC §11.1, §11.5, D12). It takes no ground-truth or `sim` input.
//
// Population. Points with disposition Evaluated (ledger `evaluated`) that have
// a valid unsigned measurement; the distance is the unsigned point-to-CAD
// distance `distance_mm`. Evaluated points without a valid measurement are
// counted as `query_failed` and never enter the distribution.
// "Beyond" is the strict comparison `distance_mm > radius_mm`; a point exactly
// at the radius is not beyond.
//
// Statistics of the beyond-radius distances use the nearest-rank convention of
// deviation_statistics.hpp: the k-th smallest value, k = ceil(p N). The median
// is k = N - floor(N / 2) and p95 is k = N - floor(N / 20). They are absent
// (nullopt) for an empty beyond set, and the fraction is absent when the
// denominator is zero: never zero, NaN or Inf.
//
// A beyond-radius point is a SUSPECTED outlier only. It is not confirmed to be
// a spurious measurement: a genuine large deviation, a registration error or
// a physical defect looks identical. Membership in an accepted defect region
// is the result of an algorithmic grouping (SPEC §9.3), not an independent
// confirmation of a physical defect. The radius has no default and is not a
// tolerance (SPEC §12).

#include <cstddef>
#include <optional>

#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "inspection/defect_regions.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/tolerance_classification.hpp"

namespace scan_to_cad {

struct OutlierDiagnostics {
    double radius_mm = 0.0;
    std::size_t evaluated_points = 0;        // ledger `evaluated`
    std::size_t evaluated_valid = 0;         // denominator: evaluated with a valid measurement
    std::size_t query_failed = 0;            // evaluated without a valid measurement
    std::size_t beyond_count = 0;
    std::optional<double> beyond_fraction;   // beyond_count / evaluated_valid
    std::optional<double> min_mm, median_mm, p95_mm, max_mm;  // of beyond distances
    // Cross-tabulation of the beyond-radius points (each point in exactly one
    // tolerance state and exactly one membership class).
    std::size_t beyond_in_tolerance = 0;
    std::size_t beyond_out_of_tolerance = 0;
    std::size_t beyond_indeterminate = 0;
    std::size_t beyond_in_accepted_regions = 0;
    std::size_t beyond_in_unsupported_exceedances = 0;  // isolated or undersupported
    std::size_t beyond_in_no_region = 0;
};

// Errors: radius not finite or not positive, or inconsistent input sizes.
// `out` is unchanged on error.
[[nodiscard]] Status compute_outlier_diagnostics(
    const UnsignedDeviationResult& unsigned_result,
    const ToleranceClassificationResult& classification,
    const InspectionPopulation& population, const DefectRegionAnalysis& defects,
    double radius_mm, OutlierDiagnostics& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_OUTLIER_DIAGNOSTICS_HPP
