#include "inspection/outlier_diagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace scan_to_cad {

Status compute_outlier_diagnostics(const UnsignedDeviationResult& u,
                                   const ToleranceClassificationResult& cls,
                                   const InspectionPopulation& pop, const DefectRegionAnalysis& defects,
                                   double radius_mm, OutlierDiagnostics& out) {
    if (!std::isfinite(radius_mm) || !(radius_mm > 0.0)) {
        return Status::error("outlier diagnostics: radius must be finite and positive");
    }
    const std::size_t n = u.points.size();
    if (cls.points.size() != n || pop.dispositions.size() != n) {
        return Status::error("outlier diagnostics: inconsistent input sizes");
    }
    // 0 none, 1 accepted region, 2 unsupported exceedance.
    std::vector<unsigned char> member(n, 0);
    const auto mark = [&](const std::vector<std::size_t>& idx, unsigned char v) -> bool {
        for (std::size_t i : idx) {
            if (i >= n) return false;
            member[i] = v;
        }
        return true;
    };
    for (const DefectRegion& r : defects.regions) {
        if (!mark(r.point_indices, 1)) return Status::error("outlier diagnostics: bad region index");
    }
    if (!mark(defects.isolated_point_indices, 2) || !mark(defects.undersupported_point_indices, 2)) {
        return Status::error("outlier diagnostics: bad unsupported index");
    }

    OutlierDiagnostics d;
    d.radius_mm = radius_mm;
    std::vector<double> beyond;
    for (std::size_t i = 0; i < n; ++i) {
        if (pop.dispositions[i] != PointDisposition::Evaluated) continue;
        ++d.evaluated_points;
        const PointDeviation& p = u.points[i];
        if (!p.is_valid() || !p.measurement) {
            ++d.query_failed;
            continue;
        }
        ++d.evaluated_valid;
        const double dist = p.measurement->distance_mm;
        if (!(dist > radius_mm)) continue;
        beyond.push_back(dist);
        switch (cls.points[i].state) {
            case ToleranceState::InTolerance: ++d.beyond_in_tolerance; break;
            case ToleranceState::OutOfTolerance: ++d.beyond_out_of_tolerance; break;
            case ToleranceState::Indeterminate: ++d.beyond_indeterminate; break;
            case ToleranceState::Unavailable: break;  // not reachable for a valid measurement
        }
        if (member[i] == 1) ++d.beyond_in_accepted_regions;
        else if (member[i] == 2) ++d.beyond_in_unsupported_exceedances;
        else ++d.beyond_in_no_region;
    }
    d.beyond_count = beyond.size();
    if (d.evaluated_valid > 0) {
        d.beyond_fraction = static_cast<double>(d.beyond_count) / static_cast<double>(d.evaluated_valid);
    }
    if (!beyond.empty()) {
        std::sort(beyond.begin(), beyond.end());
        const std::size_t m = beyond.size();
        d.min_mm = beyond.front();
        d.max_mm = beyond.back();
        d.median_mm = beyond[(m - m / 2) - 1];
        d.p95_mm = beyond[(m - m / 20) - 1];
    }
    out = d;
    return Status::ok();
}

}  // namespace scan_to_cad
