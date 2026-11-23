#ifndef SCAN_TO_CAD_CORE_UNITS_HPP
#define SCAN_TO_CAD_CORE_UNITS_HPP

// Length-unit conversion to millimetres (SPEC §2, §4.1, §4.2, §6.1, §13).
// Header-only; no file I/O and no dependency on other project modules
// (SPEC §3.2). All computation is in double precision.
//
// Non-finite coordinates (NaN, Inf) are passed through unchanged: their
// disposition belongs to the point ledger (SPEC §11). A finite input whose
// converted value is not finite (overflow) is an error (SPEC §13, §17).
// Parsing of unit strings and configuration handling are out of scope.

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

enum class LengthUnit {
    Millimetre,
    Centimetre,
    Metre,
    Micrometre,
    Inch
};

// Millimetres per one declared unit. On failure `factor_mm_per_unit` is left
// unchanged. The factor for Micrometre (0.001) is the nearest double and not
// exactly representable; the Inch factor is the exact definition 25.4 mm,
// likewise rounded to the nearest double.
[[nodiscard]] inline Status length_unit_to_mm_factor(
    LengthUnit unit, double& factor_mm_per_unit) {
    switch (unit) {
        case LengthUnit::Millimetre:
            factor_mm_per_unit = 1.0;
            return Status::ok();
        case LengthUnit::Centimetre:
            factor_mm_per_unit = 10.0;
            return Status::ok();
        case LengthUnit::Metre:
            factor_mm_per_unit = 1000.0;
            return Status::ok();
        case LengthUnit::Micrometre:
            factor_mm_per_unit = 0.001;
            return Status::ok();
        case LengthUnit::Inch:
            factor_mm_per_unit = 25.4;
            return Status::ok();
    }
    return Status::error("unsupported length unit");
}

// Converts a scalar length to millimetres. A non-finite value passes through
// unchanged. A finite value whose converted result is not finite is an
// error. On failure `out_mm` is left unchanged.
[[nodiscard]] inline Status convert_to_mm(double value, LengthUnit from,
                                          double& out_mm) {
    double factor = 0.0;
    const Status s = length_unit_to_mm_factor(from, factor);
    if (!s.is_ok()) {
        return s;
    }
    if (!std::isfinite(value)) {
        out_mm = value;
        return Status::ok();
    }
    const double result = value * factor;
    if (std::isfinite(value) && !std::isfinite(result)) {
        return Status::error("unit conversion overflow");
    }
    out_mm = result;
    return Status::ok();
}

// Converts every point in place to millimetres, preserving count and order.
// Atomic: all coordinates are validated before any change is committed, so
// on failure `points` is unchanged. An empty vector is a valid no-op, but an
// unsupported unit is still rejected.
[[nodiscard]] inline Status convert_points_to_mm(
    std::vector<Eigen::Vector3d>& points, LengthUnit from) {
    double factor = 0.0;
    const Status s = length_unit_to_mm_factor(from, factor);
    if (!s.is_ok()) {
        return s;
    }
    std::vector<Eigen::Vector3d> converted;
    converted.reserve(points.size());
    for (const Eigen::Vector3d& p : points) {
        Eigen::Vector3d q = p;
        for (int k = 0; k < 3; ++k) {
            if (std::isfinite(p[k])) {
                q[k] = p[k] * factor;
            }
        }
        for (int k = 0; k < 3; ++k) {
            if (std::isfinite(p[k]) && !std::isfinite(q[k])) {
                return Status::error("unit conversion overflow");
            }
        }
        converted.push_back(q);
    }
    points = std::move(converted);
    return Status::ok();
}

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CORE_UNITS_HPP
