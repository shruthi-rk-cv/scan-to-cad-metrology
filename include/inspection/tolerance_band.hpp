#ifndef SCAN_TO_CAD_INSPECTION_TOLERANCE_BAND_HPP
#define SCAN_TO_CAD_INSPECTION_TOLERANCE_BAND_HPP

// Manufacturing tolerance band in millimetres (SPEC §9.2, §12, §24 D6).
//
// The band is [-t_minus, +t_plus] with t_minus >= 0 (inward, negative
// deviations) and t_plus >= 0 (outward, positive deviations). Both limits are
// explicit: there is no default tolerance value. Zero is a valid limit. The
// limits are inclusive: a deviation exactly on a limit is within tolerance.
//
// This type is separate from every numerical allowance of the code base: the
// Float32 backend consistency allowance, numerical test tolerances,
// registration acceptance thresholds and heatmap visualization ranges share
// no constants with it (SPEC §12). It carries no measurement uncertainty and
// no guard band, and no upper bound is imposed beyond finiteness (SPEC §9.2
// states none). Per-region overrides are not supported.

#include "core/status.hpp"

namespace scan_to_cad {

class ToleranceBand {
public:
    // A default-constructed band is unset: classification rejects it.
    ToleranceBand() = default;

    // Error Status unless both limits are finite and >= 0. A negative zero is
    // stored as +0.0. `out` is unchanged on error.
    [[nodiscard]] static Status create(double t_minus_mm, double t_plus_mm,
                                       ToleranceBand& out);
    // t_minus == t_plus == t_mm.
    [[nodiscard]] static Status create_symmetric(double t_mm, ToleranceBand& out);

    [[nodiscard]] bool is_set() const { return set_; }
    [[nodiscard]] double t_minus_mm() const { return t_minus_mm_; }
    [[nodiscard]] double t_plus_mm() const { return t_plus_mm_; }
    // Exact equality of the two limits. False for an unset band.
    [[nodiscard]] bool is_symmetric() const {
        return set_ && t_minus_mm_ == t_plus_mm_;
    }

private:
    bool set_ = false;
    double t_minus_mm_ = 0.0;
    double t_plus_mm_ = 0.0;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_TOLERANCE_BAND_HPP
