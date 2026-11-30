#include "inspection/tolerance_band.hpp"

#include <cmath>

namespace scan_to_cad {

Status ToleranceBand::create(double t_minus_mm, double t_plus_mm, ToleranceBand& out) {
    if (!std::isfinite(t_minus_mm)) {
        return Status::error("tolerance: t_minus_mm is not finite");
    }
    if (!std::isfinite(t_plus_mm)) {
        return Status::error("tolerance: t_plus_mm is not finite");
    }
    if (t_minus_mm < 0.0) {
        return Status::error("tolerance: t_minus_mm is negative");
    }
    if (t_plus_mm < 0.0) {
        return Status::error("tolerance: t_plus_mm is negative");
    }
    ToleranceBand b;
    b.set_ = true;
    // Adding +0.0 turns a negative zero into +0.0.
    b.t_minus_mm_ = t_minus_mm + 0.0;
    b.t_plus_mm_ = t_plus_mm + 0.0;
    out = b;
    return Status::ok();
}

Status ToleranceBand::create_symmetric(double t_mm, ToleranceBand& out) {
    return create(t_mm, t_mm, out);
}

}  // namespace scan_to_cad
