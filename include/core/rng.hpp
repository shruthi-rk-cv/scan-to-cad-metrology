#ifndef SCAN_TO_CAD_CORE_RNG_HPP
#define SCAN_TO_CAD_CORE_RNG_HPP

// Seeded random-number wrapper (SPEC §6.1, §14). Header-only; no file I/O and
// no dependency on other project modules (SPEC §3.2). The engine is
// std::mt19937_64 seeded directly with a std::uint64_t; std::random_device is
// never used (SPEC §14).

#include <cmath>
#include <cstdint>
#include <random>

#include "core/status.hpp"

namespace scan_to_cad {

class SeededRng {
public:
    // Any seed value is valid.
    explicit SeededRng(std::uint64_t seed) : seed_(seed), engine_(seed) {}

    // The seed given at construction, unaffected by later draws.
    [[nodiscard]] std::uint64_t seed() const { return seed_; }

    // Stable engine identifier for recording in manifests (SPEC §10.3, §14).
    [[nodiscard]] static const char* engine_id() { return "std::mt19937_64"; }

    // Next raw 64-bit engine output.
    std::uint64_t next_u64() { return engine_(); }

    // Uniform double on [0, 1): the upper 53 bits of one next_u64() draw
    // scaled by 2^-53. Consumes exactly one engine draw. The result is an
    // integer multiple of 2^-53 and is strictly below 1.
    double uniform_01() {
        return static_cast<double>(next_u64() >> 11) * kTwoPowMinus53;
    }

    // Uniform double on [lo, hi]. Requires finite lo and hi with lo <= hi.
    // When lo == hi the result is lo and no engine draw is consumed;
    // otherwise exactly one uniform_01() draw is consumed.
    //
    // The result is the convex combination lo*(1-u) + hi*u, which avoids
    // forming hi - lo (that difference can overflow for finite bounds of
    // opposite sign), then clamped to [lo, hi] to remove rounding excursions.
    // Because the bounds are finite, the clamped result is always finite.
    //
    // On invalid arguments `out` is unchanged and the engine state does not
    // advance.
    [[nodiscard]] Status uniform(double lo, double hi, double& out) {
        if (!std::isfinite(lo) || !std::isfinite(hi)) {
            return Status::error("uniform bounds must be finite");
        }
        if (lo > hi) {
            return Status::error("uniform bounds require lo <= hi");
        }
        if (lo == hi) {
            out = lo;
            return Status::ok();
        }
        const double u = uniform_01();
        double r = lo * (1.0 - u) + hi * u;
        if (r < lo) {
            r = lo;
        }
        if (r > hi) {
            r = hi;
        }
        out = r;
        return Status::ok();
    }

    // Normal sample with the given mean and standard deviation sigma_mm (mm),
    // by the Marsaglia polar method. Requires finite mean and finite
    // sigma_mm >= 0. When sigma_mm == 0 the result is mean and no engine draw
    // is consumed.
    //
    // Algorithm: draw u = 2a - 1 and v = 2b - 1 from uniform_01() (each in
    // [-1, 1)) until 0 < s = u*u + v*v < 1, then z = u * sqrt(-2 ln(s) / s)
    // is standard normal and the result is mean + sigma_mm * z. The second
    // variate v * sqrt(-2 ln(s) / s) is discarded; nothing is cached between
    // calls, so the single engine stream fully determines the results.
    //
    // Numerical notes: s is bounded below by a positive multiple of 2^-104 for
    // accepted pairs, so -2 ln(s) / s and z remain finite. Only the final
    // mean + sigma_mm * z can overflow (for very large sigma_mm or mean).
    // std::log is a transcendental function whose last-bit result may differ
    // between standard-library implementations, so Gaussian values are
    // repeatable for a given seed and build (SPEC §14) but are not promised to
    // be bit-identical across platforms. The raw engine, uniform_01() and
    // uniform() use only exactly specified operations.
    //
    // On invalid arguments, or when the final result is not finite, `out` is
    // unchanged and the engine state is exactly as it was before the call.
    [[nodiscard]] Status normal(double mean, double sigma_mm, double& out) {
        if (!std::isfinite(mean)) {
            return Status::error("normal mean must be finite");
        }
        if (!std::isfinite(sigma_mm) || sigma_mm < 0.0) {
            return Status::error(
                "normal sigma must be finite and non-negative");
        }
        if (sigma_mm == 0.0) {
            out = mean;
            return Status::ok();
        }
        const std::mt19937_64 saved_engine = engine_;
        double u = 0.0;
        double s = 0.0;
        do {
            u = 2.0 * uniform_01() - 1.0;
            const double v = 2.0 * uniform_01() - 1.0;
            s = u * u + v * v;
        } while (s == 0.0 || s >= 1.0);
        const double z = u * std::sqrt(-2.0 * std::log(s) / s);
        const double result = mean + sigma_mm * z;
        if (!std::isfinite(result)) {
            engine_ = saved_engine;
            return Status::error("normal sample overflows the double range");
        }
        out = result;
        return Status::ok();
    }

private:
    // 2^-53, exactly representable as a double.
    static constexpr double kTwoPowMinus53 = 0x1.0p-53;

    std::uint64_t seed_;
    std::mt19937_64 engine_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CORE_RNG_HPP
