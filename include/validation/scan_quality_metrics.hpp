#ifndef SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_METRICS_HPP
#define SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_METRICS_HPP

// Metric helpers of the scan-quality experiments (docs/scan_quality_validation.md).
// Validation code only. Pure functions on plain values: error summaries with
// explicit populations, three-class reference labels, and a confusion
// accounting that keeps boundary, unresolved and unavailable points visible.

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

namespace scan_to_cad::validation {

// Independent analytic signed distance to the axis-aligned 40 x 25 x 10 mm
// package box fixture (positive outside, negative inside).
[[nodiscard]] double analytic_box_signed_distance(const Eigen::Vector3d& p_mm);

// Percentile of an ascending-sorted, non-empty vector by linear interpolation
// between order statistics (type 7: h = (n - 1) p, p in [0, 1]).
[[nodiscard]] double percentile_type7(const std::vector<double>& ascending, double p);

// Summary of a population of signed errors. Empty populations have n = 0 and
// every statistic absent (never zero). The sums allow exact pooling.
struct ErrorSummary {
    std::size_t n = 0;
    double sum = 0.0, sum_sq = 0.0, sum_abs = 0.0;
    std::optional<double> bias, mae, rmse, p50_abs, p95_abs, p99_abs, max_abs;
    std::optional<double> min_signed, max_signed;
};
[[nodiscard]] ErrorSummary summarize_errors(const std::vector<double>& errors);

// Reference label of a distance against the band [-t_minus, +t_plus]: points
// within `guard` of a limit are Boundary (reported, never discarded).
enum class RefLabel { Positive = 0, Negative = 1, Boundary = 2 };  // Positive: out of tolerance
[[nodiscard]] RefLabel reference_label(double signed_distance_mm, double t_minus_mm,
                                       double t_plus_mm, double guard_mm);

// Classification outcome of the pipeline for one point.
enum class Prediction { OutOfTolerance, InTolerance, Indeterminate, QueryFailed, NonFinite };

// Complete accounting of one reference population: counts[reference][outcome]
// with outcome 0 = out of tolerance, 1 = in tolerance, 2 = unresolved.
// Unresolved points are additionally split by reason. The total equals the
// population size by construction; consistent() checks the reason split.
struct ConfusionCounts {
    std::array<std::array<std::size_t, 3>, 3> n{};
    std::size_t unresolved_indeterminate = 0;
    std::size_t unresolved_query_failed = 0;
    std::size_t unresolved_non_finite = 0;

    void add(RefLabel reference, Prediction prediction);
    [[nodiscard]] std::size_t total() const;
    [[nodiscard]] std::size_t tp() const { return n[0][0]; }
    [[nodiscard]] std::size_t fn() const { return n[0][1]; }
    [[nodiscard]] std::size_t unresolved_positive() const { return n[0][2]; }
    [[nodiscard]] std::size_t fp() const { return n[1][0]; }
    [[nodiscard]] std::size_t tn() const { return n[1][1]; }
    [[nodiscard]] std::size_t unresolved_negative() const { return n[1][2]; }
    [[nodiscard]] std::size_t boundary_total() const;
    [[nodiscard]] std::size_t unresolved_total() const;
    [[nodiscard]] bool consistent() const;

    // Resolved-only metrics are conditional on a resolved classification and
    // exclude boundary points; they are absent when the denominator is zero.
    [[nodiscard]] std::optional<double> precision_resolved() const;
    [[nodiscard]] std::optional<double> recall_resolved() const;
    // Unresolved positives counted as missed.
    [[nodiscard]] std::optional<double> recall_conservative() const;
    [[nodiscard]] std::optional<double> fpr_resolved() const;
    [[nodiscard]] std::optional<double> unresolved_rate_positive() const;
    [[nodiscard]] std::optional<double> unresolved_rate_negative() const;
};

// FNV-1a 64-bit accumulation over raw bytes (pairing fingerprints).
class Fnv64 {
public:
    void add_bytes(const void* data, std::size_t n);
    void add_u64(std::uint64_t v) { add_bytes(&v, sizeof v); }
    void add_double(double v) { add_bytes(&v, sizeof v); }
    [[nodiscard]] std::uint64_t value() const { return h_; }

private:
    std::uint64_t h_ = 1469598103934665603ULL;
};

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_METRICS_HPP
