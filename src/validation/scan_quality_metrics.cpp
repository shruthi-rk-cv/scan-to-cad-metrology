#include "validation/scan_quality_metrics.hpp"

#include <algorithm>
#include <cmath>

namespace scan_to_cad::validation {

double analytic_box_signed_distance(const Eigen::Vector3d& p_mm) {
    const Eigen::Vector3d centre(20.0, 12.5, 5.0);
    const Eigen::Vector3d half(20.0, 12.5, 5.0);
    const Eigen::Vector3d q = (p_mm - centre).cwiseAbs() - half;
    return q.cwiseMax(0.0).norm() + std::min(q.maxCoeff(), 0.0);
}

double percentile_type7(const std::vector<double>& ascending, double p) {
    const std::size_t n = ascending.size();
    const double h = static_cast<double>(n - 1) * p;
    const double fl = std::floor(h);
    const std::size_t lo = static_cast<std::size_t>(fl);
    if (lo + 1 >= n) {
        return ascending[n - 1];
    }
    return ascending[lo] + (h - fl) * (ascending[lo + 1] - ascending[lo]);
}

ErrorSummary summarize_errors(const std::vector<double>& errors) {
    ErrorSummary s;
    s.n = errors.size();
    if (errors.empty()) {
        return s;
    }
    std::vector<double> abs_sorted;
    abs_sorted.reserve(errors.size());
    double mn = errors.front(), mx = errors.front();
    for (const double e : errors) {
        s.sum += e;
        s.sum_sq += e * e;
        s.sum_abs += std::fabs(e);
        abs_sorted.push_back(std::fabs(e));
        mn = std::min(mn, e);
        mx = std::max(mx, e);
    }
    std::sort(abs_sorted.begin(), abs_sorted.end());
    const double n = static_cast<double>(s.n);
    s.bias = s.sum / n;
    s.mae = s.sum_abs / n;
    s.rmse = std::sqrt(s.sum_sq / n);
    s.p50_abs = percentile_type7(abs_sorted, 0.50);
    s.p95_abs = percentile_type7(abs_sorted, 0.95);
    s.p99_abs = percentile_type7(abs_sorted, 0.99);
    s.max_abs = abs_sorted.back();
    s.min_signed = mn;
    s.max_signed = mx;
    return s;
}

RefLabel reference_label(double sd, double t_minus, double t_plus, double guard) {
    if (std::fabs(sd - t_plus) <= guard || std::fabs(sd + t_minus) <= guard) {
        return RefLabel::Boundary;
    }
    return (sd > t_plus || sd < -t_minus) ? RefLabel::Positive : RefLabel::Negative;
}

void ConfusionCounts::add(RefLabel reference, Prediction prediction) {
    std::size_t col = 2;
    switch (prediction) {
        case Prediction::OutOfTolerance: col = 0; break;
        case Prediction::InTolerance: col = 1; break;
        case Prediction::Indeterminate: ++unresolved_indeterminate; break;
        case Prediction::QueryFailed: ++unresolved_query_failed; break;
        case Prediction::NonFinite: ++unresolved_non_finite; break;
    }
    ++n[static_cast<std::size_t>(reference)][col];
}

std::size_t ConfusionCounts::total() const {
    std::size_t t = 0;
    for (const auto& row : n) {
        for (const std::size_t v : row) t += v;
    }
    return t;
}
std::size_t ConfusionCounts::boundary_total() const { return n[2][0] + n[2][1] + n[2][2]; }
std::size_t ConfusionCounts::unresolved_total() const { return n[0][2] + n[1][2] + n[2][2]; }
bool ConfusionCounts::consistent() const {
    return unresolved_total() ==
           unresolved_indeterminate + unresolved_query_failed + unresolved_non_finite;
}

namespace {
std::optional<double> ratio(std::size_t num, std::size_t den) {
    if (den == 0) return std::nullopt;
    return static_cast<double>(num) / static_cast<double>(den);
}
}  // namespace

std::optional<double> ConfusionCounts::precision_resolved() const { return ratio(tp(), tp() + fp()); }
std::optional<double> ConfusionCounts::recall_resolved() const { return ratio(tp(), tp() + fn()); }
std::optional<double> ConfusionCounts::recall_conservative() const {
    return ratio(tp(), tp() + fn() + unresolved_positive());
}
std::optional<double> ConfusionCounts::fpr_resolved() const { return ratio(fp(), fp() + tn()); }
std::optional<double> ConfusionCounts::unresolved_rate_positive() const {
    return ratio(unresolved_positive(), tp() + fn() + unresolved_positive());
}
std::optional<double> ConfusionCounts::unresolved_rate_negative() const {
    return ratio(unresolved_negative(), fp() + tn() + unresolved_negative());
}

void Fnv64::add_bytes(const void* data, std::size_t n) {
    const unsigned char* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < n; ++i) {
        h_ ^= p[i];
        h_ *= 1099511628211ULL;
    }
}

}  // namespace scan_to_cad::validation
