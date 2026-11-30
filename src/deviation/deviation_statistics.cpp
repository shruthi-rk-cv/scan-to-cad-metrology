#include "deviation/deviation_statistics.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace scan_to_cad {

namespace {

Status invalid(const std::string& what) {
    return Status::error("deviation records: " + what);
}

std::string at(std::size_t i) { return " (record " + std::to_string(i) + ")"; }

// Neumaier compensated sum of an already ordered sequence.
double compensated_sum(const std::vector<double>& ordered) {
    double sum = 0.0;
    double c = 0.0;
    for (const double x : ordered) {
        const double t = sum + x;
        if (std::fabs(sum) >= std::fabs(x)) {
            c += (sum - t) + x;
        } else {
            c += (x - t) + sum;
        }
        sum = t;
    }
    return sum + c;
}

// Statistics of `values` (signed populations: the signed values; magnitude
// populations: non-negative magnitudes).
Status compute_statistics(StatisticsPopulation population, bool is_signed,
                          std::vector<double> values, DeviationStatistics& out) {
    DeviationStatistics s;
    s.population = population;
    s.count = values.size();
    for (const double v : values) {
        if (!std::isfinite(v)) {
            return Status::error("statistics: a population value is not finite");
        }
    }
    if (values.empty()) {
        out = s;
        return Status::ok();
    }
    const double n = static_cast<double>(values.size());
    std::sort(values.begin(), values.end());
    std::vector<double> mags(values.size());
    std::transform(values.begin(), values.end(), mags.begin(),
                   [](double v) { return std::fabs(v); });
    std::sort(mags.begin(), mags.end());

    // Adding +0.0 turns a negative zero into +0.0.
    const double mean_value = compensated_sum(values) / n + 0.0;
    const double mean_abs = compensated_sum(mags) / n + 0.0;

    std::vector<double> sq_dev(values.size());
    std::transform(values.begin(), values.end(), sq_dev.begin(),
                   [&](double v) { return (v - mean_value) * (v - mean_value); });
    std::sort(sq_dev.begin(), sq_dev.end());
    const double variance = compensated_sum(sq_dev) / n;

    std::vector<double> sq(mags.size());
    std::transform(mags.begin(), mags.end(), sq.begin(),
                   [](double v) { return v * v; });
    const double rms = std::sqrt(compensated_sum(sq) / n);

    // Nearest rank k = ceil(0.95 N) = N - floor(N / 20); 1 <= k <= N.
    const std::size_t k = mags.size() - mags.size() / 20;

    const double std_dev = std::sqrt(variance) + 0.0;
    if (!std::isfinite(mean_value) || !std::isfinite(mean_abs) ||
        !std::isfinite(std_dev) || !std::isfinite(rms)) {
        return Status::error("statistics: a statistic is not finite");
    }
    if (is_signed) {
        s.mean_signed_mm = mean_value;
    }
    s.mean_abs_mm = mean_abs;
    s.std_dev_mm = std_dev;
    s.rms_mm = rms;
    s.max_abs_mm = mags.back();
    s.p95_abs_mm = mags[k - 1];
    out = s;
    return Status::ok();
}

}  // namespace

Status validate_deviation_records(const UnsignedDeviationResult& u,
                                  const SignedDeviationResult& g,
                                  const TriangleMesh& mesh,
                                  const DeviationModeDecision& decision,
                                  RecordLedger& ledger) {
    const std::size_t n = u.points.size();
    if (n == 0) {
        return invalid("no records");
    }
    if (g.points.size() != n) {
        return invalid("signed and unsigned record counts differ");
    }
    const std::uint64_t fp = mesh_fingerprint(mesh);
    if (u.mesh_fingerprint != fp) {
        return invalid("unsigned result refers to a different mesh");
    }
    if (decision.mesh_fingerprint != fp) {
        return invalid("mode decision refers to a different mesh");
    }
    const bool signed_mode = decision.mode == DeviationMode::Signed;

    RecordLedger r;
    r.input_points = n;
    std::size_t no_unsigned = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const PointDeviation& pu = u.points[i];
        const PointSignedDeviation& ps = g.points[i];
        if (pu.index != i || ps.index != i) {
            return invalid("record index differs from its position" + at(i));
        }
        if (pu.measurement.has_value() != pu.is_valid()) {
            return invalid("measurement presence differs from validity" + at(i));
        }
        if (!pu.is_valid()) {
            if (pu.validity == DeviationValidity::NonFinitePoint) {
                ++r.excluded_non_finite;
            } else {
                ++r.query_failed;
            }
            ++no_unsigned;
            if (ps.sign_state != SignState::NoUnsignedMeasurement ||
                ps.signed_measurement.has_value() ||
                ps.normal_projected.has_value() ||
                ps.ambiguity != SignAmbiguity::None) {
                return invalid("signed record of an unmeasured point carries data" +
                               at(i));
            }
            continue;
        }
        ++r.measured;
        const SurfaceMeasurement& m = *pu.measurement;
        if (!m.point_cad_mm.allFinite() || !m.closest_cad_mm.allFinite() ||
            !std::isfinite(m.distance_mm) || m.distance_mm < 0.0) {
            return invalid("measurement is not finite or negative" + at(i));
        }
        if (m.face >= mesh.triangle_count()) {
            return invalid("face index out of range" + at(i));
        }
        if (ps.sign_state == SignState::NoUnsignedMeasurement) {
            return invalid("valid measurement without sign state" + at(i));
        }
        if (signed_mode) {
            if (ps.sign_state == SignState::NotAttempted) {
                return invalid("NotAttempted record in Signed mode" + at(i));
            }
        } else if (ps.sign_state != SignState::NotAttempted) {
            return invalid("sign state in UnsignedFallback mode" + at(i));
        }
        if ((ps.sign_state == SignState::Ambiguous) !=
            (ps.ambiguity != SignAmbiguity::None)) {
            return invalid("ambiguity reason inconsistent with sign state" +
                           at(i));
        }
        if (ps.signed_measurement.has_value() !=
            (ps.sign_state == SignState::Determined)) {
            return invalid("signed value inconsistent with sign state" + at(i));
        }
        switch (ps.sign_state) {
            case SignState::NotAttempted: ++r.not_attempted; break;
            case SignState::Determined: ++r.determined; break;
            case SignState::Ambiguous: ++r.ambiguous; break;
            case SignState::NoUnsignedMeasurement: break;
        }
        if (ps.signed_measurement.has_value()) {
            const SignedMeasurement& sm = *ps.signed_measurement;
            if (!std::isfinite(sm.signed_distance_mm) ||
                std::fabs(sm.signed_distance_mm) != m.distance_mm) {
                return invalid("signed magnitude differs from the unsigned distance" +
                               at(i));
            }
            const bool side_ok =
                (sm.side == SideOfSurface::OnSurface &&
                 m.distance_mm == 0.0 && sm.signed_distance_mm == 0.0) ||
                (sm.side == SideOfSurface::Outside && m.distance_mm > 0.0 &&
                 sm.signed_distance_mm > 0.0) ||
                (sm.side == SideOfSurface::Inside && m.distance_mm > 0.0 &&
                 sm.signed_distance_mm < 0.0);
            if (!side_ok) {
                return invalid("side inconsistent with the signed value" + at(i));
            }
        }
        if (ps.normal_projected.has_value()) {
            const NormalProjectedDeviation& np = *ps.normal_projected;
            if (!std::isfinite(np.value_mm) || !np.reference_normal.allFinite()) {
                return invalid("normal-projected value is not finite" + at(i));
            }
            if (ps.signed_measurement.has_value()) {
                const SideOfSurface side = ps.signed_measurement->side;
                const bool np_ok = (side == SideOfSurface::Outside && np.value_mm > 0.0) ||
                                   (side == SideOfSurface::Inside && np.value_mm < 0.0) ||
                                   (side == SideOfSurface::OnSurface && np.value_mm == 0.0);
                if (!np_ok) {
                    return invalid("normal-projected sign disagrees with the side" +
                                   at(i));
                }
            }
        }
    }

    // Stored counts against the recount, then both identities.
    const DeviationCounts& uc = u.counts;
    if (uc.input_points != n || uc.excluded_non_finite != r.excluded_non_finite ||
        uc.query_failed != r.query_failed || uc.measured != r.measured ||
        uc.input_points !=
            uc.excluded_non_finite + uc.query_failed + uc.measured) {
        return invalid("stored unsigned counts differ from the records");
    }
    const SignCounts& sc = g.counts;
    if (sc.input_points != n || sc.unsigned_valid != r.measured ||
        sc.no_unsigned_measurement != no_unsigned ||
        sc.not_attempted != r.not_attempted || sc.determined != r.determined ||
        sc.ambiguous != r.ambiguous ||
        sc.input_points != sc.no_unsigned_measurement + sc.not_attempted +
                               sc.determined + sc.ambiguous ||
        sc.unsigned_valid != sc.not_attempted + sc.determined + sc.ambiguous) {
        return invalid("stored sign counts differ from the records");
    }
    ledger = r;
    return Status::ok();
}

Status summarize_deviation_statistics(const UnsignedDeviationResult& u,
                                      const SignedDeviationResult& g,
                                      const TriangleMesh& mesh,
                                      const DeviationModeDecision& decision,
                                      DeviationStatisticsSummary& out) {
    DeviationStatisticsSummary s;
    s.mode = decision.mode;
    Status st = validate_deviation_records(u, g, mesh, decision, s.ledger);
    if (!st.is_ok()) {
        return st;
    }
    std::vector<double> magnitude, signed_values, np_magnitude, np_directional;
    for (std::size_t i = 0; i < u.points.size(); ++i) {
        if (!u.points[i].is_valid()) {
            continue;
        }
        const PointSignedDeviation& ps = g.points[i];
        magnitude.push_back(u.points[i].measurement->distance_mm);
        if (ps.sign_state == SignState::Determined) {
            signed_values.push_back(ps.signed_measurement->signed_distance_mm);
        }
        if (!ps.normal_projected.has_value()) {
            ++s.np_absent;
            continue;
        }
        ++s.np_present;
        np_magnitude.push_back(std::fabs(ps.normal_projected->value_mm));
        switch (ps.sign_state) {
            case SignState::Determined:
                ++s.np_directional;
                np_directional.push_back(ps.normal_projected->value_mm);
                break;
            case SignState::Ambiguous: ++s.np_excluded_ambiguous; break;
            default: ++s.np_excluded_mode_not_signed; break;
        }
    }
    st = compute_statistics(StatisticsPopulation::UnsignedMagnitude, false,
                            std::move(magnitude), s.unsigned_magnitude);
    if (st.is_ok() && decision.mode == DeviationMode::Signed) {
        DeviationStatistics d;
        st = compute_statistics(StatisticsPopulation::SignedDetermined, true,
                                std::move(signed_values), d);
        s.signed_determined = d;
    }
    if (st.is_ok()) {
        st = compute_statistics(StatisticsPopulation::NormalProjectedMagnitude,
                                false, std::move(np_magnitude),
                                s.normal_projected_magnitude);
    }
    if (st.is_ok()) {
        st = compute_statistics(StatisticsPopulation::NormalProjectedDirectional,
                                true, std::move(np_directional),
                                s.normal_projected_directional);
    }
    if (!st.is_ok()) {
        return st;
    }
    out = std::move(s);
    return Status::ok();
}

}  // namespace scan_to_cad
