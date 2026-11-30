#ifndef SCAN_TO_CAD_DEVIATION_DEVIATION_STATISTICS_HPP
#define SCAN_TO_CAD_DEVIATION_DEVIATION_STATISTICS_HPP

// Descriptive deviation statistics and the shared consistency check of the
// deviation records (SPEC §2 Statistics, §6.6, §9.1, §11, §13). Millimetres,
// double precision. No manufacturing tolerance, out-of-tolerance fraction or
// verdict is computed here (SPEC §12).
//
// Measurement populations
// -----------------------
// Four populations are reported separately and are never merged. Each carries
// its explicit count N, which is the denominator of every statistic of that
// population.
//   UnsignedMagnitude          every record with a valid unsigned measurement
//                              (both deviation modes), value = distance_mm.
//                              Sign-ambiguous records remain members, so the
//                              headline magnitude statistics hide nothing.
//   SignedDetermined           records with sign_state Determined (Signed mode
//                              only), value = signed_distance_mm.
//   NormalProjectedMagnitude   records with a normal-projected value,
//                              value = |(p - c) . n|.
//   NormalProjectedDirectional records with a normal-projected value whose
//                              sign_state is Determined, value = (p - c) . n.
// Normal-projected statistics are approximations (SPEC §2): the value is not
// a point-to-mesh distance. Determined is a conservative eligibility
// criterion for directional statistics (it excludes values inside the
// Float32 ambiguity band, SPEC §9.1), not an independent proof of the
// accuracy of the normal projection. Records are excluded from the
// directional population by reason and counted: Ambiguous sign, mode not
// Signed (NotAttempted), and absent normal. No zero is substituted for any
// missing, ambiguous or invalid measurement, and no record is dropped by the
// magnitude of its deviation (SPEC §11.1).
//
// Definitions
// -----------
//   mean_signed_mm  mean of the stored signed values (signed populations).
//   mean_abs_mm     mean of |x|.
//   std_dev_mm      population standard deviation (divisor N) of the stored
//                   values: the signed values for signed populations, the
//                   magnitudes for magnitude populations. Zero for N = 1.
//   rms_mm          sqrt(sum x^2 / N).
//   max_abs_mm      max |x|.
//   p95_abs_mm      nearest-rank 95th percentile of |x|: the k-th smallest
//                   magnitude with k = ceil(0.95 N), computed in integers as
//                   k = N - floor(N / 20), which cannot overflow.
// Sums are taken over the values sorted in ascending order with Neumaier
// compensated summation, and the variance is a two-pass computation about the
// compensated mean. The sorted multiset does not depend on input order, so
// every statistic is bitwise invariant under permutation of the points
// (SPEC §6.6). An empty population has count 0 and every statistic absent
// (std::nullopt): never NaN, Inf or zero. A non-finite input or result is an
// error and the output is unchanged.

#include <cstddef>
#include <optional>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"

namespace scan_to_cad {

// Counts recomputed from the records themselves (never copied from the stored
// counts of the results).
struct RecordLedger {
    std::size_t input_points = 0;
    std::size_t excluded_non_finite = 0;
    std::size_t query_failed = 0;
    std::size_t measured = 0;  // valid unsigned measurements
    std::size_t not_attempted = 0;
    std::size_t determined = 0;
    std::size_t ambiguous = 0;
};

// Validates, before statistics or export, that the unsigned records, the
// signed records, the mode decision and the mesh form one consistent set:
//   - equal sizes, record index == position, non-empty;
//   - mesh_fingerprint of the unsigned result, the decision and `mesh` agree;
//   - every stored count of both results equals the recount over the records,
//     and both accounting identities hold;
//   - measurement presence equals Valid; measurement values are finite, the
//     distance is >= 0 and the face index is in range;
//   - sign states match the mode (Signed: no NotAttempted; UnsignedFallback:
//     only NotAttempted or NoUnsignedMeasurement) and the validity of the
//     unsigned record;
//   - a Determined record has a signed value whose magnitude equals the
//     unsigned distance exactly, whose side matches the sign (OnSurface only
//     for distance 0, Outside > 0, Inside < 0); other states have no signed
//     value; Ambiguous holds if and only if an ambiguity reason is given;
//   - a normal-projected value exists only for a valid measurement, is finite
//     with a finite unit reference normal, and for a Determined record its
//     sign agrees with the side.
// Error Status describing the first violation; `ledger` is unchanged on
// error.
[[nodiscard]] Status validate_deviation_records(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result, const TriangleMesh& mesh,
    const DeviationModeDecision& decision, RecordLedger& ledger);

enum class StatisticsPopulation {
    UnsignedMagnitude,
    SignedDetermined,
    NormalProjectedMagnitude,
    NormalProjectedDirectional
};

struct DeviationStatistics {
    StatisticsPopulation population = StatisticsPopulation::UnsignedMagnitude;
    std::size_t count = 0;  // N, the denominator of every statistic below
    // Present when count > 0 (mean_signed_mm only for signed populations).
    std::optional<double> mean_signed_mm;
    std::optional<double> mean_abs_mm;
    std::optional<double> std_dev_mm;
    std::optional<double> rms_mm;
    std::optional<double> max_abs_mm;
    std::optional<double> p95_abs_mm;
};

struct DeviationStatisticsSummary {
    DeviationMode mode = DeviationMode::UnsignedFallback;
    RecordLedger ledger;
    // Normal-projected membership: present = directional + excluded_ambiguous
    // + excluded_mode_not_signed; absent counts valid records without a value.
    std::size_t np_present = 0;
    std::size_t np_directional = 0;
    std::size_t np_excluded_ambiguous = 0;
    std::size_t np_excluded_mode_not_signed = 0;
    std::size_t np_absent = 0;
    DeviationStatistics unsigned_magnitude;
    // Signed mode only; its count may be zero.
    std::optional<DeviationStatistics> signed_determined;
    DeviationStatistics normal_projected_magnitude;
    DeviationStatistics normal_projected_directional;
};

// Runs validate_deviation_records and computes the statistics of the four
// populations. On error `out` is unchanged.
[[nodiscard]] Status summarize_deviation_statistics(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result, const TriangleMesh& mesh,
    const DeviationModeDecision& decision, DeviationStatisticsSummary& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_DEVIATION_DEVIATION_STATISTICS_HPP
