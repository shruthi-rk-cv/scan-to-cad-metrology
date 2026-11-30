#ifndef SCAN_TO_CAD_VALIDATION_DEVIATION_VALIDATION_HPP
#define SCAN_TO_CAD_VALIDATION_DEVIATION_VALIDATION_HPP

// Focused synthetic validation of the deviation measurement and export
// (SPEC §10.4, §15.1, §16.1). Validation code only: it may use the simulator
// and its ground truth; the production deviation and report code it calls
// receives only the scan, the transform, the CAD mesh and its own records.
// Nothing in the inspection path links this library.
//
// The known true scan-to-CAD transform is supplied directly to the
// measurement, so that measurement accuracy is isolated from registration
// error. This is a statement about controlled, noise-free fixtures. The
// bounds below are numerical-consistency bounds of these fixtures (SPEC
// §15.1), not a global accuracy guarantee of the Float32 candidate selection
// (SPEC §6.10).
//
// Reference. The CAD fixture is an axis-aligned box; its analytic signed
// distance (positive outside) is, for centre c and half extents h,
//     q = |p - c| - h,  sd = ||max(q, 0)|| + min(max(q_x, q_y, q_z), 0)
// evaluated at the true CAD-frame point of each inlier. It is independent of
// the mesh queries under test and is used only here.
//
// Expected classes of an inlier are fixed from |sd| alone, before and
// independently of the measured value. With the Float32 allowance
// band = backend_consistency_tolerance_mm (SPEC §6.10, the definition of the
// ambiguity band), B = 100 eps s (SPEC §15.1, c = 100, s the largest
// coordinate magnitude of mesh, scan and aligned points of the case) and the
// derived guard g = 2 B:
//     |sd| <= g                 ZERO        numerically zero: OnSurface or
//                                           Ambiguous (WithinFloat32Band)
//     g < |sd| < band - g       AMBIGUOUS   Ambiguous (WithinFloat32Band)
//     band-g <= |sd| <= band+g  BOUNDARY    either state accepted
//     |sd| > band + g           DETERMINED  Determined, sign(sd)
// Every point (inliers and outliers) is expected to have a valid measurement.
// Any deviation from an expectation is a failure and is counted, never
// removed from the comparison. Outliers receive no injected-displacement or
// class expectation.

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "deviation/deviation_statistics.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "report/deviation_heatmap.hpp"
#include "sim/defect_injection.hpp"

namespace scan_to_cad::validation {

enum class DefectKind { None, Bump, Pocket };

struct DeviationCaseSpec {
    std::string name;
    bool nontrivial_transform = false;
    DefectKind defect = DefectKind::None;
    bool partial_observation_and_outliers = false;
};

// The five fixed cases: ideal, outward, inward, transformed, accounting.
[[nodiscard]] std::vector<DeviationCaseSpec> deviation_validation_cases();

struct ErrorMetrics {
    std::size_t count = 0;
    std::optional<double> bias;     // mean(measured - reference)
    std::optional<double> mae;
    std::optional<double> rmse;
    std::optional<double> max_abs;
};

enum ExpectedClass { kZero = 0, kAmbiguous = 1, kDetermined = 2, kBoundary = 3 };
enum ObservedState {
    kOnSurface = 0,       // Determined, exactly zero
    kAmbiguousBand = 1,   // Ambiguous, WithinFloat32Band
    kAmbiguousOther = 2,  // Ambiguous, another reason
    kDeterminedNonzero = 3,
    kNoMeasurement = 4
};

struct DeviationCaseResult {
    std::string name;
    // Configuration.
    std::uint64_t sampling_seed = 0;
    std::size_t sample_count = 0;
    std::string transform_description;
    std::string defect_description;
    std::string imperfections_description;
    DeviationMode observed_mode = DeviationMode::UnsignedFallback;
    std::vector<std::string> mode_reasons;
    double coordinate_scale_mm = 0.0;  // s
    double bound_mm = 0.0;             // B = 100 eps s
    double guard_mm = 0.0;             // g = 2 B
    double float32_band_min_mm = 0.0;  // smallest band over the inliers
    double float32_band_max_mm = 0.0;
    double heatmap_range_mm = 0.0;

    // Scan-point accounting (observed points, not nominal CAD coverage).
    std::size_t scan_points = 0, inlier_points = 0, outlier_points = 0;
    std::size_t removed_by_visibility = 0;
    std::optional<double> nominal_facing_area_fraction;  // simulator, not coverage
    RecordLedger ledger;
    std::size_t csv_rows = 0;
    HeatmapSummary heatmap;

    // Measurement availability.
    std::size_t expected_valid = 0, observed_valid = 0;
    // Inliers: expected class (from the analytic reference) against the
    // observed state, [expected][observed].
    std::array<std::size_t, 4> expected_class_counts{};
    std::array<std::array<std::size_t, 5>, 4> class_by_state{};
    // Sign agreement: denominator = every inlier expected Determined.
    std::size_t sign_denominator = 0, sign_agree = 0;
    // Outliers: observed only; no expectation exists.
    std::array<std::size_t, 5> outlier_states{};

    // Error metrics against the analytic reference (inliers).
    ErrorMetrics magnitude_vs_analytic;  // unsigned magnitude vs |sd|
    ErrorMetrics signed_vs_analytic;     // Determined signed vs sd
    // Injected displacement (CAD-normal), geometrically justified samples.
    std::size_t injected_samples = 0, injected_justified = 0;
    ErrorMetrics injected_magnitude;     // unsigned magnitude vs |delta|
    ErrorMetrics injected_signed;        // Determined signed vs delta

    // Failures (each must be zero).
    std::size_t fail_mode = 0, fail_query = 0, fail_state = 0, fail_sign = 0;
    std::size_t fail_magnitude = 0, fail_signed = 0, fail_accounting = 0;
    [[nodiscard]] bool passed() const {
        return fail_mode + fail_query + fail_state + fail_sign + fail_magnitude +
                   fail_signed + fail_accounting ==
               0;
    }
    DeviationStatisticsSummary statistics;
};

// Owns everything the exporters need so that the representative artifacts
// can be written from the same measurement.
struct DeviationCaseRun {
    TriangleMesh mesh;
    PointCloud scan;
    RigidTransform T_scan_to_cad_true;
    UnsignedDeviationResult unsigned_result;
    SignedDeviationResult signed_result;
    DeviationModeDecision decision;
    DeviationCaseResult result;
};

// Visualization range used for every case (not a tolerance, SPEC §12).
inline constexpr double kHeatmapRangeMm = 0.5;

// Scan sample count and sampling seed of every fixture case (shared with the
// inspection validation, which uses the same fixture and defects).
inline constexpr std::size_t kSampleCount = 20000;
inline constexpr std::uint64_t kSamplingSeed = 20240601;

// The injected defect of a case on the package-box fixture (face 3, centre
// barycentric (0.25, 0.25, 0.5), support radius 5 mm; Gaussian bump +0.5 mm
// with sigma 2 mm, or flat pocket -0.5 mm). Empty for DefectKind::None.
[[nodiscard]] std::vector<DefectSpec> make_defects(DefectKind kind);

// Runs one case on the STL at `cad_path` (millimetres). A non-OK Status is a
// harness or production-code error; measurement failures are recorded in the
// result's failure counters.
[[nodiscard]] Status run_deviation_case(const DeviationCaseSpec& spec,
                                        const std::string& cad_path,
                                        DeviationCaseRun& out);

// Deterministic text serializations (no timestamps or paths).
[[nodiscard]] std::string serialize_case_metrics_csv(
    const std::vector<DeviationCaseResult>& results);
[[nodiscard]] std::string serialize_validation_summary(
    const std::vector<DeviationCaseResult>& results,
    const std::string& open3d_version);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_DEVIATION_VALIDATION_HPP
