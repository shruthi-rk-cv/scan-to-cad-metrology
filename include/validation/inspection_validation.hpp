#ifndef SCAN_TO_CAD_VALIDATION_INSPECTION_VALIDATION_HPP
#define SCAN_TO_CAD_VALIDATION_INSPECTION_VALIDATION_HPP

// Controlled inspection validation (SPEC §9.5, §9.6, §10.4, §22.3). Validation
// code only: it may use the simulator and its ground truth; the production
// inspection and report code it calls receives only the scan, the supplied
// alignment, the CAD mesh and its own records. Nothing in the inspection path
// links this library.
//
// This is validation of the inspection chain with a SUPPLIED known alignment
// (identity). It isolates inspection behaviour from registration error and
// says nothing about automatic registration. The configuration below is a
// set of fixture parameters (docs/inspection_validation.md), not production
// defaults and not a manufacturing specification (SPEC §12, §24 D7). The
// expectations of each case were fixed from the geometry before execution.
//
// Ground-truth use (harness only): the independent analytic signed distance
// of the defected CAD point of each scan point (axis-aligned box) defines the
// analytically expected exceedance set. The only boundary treatment is the
// documented numerical bound B = 100 eps s and guard g = 2B of SPEC §15.1.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "report/inspection_report.hpp"
#include "validation/deviation_validation.hpp"

namespace scan_to_cad::validation {

// Fixture configuration shared by all cases.
inline constexpr double kToleranceMm = 0.25;
inline constexpr double kClusterRadiusMm = 1.0;
inline constexpr std::size_t kMinRegionPoints = 25;
inline constexpr std::size_t kCoverageSamples = 5000;
inline constexpr std::uint64_t kCoverageSeed = 7;
inline constexpr double kCoverageRadiusMm = 1.0;
inline constexpr std::size_t kCoverageMinSupport = 3;
inline constexpr double kCoverageMinFraction = 0.95;

struct InspectionCaseSpec {
    std::string name;
    DefectKind defect = DefectKind::None;
    bool partial_observation = false;      // view direction (0, 0, -1), grazing 0.1
    bool add_unsupported_points = false;   // 1 isolated point and a 3-point group
    bool registration_failed = false;      // harness-supplied failed gate
    // Expectations (fixed before execution).
    std::optional<Verdict> expected_verdict;
    std::size_t expected_regions = 0;
    std::optional<RegionDirection> expected_direction;
    std::size_t expected_isolated = 0;
    std::size_t expected_undersupported = 0;
    bool expect_coverage_sufficient = true;
    bool expect_defect_reason = false;
};

// The six fixed cases: pass, fail_outward, fail_inward, insufficient_coverage,
// inconclusive, registration_failure.
[[nodiscard]] std::vector<InspectionCaseSpec> inspection_validation_cases();

struct InspectionCaseResult {
    std::string name;
    std::string expected_verdict;  // "NONE" for no verdict
    std::string observed_verdict;
    std::vector<std::string> reasons;
    std::string registration_source;
    std::string deviation_mode;  // "UNAVAILABLE" without a measurement

    std::size_t scan_points = 0;
    std::optional<double> nominal_facing_area_fraction;  // simulator, not coverage
    double bound_mm = 0.0;  // B
    double guard_mm = 0.0;  // g = 2B

    // Pre-ROI classification and ROI ledger.
    std::size_t in_tolerance = 0, out_of_tolerance = 0, indeterminate = 0, query_failed = 0;
    std::size_t evaluated = 0, excluded_non_finite = 0, excluded_outside_roi = 0;

    // Defects.
    std::size_t regions = 0, isolated = 0, undersupported = 0;
    std::vector<std::size_t> region_point_counts;
    std::optional<double> peak_abs_deviation_mm;  // maximum over the regions
    std::string direction = "NONE";               // direction of the first region

    // Coverage.
    std::optional<double> coverage_fraction;
    std::string coverage_status = "UNAVAILABLE";
    std::size_t unobserved = 0;

    // Analytic expectation (harness-only).
    std::size_t analytic_exceeding = 0;  // samples with |sd| > t + g
    std::size_t analytic_boundary = 0;   // samples within g of the limit
    std::optional<double> analytic_peak_mm;
    std::size_t members_missing_from_regions = 0;  // analytic exceedance not a member
    std::size_t members_below_limit = 0;           // member with |sd| < t - g

    // Cross-artifact accounting.
    std::size_t csv_rows = 0, csv_true = 0, csv_false = 0, csv_empty = 0;
    std::size_t csv_evaluated = 0, csv_outside_roi = 0, csv_non_finite = 0;
    std::size_t heatmap_vertices = 0;

    // Failed checks, each with a description (empty means the case passed).
    std::vector<std::string> failures;
    [[nodiscard]] bool passed() const { return failures.empty(); }
};

// Everything the artifacts are built from, so that the caller can serialize
// and publish them from the same validated model.
struct InspectionCaseRun {
    InspectionReportModel model;
    InspectionCaseResult result;
};

// Runs one case on the STL at `cad_path`. A non-OK Status is a harness or
// production-code error; check failures are recorded in the result.
[[nodiscard]] Status run_inspection_case(const InspectionCaseSpec& spec,
                                         const std::string& cad_path,
                                         InspectionCaseRun& out);

// Deterministic text serializations (no timestamps or paths).
[[nodiscard]] std::string serialize_inspection_cases_csv(
    const std::vector<InspectionCaseResult>& results);
[[nodiscard]] std::string serialize_inspection_validation_summary(
    const std::vector<InspectionCaseResult>& results, const std::string& open3d_version);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_INSPECTION_VALIDATION_HPP
