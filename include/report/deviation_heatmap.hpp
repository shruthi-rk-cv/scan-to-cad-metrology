#ifndef SCAN_TO_CAD_REPORT_DEVIATION_HEATMAP_HPP
#define SCAN_TO_CAD_REPORT_DEVIATION_HEATMAP_HPP

// Colored PLY deviation heatmap (SPEC §11.4, §18.3).
//
// Vertices are the finite scan points whose aligned coordinate
// p_cad_aligned = T_scan_to_cad * p_scan is finite, in input order. Every
// other point is omitted and counted explicitly in HeatmapSummary
// (omitted_non_finite_scan, omitted_non_finite_aligned); it remains in the
// CSV. Finite points without a valid measurement are retained and drawn in
// the no-measurement colour; they are never coloured as a zero deviation.
//
// Colour policy (sRGB, linear interpolation, round half up, deterministic)
//   Signed mode, sign Determined:   diverging map over [-R, +R]
//                                   -R (33,102,172), 0 (247,247,247),
//                                   +R (178,24,43)
//   Signed mode, sign Ambiguous:    kHeatmapSignUndeterminedColor
//   UnsignedFallback, valid:        sequential map over [0, R] of the
//                                   unsigned magnitude (68,1,84) ->
//                                   (33,145,140) -> (253,231,37)
//   No valid measurement:           kHeatmapNoMeasurementColor
// Values beyond the range take the end colour. Normal-projected values are
// not coloured.
//
// Inspection results (SPEC §18.3). When DeviationExportInput::inspection is
// set, points with the disposition ExcludedOutsideRoi are omitted and counted
// in omitted_outside_roi, so that the vertices are the evaluated points with
// a finite aligned position. Colours, range accounting and the treatment of
// query failures, ambiguous signs and non-finite points are unchanged. Without
// inspection results the output is that of the deviation-only heatmap.
//
// R is the explicitly configured visualization range in millimetres: finite
// and positive, no default, independent of any manufacturing tolerance
// (SPEC §12).
//
// Range accounting. A valid value is counted exactly once as clipped_low
// (value < low end), at_low_endpoint (== low end), strictly_inside,
// at_high_endpoint (== R) or clipped_high (value > R). The low end is -R for
// the diverging map and 0 for the sequential map. Identities checked before
// writing (a violation is an internal error and nothing is written):
//   vertices + omitted_non_finite_scan + omitted_outside_roi
//       + omitted_non_finite_aligned == input_points
//   colored_valid + sign_undetermined + no_measurement == vertices
//   clipped_low + at_low_endpoint + strictly_inside + at_high_endpoint
//       + clipped_high == colored_valid

#include <cstddef>
#include <string>

#include "core/status.hpp"
#include "io/ply_writer.hpp"
#include "report/deviation_export.hpp"

namespace scan_to_cad {

enum class HeatmapColorMap { DivergingSigned, SequentialMagnitude };

// Names recorded in summaries.
[[nodiscard]] const char* heatmap_color_map_name(HeatmapColorMap map);

inline constexpr Rgb8 kHeatmapSignUndeterminedColor{255, 221, 0};
inline constexpr Rgb8 kHeatmapNoMeasurementColor{128, 128, 128};

struct HeatmapConfig {
    double range_mm = 0.0;  // no default: must be set, finite and > 0
    // false (default): a heatmap without any vertex is an error ("no point can
    // be written"). true: a structurally valid input without eligible vertices
    // (for example every point excluded or outside the ROI, a legitimate
    // insufficient-coverage outcome) returns success with an empty vertex set,
    // empty colours and the complete omission accounting; no vertex is
    // fabricated. Range, consistency and backend errors are never suppressed.
    bool allow_empty = false;
};

struct HeatmapSummary {
    HeatmapColorMap color_map = HeatmapColorMap::SequentialMagnitude;
    double range_mm = 0.0;
    std::size_t input_points = 0;
    std::size_t vertices = 0;
    std::size_t omitted_non_finite_scan = 0;
    std::size_t omitted_non_finite_aligned = 0;
    // Valid measurements whose closest point is outside the ROI; nonzero only
    // when inspection results are attached (see below).
    std::size_t omitted_outside_roi = 0;
    std::size_t colored_valid = 0;
    std::size_t sign_undetermined = 0;
    std::size_t no_measurement = 0;
    std::size_t clipped_low = 0;
    std::size_t at_low_endpoint = 0;
    std::size_t strictly_inside = 0;
    std::size_t at_high_endpoint = 0;
    std::size_t clipped_high = 0;
};

// Builds the vertices and colours without writing a file. On error the
// outputs are unchanged.
[[nodiscard]] Status build_deviation_heatmap(const DeviationExportInput& input,
                                             const HeatmapConfig& config,
                                             PointCloud& vertices,
                                             std::vector<Rgb8>& colors,
                                             HeatmapSummary& summary);

// Builds and writes `path` (must end in ".ply") through
// write_ply_colored_point_cloud (atomic, existing destination unchanged on
// failure). `summary` is assigned only on success.
[[nodiscard]] Status write_deviation_heatmap_ply(const std::string& path,
                                                 const DeviationExportInput& input,
                                                 const HeatmapConfig& config,
                                                 HeatmapSummary& summary);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_DEVIATION_HEATMAP_HPP
