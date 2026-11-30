#include "report/deviation_heatmap.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace scan_to_cad {

namespace {

struct Stop {
    double r, g, b;
};

constexpr Stop kNeg{33, 102, 172};
constexpr Stop kMid{247, 247, 247};
constexpr Stop kPos{178, 24, 43};
constexpr Stop kSeq0{68, 1, 84};
constexpr Stop kSeq1{33, 145, 140};
constexpr Stop kSeq2{253, 231, 37};

std::uint8_t channel(double a, double b, double w) {
    const double v = std::floor(a + w * (b - a) + 0.5);
    return static_cast<std::uint8_t>(std::clamp(v, 0.0, 255.0));
}

Rgb8 lerp(const Stop& a, const Stop& b, double w) {
    return Rgb8{channel(a.r, b.r, w), channel(a.g, b.g, w), channel(a.b, b.b, w)};
}

Rgb8 diverging(double v, double range) {
    const double t = std::clamp(v / range, -1.0, 1.0);
    return t < 0.0 ? lerp(kMid, kNeg, -t) : lerp(kMid, kPos, t);
}

Rgb8 sequential(double v, double range) {
    const double t = std::clamp(v / range, 0.0, 1.0);
    return t < 0.5 ? lerp(kSeq0, kSeq1, 2.0 * t) : lerp(kSeq1, kSeq2, 2.0 * t - 1.0);
}

}  // namespace

const char* heatmap_color_map_name(HeatmapColorMap map) {
    return map == HeatmapColorMap::DivergingSigned ? "DIVERGING_RDBU_3STOP"
                                                   : "SEQUENTIAL_VIRIDIS_3STOP";
}

Status build_deviation_heatmap(const DeviationExportInput& in,
                               const HeatmapConfig& config, PointCloud& vertices,
                               std::vector<Rgb8>& colors, HeatmapSummary& summary) {
    if (!std::isfinite(config.range_mm) || !(config.range_mm > 0.0)) {
        return Status::error("heatmap: the visualization range must be finite and positive");
    }
    RecordLedger ledger;
    Status s = validate_deviation_export_input(in, ledger);
    if (!s.is_ok()) {
        return s;
    }
    const bool signed_mode = in.decision.mode == DeviationMode::Signed;
    const double range = config.range_mm;
    HeatmapSummary h;
    h.color_map = signed_mode ? HeatmapColorMap::DivergingSigned
                              : HeatmapColorMap::SequentialMagnitude;
    h.range_mm = range;
    h.input_points = ledger.input_points;

    std::vector<Eigen::Vector3d> pts;
    std::vector<Rgb8> cols;
    for (std::size_t i = 0; i < ledger.input_points; ++i) {
        if (!in.scan_mm.is_finite(i)) {
            ++h.omitted_non_finite_scan;
            continue;
        }
        if (in.inspection != nullptr &&
            in.inspection->population.dispositions[i] == PointDisposition::ExcludedOutsideRoi) {
            ++h.omitted_outside_roi;  // not part of the inspected region (SPEC §18.3)
            continue;
        }
        const Eigen::Vector3d aligned = in.T_scan_to_cad.apply(in.scan_mm.point_mm(i));
        if (!aligned.allFinite()) {
            ++h.omitted_non_finite_aligned;
            continue;
        }
        const PointDeviation& u = in.unsigned_result.points[i];
        const PointSignedDeviation& g = in.signed_result.points[i];
        Rgb8 color = kHeatmapNoMeasurementColor;
        if (!u.is_valid()) {
            ++h.no_measurement;
        } else if (signed_mode && g.sign_state != SignState::Determined) {
            color = kHeatmapSignUndeterminedColor;
            ++h.sign_undetermined;
        } else {
            const double value = signed_mode ? g.signed_measurement->signed_distance_mm
                                             : u.measurement->distance_mm;
            const double low = signed_mode ? -range : 0.0;
            color = signed_mode ? diverging(value, range) : sequential(value, range);
            ++h.colored_valid;
            if (value < low) {
                ++h.clipped_low;
            } else if (value == low) {
                ++h.at_low_endpoint;
            } else if (value > range) {
                ++h.clipped_high;
            } else if (value == range) {
                ++h.at_high_endpoint;
            } else {
                ++h.strictly_inside;
            }
        }
        pts.push_back(aligned);
        cols.push_back(color);
    }
    h.vertices = pts.size();
    const bool ok =
        h.vertices + h.omitted_non_finite_scan + h.omitted_outside_roi +
                h.omitted_non_finite_aligned ==
            h.input_points &&
        h.colored_valid + h.sign_undetermined + h.no_measurement == h.vertices &&
        h.clipped_low + h.at_low_endpoint + h.strictly_inside + h.at_high_endpoint +
                h.clipped_high ==
            h.colored_valid;
    if (!ok) {
        return Status::error("heatmap: accounting identity violated (internal error)");
    }
    if (pts.empty() && config.allow_empty) {
        vertices = PointCloud();
        colors.clear();
        summary = h;
        return Status::ok();
    }
    PointCloud cloud;
    s = PointCloud::from_points(std::move(pts), cloud);
    if (!s.is_ok()) {
        return Status::error("heatmap: no point can be written (" + s.message() + ")");
    }
    vertices = std::move(cloud);
    colors = std::move(cols);
    summary = h;
    return Status::ok();
}

Status write_deviation_heatmap_ply(const std::string& path,
                                   const DeviationExportInput& input,
                                   const HeatmapConfig& config,
                                   HeatmapSummary& summary) {
    PointCloud vertices;
    std::vector<Rgb8> colors;
    HeatmapSummary h;
    Status s = build_deviation_heatmap(input, config, vertices, colors, h);
    if (!s.is_ok()) {
        return s;
    }
    s = write_ply_colored_point_cloud(path, vertices, colors);
    if (!s.is_ok()) {
        return s;
    }
    summary = h;
    return Status::ok();
}

}  // namespace scan_to_cad
