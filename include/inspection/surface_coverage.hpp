#ifndef SCAN_TO_CAD_INSPECTION_SURFACE_COVERAGE_HPP
#define SCAN_TO_CAD_INSPECTION_SURFACE_COVERAGE_HPP

// Sampling-based estimate of how much of the required nominal CAD surface is
// supported by measured correspondences (SPEC §9.4, §11.1, §14). Millimetres,
// CAD frame, double precision.
//
// Method
// ------
//   1. Reference samples: sample_surface(mesh, reference_sample_count,
//      sampling_seed): equal-weight samples drawn uniformly with respect to
//      surface area (deterministic for a fixed seed). Because the samples have
//      equal weight, the area-weighted fraction of SPEC §9.4 equals the sample
//      fraction.
//   2. Required surface: the samples inside the ROI (inclusive box, nominal
//      CAD frame; all samples when no ROI is given). Denominator = their count.
//   3. Support points: closest CAD correspondences (`closest_cad_mm`) of
//      points that are Evaluated (inside the ROI) with a valid measurement.
//      Tolerance state and sign availability play no role: a defective surface
//      that was measured is observed. No deviation-based exclusion or
//      outlier-distance gate is applied (SPEC §11.1, §11.5).
//   4. A sample is supported iff at least min_support_points support points lie
//      within support_radius_mm of it (inclusive; exact double comparison,
//      NearestNeighborIndex::radius_neighbors). Duplicated or densely
//      concentrated correspondences each count.
//   5. coverage = supported / samples_in_roi, compared inclusively with
//      min_coverage_fraction in (0, 1]: coverage == minimum is sufficient.
//
// Undefined and degenerate cases are explicit and never sufficient:
//   EmptyRequiredSurface  no sample inside the ROI; the fraction is absent.
//   NoValidMeasurements   no support point (empty evaluated population or no
//                         valid measurement); the fraction is 0.
// Unobserved samples are returned (index, face, position, support count).
// A missing observation is not a defect: no defect region is derived from it.
//
// Parameters have no defaults (SPEC §9.4, §24 D7) and are independent of the
// manufacturing tolerance and of the defect-clustering radius (SPEC §12).
//
// Limitations. This is a correspondence-support estimate, not verified
// scanner visibility and not a guarantee of complete physical surface
// coverage.
//  * Sampling: the estimate depends on the sample count and seed and its
//    sampling error is not modelled; a small ROI contains few samples and a
//    coarse fraction.
//  * Projected outliers: a floating point projects onto the nearest surface
//    and can support a sample it did not observe.
//  * Nearby surfaces: a wall thinner than the support radius lets one side's
//    measurements support samples on the other side.
//  * Nonuniform scan density or repeated measurements: dense clusters can
//    leave neighbouring surface unsupported while duplicates inflate counts.
//  * Float32 candidate selection (SPEC §6.10) may attribute a point to a
//    neighbouring triangle.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "inspection/inspection_region.hpp"

namespace scan_to_cad {

struct CoverageParameters {
    std::size_t reference_sample_count = 0;  // >= 1
    std::uint64_t sampling_seed = 0;
    double support_radius_mm = 0.0;          // finite, > 0
    std::size_t min_support_points = 0;      // >= 1
    double min_coverage_fraction = 0.0;      // in (0, 1]
};

enum class CoverageStatus {
    Sufficient,
    BelowMinimum,
    NoValidMeasurements,
    EmptyRequiredSurface
};

struct UnobservedSample {
    std::size_t sample_index = 0;  // position in the draw order
    std::size_t face = 0;          // CAD triangle of the sample
    Eigen::Vector3d position_mm = Eigen::Vector3d::Zero();
    std::size_t support_count = 0;  // support points within the radius (< min)
};

struct CoverageResult {
    std::uint64_t mesh_fingerprint = 0;
    std::size_t input_points = 0;
    CoverageParameters parameters;
    std::size_t reference_samples = 0;  // drawn
    std::size_t samples_in_roi = 0;     // denominator
    std::size_t supported_samples = 0;
    std::size_t support_points = 0;
    // Absent iff status == EmptyRequiredSurface.
    std::optional<double> coverage_fraction;
    CoverageStatus status = CoverageStatus::EmptyRequiredSurface;
    std::vector<UnobservedSample> unobserved;  // samples in the ROI, draw order

    [[nodiscard]] bool sufficient() const { return status == CoverageStatus::Sufficient; }
};

// Error Status (with `out` unchanged) for invalid parameters, a mesh that is
// not the one the measurements refer to, structural inconsistency or a
// sampling failure.
[[nodiscard]] Status estimate_surface_coverage(
    const TriangleMesh& mesh, const UnsignedDeviationResult& unsigned_result,
    const InspectionPopulation& population,
    const std::optional<InspectionRegion>& region,
    const CoverageParameters& parameters, CoverageResult& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_SURFACE_COVERAGE_HPP
