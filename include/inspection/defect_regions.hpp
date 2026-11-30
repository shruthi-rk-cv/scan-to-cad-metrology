#ifndef SCAN_TO_CAD_INSPECTION_DEFECT_REGIONS_HPP
#define SCAN_TO_CAD_INSPECTION_DEFECT_REGIONS_HPP

// Spatial grouping of out-of-tolerance measurements into defect regions
// (SPEC §9.3, §11.1). Millimetres, CAD frame, double precision.
//
// Algorithm
// ---------
// Candidates are the evaluated points (inside the ROI) whose tolerance state
// is OutOfTolerance. Two candidates are adjacent iff the squared distance
// between their closest CAD correspondences, computed in double, does not
// exceed cluster_radius_mm^2 (inclusive; NearestNeighborIndex::radius_neighbors).
// Regions are the connected components of that relation (single linkage),
// found with union-find in which the smaller root always survives, so the
// root of a component is its smallest original scan index. Region identifiers
// are the zero-based ranks of the components by that smallest index. Members
// are listed in ascending original scan index. Because adjacency is a
// symmetric set relation fixed by exact comparisons, membership and
// identifiers do not depend on the order in which the backend enumerates
// neighbours. They are determined by the original scan indices; no claim is
// made for arbitrary reordering of the scan.
//
// A component is ACCEPTED as a defect region iff its point count is at least
// min_region_points. Other components are unsupported: a single point is an
// isolated exceedance, two or more are an undersupported exceedance. The
// members of unsupported components keep their OutOfTolerance classification,
// remain in the accounting and are never labelled sensor noise: small point
// support does not prove a physical defect is absent. No parameter has a
// default (SPEC §8.5, §9.4); minimum-area filtering and physical defect-area
// estimation are not implemented.
//
// Coordinate space. Grouping uses the closest CAD correspondence of each
// measurement (`closest_cad_mm`), the nominal-surface footprint of the
// exceedance. It does not depend on the magnitude of the deviation.
//
// Descriptors
// -----------
// All sums run over the members in ascending scan index, so accumulation is
// deterministic. centroid_cad_mm is the arithmetic mean of the members'
// closest CAD points and is not guaranteed to lie on the surface.
// bbox_min/max_cad_mm is the axis-aligned box of those points; it is not a
// defect area, and neither are the point count or density. peak_* refers to the
// largest unsigned distance, ties resolved to the smallest scan index. Signed
// quantities and `direction` use only members with a Determined sign;
// Positive or Negative direction does not imply the ambiguous members share it
// (their count is reported). In UnsignedFallback mode the direction is
// Undetermined. A non-finite descriptor is an error.
//
// Accounting
//   candidate_points = points_in_regions + isolated + undersupported
//   points_in_regions = sum of region point counts
//
// Limitations
//  * Euclidean proximity: points on nearby but distinct surfaces (opposite
//    sides of a thin wall, adjacent faces at an edge) merge when their
//    correspondences are within the radius. No face-adjacency segmentation.
//  * Single-linkage chaining: a sparse chain of points spaced by at most the
//    radius forms one region.
//  * Scan density: a physical defect sampled by fewer points than
//    min_region_points is not accepted.
//  * Projected outliers: a floating point projects onto the surface and can
//    start or join a region; no deviation-based exclusion is permitted
//    (SPEC §11.1).
//  * The tolerance quantity inherits the Float32 candidate-selection caveat
//    of SPEC §6.10.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"
#include "deviation/signed_deviation.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/tolerance_classification.hpp"

namespace scan_to_cad {

struct DefectGroupingParameters {
    double cluster_radius_mm = 0.0;       // finite, > 0
    std::size_t min_region_points = 0;    // >= 1
};

enum class RegionDirection { Positive, Negative, Mixed, Undetermined };

struct DefectRegion {
    std::size_t region_id = 0;
    std::vector<std::size_t> point_indices;  // original scan indices, ascending
    std::size_t point_count = 0;
    Eigen::Vector3d centroid_cad_mm = Eigen::Vector3d::Zero();
    Eigen::Vector3d bbox_min_cad_mm = Eigen::Vector3d::Zero();
    Eigen::Vector3d bbox_max_cad_mm = Eigen::Vector3d::Zero();
    double peak_abs_deviation_mm = 0.0;
    std::size_t peak_point_index = 0;
    double mean_abs_deviation_mm = 0.0;
    // Sign availability: count = determined + ambiguous + not_attempted.
    std::size_t n_sign_determined = 0;
    std::size_t n_sign_ambiguous = 0;
    std::size_t n_sign_not_attempted = 0;
    std::size_t n_positive = 0;  // determined, signed value > 0
    std::size_t n_negative = 0;  // determined, signed value < 0
    // Present iff n_sign_determined > 0 (determined members only).
    std::optional<double> max_signed_mm;
    std::optional<double> min_signed_mm;
    RegionDirection direction = RegionDirection::Undetermined;
};

struct DefectRegionAnalysis {
    std::uint64_t mesh_fingerprint = 0;
    std::size_t input_points = 0;
    DefectGroupingParameters parameters;
    std::size_t candidate_points = 0;      // evaluated OutOfTolerance points
    std::size_t candidate_components = 0;  // accepted + unsupported
    std::vector<DefectRegion> regions;     // accepted, by region_id
    std::size_t points_in_regions = 0;
    // Original scan indices of unsupported exceedances, ascending.
    std::vector<std::size_t> isolated_point_indices;
    std::vector<std::size_t> undersupported_point_indices;

    [[nodiscard]] std::size_t unsupported_points() const {
        return isolated_point_indices.size() + undersupported_point_indices.size();
    }
};

// Error Status (with `out` unchanged) for invalid parameters, any structural
// inconsistency between the inputs, or a non-finite descriptor.
[[nodiscard]] Status group_defect_regions(
    const UnsignedDeviationResult& unsigned_result,
    const SignedDeviationResult& signed_result,
    const ToleranceClassificationResult& classification,
    const InspectionPopulation& population,
    const DefectGroupingParameters& parameters, DefectRegionAnalysis& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_INSPECTION_DEFECT_REGIONS_HPP
