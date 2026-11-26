#ifndef SCAN_TO_CAD_REGISTRATION_CORRESPONDENCES_HPP
#define SCAN_TO_CAD_REGISTRATION_CORRESPONDENCES_HPP

// Nearest-neighbour correspondence construction and distance filtering for
// point-to-point registration (SPEC §8.1, §8.2, §11.2).
//
// The source is the prepared registration source cloud, already expressed in
// the target (CAD) frame; the target is the cloud indexed by the supplied
// NearestNeighborIndex. Every source point is queried against the index. A
// correspondence is accepted when its distance does not exceed the configured
// maximum, i.e. squared_distance_mm2 <= max_distance_mm^2 (inclusive; SPEC
// §8.2 rejects only farther correspondences). Rejection affects the fit only
// and is a registration diagnostic, not a ledger entry (SPEC §11.2).
//
// Input preparation and the original-scan point ledger (non-finite and ROI
// accounting) are not handled here. Any non-finite source coordinate is a
// NonFinite failure for the whole call; no point is skipped. Matches are not
// deduplicated (several sources may share a target) and source order is
// preserved: accepted pairs are in ascending source_index.
//
// Units: distances in mm, squared distances in mm^2.
//
// Failure and preservation
// ------------------------
// `out` is modified only on Success. Diagnostics are fully reset on every
// call. Diagnostic counts:
//   - complete (search_completed == true) for Success, NoCorrespondences and
//     InsufficientCorrespondences; then
//     source_count == accepted_count + rejected_by_distance_count;
//   - partial for an early abort (NonFinite or QueryFailure during the
//     search): they cover the points processed before the abort and the
//     sum is the last finite partial sum; the invariant does not hold;
//   - all zero when parameter, source or index validation fails, or when the
//     up-front source finiteness check fails (source_count is then set only
//     if validation succeeded; see below).
// source_count is set as soon as parameters, source and index are validated.
//
// The ICP stopping rule, convergence and registration status classification
// (SPEC §8.5) are not implemented here.

#include <cstddef>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "adapters/nearest_neighbor_index.hpp"
#include "core/point_cloud.hpp"
#include "core/status.hpp"

namespace scan_to_cad::registration {

struct CorrespondenceParameters {
    double max_distance_mm;           // finite, > 0; max_distance_mm^2 must be
                                      // finite and > 0. No default.
    std::size_t min_correspondences;  // >= 3 (SPEC §8.3). No default. Kabsch
                                      // remains responsible for geometric
                                      // degeneracy.
};

struct Correspondence {
    std::size_t source_index;       // position in the supplied source cloud
    std::size_t target_index;       // position in the indexed target cloud
    double squared_distance_mm2;    // mm^2
};

// Accepted correspondences. source_mm[k] and target_mm[k] belong to pairs[k]
// and can be passed directly to estimate_rigid_kabsch(). target_mm is read
// from the index's own data.
struct CorrespondenceSet {
    std::vector<Correspondence> pairs;
    std::vector<Eigen::Vector3d> source_mm;
    std::vector<Eigen::Vector3d> target_mm;
};

enum class CorrespondenceOutcome {
    Success,
    // Invalid parameters, empty/default source cloud, or unbuilt index.
    InvalidInput,
    // Non-finite source coordinate, non-finite squared distance, or
    // non-finite accumulated squared-distance sum.
    NonFinite,
    // The index reported a failure other than non-finite arithmetic.
    QueryFailure,
    // Search completed; no correspondence within the maximum distance.
    NoCorrespondences,
    // Search completed; 0 < accepted_count < min_correspondences.
    InsufficientCorrespondences
};

struct CorrespondenceDiagnostics {
    // Reset on every call; initial outcome is InvalidInput.
    CorrespondenceOutcome outcome = CorrespondenceOutcome::InvalidInput;
    std::size_t source_count = 0;   // size of the prepared source cloud
    std::size_t processed_count = 0;  // source points queried
    std::size_t accepted_count = 0;
    std::size_t rejected_by_distance_count = 0;
    bool search_completed = false;  // true when every source point was queried
    double sum_squared_distance_mm2 = 0.0;  // over accepted, mm^2, finite

    // Registration fitness = accepted_count / source_count, where source_count
    // is the complete prepared source cloud (distance-rejected points stay in
    // the denominator). This is registration fitness, not inspection coverage
    // (SPEC §9.4), and is not claimed equivalent to Open3D's fitness.
    // Available only when the search completed.
    [[nodiscard]] std::optional<double> fitness() const {
        if (!search_completed || source_count == 0) return std::nullopt;
        return static_cast<double>(accepted_count) /
               static_cast<double>(source_count);
    }

    // Inlier RMSE sqrt(sum / accepted_count) in mm. Undefined (nullopt) when
    // the search did not complete or no correspondence was accepted.
    [[nodiscard]] std::optional<double> rmse_mm() const;
};

[[nodiscard]] Status build_correspondences(
    const PointCloud& source_in_target_frame_mm,
    const NearestNeighborIndex& target_index,
    const CorrespondenceParameters& params, CorrespondenceSet& out,
    CorrespondenceDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_CORRESPONDENCES_HPP
