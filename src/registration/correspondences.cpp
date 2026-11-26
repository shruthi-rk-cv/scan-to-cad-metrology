// Nearest-neighbour correspondence construction and distance filtering
// (SPEC §8.1, §8.2, §11.2, §13).

#include "registration/correspondences.hpp"

#include <cmath>
#include <string>
#include <utility>

namespace scan_to_cad::registration {

std::optional<double> CorrespondenceDiagnostics::rmse_mm() const {
    if (!search_completed || accepted_count == 0) return std::nullopt;
    const double rmse =
        std::sqrt(sum_squared_distance_mm2 / static_cast<double>(accepted_count));
    if (!std::isfinite(rmse)) return std::nullopt;
    return rmse;
}

Status build_correspondences(const PointCloud& source_in_target_frame_mm,
                             const NearestNeighborIndex& target_index,
                             const CorrespondenceParameters& params,
                             CorrespondenceSet& out,
                             CorrespondenceDiagnostics& diagnostics) {
    diagnostics = CorrespondenceDiagnostics{};
    diagnostics.outcome = CorrespondenceOutcome::InvalidInput;

    // Parameter, source and index validation (SPEC §8.2, §8.3).
    if (!std::isfinite(params.max_distance_mm) || !(params.max_distance_mm > 0.0)) {
        return Status::error(
            "correspondences: max_distance_mm must be finite and greater than zero");
    }
    const double max_sq = params.max_distance_mm * params.max_distance_mm;
    if (!std::isfinite(max_sq) || !(max_sq > 0.0)) {
        return Status::error(
            "correspondences: max_distance_mm squared must be finite and greater "
            "than zero");
    }
    if (params.min_correspondences < 3) {
        return Status::error("correspondences: min_correspondences must be at least 3");
    }
    const std::size_t source_count = source_in_target_frame_mm.size();
    if (source_count == 0) {
        return Status::error("correspondences: source cloud is empty");
    }
    if (!target_index.is_built()) {
        return Status::error("correspondences: target index is not built");
    }

    diagnostics.source_count = source_count;

    // Every source coordinate must be finite; no point is skipped (SPEC §11).
    for (std::size_t i = 0; i < source_count; ++i) {
        if (!source_in_target_frame_mm.is_finite(i)) {
            diagnostics.outcome = CorrespondenceOutcome::NonFinite;
            return Status::error(
                "correspondences: non-finite source coordinate at index " +
                std::to_string(i));
        }
    }

    CorrespondenceSet result;

    for (std::size_t i = 0; i < source_count; ++i) {
        const Eigen::Vector3d& query = source_in_target_frame_mm.point_mm(i);

        NearestNeighbor nn;
        NearestNeighborOutcome nn_outcome = NearestNeighborOutcome::BackendFailure;
        const Status st = target_index.nearest(query, nn, nn_outcome);
        if (!st.is_ok() || nn_outcome != NearestNeighborOutcome::Success) {
            diagnostics.outcome = (nn_outcome == NearestNeighborOutcome::NonFinite)
                                      ? CorrespondenceOutcome::NonFinite
                                      : CorrespondenceOutcome::QueryFailure;
            return Status::error(
                "correspondences: nearest-neighbour query failed at source index " +
                std::to_string(i) + ": " + st.message());
        }

        if (nn.squared_distance_mm2 <= max_sq) {
            const double new_sum =
                diagnostics.sum_squared_distance_mm2 + nn.squared_distance_mm2;
            if (!std::isfinite(new_sum)) {
                diagnostics.outcome = CorrespondenceOutcome::NonFinite;
                return Status::error(
                    "correspondences: accumulated squared distance is not finite at "
                    "source index " +
                    std::to_string(i));
            }
            diagnostics.sum_squared_distance_mm2 = new_sum;
            result.pairs.push_back(
                Correspondence{i, nn.target_index, nn.squared_distance_mm2});
            result.source_mm.push_back(query);
            result.target_mm.push_back(nn.target_point_mm);
            ++diagnostics.accepted_count;
        } else {
            ++diagnostics.rejected_by_distance_count;
        }
        ++diagnostics.processed_count;
    }

    diagnostics.search_completed = true;

    if (diagnostics.source_count !=
        diagnostics.accepted_count + diagnostics.rejected_by_distance_count) {
        diagnostics.outcome = CorrespondenceOutcome::QueryFailure;
        return Status::error(
            "correspondences: internal count mismatch between source, accepted and "
            "rejected points");
    }

    if (diagnostics.accepted_count == 0) {
        diagnostics.outcome = CorrespondenceOutcome::NoCorrespondences;
        return Status::error(
            "correspondences: no correspondence within the maximum distance");
    }
    if (diagnostics.accepted_count < params.min_correspondences) {
        diagnostics.outcome = CorrespondenceOutcome::InsufficientCorrespondences;
        return Status::error(
            "correspondences: accepted correspondences " +
            std::to_string(diagnostics.accepted_count) + " below the minimum " +
            std::to_string(params.min_correspondences));
    }

    out = std::move(result);
    diagnostics.outcome = CorrespondenceOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad::registration
