#ifndef SCAN_TO_CAD_SRC_REGISTRATION_ICP_INTERNAL_HPP
#define SCAN_TO_CAD_SRC_REGISTRATION_ICP_INTERNAL_HPP

// Private helpers shared by the ICP implementations in src/registration
// (icp_eigen.cpp, icp_open3d.cpp). This header is NOT part of the public
// interface: it lives beside the sources, is not under include/, and must not
// be included by other modules or tests. The functions were moved here
// unchanged from icp_eigen.cpp (SPEC §8.2, §8.3, §8.5, §13); the behaviour of
// registration::run_icp_point_to_point is unchanged.

#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "adapters/nearest_neighbor_index.hpp"
#include "registration/icp_eigen.hpp"

namespace scan_to_cad::registration::detail {

// Sets the typed outcome and returns an error Status. Messages are
// descriptive only; callers classify by diagnostics.outcome.
inline Status fail(IcpDiagnostics& diagnostics, IcpOutcome outcome,
            const std::string& message) {
    diagnostics.outcome = outcome;
    return Status::error("icp: " + message);
}

// Geodesic rotation angle in [0, pi]:
// atan2(|vee(R - R^T)| / 2, (tr R - 1) / 2).
inline double rotation_angle_rad(const Eigen::Matrix3d& R) {
    Eigen::Vector3d vee;
    vee << R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1);
    const double sin_part = 0.5 * vee.stableNorm();
    const double cos_part = 0.5 * (R.trace() - 1.0);
    return std::atan2(sin_part, cos_part);
}

inline bool transform_is_finite(const RigidTransform& T) {
    return T.rotation().allFinite() && T.translation_mm().allFinite();
}

// Validates the parameters (SPEC §8.2, §8.3, §8.5). Returns an empty string
// when valid, otherwise a description of the first violation.
inline std::string validate_parameters(const IcpParameters& p) {
    const CorrespondenceParameters& c = p.correspondence;
    if (!std::isfinite(c.max_distance_mm) || !(c.max_distance_mm > 0.0)) {
        return "correspondence.max_distance_mm must be finite and > 0";
    }
    const double max_sq = c.max_distance_mm * c.max_distance_mm;
    if (!std::isfinite(max_sq) || !(max_sq > 0.0)) {
        return "correspondence.max_distance_mm squared must be finite and > 0";
    }
    if (c.min_correspondences < 3) {
        return "correspondence.min_correspondences must be at least 3";
    }
    const KabschParameters& k = p.kabsch;
    if (!std::isfinite(k.tau_rel) || k.tau_rel < 0.0 || !(k.tau_rel < 1.0)) {
        return "kabsch.tau_rel must be finite and in [0, 1)";
    }
    if (!std::isfinite(k.tau_abs) || k.tau_abs < 0.0) {
        return "kabsch.tau_abs must be finite and >= 0";
    }
    if (!std::isfinite(k.coordinate_scale_mm) || !(k.coordinate_scale_mm > 0.0)) {
        return "kabsch.coordinate_scale_mm must be finite and > 0";
    }
    if (!std::isfinite(k.tau_abs * k.coordinate_scale_mm * k.coordinate_scale_mm)) {
        return "kabsch.tau_abs * coordinate_scale_mm^2 must be finite";
    }
    if (!std::isfinite(k.rotation_tolerance) || k.rotation_tolerance < 0.0) {
        return "kabsch.rotation_tolerance must be finite and >= 0";
    }
    if (p.max_iterations < 1) return "max_iterations must be at least 1";
    if (!std::isfinite(p.rotation_threshold_rad) || p.rotation_threshold_rad < 0.0) {
        return "rotation_threshold_rad must be finite and >= 0";
    }
    if (!std::isfinite(p.translation_threshold_mm) ||
        p.translation_threshold_mm < 0.0) {
        return "translation_threshold_mm must be finite and >= 0";
    }
    if (!std::isfinite(p.min_fitness) || p.min_fitness < 0.0 || p.min_fitness > 1.0) {
        return "min_fitness must be finite and in [0, 1]";
    }
    if (!std::isfinite(p.max_inlier_rmse_mm) || p.max_inlier_rmse_mm < 0.0) {
        return "max_inlier_rmse_mm must be finite and >= 0";
    }
    if (!std::isfinite(p.rmse_increase_tolerance_mm) ||
        p.rmse_increase_tolerance_mm < 0.0) {
        return "rmse_increase_tolerance_mm must be finite and >= 0";
    }
    if (!std::isfinite(p.max_translation_from_initial_mm) ||
        p.max_translation_from_initial_mm < 0.0) {
        return "max_translation_from_initial_mm must be finite and >= 0";
    }
    if (!std::isfinite(p.max_rotation_from_initial_rad) ||
        p.max_rotation_from_initial_rad < 0.0) {
        return "max_rotation_from_initial_rad must be finite and >= 0";
    }
    return std::string();
}

// One evaluation: transforms the original source by T, builds
// correspondences and records diagnostics. `eval` is set whenever the search
// completed. `set` is replaced only on a successful search. On failure the
// typed outcome is set in `diagnostics`.
inline Status evaluate(const PointCloud& source, const RigidTransform& T,
                const NearestNeighborIndex& index,
                const CorrespondenceParameters& cparams, CorrespondenceSet& set,
                IcpDiagnostics& diagnostics, std::optional<IcpEvaluation>& eval) {
    eval.reset();

    std::vector<Eigen::Vector3d> moved;
    moved.reserve(source.size());
    for (std::size_t i = 0; i < source.size(); ++i) {
        moved.push_back(T.apply(source.point_mm(i)));
    }
    PointCloud moved_cloud;
    if (!PointCloud::from_points(std::move(moved), moved_cloud).is_ok()) {
        return fail(diagnostics, IcpOutcome::InternalFailure,
                    "could not build the transformed source cloud");
    }

    CorrespondenceDiagnostics cd;
    const Status st =
        build_correspondences(moved_cloud, index, cparams, set, cd);
    diagnostics.last_correspondence = cd;

    if (cd.search_completed) {
        IcpEvaluation e;
        e.source_count = cd.source_count;
        e.accepted_count = cd.accepted_count;
        e.rejected_by_distance_count = cd.rejected_by_distance_count;
        e.fitness = cd.fitness();
        e.inlier_rmse_mm = cd.rmse_mm();
        eval = e;
        diagnostics.has_last_evaluated_transform = true;
        diagnostics.last_evaluated_transform = T;
        diagnostics.last_evaluated_met_min_correspondences =
            (cd.outcome == CorrespondenceOutcome::Success);
    }

    if (st.is_ok() && cd.outcome == CorrespondenceOutcome::Success) {
        return Status::ok();
    }
    switch (cd.outcome) {
        case CorrespondenceOutcome::NonFinite:
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "non-finite value during correspondence search");
        case CorrespondenceOutcome::NoCorrespondences:
        case CorrespondenceOutcome::InsufficientCorrespondences:
            return fail(diagnostics, IcpOutcome::InsufficientCorrespondences,
                        "too few correspondences within the maximum distance");
        case CorrespondenceOutcome::QueryFailure:
        case CorrespondenceOutcome::InvalidInput:
        case CorrespondenceOutcome::Success:
        default:
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "correspondence search failed: " + st.message());
    }
}

// Number of identity changes between two accepted-pair lists (both ascending in
// source_index): a source point present in only one list counts 1, a source
// point present in both with a different target index counts 2 (it leaves one
// pair and joins another), i.e. the size of the symmetric difference of the
// (source_index, target_index) sets. Diagnostic only.
inline std::size_t pair_identity_changes(const std::vector<Correspondence>& a,
                                         const std::vector<Correspondence>& b) {
    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t changes = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i].source_index == b[j].source_index) {
            if (a[i].target_index != b[j].target_index) changes += 2;
            ++i;
            ++j;
        } else if (a[i].source_index < b[j].source_index) {
            ++changes;
            ++i;
        } else {
            ++changes;
            ++j;
        }
    }
    return changes + (a.size() - i) + (b.size() - j);
}

}  // namespace scan_to_cad::registration::detail

#endif  // SCAN_TO_CAD_SRC_REGISTRATION_ICP_INTERNAL_HPP
