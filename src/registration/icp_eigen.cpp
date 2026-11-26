// Custom Eigen-based point-to-point ICP (SPEC §8.2, §8.3, §8.5, §13).
// Algorithm, termination order and diagnostics follow the contract in
// registration/icp_eigen.hpp. Kabsch estimation, correspondence construction
// and nearest-neighbour search are reused from their own modules.

#include "registration/icp_eigen.hpp"

#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "adapters/nearest_neighbor_index.hpp"

namespace scan_to_cad::registration {

namespace {

// Sets the typed outcome and returns an error Status. Messages are
// descriptive only; callers classify by diagnostics.outcome.
Status fail(IcpDiagnostics& diagnostics, IcpOutcome outcome,
            const std::string& message) {
    diagnostics.outcome = outcome;
    return Status::error("icp: " + message);
}

// Geodesic rotation angle in [0, pi]:
// atan2(|vee(R - R^T)| / 2, (tr R - 1) / 2).
double rotation_angle_rad(const Eigen::Matrix3d& R) {
    Eigen::Vector3d vee;
    vee << R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1);
    const double sin_part = 0.5 * vee.stableNorm();
    const double cos_part = 0.5 * (R.trace() - 1.0);
    return std::atan2(sin_part, cos_part);
}

bool transform_is_finite(const RigidTransform& T) {
    return T.rotation().allFinite() && T.translation_mm().allFinite();
}

// Validates the parameters (SPEC §8.2, §8.3, §8.5). Returns an empty string
// when valid, otherwise a description of the first violation.
std::string validate_parameters(const IcpParameters& p) {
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
Status evaluate(const PointCloud& source, const RigidTransform& T,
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

}  // namespace

Status run_icp_point_to_point(const PointCloud& source_scan_mm,
                              const PointCloud& target_cad_mm,
                              const RigidTransform& initial_T_scan_to_cad,
                              const IcpParameters& params, IcpResult& out,
                              IcpDiagnostics& diagnostics) {
    diagnostics = IcpDiagnostics{};
    diagnostics.outcome = IcpOutcome::InvalidInput;

    // Input validation (SPEC §8.5, §13).
    const std::string param_error = validate_parameters(params);
    if (!param_error.empty()) {
        return fail(diagnostics, IcpOutcome::InvalidInput, param_error);
    }
    if (source_scan_mm.size() == 0) {
        return fail(diagnostics, IcpOutcome::InvalidInput,
                    "source cloud is empty");
    }
    if (target_cad_mm.size() == 0) {
        return fail(diagnostics, IcpOutcome::InvalidInput,
                    "target cloud is empty");
    }
    for (std::size_t i = 0; i < source_scan_mm.size(); ++i) {
        if (!source_scan_mm.is_finite(i)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "non-finite source coordinate at index " +
                            std::to_string(i));
        }
    }

    const double rot_tol = params.kabsch.rotation_tolerance;

    RigidTransform T_initial;
    if (!RigidTransform::from_rotation_translation(
             initial_T_scan_to_cad.rotation(),
             initial_T_scan_to_cad.translation_mm(), rot_tol, T_initial)
             .is_ok()) {
        return fail(diagnostics, IcpOutcome::InvalidInput,
                    "initial transform failed validation");
    }

    NearestNeighborIndex index;
    NearestNeighborOutcome nn_outcome = NearestNeighborOutcome::BackendFailure;
    const Status build_status =
        NearestNeighborIndex::build(target_cad_mm, index, nn_outcome);
    if (!build_status.is_ok() || nn_outcome != NearestNeighborOutcome::Success) {
        IcpOutcome mapped = IcpOutcome::InternalFailure;
        if (nn_outcome == NearestNeighborOutcome::InvalidInput) {
            mapped = IcpOutcome::InvalidInput;
        } else if (nn_outcome == NearestNeighborOutcome::NonFinite) {
            mapped = IcpOutcome::NonFinite;
        }
        return fail(diagnostics, mapped,
                    "nearest-neighbour index build failed: " +
                        build_status.message());
    }

    // Initial evaluation at T_0.
    CorrespondenceSet pre_set;
    std::optional<IcpEvaluation> eval;
    {
        const Status st = evaluate(source_scan_mm, T_initial, index,
                                   params.correspondence, pre_set, diagnostics,
                                   eval);
        diagnostics.initial_evaluation = eval;
        if (!st.is_ok()) return st;
    }

    RigidTransform T_prev = T_initial;
    IcpEvaluation pre_eval = *eval;
    const RigidTransform T_initial_inverse = T_initial.inverse();

    for (std::size_t k = 0; k < params.max_iterations; ++k) {
        const std::size_t iteration = k + 1;
        diagnostics.failure_iteration = iteration;

        // 1. Incremental estimate from the pairs of Evaluation(T_{k-1}).
        RigidTransform delta;
        KabschDiagnostics kd;
        const Status kst = estimate_rigid_kabsch(
            pre_set.source_mm, pre_set.target_mm, params.kabsch, delta, kd);
        diagnostics.last_kabsch = kd;
        if (!kst.is_ok() || kd.outcome != KabschOutcome::Success) {
            IcpOutcome mapped = IcpOutcome::InternalFailure;
            if (kd.outcome == KabschOutcome::Degenerate) {
                mapped = IcpOutcome::EstimatorDegenerate;
            } else if (kd.outcome == KabschOutcome::NonFinite) {
                mapped = IcpOutcome::NonFinite;
            }
            return fail(diagnostics, mapped,
                        "Kabsch estimation failed: " + kst.message());
        }

        // 2-3. Composition, finiteness, then validation.
        const RigidTransform composed = delta.compose(T_prev);
        if (!transform_is_finite(composed)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "cumulative transform is not finite");
        }
        RigidTransform T_k;
        if (!RigidTransform::from_rotation_translation(
                 composed.rotation(), composed.translation_mm(), rot_tol, T_k)
                 .is_ok()) {
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "cumulative transform failed validation");
        }

        // 4. Increments of Delta_k.
        const double rot_increment = rotation_angle_rad(delta.rotation());
        const double trans_increment = delta.translation_mm().stableNorm();
        if (!std::isfinite(rot_increment) || !std::isfinite(trans_increment)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "transform increment is not finite");
        }

        IcpIterationRecord record;
        record.iteration = iteration;
        record.pre_update = pre_eval;
        record.rotation_increment_rad = rot_increment;
        record.translation_increment_mm = trans_increment;
        diagnostics.iterations.push_back(std::move(record));

        // Cumulative bounds on T_k . inverse(T_initial).
        const RigidTransform relative_raw = T_k.compose(T_initial_inverse);
        if (!transform_is_finite(relative_raw)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "relative transform is not finite");
        }
        RigidTransform relative;
        if (!RigidTransform::from_rotation_translation(
                 relative_raw.rotation(), relative_raw.translation_mm(),
                 rot_tol, relative)
                 .is_ok()) {
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "relative transform failed validation");
        }
        const double relative_angle = rotation_angle_rad(relative.rotation());
        const double relative_translation =
            relative.translation_mm().stableNorm();
        if (!std::isfinite(relative_angle) ||
            !std::isfinite(relative_translation)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "relative transform metrics are not finite");
        }
        if (relative_angle > params.max_rotation_from_initial_rad ||
            relative_translation > params.max_translation_from_initial_mm) {
            return fail(diagnostics, IcpOutcome::Diverged,
                        "cumulative transform exceeded the configured bound");
        }

        // 5. Post-update evaluation at T_k.
        CorrespondenceSet post_set;
        std::optional<IcpEvaluation> post_eval;
        const Status est = evaluate(source_scan_mm, T_k, index,
                                    params.correspondence, post_set,
                                    diagnostics, post_eval);
        if (post_eval.has_value()) {
            diagnostics.iterations.back().post_update = post_eval;
        }
        if (!est.is_ok()) return est;

        // 6. Divergence guard and stopping rule.
        if (pre_eval.inlier_rmse_mm.has_value() &&
            post_eval->inlier_rmse_mm.has_value()) {
            const double diff =
                *post_eval->inlier_rmse_mm - *pre_eval.inlier_rmse_mm;
            if (!std::isfinite(diff)) {
                return fail(diagnostics, IcpOutcome::NonFinite,
                            "RMSE change is not finite");
            }
            if (diff > params.rmse_increase_tolerance_mm) {
                return fail(diagnostics, IcpOutcome::Diverged,
                            "inlier RMSE increased beyond the tolerance");
            }
        }

        if (rot_increment < params.rotation_threshold_rad &&
            trans_increment < params.translation_threshold_mm) {
            if (!post_eval->fitness.has_value() ||
                !post_eval->inlier_rmse_mm.has_value() ||
                !std::isfinite(*post_eval->fitness) ||
                !std::isfinite(*post_eval->inlier_rmse_mm)) {
                return fail(diagnostics, IcpOutcome::QualityFailed,
                            "final fitness or inlier RMSE is unavailable");
            }
            if (!(*post_eval->fitness >= params.min_fitness) ||
                !(*post_eval->inlier_rmse_mm <= params.max_inlier_rmse_mm)) {
                return fail(diagnostics, IcpOutcome::QualityFailed,
                            "final fitness or inlier RMSE fails the quality "
                            "check");
            }
            out.T_scan_to_cad_est = T_k;
            out.iteration_count = iteration;
            out.final_evaluation = *post_eval;
            diagnostics.outcome = IcpOutcome::Success;
            diagnostics.failure_iteration.reset();
            return Status::ok();
        }

        if (iteration == params.max_iterations) {
            return fail(diagnostics, IcpOutcome::NotConverged,
                        "maximum iterations reached without convergence");
        }

        // Reuse the post-update evaluation as the next pre-update evaluation.
        pre_set = std::move(post_set);
        pre_eval = *post_eval;
        T_prev = T_k;
    }

    return fail(diagnostics, IcpOutcome::NotConverged,
                "maximum iterations reached without convergence");
}

}  // namespace scan_to_cad::registration
