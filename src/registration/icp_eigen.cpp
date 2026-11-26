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
#include "icp_internal.hpp"

namespace scan_to_cad::registration {

using detail::evaluate;
using detail::fail;
using detail::rotation_angle_rad;
using detail::transform_is_finite;
using detail::validate_parameters;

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
