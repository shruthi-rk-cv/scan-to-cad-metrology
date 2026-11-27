// Trimmed point-to-point ICP (SPEC §8.2, §8.3, §8.5, §13). The mathematical
// contract is documented in registration/icp_trimmed.hpp; the loop, termination
// order and cumulative bounds follow registration/icp_eigen.hpp.

#include "registration/icp_trimmed.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <numeric>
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

namespace {

// Retained subset of one evaluation.
struct Selection {
    std::size_t accepted = 0;  // M
    std::size_t retained = 0;  // h
    std::vector<std::size_t> positions;  // ascending positions in pairs
    // prefix[j] = sum of the j smallest squared distances (mm^2), j = 0..M,
    // accumulated in ascending (squared_distance, source_index) order.
    std::vector<double> prefix;
    double threshold_distance_mm = 0.0;  // largest retained distance
};

bool order_less(const CorrespondenceSet& set, std::size_t a, std::size_t b) {
    const Correspondence& ca = set.pairs[a];
    const Correspondence& cb = set.pairs[b];
    if (ca.squared_distance_mm2 != cb.squared_distance_mm2) {
        return ca.squared_distance_mm2 < cb.squared_distance_mm2;
    }
    return ca.source_index < cb.source_index;
}

Selection make_selection(const CorrespondenceSet& set, double rho) {
    Selection s;
    s.accepted = set.pairs.size();
    s.retained = trimmed_retained_count(rho, s.accepted);
    std::vector<std::size_t> order(s.accepted);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return order_less(set, a, b);
    });
    s.prefix.assign(s.accepted + 1, 0.0);
    for (std::size_t j = 0; j < s.accepted; ++j) {
        s.prefix[j + 1] = s.prefix[j] + set.pairs[order[j]].squared_distance_mm2;
    }
    std::vector<char> keep(s.accepted, 0);
    for (std::size_t j = 0; j < s.retained; ++j) keep[order[j]] = 1;
    s.positions.reserve(s.retained);
    for (std::size_t i = 0; i < s.accepted; ++i) {
        if (keep[i]) s.positions.push_back(i);
    }
    if (s.retained > 0) {
        s.threshold_distance_mm =
            std::sqrt(set.pairs[order[s.retained - 1]].squared_distance_mm2);
    }
    return s;
}

double rmse_of_smallest(const Selection& s, std::size_t count) {
    return std::sqrt(s.prefix[count] / static_cast<double>(count));
}

std::size_t identity_changes(const CorrespondenceSet& a,
                             const std::vector<std::size_t>& pa,
                             const CorrespondenceSet& b,
                             const std::vector<std::size_t>& pb) {
    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t changes = 0;
    while (i < pa.size() && j < pb.size()) {
        const Correspondence& ca = a.pairs[pa[i]];
        const Correspondence& cb = b.pairs[pb[j]];
        if (ca.source_index == cb.source_index) {
            if (ca.target_index != cb.target_index) changes += 2;
            ++i;
            ++j;
        } else if (ca.source_index < cb.source_index) {
            ++changes;
            ++i;
        } else {
            ++changes;
            ++j;
        }
    }
    changes += (pa.size() - i) + (pb.size() - j);
    return changes;
}

std::string validate_trimmed(const TrimmedIcpParameters& p) {
    std::string base = validate_parameters(p.icp);
    if (!base.empty()) return base;
    if (!std::isfinite(p.retained_fraction) || !(p.retained_fraction > 0.0) ||
        !(p.retained_fraction <= 1.0)) {
        return "retained_fraction must be finite and in (0, 1]";
    }
    if (p.min_retained_correspondences < 3) {
        return "min_retained_correspondences must be at least 3";
    }
    return std::string();
}

}  // namespace

std::size_t trimmed_retained_count(double rho, std::size_t accepted) {
    if (accepted == 0) return 0;
    if (!(rho > 0.0)) return 0;
    if (rho >= 1.0) return accepted;
    const double q = rho * static_cast<double>(accepted);
    const double nearest = std::nearbyint(q);
    const double tol = 8.0 * DBL_EPSILON * std::max(1.0, q);
    const double h = (std::fabs(q - nearest) <= tol) ? nearest : std::ceil(q);
    if (!(h >= 1.0)) return 1;
    if (h >= static_cast<double>(accepted)) return accepted;
    return static_cast<std::size_t>(h);
}

std::vector<std::size_t> select_trimmed_positions(const CorrespondenceSet& set,
                                                  std::size_t retained) {
    if (retained < 1 || retained > set.pairs.size()) return {};
    std::vector<std::size_t> order(set.pairs.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return order_less(set, a, b);
    });
    std::vector<std::size_t> out(order.begin(), order.begin() + retained);
    std::sort(out.begin(), out.end());
    return out;
}

Status run_icp_trimmed_point_to_point(const PointCloud& source_scan_mm,
                                      const PointCloud& target_cad_mm,
                                      const RigidTransform& initial_T_scan_to_cad,
                                      const TrimmedIcpParameters& tp,
                                      IcpResult& out,
                                      TrimmedIcpDiagnostics& td) {
    td = TrimmedIcpDiagnostics{};
    IcpDiagnostics& diagnostics = td.icp;
    diagnostics = IcpDiagnostics{};
    diagnostics.outcome = IcpOutcome::InvalidInput;
    const IcpParameters& params = tp.icp;

    const std::string param_error = validate_trimmed(tp);
    if (!param_error.empty()) {
        return fail(diagnostics, IcpOutcome::InvalidInput, param_error);
    }
    if (source_scan_mm.size() == 0) {
        return fail(diagnostics, IcpOutcome::InvalidInput, "source cloud is empty");
    }
    if (target_cad_mm.size() == 0) {
        return fail(diagnostics, IcpOutcome::InvalidInput, "target cloud is empty");
    }
    for (std::size_t i = 0; i < source_scan_mm.size(); ++i) {
        if (!source_scan_mm.is_finite(i)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "non-finite source coordinate at index " + std::to_string(i));
        }
    }
    const double rot_tol = params.kabsch.rotation_tolerance;
    const double n_source = static_cast<double>(source_scan_mm.size());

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
                    "nearest-neighbour index build failed: " + build_status.message());
    }

    // Marks a failed evaluation caused by the distance filter.
    const auto mark_eval_failure = [&]() {
        if (diagnostics.outcome == IcpOutcome::InsufficientCorrespondences) {
            td.rejection_stage = RejectionStage::Distance;
        }
    };
    const auto trimming_failure = [&](const Selection& sel) {
        td.rejection_stage = RejectionStage::Trimming;
        return fail(diagnostics, IcpOutcome::InsufficientCorrespondences,
                    "retained correspondence count " + std::to_string(sel.retained) +
                        " is below the minimum " +
                        std::to_string(tp.min_retained_correspondences) +
                        " (trimming)");
    };

    CorrespondenceSet pre_set;
    std::optional<IcpEvaluation> eval;
    {
        const Status st = evaluate(source_scan_mm, T_initial, index,
                                   params.correspondence, pre_set, diagnostics, eval);
        diagnostics.initial_evaluation = eval;
        if (!st.is_ok()) {
            mark_eval_failure();
            return st;
        }
    }
    Selection pre_sel = make_selection(pre_set, tp.retained_fraction);
    if (pre_sel.retained < tp.min_retained_correspondences) {
        return trimming_failure(pre_sel);
    }

    RigidTransform T_prev = T_initial;
    IcpEvaluation pre_eval = *eval;
    const RigidTransform T_initial_inverse = T_initial.inverse();
    CorrespondenceSet prev_set;  // previous update's pairs (identity changes)
    std::vector<std::size_t> prev_positions;
    bool have_prev = false;

    for (std::size_t k = 0; k < params.max_iterations; ++k) {
        const std::size_t iteration = k + 1;
        diagnostics.failure_iteration = iteration;

        // 1. Retained subset of Evaluation(T_{k-1}), accumulated in ascending
        //    source_index order, and the incremental Kabsch estimate.
        std::vector<Eigen::Vector3d> src_r;
        std::vector<Eigen::Vector3d> tgt_r;
        src_r.reserve(pre_sel.retained);
        tgt_r.reserve(pre_sel.retained);
        for (std::size_t pos : pre_sel.positions) {
            src_r.push_back(pre_set.source_mm[pos]);
            tgt_r.push_back(pre_set.target_mm[pos]);
        }
        RigidTransform delta;
        KabschDiagnostics kd;
        const Status kst = estimate_rigid_kabsch(src_r, tgt_r, params.kabsch, delta, kd);
        diagnostics.last_kabsch = kd;
        if (!kst.is_ok() || kd.outcome != KabschOutcome::Success) {
            IcpOutcome mapped = IcpOutcome::InternalFailure;
            if (kd.outcome == KabschOutcome::Degenerate) {
                mapped = IcpOutcome::EstimatorDegenerate;
                // Distinguish trimming-induced degeneracy: probe the full
                // accepted set with the same estimator (diagnostic only).
                RigidTransform unused;
                KabschDiagnostics full_kd;
                const Status full_st = estimate_rigid_kabsch(
                    pre_set.source_mm, pre_set.target_mm, params.kabsch, unused,
                    full_kd);
                td.rejection_stage =
                    (full_st.is_ok() && full_kd.outcome == KabschOutcome::Success)
                        ? RejectionStage::TrimmingDegenerate
                        : RejectionStage::Geometry;
            } else if (kd.outcome == KabschOutcome::NonFinite) {
                mapped = IcpOutcome::NonFinite;
            }
            return fail(diagnostics, mapped,
                        "Kabsch estimation failed on the retained subset: " +
                            kst.message());
        }

        // Fixed-pair, fixed-subset objective before and after Delta_k.
        double f_before = 0.0;
        double f_after = 0.0;
        double scale_sum = 0.0;
        for (std::size_t i = 0; i < src_r.size(); ++i) {
            f_before += (src_r[i] - tgt_r[i]).squaredNorm();
            f_after += (delta.apply(src_r[i]) - tgt_r[i]).squaredNorm();
            const double m = src_r[i].norm() + tgt_r[i].norm();
            scale_sum += m * m;
        }
        const double allowance =
            (static_cast<double>(src_r.size()) + 16.0) * DBL_EPSILON * scale_sum;
        if (!std::isfinite(f_before) || !std::isfinite(f_after) ||
            !std::isfinite(allowance)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "fixed-subset objective is not finite");
        }
        if (f_after > f_before + allowance) {
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "fixed-subset Kabsch objective increased beyond the "
                        "floating-point allowance");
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

        TrimmedIterationDetail detail;
        detail.iteration = iteration;
        detail.accepted_count = pre_sel.accepted;
        detail.retained_count = pre_sel.retained;
        detail.trimmed_count = pre_sel.accepted - pre_sel.retained;
        detail.retained_fraction_of_accepted =
            static_cast<double>(pre_sel.retained) / static_cast<double>(pre_sel.accepted);
        detail.retained_fraction_of_source =
            static_cast<double>(pre_sel.retained) / n_source;
        detail.trim_threshold_distance_mm = pre_sel.threshold_distance_mm;
        detail.retained_rmse_pre_mm =
            std::sqrt(f_before / static_cast<double>(pre_sel.retained));
        detail.fixed_subset_objective_before_mm2 = f_before;
        detail.fixed_subset_objective_after_mm2 = f_after;
        detail.fixed_subset_allowance_mm2 = allowance;
        if (have_prev) {
            detail.retained_pair_identity_changes =
                identity_changes(prev_set, prev_positions, pre_set, pre_sel.positions);
        }
        td.details.push_back(detail);

        // Cumulative bounds on T_k . inverse(T_initial).
        const RigidTransform relative_raw = T_k.compose(T_initial_inverse);
        if (!transform_is_finite(relative_raw)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "relative transform is not finite");
        }
        RigidTransform relative;
        if (!RigidTransform::from_rotation_translation(
                 relative_raw.rotation(), relative_raw.translation_mm(), rot_tol,
                 relative)
                 .is_ok()) {
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "relative transform failed validation");
        }
        const double relative_angle = rotation_angle_rad(relative.rotation());
        const double relative_translation = relative.translation_mm().stableNorm();
        if (!std::isfinite(relative_angle) || !std::isfinite(relative_translation)) {
            return fail(diagnostics, IcpOutcome::NonFinite,
                        "relative transform metrics are not finite");
        }
        if (relative_angle > params.max_rotation_from_initial_rad ||
            relative_translation > params.max_translation_from_initial_mm) {
            return fail(diagnostics, IcpOutcome::Diverged,
                        "cumulative transform exceeded the configured bound");
        }

        // 5. Post-update evaluation at T_k and its retained subset.
        CorrespondenceSet post_set;
        std::optional<IcpEvaluation> post_eval;
        const Status est = evaluate(source_scan_mm, T_k, index, params.correspondence,
                                    post_set, diagnostics, post_eval);
        if (post_eval.has_value()) {
            diagnostics.iterations.back().post_update = post_eval;
        }
        if (!est.is_ok()) {
            mark_eval_failure();
            return est;
        }
        Selection post_sel = make_selection(post_set, tp.retained_fraction);
        td.details.back().post_accepted_count = post_sel.accepted;
        td.details.back().post_retained_count = post_sel.retained;
        if (post_sel.retained < tp.min_retained_correspondences) {
            return trimming_failure(post_sel);
        }

        // 6. Divergence heuristic (common-count RMSE) and stopping rule.
        {
            const std::size_t h_c = std::min(pre_sel.retained, post_sel.retained);
            const double rmse_pre = rmse_of_smallest(pre_sel, h_c);
            const double rmse_post = rmse_of_smallest(post_sel, h_c);
            td.details.back().common_count = h_c;
            td.details.back().common_count_rmse_pre_mm = rmse_pre;
            td.details.back().common_count_rmse_post_mm = rmse_post;
            const double diff = rmse_post - rmse_pre;
            if (!std::isfinite(diff)) {
                return fail(diagnostics, IcpOutcome::NonFinite,
                            "common-count RMSE change is not finite");
            }
            if (diff > params.rmse_increase_tolerance_mm) {
                return fail(diagnostics, IcpOutcome::Diverged,
                            "common-count RMSE increased beyond the tolerance");
            }
        }

        if (rot_increment < params.rotation_threshold_rad &&
            trans_increment < params.translation_threshold_mm) {
            if (!post_eval->fitness.has_value() || !post_eval->inlier_rmse_mm.has_value() ||
                !std::isfinite(*post_eval->fitness) ||
                !std::isfinite(*post_eval->inlier_rmse_mm)) {
                return fail(diagnostics, IcpOutcome::QualityFailed,
                            "final fitness or inlier RMSE is unavailable");
            }
            if (!(*post_eval->fitness >= params.min_fitness) ||
                !(*post_eval->inlier_rmse_mm <= params.max_inlier_rmse_mm)) {
                return fail(diagnostics, IcpOutcome::QualityFailed,
                            "final fitness or inlier RMSE fails the quality check");
            }
            out.T_scan_to_cad_est = T_k;
            out.iteration_count = iteration;
            out.final_evaluation = *post_eval;
            TrimmedFinalSummary fs;
            fs.accepted_count = post_sel.accepted;
            fs.retained_count = post_sel.retained;
            fs.retained_fraction_of_accepted =
                static_cast<double>(post_sel.retained) /
                static_cast<double>(post_sel.accepted);
            fs.retained_fraction_of_source =
                static_cast<double>(post_sel.retained) / n_source;
            fs.retained_rmse_mm = rmse_of_smallest(post_sel, post_sel.retained);
            td.final_summary = fs;
            diagnostics.outcome = IcpOutcome::Success;
            diagnostics.failure_iteration.reset();
            return Status::ok();
        }

        if (iteration == params.max_iterations) {
            return fail(diagnostics, IcpOutcome::NotConverged,
                        "maximum iterations reached without convergence");
        }

        prev_set = std::move(pre_set);
        prev_positions = std::move(pre_sel.positions);
        have_prev = true;
        pre_set = std::move(post_set);
        pre_sel = std::move(post_sel);
        pre_eval = *post_eval;
        T_prev = T_k;
    }

    return fail(diagnostics, IcpOutcome::NotConverged,
                "maximum iterations reached without convergence");
}

}  // namespace scan_to_cad::registration
