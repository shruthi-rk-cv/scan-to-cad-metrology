#ifndef SCAN_TO_CAD_REGISTRATION_ICP_TRIMMED_HPP
#define SCAN_TO_CAD_REGISTRATION_ICP_TRIMMED_HPP

// Trimmed point-to-point ICP, Eigen-based (SPEC §8.2, §8.3, §8.5, §13).
//
// Source is the prepared scan cloud, target the CAD reference (SPEC §2); the
// result is T_scan_to_cad_est. The original source is never modified. Depends
// on core, the adapter KD-tree header, kabsch.hpp, correspondences.hpp and
// icp_eigen.hpp only (SPEC §3.2). No ground truth is accepted (SPEC §10.4).
// The baseline run_icp_point_to_point is unchanged.
//
// Objective
// ---------
// Evaluation(T): transform the source by T, build nearest-neighbour pairs and
// accept those with distance <= d (build_correspondences). M is the accepted
// count. With retained fraction rho in (0, 1] the retained count is
//     h = ceil(rho * M)        (count rule below), 1 <= h <= M,
// and the retained subset S is the h pairs that are smallest under the strict
// total order (squared_distance, source_index). One update minimises
//     sum_{i in S} | R p_i + t - q_i |^2
// over the rigid transform with the pairs and S held fixed (Kabsch). The
// subset is chosen from residuals only: no label, ground truth or overlap
// information is used. Pairs are accumulated in ascending source_index.
//
// Retained count rule. rho = 1 gives h = M exactly. Otherwise q = rho * M in
// double; when |q - nearbyint(q)| <= 8 * eps * max(1, q) the product is taken
// as that integer (guards ceil of a rounded product such as 27.000000000000004),
// else h = ceil(q); then h is clamped to [1, M]. h is never raised to satisfy
// the minimum: h < min_retained_correspondences is a failure.
//
// Fractions and metrics (kept distinct)
// -------------------------------------
//   full-input fitness   accepted M / original source count N   (IcpEvaluation)
//   full-input RMSE      sqrt(sum d^2 / M) over ALL accepted pairs (mm)
//   retained / M         h / M
//   retained / N         h / N
//   retained RMSE        sqrt(sum_{S} d^2 / h) (mm), diagnostics only
// The returned IcpResult::final_evaluation and the final quality gates
// (fitness >= min_fitness, RMSE <= max_inlier_rmse_mm) use the full-input
// evaluation only. There is no trimmed-RMSE acceptance gate.
//
// Failure classification (TrimmedIcpDiagnostics::rejection_stage)
//   Distance            fewer than correspondence.min_correspondences pairs
//                       within the distance (IcpOutcome::InsufficientCorrespondences)
//   Trimming            h < min_retained_correspondences
//                       (IcpOutcome::InsufficientCorrespondences)
//   TrimmingDegenerate  Kabsch is degenerate on the retained subset but not on
//                       the full accepted set (IcpOutcome::EstimatorDegenerate)
//   Geometry            Kabsch is degenerate on the full accepted set as well
// IcpOutcome gains no new enumerator.
//
// Checks per update
// -----------------
//   Fixed-subset objective (numerical-consistency check, not a data
//   tolerance): with the SAME pairs (p_i, q_i) of S, F_before = sum |p_i - q_i|^2
//   and F_after = sum |Delta p_i - q_i|^2 (mm^2). Kabsch minimises F, so
//   F_after <= F_before + allowance, allowance = (h + 16) * eps *
//   sum (|p_i| + |q_i|)^2 (mm^2; first-order rounding bound of a sum of h
//   squared distances, the factor 16 as in kUnitNormTolerance). A violation is
//   InternalFailure. These are fixed-pair residuals; they are not the
//   recomputed nearest-neighbour residuals of the next evaluation.
//
//   Divergence heuristic (EXPERIMENTAL, documented): the accepted set, h and
//   the pair identities change from one evaluation to the next, so no
//   monotonicity of any recomputed quantity is claimed. The configured guard
//   compares the RMSE (mm) of the h_c = min(h_pre, h_post) smallest residuals
//   at T_{k-1} and at T_k; RMSE_post - RMSE_pre > icp.rmse_increase_tolerance_mm
//   is Diverged. For robust trimmed experiments this tolerance is an explicit
//   robust-method configuration value; it is not the Eigen baseline value.
//   Cumulative bounds, the stopping rule (strict, logical AND, SPEC §8.2) and
//   the order of checks are those of icp_eigen.hpp. With rho = 1 and a run in
//   which neither divergence policy fires, the iterates equal those of
//   run_icp_point_to_point; the two guards are different policies and no
//   equivalence is claimed otherwise.
//
// Output contract: `out` is modified only on Success; diagnostics are fully
// reset on every call; non-finite input is an error, never removed.
// Complexity per update: O(N log M_t) search + O(M log M) ordering + O(h)
// Kabsch.

#include <cstddef>
#include <optional>
#include <vector>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"

namespace scan_to_cad::registration {

struct TrimmedIcpParameters {
    // Reused unchanged. icp.rmse_increase_tolerance_mm is the tolerance of the
    // common-count divergence heuristic (see above).
    IcpParameters icp;
    double retained_fraction;                  // rho, finite, in (0, 1]; no default
    std::size_t min_retained_correspondences;  // >= 3; no default
};

enum class RejectionStage {
    None,
    Distance,
    Trimming,
    TrimmingDegenerate,
    Geometry
};

// Per completed update (parallel to IcpDiagnostics::iterations).
struct TrimmedIterationDetail {
    std::size_t iteration = 0;  // 1-based
    // Selection at T_{k-1} (the pairs Kabsch used).
    std::size_t accepted_count = 0;  // M
    std::size_t retained_count = 0;  // h
    std::size_t trimmed_count = 0;   // M - h
    double retained_fraction_of_accepted = 0.0;  // h / M
    double retained_fraction_of_source = 0.0;    // h / N
    double trim_threshold_distance_mm = 0.0;     // largest retained distance
    double retained_rmse_pre_mm = 0.0;
    // Fixed-pair, fixed-subset objective (mm^2) before and after Delta_k.
    double fixed_subset_objective_before_mm2 = 0.0;
    double fixed_subset_objective_after_mm2 = 0.0;
    double fixed_subset_allowance_mm2 = 0.0;
    // Identity changes of the retained (source_index, target_index) pairs
    // relative to the previous update's retained pairs (symmetric difference
    // size); empty for the first update.
    std::optional<std::size_t> retained_pair_identity_changes;
    // Common-count divergence heuristic; empty when not evaluated.
    std::size_t common_count = 0;
    std::optional<double> common_count_rmse_pre_mm;
    std::optional<double> common_count_rmse_post_mm;
    // Selection at T_k (empty when the post-update evaluation was not built).
    std::optional<std::size_t> post_accepted_count;
    std::optional<std::size_t> post_retained_count;
};

struct TrimmedFinalSummary {
    std::size_t accepted_count = 0;  // M at the returned transform
    std::size_t retained_count = 0;  // h
    double retained_fraction_of_accepted = 0.0;
    double retained_fraction_of_source = 0.0;
    double retained_rmse_mm = 0.0;
};

struct TrimmedIcpDiagnostics {
    // Reset on every call; same semantics as run_icp_point_to_point.
    IcpDiagnostics icp;
    std::vector<TrimmedIterationDetail> details;
    RejectionStage rejection_stage = RejectionStage::None;
    // Set on Success only.
    std::optional<TrimmedFinalSummary> final_summary;
};

// h for a rho and an accepted count M (rule above). 0 for M = 0.
[[nodiscard]] std::size_t trimmed_retained_count(double rho, std::size_t accepted);

// Positions (indices into set.pairs) of the `retained` smallest pairs under
// the total order (squared_distance, source_index), returned in ascending
// position (= ascending source_index) order. Requires 1 <= retained <=
// set.pairs.size(); otherwise the result is empty.
[[nodiscard]] std::vector<std::size_t> select_trimmed_positions(
    const CorrespondenceSet& set, std::size_t retained);

[[nodiscard]] Status run_icp_trimmed_point_to_point(
    const PointCloud& source_scan_mm, const PointCloud& target_cad_mm,
    const RigidTransform& initial_T_scan_to_cad,
    const TrimmedIcpParameters& params, IcpResult& out,
    TrimmedIcpDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_ICP_TRIMMED_HPP
