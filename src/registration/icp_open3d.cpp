// Open3D-backed local ICP (point-to-point and point-to-plane). Algorithm,
// termination order and diagnostics follow the contract in
// registration/icp_open3d.hpp and, for everything not specific to the backend
// step, registration/icp_eigen.hpp (SPEC §8.2, §8.3, §8.4, §8.5, §13).

#include "registration/icp_open3d.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>

#include "adapters/local_registration.hpp"
#include "adapters/nearest_neighbor_index.hpp"
#include "icp_internal.hpp"
#include "registration/kabsch.hpp"
#include "registration/preprocessing.hpp"

namespace scan_to_cad::registration {

using detail::evaluate;
using detail::fail;
using detail::rotation_angle_rad;
using detail::transform_is_finite;
using detail::validate_parameters;

namespace {

using Vector6d = Eigen::Matrix<double, 6, 1>;

std::string validate_open3d_parameters(const Open3dIcpParameters& p) {
    std::string base = validate_parameters(p.icp);
    if (!base.empty()) return base;
    if (p.method != IcpEstimationMethod::PointToPoint &&
        p.method != IcpEstimationMethod::PointToPlane) {
        return "estimation method is not a valid enumerator";
    }
    if (p.method == IcpEstimationMethod::PointToPlane) {
        if (!std::isfinite(p.observability.tau_rel) ||
            p.observability.tau_rel < 0.0 || !(p.observability.tau_rel < 1.0)) {
            return "observability.tau_rel must be finite and in [0, 1)";
        }
        if (!std::isfinite(p.observability.tau_abs) ||
            p.observability.tau_abs < 0.0) {
            return "observability.tau_abs must be finite and >= 0";
        }
    }
    return std::string();
}

// Maps an adapter outcome onto the typed ICP outcome. InvalidInput from the
// adapter means the project passed something it had already validated, which
// is an internal inconsistency.
IcpOutcome map_backend_outcome(LocalBackendOutcome o) {
    return o == LocalBackendOutcome::NonFinite ? IcpOutcome::NonFinite
                                               : IcpOutcome::InternalFailure;
}

}  // namespace

namespace {

Status analyze_system_impl(const CorrespondenceSet& pairs,
                           const std::vector<Eigen::Vector3d>& target_normals,
                           double coordinate_scale_mm, PointToPlaneSystem& out) {
    const std::size_t n = pairs.pairs.size();
    if (n == 0) return Status::error("point-to-plane system: no correspondences");
    if (pairs.source_mm.size() != n || pairs.target_mm.size() != n) {
        return Status::error("point-to-plane system: inconsistent pair arrays");
    }
    if (!std::isfinite(coordinate_scale_mm) || !(coordinate_scale_mm > 0.0)) {
        return Status::error(
            "point-to-plane system: scale must be finite and > 0");
    }
    for (std::size_t k = 0; k < n; ++k) {
        if (pairs.pairs[k].target_index >= target_normals.size()) {
            return Status::error(
                "point-to-plane system: normal index out of range");
        }
    }

    const double s = coordinate_scale_mm;
    Eigen::Vector3d c = Eigen::Vector3d::Zero();
    for (const Eigen::Vector3d& p : pairs.source_mm) c += p;
    c /= static_cast<double>(n);

    Eigen::Matrix<double, 6, 6> A = Eigen::Matrix<double, 6, 6>::Zero();
    Vector6d g = Vector6d::Zero();
    double plane_sum = 0.0;
    double geometric_sum = 0.0;
    double eps_g_sum = 0.0;  // sum |a| (|p| + |q|)
    double eps_a_sum = 0.0;  // sum |a|^2
    for (std::size_t k = 0; k < n; ++k) {
        const Eigen::Vector3d& p = pairs.source_mm[k];
        const Eigen::Vector3d& q = pairs.target_mm[k];
        const Eigen::Vector3d& nk = target_normals[pairs.pairs[k].target_index];
        Vector6d a;
        a.head<3>() = (p - c).cross(nk) / s;
        a.tail<3>() = nk;
        const double r = (p - q).dot(nk);
        const double a_norm = a.norm();
        const double pq_norm = p.norm() + q.norm();
        A.noalias() += a * a.transpose();
        g += a * r;
        eps_a_sum += a_norm * a_norm;
        plane_sum += r * r;
        geometric_sum += (p - q).squaredNorm();
        eps_g_sum += a_norm * pq_norm;
    }
    const double inv_n = 1.0 / static_cast<double>(n);
    A *= inv_n;
    g *= inv_n;

    if (!A.allFinite() || !g.allFinite() || !std::isfinite(plane_sum) ||
        !std::isfinite(geometric_sum) || !std::isfinite(eps_g_sum) ||
        !std::isfinite(eps_a_sum)) {
        return Status::error("point-to-plane system: non-finite value");
    }

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> eig(A);
    if (eig.info() != Eigen::Success) {
        return Status::error("point-to-plane system: eigen-solver failure");
    }
    const Vector6d lambda = eig.eigenvalues();  // ascending
    if (!lambda.allFinite()) {
        return Status::error("point-to-plane system: non-finite eigenvalue");
    }

    PointToPlaneSystem sys;
    sys.pair_count = n;
    sys.coordinate_scale_mm = s;
    sys.centroid_mm = c;
    sys.eigenvalues_ascending = lambda;
    sys.weakest_direction = eig.eigenvectors().col(0);
    sys.plane_rms_mm = std::sqrt(plane_sum * inv_n);
    sys.geometric_rms_mm = std::sqrt(geometric_sum * inv_n);
    sys.gradient_mm = g;

    // Rounding model: fixed per-term operation factor 16 (as for
    // kUnitNormTolerance; derivation in icp_open3d.hpp).
    const double gamma = (static_cast<double>(n) + 16.0) * DBL_EPSILON;
    const double eps_g = gamma * eps_g_sum * inv_n;
    const double eps_a = gamma * eps_a_sum * inv_n;
    if (lambda(0) > eps_a) {
        // x = -A^{-1} g through the eigen-decomposition (A = V diag(l) V^T).
        const Eigen::Matrix<double, 6, 6>& V = eig.eigenvectors();
        const Vector6d coeff = V.transpose() * g;
        Vector6d x = Vector6d::Zero();
        for (int i = 0; i < 6; ++i) x += V.col(i) * (-coeff(i) / lambda(i));
        sys.predicted_step_mm = x;
        sys.step_noise_floor_mm = eps_g / (lambda(0) - eps_a);
        sys.step_established_nonzero =
            x.allFinite() && std::isfinite(sys.step_noise_floor_mm) &&
            x.norm() > sys.step_noise_floor_mm;
    } else {
        sys.predicted_step_mm = Vector6d::Zero();
        sys.step_noise_floor_mm = std::numeric_limits<double>::infinity();
        sys.step_established_nonzero = false;
    }
    out = sys;
    return Status::ok();
}

}  // namespace

Status analyze_point_to_plane_system(
    const CorrespondenceSet& pairs,
    const std::vector<Eigen::Vector3d>& target_normals,
    double coordinate_scale_mm, PointToPlaneSystem& out) {
    return analyze_system_impl(pairs, target_normals, coordinate_scale_mm, out);
}

bool backend_identity_contradicts_system(const PointToPlaneSystem& system,
                                         const Eigen::Matrix4d& delta) {
    // Bit-exact comparison is intended: only an exactly identity matrix can be
    // the silent no-update of the backend solver.
    return delta == Eigen::Matrix4d::Identity() &&
           system.step_established_nonzero;
}

Status run_icp_open3d(const PointCloud& source_scan_mm,
                      const PointCloud& target_cad_mm,
                      const std::vector<Eigen::Vector3d>& target_normals,
                      const RigidTransform& initial_T_scan_to_cad,
                      const Open3dIcpParameters& op, IcpResult& out,
                      Open3dIcpDiagnostics& od) {
    od = Open3dIcpDiagnostics{};
    IcpDiagnostics& diagnostics = od.icp;
    diagnostics = IcpDiagnostics{};
    diagnostics.outcome = IcpOutcome::InvalidInput;
    const IcpParameters& params = op.icp;
    const bool plane = (op.method == IcpEstimationMethod::PointToPlane);

    // Input validation (SPEC §8.5, §13).
    const std::string param_error = validate_open3d_parameters(op);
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
    if (!plane) {
        if (!target_normals.empty()) {
            return fail(diagnostics, IcpOutcome::InvalidInput,
                        "target normals are not accepted for point-to-point");
        }
    } else {
        if (target_normals.size() != target_cad_mm.size()) {
            return fail(diagnostics, IcpOutcome::InvalidInput,
                        "point-to-plane requires one target normal per target "
                        "point");
        }
        for (std::size_t i = 0; i < target_normals.size(); ++i) {
            const Eigen::Vector3d& nrm = target_normals[i];
            if (!nrm.allFinite()) {
                od.invalid_normal_index = i;
                return fail(diagnostics, IcpOutcome::InvalidInput,
                            "non-finite target normal at index " +
                                std::to_string(i));
            }
            const double len = nrm.stableNorm();
            if (!std::isfinite(len) || std::abs(len - 1.0) > kUnitNormTolerance) {
                od.invalid_normal_index = i;
                return fail(diagnostics, IcpOutcome::InvalidInput,
                            "target normal at index " + std::to_string(i) +
                                " is not unit length");
            }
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

    std::vector<Eigen::Vector3d> target_points;
    target_points.reserve(target_cad_mm.size());
    for (std::size_t i = 0; i < target_cad_mm.size(); ++i) {
        target_points.push_back(target_cad_mm.point_mm(i));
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
    std::vector<Correspondence> previous_pairs;  // diagnostics only
    bool have_previous_pairs = false;

    for (std::size_t k = 0; k < params.max_iterations; ++k) {
        const std::size_t iteration = k + 1;
        diagnostics.failure_iteration = iteration;
        od.details.emplace_back();
        od.details.back().iteration = iteration;
        if (have_previous_pairs) {
            od.details.back().pair_identity_changes =
                detail::pair_identity_changes(previous_pairs, pre_set.pairs);
        }
        previous_pairs = pre_set.pairs;
        have_previous_pairs = true;

        // 1. Precheck on the project-side pairs of Evaluation(T_{k-1}).
        if (!plane) {
            RigidTransform unused;  // the Kabsch estimate itself is not used
            KabschDiagnostics kd;
            const Status kst = estimate_rigid_kabsch(
                pre_set.source_mm, pre_set.target_mm, params.kabsch, unused,
                kd);
            diagnostics.last_kabsch = kd;
            if (!kst.is_ok() || kd.outcome != KabschOutcome::Success) {
                IcpOutcome mapped = IcpOutcome::InternalFailure;
                if (kd.outcome == KabschOutcome::Degenerate) {
                    mapped = IcpOutcome::EstimatorDegenerate;
                } else if (kd.outcome == KabschOutcome::NonFinite) {
                    mapped = IcpOutcome::NonFinite;
                }
                return fail(diagnostics, mapped,
                            "Kabsch degeneracy precheck failed: " +
                                kst.message());
            }
        } else {
            PointToPlaneSystem sys;
            const Status ast = analyze_point_to_plane_system(
                pre_set, target_normals, params.kabsch.coordinate_scale_mm, sys);
            if (!ast.is_ok()) {
                return fail(diagnostics, IcpOutcome::InternalFailure,
                            "point-to-plane system analysis failed: " +
                                ast.message());
            }
            od.details.back().system = sys;
            const double l_min = sys.eigenvalues_ascending(0);
            const double l_max = sys.eigenvalues_ascending(5);
            if (l_min <= op.observability.tau_abs ||
                l_min <= op.observability.tau_rel * l_max) {
                return fail(diagnostics, IcpOutcome::EstimatorDegenerate,
                            "point-to-plane system is not locally observable");
            }
        }

        // 2. One backend update from the source moved to T_{k-1}.
        std::vector<Eigen::Vector3d> moved;
        moved.reserve(source_scan_mm.size());
        for (std::size_t i = 0; i < source_scan_mm.size(); ++i) {
            moved.push_back(T_prev.apply(source_scan_mm.point_mm(i)));
        }
        Eigen::Matrix4d delta_matrix = Eigen::Matrix4d::Identity();
        LocalStepReport step;
        LocalBackendOutcome step_outcome = LocalBackendOutcome::BackendFailure;
        const Status step_status = run_icp_single_step(
            moved, target_points, target_normals,
            plane ? LocalEstimationKind::PointToPlane
                  : LocalEstimationKind::PointToPoint,
            params.correspondence.max_distance_mm, delta_matrix, step,
            step_outcome);
        Open3dIterationDetail& detail_k = od.details.back();
        detail_k.backend_ran = step.backend_ran;
        detail_k.backend_correspondence_count =
            step.backend_correspondence_count;
        detail_k.backend_fitness = step.backend_fitness;
        detail_k.backend_inlier_rmse_mm = step.backend_inlier_rmse_mm;
        if (!step_status.is_ok() ||
            step_outcome != LocalBackendOutcome::Success) {
            return fail(diagnostics, map_backend_outcome(step_outcome),
                        "backend update failed: " + step_status.message());
        }

        // 3. Validate Delta_k without repair.
        RigidTransform delta;
        if (!RigidTransform::from_homogeneous(delta_matrix, rot_tol, delta)
                 .is_ok()) {
            return fail(diagnostics, IcpOutcome::InternalFailure,
                        "backend update failed rigid-transform validation");
        }

        detail_k.delta_recorded = true;
        detail_k.backend_delta = delta_matrix;

        // Silent identity update check (point-to-plane only; see header).
        if (plane && detail_k.system.has_value()) {
            detail_k.pair_count_matches =
                (step.backend_correspondence_count ==
                 pre_set.pairs.size());
            if (delta_matrix == Eigen::Matrix4d::Identity() &&
                detail_k.pair_count_matches) {
                detail_k.stationarity_check_applied = true;
                if (backend_identity_contradicts_system(*detail_k.system,
                                                        delta_matrix)) {
                    return fail(diagnostics, IcpOutcome::InternalFailure,
                                "backend returned an identity update although "
                                "the project-side system establishes a "
                                "non-zero step");
                }
            }
        }

        // 4. Composition, finiteness, then validation.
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

        // 5. Increments of Delta_k.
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

        // Post-update independent evaluation at T_k.
        CorrespondenceSet post_set;
        std::optional<IcpEvaluation> post_eval;
        const Status est = evaluate(source_scan_mm, T_k, index,
                                    params.correspondence, post_set,
                                    diagnostics, post_eval);
        if (post_eval.has_value()) {
            diagnostics.iterations.back().post_update = post_eval;
        }
        if (!est.is_ok()) return est;

        // Divergence guard (geometric RMSE; provisional rule, see header) and
        // stopping rule.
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
            if (plane) {
                PointToPlaneSystem final_sys;
                const Status fst = analyze_point_to_plane_system(
                    post_set, target_normals, params.kabsch.coordinate_scale_mm,
                    final_sys);
                if (!fst.is_ok()) {
                    return fail(diagnostics, IcpOutcome::InternalFailure,
                                "final point-to-plane system analysis failed");
                }
                od.final_system = final_sys;
            }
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

        pre_set = std::move(post_set);
        pre_eval = *post_eval;
        T_prev = T_k;
    }

    return fail(diagnostics, IcpOutcome::NotConverged,
                "maximum iterations reached without convergence");
}

}  // namespace scan_to_cad::registration
