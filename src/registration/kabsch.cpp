// Unweighted Kabsch/SVD rigid estimator (SPEC §8.3, §13). The contract and
// formulation are documented in registration/kabsch.hpp.

#include "registration/kabsch.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/LU>
#include <Eigen/SVD>

namespace scan_to_cad::registration {

namespace {

Status fail(KabschDiagnostics& diagnostics, KabschOutcome outcome,
            const std::string& message) {
    diagnostics.outcome = outcome;
    return Status::error(message);
}

}  // namespace

Status estimate_rigid_kabsch(const std::vector<Eigen::Vector3d>& source_mm,
                             const std::vector<Eigen::Vector3d>& target_mm,
                             const KabschParameters& params, RigidTransform& out,
                             KabschDiagnostics& diagnostics) {
    // Full reset of diagnostics before any stage runs.
    diagnostics = KabschDiagnostics{};

    // Parameter validation. No defaults are applied (SPEC §8.5).
    if (!std::isfinite(params.tau_rel) || params.tau_rel < 0.0 ||
        params.tau_rel >= 1.0) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "tau_rel must be finite and in [0, 1)");
    }
    if (!std::isfinite(params.tau_abs) || params.tau_abs < 0.0) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "tau_abs must be finite and non-negative");
    }
    if (!std::isfinite(params.coordinate_scale_mm) ||
        params.coordinate_scale_mm <= 0.0) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "coordinate_scale_mm must be finite and positive");
    }
    const double abs_threshold_mm2 = params.tau_abs *
                                     params.coordinate_scale_mm *
                                     params.coordinate_scale_mm;
    if (!std::isfinite(abs_threshold_mm2)) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "tau_abs * coordinate_scale_mm^2 must be finite");
    }
    if (!std::isfinite(params.rotation_tolerance) ||
        params.rotation_tolerance < 0.0) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "rotation_tolerance must be finite and non-negative");
    }
    if (source_mm.size() != target_mm.size()) {
        return fail(diagnostics, KabschOutcome::InvalidInput,
                    "source and target point counts differ");
    }

    const std::size_t n = source_mm.size();
    diagnostics.correspondence_count = n;

    if (n < 3) {
        return fail(diagnostics, KabschOutcome::Degenerate,
                    "at least 3 correspondences are required");
    }

    for (std::size_t i = 0; i < n; ++i) {
        if (!source_mm[i].allFinite() || !target_mm[i].allFinite()) {
            return fail(diagnostics, KabschOutcome::NonFinite,
                        "input point contains a non-finite coordinate");
        }
    }

    // Centroids, centred points and H = (1/N) sum p_i q_i^T.
    const double n_d = static_cast<double>(n);
    Eigen::Vector3d c_s = Eigen::Vector3d::Zero();
    Eigen::Vector3d c_t = Eigen::Vector3d::Zero();
    for (std::size_t i = 0; i < n; ++i) {
        c_s += source_mm[i];
        c_t += target_mm[i];
    }
    c_s /= n_d;
    c_t /= n_d;
    if (!c_s.allFinite() || !c_t.allFinite()) {
        return fail(diagnostics, KabschOutcome::NonFinite,
                    "centroid is non-finite");
    }

    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    for (std::size_t i = 0; i < n; ++i) {
        const Eigen::Vector3d p = source_mm[i] - c_s;
        const Eigen::Vector3d q = target_mm[i] - c_t;
        H += p * q.transpose();
    }
    H /= n_d;
    if (!H.allFinite()) {
        return fail(diagnostics, KabschOutcome::NonFinite,
                    "covariance matrix is non-finite");
    }

    Eigen::JacobiSVD<Eigen::Matrix3d> svd(
        H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    if (svd.info() != Eigen::Success) {
        return fail(diagnostics, KabschOutcome::NumericalFailure,
                    "SVD of the covariance matrix did not converge");
    }
    const Eigen::Matrix3d U = svd.matrixU();
    const Eigen::Matrix3d V = svd.matrixV();
    const Eigen::Vector3d sigma = svd.singularValues();
    if (!U.allFinite() || !V.allFinite() || !sigma.allFinite()) {
        return fail(diagnostics, KabschOutcome::NonFinite,
                    "SVD produced non-finite values");
    }
    diagnostics.sigma1 = sigma(0);
    diagnostics.sigma2 = sigma(1);
    diagnostics.sigma3 = sigma(2);
    diagnostics.singular_values_available = true;

    // Degeneracy criteria on sigma1, sigma2 only (SPEC §8.3). sigma3 is not
    // used: coplanar non-collinear correspondences are accepted.
    const double rel_threshold = params.tau_rel * sigma(0);
    if (!std::isfinite(rel_threshold)) {
        return fail(diagnostics, KabschOutcome::NonFinite,
                    "relative degeneracy threshold is non-finite");
    }
    if (sigma(1) <= rel_threshold) {
        return fail(diagnostics, KabschOutcome::Degenerate,
                    "correspondences are degenerate: sigma2 <= tau_rel * sigma1");
    }
    if (sigma(0) <= abs_threshold_mm2) {
        return fail(diagnostics, KabschOutcome::Degenerate,
                    "correspondences are degenerate: sigma1 <= tau_abs * s^2");
    }

    // Proper rotation: flip the last axis if V U^T is a reflection.
    const double d = ((V * U.transpose()).determinant() < 0.0) ? -1.0 : 1.0;
    const Eigen::Vector3d diag(1.0, 1.0, d);
    const Eigen::Matrix3d R = V * diag.asDiagonal() * U.transpose();
    const Eigen::Vector3d t = c_t - R * c_s;
    if (!R.allFinite() || !t.allFinite()) {
        return fail(diagnostics, KabschOutcome::NonFinite,
                    "estimated rotation or translation is non-finite");
    }

    const Status status = RigidTransform::from_rotation_translation(
        R, t, params.rotation_tolerance, out);
    if (!status.is_ok()) {
        return fail(diagnostics, KabschOutcome::NumericalFailure,
                    "estimated transform failed validation: " +
                        status.message());
    }

    diagnostics.outcome = KabschOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad::registration
