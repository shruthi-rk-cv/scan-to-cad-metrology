#ifndef SCAN_TO_CAD_CORE_RIGID_TRANSFORM_HPP
#define SCAN_TO_CAD_CORE_RIGID_TRANSFORM_HPP

// Rigid transform p' = R p + t (SPEC §2, §6.1), column-vector convention,
// R in SO(3), translation in millimetres. Header-only; no file I/O and no
// dependency on other project modules (SPEC §3.2). All computation is in
// double precision (SPEC §13).
//
// Naming: a transform named T_a_to_b maps coordinates in frame a into frame b.
// For example, T_scan_to_cad maps scan points into CAD coordinates.

#include <cmath>
#include <string>

#include <Eigen/Core>
#include <Eigen/LU>  // Matrix3d::determinant() used in from_rotation_translation

#include "core/status.hpp"

namespace scan_to_cad {

class RigidTransform {
public:
    // Identity transform.
    RigidTransform()
        : rotation_(Eigen::Matrix3d::Identity()),
          translation_mm_(Eigen::Vector3d::Zero()) {}

    // Builds a transform from a rotation matrix and a translation in mm.
    //
    // Validation, in order:
    //   - rotation_tolerance is finite and >= 0 (dimensionless);
    //   - every entry of R and t_mm is finite;
    //   - max|RᵀR - I| <= rotation_tolerance;
    //   - |det(R) - 1| <= rotation_tolerance (rejects reflections).
    //
    // rotation_tolerance has no default and is not a specification constant.
    // The caller must choose a tolerance strict enough for the intended use
    // (SPEC §15.1 gives test bounds, which are not production defaults). An
    // excessively loose tolerance can admit matrices that are not rigid
    // rotations; for such matrices the transpose-based inverse() is not a
    // true inverse. A passing check bounds the deviation from orthonormality
    // but does not by itself guarantee a proper rotation for arbitrary
    // tolerances. No re-orthonormalisation is performed.
    //
    // On failure `out` is left unchanged.
    [[nodiscard]] static Status from_rotation_translation(
        const Eigen::Matrix3d& R, const Eigen::Vector3d& t_mm,
        double rotation_tolerance, RigidTransform& out) {
        if (!std::isfinite(rotation_tolerance) || rotation_tolerance < 0.0) {
            return Status::error(
                "rotation tolerance must be finite and non-negative");
        }
        if (!R.allFinite()) {
            return Status::error("rotation matrix contains non-finite values");
        }
        if (!t_mm.allFinite()) {
            return Status::error("translation contains non-finite values");
        }
        const double orthonormality_residual =
            (R.transpose() * R - Eigen::Matrix3d::Identity())
                .cwiseAbs()
                .maxCoeff();
        if (!std::isfinite(orthonormality_residual) ||
            orthonormality_residual > rotation_tolerance) {
            return Status::error(
                "rotation matrix is not orthonormal within tolerance");
        }
        const double det_residual = std::abs(R.determinant() - 1.0);
        if (!std::isfinite(det_residual) || det_residual > rotation_tolerance) {
            return Status::error(
                "rotation determinant is not +1 within tolerance");
        }
        out = RigidTransform(R, t_mm);
        return Status::ok();
    }

    // Builds a transform from a 4x4 homogeneous matrix [R t; 0 1].
    // The bottom row must be exactly [0, 0, 0, 1]; all entries must be
    // finite; the upper-left 3x3 block is validated as in
    // from_rotation_translation(). On failure `out` is left unchanged.
    [[nodiscard]] static Status from_homogeneous(const Eigen::Matrix4d& T,
                                                 double rotation_tolerance,
                                                 RigidTransform& out) {
        if (!T.allFinite()) {
            return Status::error("homogeneous matrix contains non-finite values");
        }
        if (T(3, 0) != 0.0 || T(3, 1) != 0.0 || T(3, 2) != 0.0 ||
            T(3, 3) != 1.0) {
            return Status::error(
                "homogeneous matrix bottom row must be exactly [0, 0, 0, 1]");
        }
        return from_rotation_translation(T.topLeftCorner<3, 3>(),
                                         T.topRightCorner<3, 1>(),
                                         rotation_tolerance, out);
    }

    [[nodiscard]] const Eigen::Matrix3d& rotation() const { return rotation_; }
    [[nodiscard]] const Eigen::Vector3d& translation_mm() const {
        return translation_mm_;
    }

    // T = [R t; 0 1].
    [[nodiscard]] Eigen::Matrix4d homogeneous() const {
        Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
        T.topLeftCorner<3, 3>() = rotation_;
        T.topRightCorner<3, 1>() = translation_mm_;
        return T;
    }

    // Returns R p + t for a point in mm. Extreme finite inputs may overflow
    // to non-finite values; the result is not checked.
    [[nodiscard]] Eigen::Vector3d apply(const Eigen::Vector3d& p_mm) const {
        return rotation_ * p_mm + translation_mm_;
    }

    // Returns [Rᵀ, -Rᵀ t]. This is the exact inverse only when R is
    // orthonormal; see the tolerance note on from_rotation_translation().
    [[nodiscard]] RigidTransform inverse() const {
        const Eigen::Matrix3d Rt = rotation_.transpose();
        return RigidTransform(Rt, -(Rt * translation_mm_));
    }

    // Returns this ∘ rhs: the transform that applies rhs first and this
    // second, i.e. result.apply(p) == apply(rhs.apply(p)). With
    // T_b_to_c.compose(T_a_to_b) the result is T_a_to_c.
    //
    // Rotation products accumulate floating-point rounding, so a long chain
    // of compositions drifts from exact orthonormality; the result is not
    // re-validated or re-orthonormalised. Extreme finite inputs may overflow
    // to non-finite values.
    [[nodiscard]] RigidTransform compose(const RigidTransform& rhs) const {
        return RigidTransform(rotation_ * rhs.rotation_,
                              rotation_ * rhs.translation_mm_ +
                                  translation_mm_);
    }

private:
    RigidTransform(const Eigen::Matrix3d& R, const Eigen::Vector3d& t_mm)
        : rotation_(R), translation_mm_(t_mm) {}

    Eigen::Matrix3d rotation_;
    Eigen::Vector3d translation_mm_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CORE_RIGID_TRANSFORM_HPP
