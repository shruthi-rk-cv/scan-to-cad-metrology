#ifndef SCAN_TO_CAD_REGISTRATION_KABSCH_HPP
#define SCAN_TO_CAD_REGISTRATION_KABSCH_HPP

// Unweighted Kabsch/SVD rigid estimator (SPEC §8.3, §13).
//
// Given matched points source_i and target_i (millimetres), estimates the
// proper rigid transform T_source_to_target (R in SO(3), det R = +1) that
// minimises sum |R source_i + t - target_i|^2. In registration the source is
// the scan and the target is the CAD reference, so the result is
// T_scan_to_cad (SPEC §2). Depends only on core and Eigen (SPEC §3.2).
//
// Formulation
// -----------
//   c_s, c_t   centroids of source and target                       [mm]
//   p_i, q_i   centred source and target points                     [mm]
//   H          (1/N) * sum_i p_i q_i^T   (source left, target right) [mm^2]
//   H = U diag(sigma1, sigma2, sigma3) V^T,  sigma1 >= sigma2 >= sigma3 >= 0
//   R = V diag(1, 1, d) U^T,  d = -1 if det(V U^T) < 0, else +1
//   t = c_t - R c_s                                                  [mm]
//
// H is normalised by the correspondence count N, so its singular values are
// in mm^2 and do not scale with N. This normalisation is a convention fixed
// here; SPEC §8.3 does not state one.
//
// Degeneracy criteria (singular values of H, SPEC §8.3)
// -----------------------------------------------------
//   sigma2 <= tau_rel * sigma1              (rank below 2; tau_rel dimensionless)
//   sigma1 <= tau_abs * s^2                 (tau_abs dimensionless, s in mm)
//
// SPEC §8.3 writes the absolute criterion as "sigma1 <= tau_abs * s". With
// sigma1 in mm^2 and s in mm that comparison is dimensionally inconsistent
// for a dimensionless tau_abs. This implementation compares sigma1 (mm^2)
// with tau_abs * s^2 (mm^2). SPEC.md is not modified by this change.
//
// sigma3 is never used to reject: non-collinear coplanar correspondences
// have rank 2, sigma3 ~ 0, and are accepted. Collinear and coincident
// correspondences are rejected by the criteria above.
//
// tau_rel, tau_abs, the scale s and the rotation tolerance have no defaults
// and are not constants in code (SPEC §8.5). Invalid parameters are errors;
// no tolerance is relaxed and no input is repaired or filtered.
//
// On any failure `out` is left unchanged.

#include <cstddef>
#include <vector>

#include <Eigen/Core>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"

namespace scan_to_cad::registration {

struct KabschParameters {
    double tau_rel;              // dimensionless, finite, in [0, 1)
    double tau_abs;              // dimensionless, finite, >= 0
    double coordinate_scale_mm;  // s, finite, > 0, mm
    double rotation_tolerance;   // dimensionless; forwarded to
                                 // RigidTransform::from_rotation_translation
};

enum class KabschOutcome {
    Success,
    // Invalid parameters, or source/target sizes differ. No numerics run.
    InvalidInput,
    // Fewer than 3 correspondences, or a degeneracy criterion above holds.
    // Corresponds to ESTIMATOR_DEGENERATE (SPEC §8.5).
    Degenerate,
    // A non-finite input coordinate, or a non-finite intermediate or result
    // value. Corresponds to NON_FINITE (SPEC §8.5).
    NonFinite,
    // Finite-input numerical failure: the SVD did not report success, or the
    // estimated rotation failed RigidTransform validation at
    // rotation_tolerance (SPEC §13).
    NumericalFailure
};

struct KabschDiagnostics {
    // Reset on every call. Before any stage runs: outcome = InvalidInput,
    // all counts zero, singular_values_available = false, sigmas = 0.
    KabschOutcome outcome = KabschOutcome::InvalidInput;
    std::size_t correspondence_count = 0;  // N, set once sizes agree
    // True only when an SVD of H completed successfully on this call. When
    // false, sigma1..sigma3 are 0.0 and carry no information.
    bool singular_values_available = false;
    double sigma1 = 0.0;  // mm^2
    double sigma2 = 0.0;  // mm^2
    double sigma3 = 0.0;  // mm^2
};

// Estimates T_source_to_target from matched points in mm. Returns an error
// Status for every outcome other than Success; diagnostics.outcome gives the
// classification. `out` is modified only on Success.
[[nodiscard]] Status estimate_rigid_kabsch(
    const std::vector<Eigen::Vector3d>& source_mm,
    const std::vector<Eigen::Vector3d>& target_mm,
    const KabschParameters& params, RigidTransform& out,
    KabschDiagnostics& diagnostics);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_KABSCH_HPP
