#ifndef SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP
#define SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP

// Helpers shared by the validation drivers (validation code only; nothing in
// the inspection path links them, SPEC §10.4).
//
//  * make_baseline_auto_parameters: the declared baseline configuration of the
//    integrated global-to-local registration validation, extracted unchanged
//    from auto_registration_validation.cpp so that every validation driver
//    uses one definition (no configuration drift). Coarse configuration 'A'
//    keeps the 1.5 mm coarse RMSE bound; 'B' is the exploratory 3.0 mm
//    configuration, equal to the coarse evaluation distance and therefore
//    non-restrictive by construction.
//  * rotation_error_rad, displacement: pose-difference measures between two
//    rigid transforms.
//  * auto_component_outcome_name: outcome name of the failing component.

#include <cstdint>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/rigid_transform.hpp"
#include "registration/auto_registration.hpp"

namespace scan_to_cad::validation {

// Baseline values (all in the source of validation_helpers.cpp). The Kabsch
// coordinate scale of the ICP stage is supplied by the caller, derived from
// the registration inputs only.
[[nodiscard]] registration::AutoRegistrationParameters make_baseline_auto_parameters(
    char coarse_configuration, registration::LocalRefinementMethod method,
    std::uint32_t ransac_seed, double kabsch_scale_mm);

// Outcome name of the failing component ("Success" when none failed).
[[nodiscard]] std::string auto_component_outcome_name(
    const registration::AutoRegistrationDiagnostics& d);

// Geodesic angle (rad) of a * b^T in rotation matrices.
[[nodiscard]] double rotation_error_rad(const RigidTransform& a, const RigidTransform& b);

struct Displacement {
    double rms_mm = 0.0;
    double max_mm = 0.0;
};

// ||est p - ref p|| over the same points (origin independent). `pts` must be
// non-empty.
[[nodiscard]] Displacement displacement(const RigidTransform& est,
                                        const RigidTransform& ref,
                                        const std::vector<Eigen::Vector3d>& pts);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP
