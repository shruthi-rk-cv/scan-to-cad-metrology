#ifndef SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP
#define SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP

// Helpers shared by the validation drivers (validation code only; nothing in
// the inspection path links them, SPEC §10.4).
//
//  * make_baseline_auto_parameters: the declared baseline configuration of the
//    integrated global-to-local registration validation, extracted unchanged
//    from the former auto_registration_validation utility (removed; Git
//    history, commit 17bd4de) so that every validation driver uses one
//    definition (no configuration drift). Coarse configuration 'A'
//    keeps the 1.5 mm coarse RMSE bound; 'B' is the exploratory 3.0 mm
//    configuration, equal to the coarse evaluation distance and therefore
//    non-restrictive by construction.
//  * make_frozen_auto_parameters: the selected (frozen) configuration.
//  * rotation_error_rad, displacement: pose-difference measures between two
//    rigid transforms.
//  * auto_component_outcome_name: outcome name of the failing component.

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "registration/auto_registration.hpp"

namespace scan_to_cad::validation {

// Baseline values (all in the source of validation_helpers.cpp). The Kabsch
// coordinate scale of the ICP stage is supplied by the caller, derived from
// the registration inputs only.
[[nodiscard]] registration::AutoRegistrationParameters make_baseline_auto_parameters(
    char coarse_configuration, registration::LocalRefinementMethod method,
    std::uint32_t ransac_seed, double kabsch_scale_mm);

// The frozen registration configuration: FPFH + RANSAC global registration at a
// 3 mm voxel (7.5 mm normal and 15 mm FPFH radius), coarse configuration A
// (1.5 mm coarse RMSE bound), scan-only unsupported-voxel exclusion with a cap
// of 0.10, and local refinement with a 6 mm correspondence distance. For
// EigenTrimmedPointToPoint (the selected method) the retained fraction is 0.90,
// the minimum number of retained correspondences 20 and the RMSE-increase
// tolerance 0.15 mm. All other values are those of make_baseline_auto_parameters.
// The other methods use the identical global stage and correspondence
// distance, so that comparisons are made on matched configurations.
[[nodiscard]] registration::AutoRegistrationParameters make_frozen_auto_parameters(
    registration::LocalRefinementMethod method, std::uint32_t ransac_seed,
    double kabsch_scale_mm);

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

// Largest absolute coordinate component over both clouds (0 for two empty
// clouds). Used as the coordinate scale of the registration and of the
// SPEC §15.1 numerical bounds.
[[nodiscard]] double max_abs_coordinate_mm(const PointCloud& a, const PointCloud& b);

// Shortest round-trip decimal representation of a finite double
// (std::to_chars); "NA" for an absent optional.
[[nodiscard]] std::string format_shortest(double v);
[[nodiscard]] std::string format_shortest(const std::optional<double>& v);

// T_scan_to_cad of scripts/run_simulate_demo.sh (30 deg about z composed with
// 10 deg about x, translation (12.5, -7.25, 30) mm), row-major, and the
// orthonormality tolerance used when it is built.
inline constexpr double kDemoTransform[16] = {
    0.8660254037844387, -0.49240387650610395, 0.08682408883346515, 12.5,
    0.49999999999999994, 0.8528685319524433, -0.1503837331804353, -7.25,
    0.0, 0.17364817766693033, 0.984807753012208, 30.0,
    0.0, 0.0, 0.0, 1.0};
inline constexpr double kRotationTolerance = 2.2e-14;

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_VALIDATION_HELPERS_HPP
