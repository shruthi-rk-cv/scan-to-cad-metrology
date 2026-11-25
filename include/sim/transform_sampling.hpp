#ifndef SCAN_TO_CAD_SIM_TRANSFORM_SAMPLING_HPP
#define SCAN_TO_CAD_SIM_TRANSFORM_SAMPLING_HPP

// Seeded sampling of the true scan-to-CAD rigid transform (SPEC §10.2, §14).
//
// The rotation is Haar-uniform on SO(3), obtained from uniform unit
// quaternions (four standard normal draws, normalised), conditioned by
// rejection on the rotation angle theta = 2 * atan2(|vec|, |w|) <= theta_max.
// The accepted distribution is therefore uniform on the ball of admissible
// rotations, not uniform in angle. The translation components x, y, z are
// drawn in that order from uniform(-t_max_mm, t_max_mm) on the same stream
// after the rotation has been accepted. The rotation is not re-orthonormalised;
// the result is validated by RigidTransform::from_rotation_translation.
// Identical configurations give identical results (SPEC §14).
//
// Efficiency limitation. The acceptance probability of a Haar candidate is
// (theta_max - sin(theta_max)) / pi, which falls as theta_max^3 / (6 pi) for
// small bounds (about 5e-8 at theta_max = 0.01 rad, i.e. roughly 2e7 expected
// draws). max_rotation_attempts bounds the work: exhausting it is reported as
// an error and never as a silent change of distribution. theta_max = 0 is
// handled directly (identity, no draws). No exact small-angle sampler is
// provided, because SPEC §10.2 specifies rejection sampling.

#include <cstddef>
#include <cstdint>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

struct TransformSamplingConfig {
    std::uint64_t seed = 0;                 // transform stream, separate from all other seeds
    double theta_max_rad = 0.0;             // finite, in [0, pi]
    double t_max_mm = 0.0;                  // finite, >= 0
    std::size_t max_rotation_attempts = 0;  // > 0; no implicit default
    double rotation_tolerance = 0.0;        // forwarded to RigidTransform validation
};

struct SampledTransform {
    RigidTransform T_scan_to_cad_true;
    std::size_t rotation_attempts = 0;  // Haar candidates drawn; 0 when theta_max_rad == 0
};

// Errors (`out` unchanged): invalid configuration, rotation attempts
// exhausted, transform validation failure. theta_max_rad == 0 gives the
// identity rotation without drawing; t_max_mm == 0 gives a zero translation.
[[nodiscard]] Status sample_rigid_transform(const TransformSamplingConfig& config,
                                            SampledTransform& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_SIM_TRANSFORM_SAMPLING_HPP
