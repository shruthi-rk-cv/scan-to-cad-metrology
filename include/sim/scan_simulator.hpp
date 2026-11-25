#ifndef SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP
#define SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP

// Synthetic scan generation with simulator-owned ground truth (SPEC §6.4,
// §10). Two entry points are provided.
//
//  - simulate_ideal_scan covers generation steps 1 to 3 of SPEC §10.1:
//    surface sampling in the CAD frame, optional defect injection in the CAD
//    frame (sim/defect_injection.hpp) and the mapping into the scan frame.
//  - simulate_scan runs the same steps 1 to 3 and then applies the scanner
//    imperfections of SPEC §10.1: view-dependent visibility, Gaussian
//    coordinate noise and uniformly distributed outliers, in that order.
//
// Frames and units (SPEC §2): millimetres, right-handed, column vectors.
// T_scan_to_cad_true is the authoritative transform and maps scan
// coordinates into CAD coordinates, p_cad = T_scan_to_cad_true * p_scan. The
// scan is generated with its inverse, p_scan = T_cad_to_scan_true * p_cad.
//
// Separation (SPEC §10.4): the scan and the ground truth are returned in two
// distinct objects. Only the PointCloud is intended for registration and
// inspection; the inspection path never includes this header.
//
// Output ordering and index spaces. The two entry points use different index
// spaces and they must not be mixed.
//  - simulate_ideal_scan: the ground truth is index-aligned with the scan.
//    Scan point k, nominal_cad.points[k], face_index[k] and barycentric[k]
//    all describe the same sample, in surface-sampling draw order.
//  - simulate_scan: the ground truth is SAMPLE-indexed (sample_truth and
//    visible_by_sample, size = sample_count, in surface-sampling draw order)
//    and, separately, SCAN-indexed (scan_points, size = scan size). Once
//    visibility removes samples or outliers are appended, scan index k no
//    longer equals sample index k. ScanPointTruth::source_sample_index maps
//    a scan index back to a sample index; retained samples keep their
//    relative sampling order, and outliers follow all inliers.

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "sim/defect_injection.hpp"

namespace scan_to_cad {

struct SimulationConfig {
    std::size_t sample_count = 0;       // must be > 0
    std::uint64_t seed = 0;             // any value is valid
    RigidTransform T_scan_to_cad_true;  // default: identity
    std::vector<DefectSpec> defects;    // empty = defect injection disabled
};

// Simulator-owned records (SPEC §10.3). Not an input to inspection.
struct SimulationGroundTruth {
    std::uint64_t seed = 0;
    std::string rng_engine_id;          // SeededRng::engine_id()
    RigidTransform T_scan_to_cad_true;  // authoritative, as supplied
    RigidTransform T_cad_to_scan_true;  // derived: T_scan_to_cad_true.inverse()
    // Nominal CAD-frame samples (undisplaced): points in mm, source triangle
    // and barycentric coordinates, in surface-sampling draw order
    // (index-aligned with the scan for simulate_ideal_scan; sample-indexed
    // for simulate_scan).
    SurfaceSamples nominal_cad;
    // CAD-frame points after defect injection, injected displacements and
    // defect ids, in the same order as nominal_cad. With no defects the
    // points equal nominal_cad and every displacement is zero.
    DefectedSurface defected;
    // Copy of the configured defects, for a future manifest.
    std::vector<DefectSpec> defects;
};

// Samples config.sample_count points on the CAD surface with
// SeededRng(config.seed), maps them with T_cad_to_scan_true and returns the
// scan (scan frame, mm) and the ground truth.
//
// Reliance on the supplied transform: the inverse is the transpose-based
// RigidTransform::inverse(), which is the exact inverse only for an
// orthonormal rotation. RigidTransform construction bounds the deviation
// from orthonormality only by the rotation tolerance chosen by the caller,
// and this function introduces no tolerance of its own. The caller is
// responsible for supplying a valid rigid transform built with a tolerance
// appropriate to the use. This function checks that the supplied transform,
// the computed inverse and every generated scan coordinate are finite.
//
// Errors (Status; both outputs are left unchanged): zero sample count;
// failures of sample_surface (empty mesh, zero total area, non-finite area
// or point, unstorable count); failures of inject_defects; non-finite
// supplied transform or inverse; a non-finite scan coordinate (overflow); out
// of memory.
[[nodiscard]] Status simulate_ideal_scan(const TriangleMesh& mesh,
                                         const SimulationConfig& config,
                                         PointCloud& scan_out,
                                         SimulationGroundTruth& truth_out);

// ---------------------------------------------------------------------------
// Scanner imperfections (SPEC §10.1)
// ---------------------------------------------------------------------------

enum class VisibilityMode { DISABLED, VIEW_DIRECTION, CONE };

// Facing-based visibility model. All vectors and points are in the SCAN
// frame. Directions point from the scanner TOWARDS the surface. The fields
// are ignored (not validated) when mode == DISABLED.
//
// Limitations. The model evaluates only whether the nominal outward normal of
// each sample's source triangle faces the scanner and, for CONE, whether the
// sample lies inside the field of view. No ray casting or occlusion test is
// performed, so a front-facing sample hidden behind other geometry is still
// retained. The model is exact only for convex parts, where a front-facing
// surface point cannot be hidden by the part itself.
struct VisibilityConfig {
    VisibilityMode mode = VisibilityMode::DISABLED;
    // VIEW_DIRECTION: non-zero, finite.
    Eigen::Vector3d view_direction_scan = Eigen::Vector3d::Zero();
    // CONE: finite, mm.
    Eigen::Vector3d cone_apex_mm = Eigen::Vector3d::Zero();
    // CONE: apex towards the scene; non-zero, finite.
    Eigen::Vector3d cone_axis_scan = Eigen::Vector3d::Zero();
    // CONE: finite, in (0, pi]. A sample is inside when the angle between the
    // axis and the apex-to-sample vector is <= this value (inclusive).
    double cone_half_angle_rad = std::numeric_limits<double>::quiet_NaN();
    // Dimensionless, finite, in [0, 1). There is no implicit default: the NaN
    // default is rejected when visibility is enabled. A sample is front-facing
    // if and only if dot(n_scan, d_hat) < -grazing_tolerance (strict), with
    // n_scan the nominal outward unit normal of the source triangle rotated
    // into the scan frame and d_hat the unit direction from scanner to sample.
    //
    // Cone-apex coincidence rule: when a sample coincides exactly with the
    // apex (zero apex-to-sample vector) the direction is undefined and the
    // sample is NOT visible; no zero vector is normalised.
    double grazing_tolerance = std::numeric_limits<double>::quiet_NaN();
};

// Imperfection settings. Every neutral setting (visibility DISABLED, sigma 0,
// outlier fraction 0) reproduces simulate_ideal_scan coordinates exactly.
//
// noise_sigma_mm and outlier_fraction are validated always, even at zero;
// visibility fields only when mode != DISABLED. The sampling seed remains
// SimulationConfig::seed. The three seeds seed three separately controlled
// pseudorandom streams of the same engine; this is NOT a guarantee of
// statistical independence between the streams.
struct ScannerImperfections {
    VisibilityConfig visibility;        // DISABLED = neutral
    // Per-axis standard deviation, finite, >= 0; 0 disables noise. Noise
    // vector definition: each visible sample receives an independent draw per
    // axis (x, y, z in order) from N(coordinate, sigma^2); the noise vector is
    // the post-noise minus the pre-noise scan-frame coordinate, in scan axes.
    double noise_sigma_mm = 0.0;
    std::uint64_t noise_seed = 0;       // SeededRng(noise_seed); unused if sigma == 0
    // f = n_out / (n_in + n_out), finite, in [0, 1); 0 disables outliers.
    double outlier_fraction = 0.0;
    std::uint64_t outlier_seed = 0;     // SeededRng(outlier_seed); unused if f == 0
};

enum class ScanPointRole { INLIER, OUTLIER };

// SCAN-indexed record (index k is the position in the returned PointCloud).
struct ScanPointTruth {
    ScanPointRole role = ScanPointRole::INLIER;
    // INLIER: index into the sample-indexed arrays of sample_truth
    // (nominal_cad, defected) and visible_by_sample.
    // OUTLIER: std::nullopt (no CAD correspondence, face, barycentric
    // coordinate or defect displacement exists).
    std::optional<std::size_t> source_sample_index;
    // INLIER: realized coordinate difference in mm in the scan frame: the
    // post-noise coordinate minus the pre-noise scan-frame coordinate
    // T_cad_to_scan_true * defected_cad. Exactly +0.0 components when
    // sigma == 0. This is NOT the physical defect displacement.
    // OUTLIER: std::nullopt.
    std::optional<Eigen::Vector3d> realized_noise_mm;
};

struct ScannerRealization {
    std::size_t sample_count = 0;           // = config.sample_count
    std::size_t visible_count = 0;          // n_in
    std::size_t removed_by_visibility = 0;  // sample_count - visible_count
    std::size_t outlier_count = 0;          // n_out
    double visible_fraction_by_count = 0.0; // visible_count / sample_count
    // VIEW_DIRECTION only: total area of mesh triangles that are nominally
    // front-facing under the same predicate, divided by the total mesh area.
    // It is a nominal-facing-area fraction of the CAD mesh; it is NOT
    // occlusion-aware and NOT inspection coverage (SPEC §9.4). std::nullopt
    // for the other modes.
    std::optional<double> nominal_facing_area_fraction;
    double requested_outlier_fraction = 0.0;  // = imperfections.outlier_fraction
    double realized_outlier_fraction = 0.0;   // n_out / (n_in + n_out)
};

struct ScannerSimulationGroundTruth {
    // SAMPLE-indexed (size = sample_count, in surface-sampling draw order):
    // nominal_cad, defected, seed, transforms and defects. Identical for any
    // imperfection settings with the same SimulationConfig. Do NOT index
    // these by scan index.
    SimulationGroundTruth sample_truth;
    ScannerImperfections imperfections;           // exact copy of the input
    std::vector<std::uint8_t> visible_by_sample;  // SAMPLE-indexed, 1 = retained
    std::vector<ScanPointTruth> scan_points;      // SCAN-indexed, size == scan size
    ScannerRealization realization;
};

// Generation order (SPEC §10.1): surface sampling, defect injection (CAD
// frame), mapping into the scan frame (steps 1 to 3 share the code path of
// simulate_ideal_scan), then visibility, noise and outliers.
//
// Visibility (when enabled) requires an outward-oriented mesh, established by
// validate_mesh, except when config.defects is non-empty, where
// inject_defects already enforces the same condition. The check is quadratic
// in the triangle count. Zero retained samples is an error.
//
// Noise (sigma > 0): SeededRng(noise_seed); retained samples in retained
// order; per sample the axes x, y, z in order. With sigma == 0 coordinates are
// copied untouched and no random number is drawn.
//
// Outliers (f > 0): n_out is round-half-up of f * n_in / (1 - f). Outliers are
// drawn uniformly in the tight axis-aligned box of the noisy inlier
// coordinates (no margin) with SeededRng(outlier_seed), appended after all
// inliers without shuffling. n_out may be zero; the requested and realized
// fractions are both recorded.
//
// Errors (Status; both outputs are left unchanged): every error of
// simulate_ideal_scan; invalid imperfection settings; a non-finite normal,
// direction, noise vector or outlier coordinate; no retained sample; an
// outlier count that is not finite, reaches 2^53 or cannot be stored; a failed
// internal accounting check; out of memory.
[[nodiscard]] Status simulate_scan(const TriangleMesh& mesh,
                                   const SimulationConfig& config,
                                   const ScannerImperfections& imperfections,
                                   PointCloud& scan_out,
                                   ScannerSimulationGroundTruth& truth_out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP
