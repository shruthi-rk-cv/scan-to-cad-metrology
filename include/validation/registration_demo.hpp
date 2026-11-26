#ifndef SCAN_TO_CAD_VALIDATION_REGISTRATION_DEMO_HPP
#define SCAN_TO_CAD_VALIDATION_REGISTRATION_DEMO_HPP

// End-to-end registration demonstration and independent evaluation
// (SPEC §8.2, §10, §14, §15.1, §16). Validation code: it may depend on `sim`
// and on ground truth (SPEC §10.4). The estimator it calls,
// registration::run_icp_point_to_point, receives only the source cloud, the
// target cloud, the initial transform and the explicit configuration; the
// estimator has no access to ground-truth transforms, point identities or
// simulation files.
//
// Experimental setup (controlled local-registration experiments, not blind
// initialization experiments)
// ---------------------------------------------------------------------------
//   * The harness holds T_scan_to_cad_true (explicit, recorded) and uses it to
//     CONSTRUCT the controlled initial pose T_initial = D_initial . T_true,
//     where D_initial is a rigid perturbation about the centroid of the CAD
//     target samples, expressed in the CAD frame.
//   * Exact-pairing cases (ExactPairing, ExactMulti): the scan is the
//     simulator's ideal scan; the ICP target is the simulator's nominal CAD
//     samples (the very samples the scan points came from), after
//     deterministic minimum-separation thinning applied identically to both.
//     Scan point i therefore has an exact counterpart target point i.
//   * Independent case: the target is a separate sample_surface draw with its
//     own seed; no point correspondence exists. Acceptance is practical.
//   * Ground truth and the exact counterpart indices are used by the harness
//     to build the fixtures and the initial pose, and afterwards by the
//     independent evaluation; they are never passed to the estimator.
//
// Frames: scan_original.ply is in the SCAN frame; cad_reference.ply,
// scan_initial_in_cad.ply and scan_final_in_cad.ply are in the CAD frame (mm).
//
// Fixture scale conventions (SPEC §15.1)
//   s = fixture_scale_mm: maximum absolute coordinate component over the scan
//       points, the target points and the translation vectors of T_true,
//       T_initial, T_est and their inverses.
//   m = norm_scale_mm: the same set with Euclidean norms.
//   Matrix residuals use the max-absolute-entry norm.
//
// Output safety: the output root and every case directory must not exist; they
// are created fresh and files are written exclusively. registration_summary
// .json is written last and is the completion marker; on a harness failure the
// case directory created by this call is removed.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"
#include "registration/icp_eigen.hpp"

namespace scan_to_cad::validation {

enum class DemoCaseKind { ExactPairing, ExactMulti, Independent };

struct DemoCaseConfig {
    std::string name;  // [a-z0-9_]+, also the directory name
    DemoCaseKind kind = DemoCaseKind::ExactPairing;

    // Sampling.
    std::size_t scan_sample_count = 0;
    std::uint64_t scan_seed = 0;
    // Independent only.
    std::size_t target_sample_count = 0;
    std::uint64_t target_seed = 0;
    // Exact kinds: greedy minimum-separation thinning (mm, > 0) applied in
    // sample order to the nominal CAD samples; removes duplicate coordinates.
    double min_separation_mm = 0.0;

    // Ground truth T_scan_to_cad_true = Rot(axis, angle) with translation.
    Eigen::Vector3d true_rotation_axis = Eigen::Vector3d::UnitZ();
    double true_rotation_rad = 0.0;
    Eigen::Vector3d true_translation_mm = Eigen::Vector3d::Zero();

    // Controlled initial perturbation D_initial about the centroid of the
    // target samples. ExactMulti and Independent use the given magnitudes.
    // ExactPairing derives the magnitudes: the largest displacement of any
    // source point under D_initial is set to
    // `pairing_displacement_fraction * d_min` (d_min: minimum distance between
    // distinct target samples; half of the budget goes to the rotation, half to
    // the translation); only the directions below are used.
    Eigen::Vector3d perturbation_axis = Eigen::Vector3d::UnitX();
    Eigen::Vector3d perturbation_translation_direction = Eigen::Vector3d::UnitX();
    double perturbation_rotation_rad = 0.0;   // given kinds only
    double perturbation_translation_mm = 0.0; // given kinds only
    double pairing_displacement_fraction = 0.0;  // ExactPairing only, in (0, 0.5)

    // ICP configuration (explicit; Kabsch scale and RMSE tolerance are
    // derived from the fixture scale by the harness).
    double max_distance_mm = 0.0;
    std::size_t max_iterations = 0;
    double rotation_threshold_rad = 0.0;
    double translation_threshold_mm = 0.0;
    double min_fitness = 0.0;
    double max_inlier_rmse_mm = 0.0;
    double max_translation_from_initial_mm = 0.0;
    double max_rotation_from_initial_rad = 0.0;
    double kabsch_tau_rel = 0.0;
    double kabsch_tau_abs = 0.0;
    double rotation_tolerance = 0.0;

    // Practical criteria (Independent, and the predeclared fallback
    // classification of ExactMulti): with h = sqrt(surface_area / target
    // count), a sampling-scale ESTIMATE (not a guaranteed nearest-neighbour
    // distance or mean spacing), and L the CAD bounding-box diagonal:
    //   final inlier RMSE <= practical_rmse_factor * h
    //   |t_est - t_true|  <= practical_translation_factor * h
    //   rotation error    <= practical_rotation_factor * h / L
    // These are fixture-specific regression criteria, not manufacturing
    // tolerances (SPEC §12).
    double practical_rmse_factor = 1.0;
    double practical_translation_factor = 1.0;
    double practical_rotation_factor = 1.0;
};

// The three predeclared cases (see the definitions in the source).
[[nodiscard]] std::vector<DemoCaseConfig> default_demo_cases();

struct DemoCaseResult {
    std::string name;
    registration::IcpOutcome icp_outcome = registration::IcpOutcome::InvalidInput;
    bool icp_success = false;
    bool demonstration_passed = false;
    std::size_t iteration_count = 0;
    std::string case_dir;
    std::vector<std::string> artifact_paths;  // in publication order
    std::string summary_json;                 // the published summary text
    std::string convergence_csv;              // the published CSV text
};

// Runs one case into `<out_root>/<config.name>/`. `out_root` must already
// exist (run_registration_demo creates it); the case directory must not.
// Returns an error Status only for harness failures (input, configuration,
// serialization, file system); a registration failure or a failed acceptance
// criterion is a successful harness run and is reported in the result.
[[nodiscard]] Status run_registration_demo_case(const std::string& cad_path,
                                                const std::string& out_root,
                                                const DemoCaseConfig& config,
                                                DemoCaseResult& result);

// Creates `out_root` (which must not exist; its parent must) and runs the
// cases in order.
[[nodiscard]] Status run_registration_demo(
    const std::string& cad_path, const std::string& out_root,
    const std::vector<DemoCaseConfig>& cases,
    std::vector<DemoCaseResult>& results);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_REGISTRATION_DEMO_HPP
