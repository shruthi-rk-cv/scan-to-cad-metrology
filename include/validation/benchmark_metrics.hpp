#ifndef SCAN_TO_CAD_VALIDATION_BENCHMARK_METRICS_HPP
#define SCAN_TO_CAD_VALIDATION_BENCHMARK_METRICS_HPP

// Ground-truth pose metrics, symmetry-aware assessment and result
// classification of the registration benchmark (SPEC §10.4, §15.1, §16.1).
// Validation code only: it uses ground truth and is never linked into the
// inspection path.
//
// Evaluation point sets (scan frame, noise-free, supplied by the case):
//   whole-part   every nominal CAD sample of the case, visible or not; this is
//                the primary set of the accuracy labels;
//   visible      the nominal positions of the retained inlier samples only
//                (observed region); never an outlier, never a noisy position.
// Pose-induced displacement of an estimate against a reference pose is
// ||T_est p - T_ref p|| over a set; it is independent of the coordinate
// origin, unlike the translation difference reported alongside it.
//
// Accuracy labels (experimental reporting conventions; they are not SPEC
// acceptance thresholds and not manufacturing tolerances, SPEC §12, §16.3):
// with a length scale h (mm) and the bounding-box diagonal L (mm) of the
// fixture, a pose is accurate when
//     whole-part maximum displacement <= h   and   rotation error <= h / L.
// Two scales are reported: the fixed reference h_ref = sqrt(area / 6000) and
// the sampling-relative h_case = sqrt(area / nominal CAD sample count). The
// geometric nearest-neighbour RMSE is deliberately not part of either label.
//
// Symmetry. A fixture's proper rotational symmetries are the identity and the
// declared candidates that pass verify_symmetry_candidates (a numerical check
// against the actual triangle surface). A pose equal to S_k * T_true with a
// verified S_k, k >= 1, fits the CAD reference exactly as well as the true
// pose; it is reported as SYMMETRY_EQUIVALENT and is neither counted as true
// pose recovery nor as a failure. Geometric equivalence does not establish
// the physical orientation an inspection application may require.

#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"

namespace scan_to_cad::validation {

struct PoseError {
    double rotation_error_rad = 0.0;  // geodesic angle of R_est R_ref^T
    // |t_est - t_ref|; depends on the coordinate origin whenever the rotation
    // error is not zero.
    double translation_error_mm_origin_dependent = 0.0;
    double disp_rms_mm = 0.0;
    double disp_max_mm = 0.0;
};

// `pts` must be non-empty.
[[nodiscard]] PoseError evaluate_pose(const RigidTransform& est, const RigidTransform& ref,
                                      const std::vector<Eigen::Vector3d>& pts);

struct AccuracyScales {
    double h_fixed_ref_mm = 0.0;
    double h_sampling_relative_mm = 0.0;
    double bbox_diagonal_mm = 0.0;  // L
};

// Whole-part maximum displacement <= h and rotation error <= h / L.
[[nodiscard]] bool within_accuracy(const PoseError& whole_part, double h_mm,
                                   double bbox_diagonal_mm);

enum class PoseLabel { TruePose, SymmetryEquivalent, Inaccurate };
[[nodiscard]] const char* pose_label_name(PoseLabel label);

enum class ResultClass {
    AcceptedAccurate,
    AcceptedSymmetryEquivalent,
    AcceptedInaccurate,
    Rejected
};
[[nodiscard]] const char* result_class_name(ResultClass c);

// Not accepted -> Rejected. Accepted -> by the label.
[[nodiscard]] ResultClass classify_result(bool accepted, PoseLabel label);

struct PoseAssessment {
    PoseError raw_whole, raw_visible;            // against the true pose
    std::size_t best_symmetry_index = 0;         // smallest whole-part RMS displacement
    PoseError adjusted_whole, adjusted_visible;  // against S_best * T_true
    PoseLabel label_fixed_ref = PoseLabel::Inaccurate;
    PoseLabel label_sampling_relative = PoseLabel::Inaccurate;
};

// `symmetries[0]` must be the identity; `symmetries[k]` maps the CAD frame
// onto itself. Both point sets must be non-empty.
[[nodiscard]] PoseAssessment assess_pose(const RigidTransform& est,
                                         const RigidTransform& T_true,
                                         const std::vector<RigidTransform>& symmetries,
                                         const std::vector<Eigen::Vector3d>& whole_part,
                                         const std::vector<Eigen::Vector3d>& visible,
                                         const AccuracyScales& scales);

struct SymmetrySet {
    std::vector<RigidTransform> poses;  // [0] identity, then verified symmetries
    std::vector<std::string> names;     // same order
    // Every declared candidate with its maximum distance (mm) from a mapped
    // surface point to the mesh surface, accepted or not.
    std::vector<std::string> candidate_names;
    std::vector<double> candidate_max_surface_deviation_mm;
    std::vector<bool> candidate_verified;
};

// Declared candidates: proper 180-degree rotations about the three
// bounding-box axes through the bounding-box centre. A candidate is verified
// when the mapped image of the mesh vertices and of `surface_sample_count`
// deterministic surface samples (seed fixed in the source) lies on the mesh
// SURFACE within `tolerance_mm`; vertex-set correspondence alone is not
// used, so differing triangulations of equal surfaces do not matter. This is
// not a general symmetry search.
[[nodiscard]] Status verify_symmetry_candidates(const TriangleMesh& mesh,
                                                std::size_t surface_sample_count,
                                                double tolerance_mm, SymmetrySet& out);

// Distance (mm) from p to the closed triangle (a, b, c).
[[nodiscard]] double point_triangle_distance_mm(const Eigen::Vector3d& p,
                                                const Eigen::Vector3d& a,
                                                const Eigen::Vector3d& b,
                                                const Eigen::Vector3d& c);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_BENCHMARK_METRICS_HPP
