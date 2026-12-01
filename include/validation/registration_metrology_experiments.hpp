#ifndef SCAN_TO_CAD_VALIDATION_REGISTRATION_METROLOGY_EXPERIMENTS_HPP
#define SCAN_TO_CAD_VALIDATION_REGISTRATION_METROLOGY_EXPERIMENTS_HPP

// Registration-induced metrology experiments (docs/registration_metrology_validation.md):
//   A  alignment sensitivity: deliberately perturbed supplied alignments;
//   B  ICP defect absorption: ICP initialised at the true alignment
//      (an experimental initialisation, NOT an operational registration
//      procedure);
//   C  automatic registration followed by inspection (frozen configuration);
//   D  runtime of the metrology and inspection components.
// Validation code only. It may use the simulator and ground truth; the
// registration and inspection code it calls receives only the clouds, the
// alignment, the CAD mesh and its own records (SPEC §10.4). The inspection
// parameters are those of the scan-quality experiments (fixed experiment
// parameters, not production defaults and not a manufacturing specification,
// SPEC §12, §24 D7). The numerical consistency bound B = 100 eps s and guard
// 2B (SPEC §15.1) are conventions of these fixtures; they are not a proven
// nearest-surface accuracy bound for the Float32 candidate selection
// (SPEC §6.10).
//
// Transformation conventions (SPEC §2). T_scan_to_cad maps scan points into
// the CAD frame. A perturbation is a rigid transform DeltaT acting on CAD
// coordinates (left perturbation) and the estimated alignment is
//     T_est = DeltaT . T_true         (p_est = DeltaT(p_true), CAD frame).
// A rotation of angle theta about the unit axis a through the CAD point c,
// followed by the translation dt, is
//     DeltaT(p) = R(a, theta) (p - c) + c + dt = R p + (c - R c + dt).
// The same rigid motion about another centre c' has the translation
//     dt' = dt + (R - I)(c' - c).

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "validation/benchmark_cases.hpp"
#include "validation/scan_quality_experiments.hpp"

namespace scan_to_cad::validation {

// ---------------------------------------------------------------------------
// Transformation helpers
// ---------------------------------------------------------------------------

struct Perturbation {
    std::string id;           // "P00" is the identity (true-alignment reference)
    std::string description;
    Eigen::Vector3d axis = Eigen::Vector3d::UnitZ();  // unit; ignored for angle 0
    double angle_rad = 0.0;
    Eigen::Vector3d centre_mm = Eigen::Vector3d::Zero();       // CAD frame
    Eigen::Vector3d translation_mm = Eigen::Vector3d::Zero();  // dt, CAD frame
};

// DeltaT(p) = R (p - c) + c + dt.
[[nodiscard]] Status perturbation_transform(const Perturbation& p, RigidTransform& out);
// dt' = dt + (R - I)(c' - c): translation of the same motion about c'.
[[nodiscard]] Eigen::Vector3d equivalent_translation(const Eigen::Matrix3d& R,
                                                     const Eigen::Vector3d& dt_mm,
                                                     const Eigen::Vector3d& c_mm,
                                                     const Eigen::Vector3d& c_prime_mm);
// T_est = DeltaT . T_true.
[[nodiscard]] RigidTransform estimated_alignment(const RigidTransform& delta,
                                                 const RigidTransform& T_true);
// First-order displacement dt + omega x (p - c), omega = angle * axis.
[[nodiscard]] Eigen::Vector3d first_order_displacement(const Perturbation& p,
                                                       const Eigen::Vector3d& p_mm);

// The twelve perturbations of the approved matrix (P01..P12), in order.
[[nodiscard]] std::vector<Perturbation> alignment_perturbations();
// Perturbation ids applied to the defect conditions D1 and D2.
[[nodiscard]] std::vector<std::string> defect_perturbation_ids();

// ---------------------------------------------------------------------------
// Rows and conditions
// ---------------------------------------------------------------------------

// One result row: ordered (column, value) pairs; header and values come from
// the same code, so all rows of one experiment share one schema.
using Row = std::vector<std::pair<std::string, std::string>>;

[[nodiscard]] Status serialize_rows_csv(const std::vector<Row>& rows, std::string& out);

// Defect conditions of experiments A and B on the package box (centre
// (10, 12.5, 10) mm on the top face, as in the scan-quality experiments).
struct DefectCondition {
    std::string id;
    DefectKind profile = DefectKind::None;  // Bump: Gaussian, Pocket: flat
    double amplitude_mm = 0.0;
    double support_radius_mm = 0.0;
};
[[nodiscard]] std::vector<DefectCondition> alignment_conditions();   // D0 D1 D2
[[nodiscard]] std::vector<DefectCondition> absorption_conditions();  // C0 Lp Lb Wd Wb F

inline constexpr std::size_t kAlignmentSampleCount = 20000;
inline constexpr std::size_t kAbsorptionSampleCount = 20000;
// Fixed CAD reference cloud of experiment B (shared by every run).
inline constexpr std::size_t kAbsorptionCadSampleCount = 20000;
inline constexpr std::uint64_t kAbsorptionCadSeed = 5000;
// Experiment C.
inline constexpr std::size_t kAutoSampleCount = 24000;
inline constexpr std::uint64_t kAutoSeedBase = 50000;  // + 1000 k + stream (declared)
inline constexpr double kAutoNoiseSigmaMm = 0.03;
// Experiment D.
inline constexpr int kRuntimeWarmups = 1;
inline constexpr int kRuntimeRepetitions = 3;
inline constexpr double kRuntimeNoiseSigmaMm = 0.125;

// Experiment A: the reference and all perturbed inspections of one scan
// (condition, seed k = 1..5). Appends one row per alignment (P00 first).
[[nodiscard]] Status run_alignment_scan(const ExperimentContext& box, const DefectCondition& cond,
                                        int k, std::vector<Row>& rows);

// Estimated alignments of the defect-free control C0 of one seed, per ICP
// variant (index 0 trimmed, 1 Eigen); absent after an ICP failure. The control
// scan must be run before the defective conditions of the same seed.
struct AbsorptionControl {
    std::optional<RigidTransform> T_est[2];
};

// Experiment B: one scan (condition, seed k) with the true-alignment
// reference and the two ICP variants M1 (trimmed, selected) and M2 (Eigen
// point-to-point). Appends one row per ICP variant. The condition C0 fills
// `control`; the others read it for the paired relative transformation.
[[nodiscard]] Status run_absorption_scan(const ExperimentContext& box, const DefectCondition& cond,
                                         int k, AbsorptionControl& control,
                                         std::vector<Row>& rows, std::vector<Row>& timing);

// Experiment C: fixture 0 = L-prism, 1 = box; condition 0 = clean
// defect-free, 1 = clean with pocket, 2 = pocket with Gaussian noise; k = 1..5.
struct AutoContexts {
    ExperimentContext lprism, box;
    FixtureSet fixtures;  // geometry, area, bounding box and verified symmetries
    [[nodiscard]] Status build(const std::string& fixture_dir);
};
// `row` is deterministic; `timing` holds the (non-deterministic) component times.
[[nodiscard]] Status run_auto_attempt(const AutoContexts& ctxs, int fixture, int condition, int k,
                                      Row& row, Row& timing);
[[nodiscard]] std::string auto_condition_name(int fixture, int condition);

// Experiment D: one size and condition (0 defect-free noise-free, 1 noise
// sigma 0.125 mm). `results` rows are deterministic; `timing` rows are not.
[[nodiscard]] Status run_runtime_cell(const ExperimentContext& box, std::size_t n, int condition,
                                      std::vector<Row>& results, std::vector<Row>& timing);

// Deterministic experiment configuration (no timestamps or paths).
[[nodiscard]] std::string serialize_metrology_config(const std::string& open3d_version);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_REGISTRATION_METROLOGY_EXPERIMENTS_HPP
