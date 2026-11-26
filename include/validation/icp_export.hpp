#ifndef SCAN_TO_CAD_VALIDATION_ICP_EXPORT_HPP
#define SCAN_TO_CAD_VALIDATION_ICP_EXPORT_HPP

// Lightweight serializers for the ICP convergence record and the registration
// demonstration summary (SPEC §8.2, §14, §17, §18). Pure functions: no file
// I/O, no timestamps, no absolute paths. Depends on core and the ICP header
// types only; it does not depend on `sim`, ground-truth records or the
// simulator (SPEC §3.2, §10.4). The "evaluation" record carries plain numeric
// results computed elsewhere by validation code.
//
// Conventions (same as cli/simulation_records.hpp):
//   * CSV doubles: fixed notation, shortest round-trip digits, at least nine
//     fractional digits. JSON doubles: shortest round-trip, at most 17
//     significant digits. Negative zero is written as zero.
//   * Unavailable CSV values are empty fields; unavailable JSON values are
//     null.
//   * A non-finite supplied value is a serialization error; nothing is
//     emitted and the output string is left unchanged.
//   * Fixed field order, LF line endings, UTF-8 without control characters.
//
// convergence.csv
// ---------------
// Header (exact):
//   iteration,pre_correspondences,post_correspondences,pre_fitness,
//   post_fitness,pre_rmse_mm,post_rmse_mm,rotation_increment_rad,
//   translation_increment_mm
// (one line, no spaces). Row `iteration = 0` is the initial evaluation at
// T_0: its pre_* and increment fields are empty and its post_* fields hold
// diagnostics.initial_evaluation (empty when that evaluation is unavailable).
// Row k >= 1 is IcpIterationRecord k: pre_* is the evaluation at T_{k-1}
// (the correspondences Kabsch used), post_* the evaluation at T_k (empty for
// a record whose post-update evaluation was not built), followed by the
// increments of Delta_k. "correspondences" is accepted_count; fitness is
// accepted/source_count; rmse_mm is the inlier RMSE in mm (empty when no
// correspondence was accepted). Plotting versus iteration uses the post_*
// columns, starting at iteration 0.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/icp_eigen.hpp"

namespace scan_to_cad::validation {

// Typed ICP outcome name, for example "Success", "NotConverged".
[[nodiscard]] const char* icp_outcome_name(registration::IcpOutcome outcome);

// SPEC §8.5 status mapping documented in registration/icp_eigen.hpp:
// "SUCCESS", "NON_FINITE", "ESTIMATOR_DEGENERATE", "ICP_NOT_CONVERGED",
// "ICP_QUALITY_FAILED", "ICP_DIVERGED"; "UNRESOLVED" for
// InsufficientCorrespondences; "NOT_A_SPEC_8_5_STATUS" for InvalidInput and
// InternalFailure.
[[nodiscard]] const char* icp_outcome_spec_status(
    registration::IcpOutcome outcome);

// Serializes the convergence record described above.
[[nodiscard]] Status serialize_convergence_csv(
    const registration::IcpDiagnostics& diagnostics, std::string& csv_out);

// One plain numeric evaluation result. `value` is empty when unavailable.
struct EvaluationMetric {
    std::string name;  // identifier, [a-z0-9_]+
    std::string unit;  // "rad", "deg", "mm", "1", "count", ...
    std::optional<double> value;
};

// One acceptance criterion. `category` is "numerical" (double-precision
// bound, SPEC §15.1) or "practical" (fixture-specific regression criterion,
// not a manufacturing tolerance, SPEC §12). `passed` is empty when the
// criterion was not evaluated (for example after a registration failure).
// Boolean precondition checks use value 1/0 and bound 1.
struct EvaluationCriterion {
    std::string name;
    std::string category;
    std::string unit;
    std::optional<double> value;
    std::optional<double> bound;
    std::optional<bool> passed;
};

// Result of the independent evaluation (ground-truth comparison). The same
// metric and criterion lists are emitted on success and failure; on failure
// the values are unavailable.
struct EvaluationRecord {
    // Ground-truth transform, labelled as such in the JSON. Used only by the
    // evaluation; never an input to the estimator.
    Eigen::Matrix4d T_scan_to_cad_true = Eigen::Matrix4d::Identity();
    bool pose_errors_available = false;
    std::vector<EvaluationMetric> metrics;
    std::vector<EvaluationCriterion> criteria;
    // True only when the registration succeeded and every criterion that
    // defines the case's declared claim passed.
    bool demonstration_passed = false;
    // Declared claim of the case: "exact_numerical" or "practical".
    std::string claim_level;
    // Predeclared practical criteria satisfied (empty: not applicable or not
    // evaluated). Separate from demonstration_passed.
    std::optional<bool> practical_criteria_passed;
    std::vector<std::string> notes;  // plain text, no control characters
};

struct CaseDescription {
    std::string case_name;    // [a-z0-9_]+
    std::string case_kind;    // "exact_pairing" | "exact_multi" | "independent"
    std::string cad_file_name;  // base name only
    std::string target_source;  // text, e.g. "simulator nominal CAD samples"
    std::size_t scan_point_count = 0;
    std::size_t target_point_count = 0;
    std::uint64_t scan_seed = 0;
    std::optional<std::uint64_t> target_seed;  // empty: not applicable
    std::string rng_engine;
    double fixture_scale_mm = 0.0;  // s: max |coordinate component|
    double norm_scale_mm = 0.0;     // m: max Euclidean norm
    // Controlled initial perturbation D_initial (T_initial = D_initial .
    // T_true), applied about `perturbation_center_mm` in the CAD frame.
    Eigen::Vector3d perturbation_axis = Eigen::Vector3d::UnitZ();
    double perturbation_rotation_rad = 0.0;
    Eigen::Vector3d perturbation_center_mm = Eigen::Vector3d::Zero();
    Eigen::Vector3d perturbation_translation_mm = Eigen::Vector3d::Zero();
};

struct RegistrationSummaryInput {
    CaseDescription description;
    registration::IcpParameters icp;
    registration::IcpOutcome outcome = registration::IcpOutcome::InvalidInput;
    std::size_t iteration_count = 0;  // completed updates
    std::optional<std::size_t> failure_iteration;
    RigidTransform T_initial;
    // Empty unless outcome == Success; never a diagnostic transform.
    std::optional<RigidTransform> T_scan_to_cad_est;
    std::optional<registration::IcpEvaluation> initial_evaluation;
    // Empty unless outcome == Success.
    std::optional<registration::IcpEvaluation> final_evaluation;
    EvaluationRecord evaluation;
};

// registration_summary.json: schema_version, units, case, configuration
// (every IcpParameters field), registration {icp_outcome, icp_success,
// spec_status, iteration_count, failure_iteration, T_initial,
// T_scan_to_cad_est (null on failure), initial_evaluation,
// final_evaluation}, evaluation {ground truth, metrics, criteria,
// claim_level, demonstration_passed, practical_criteria_passed, notes}.
// `icp_success` and `demonstration_passed` are separate fields.
// Transforms are row-major 4x4 arrays.
[[nodiscard]] Status serialize_registration_summary(
    const RegistrationSummaryInput& input, std::string& json_out);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_ICP_EXPORT_HPP
