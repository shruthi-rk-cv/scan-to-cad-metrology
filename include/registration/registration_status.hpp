#ifndef SCAN_TO_CAD_REGISTRATION_REGISTRATION_STATUS_HPP
#define SCAN_TO_CAD_REGISTRATION_REGISTRATION_STATUS_HPP

// Classification of registration outcomes (SPEC §6.5, §8.5, §17). Pure
// functions of the existing component outcome enums; no algorithm, threshold
// or parameter is read or changed. Every enumerator of every mapped enum is
// handled explicitly (no default branch), so a new enumerator is a compile
// warning, and the tests enumerate all values.
//
// The classification keeps the exact component outcome, the failed stage and
// a reason next to the SPEC §8.5 status; a status never replaces them. Where
// §8.5 defines no status (SPEC §8.5 note on preprocessing failures, and the
// outcomes listed in docs/inspection_command.md) the category is
// UnmappedFailure: a registration failure with `spec_status` null and the
// stage and message reported. No status is invented.
//
// Categories
//   Success          registration completed (SPEC §8.5 SUCCESS)
//   SpecStatus       a §8.5 status other than SUCCESS (registration failure)
//   UnmappedFailure  a registration failure without a §8.5 status
//   ConfigError      parameters rejected by a component (input/configuration)
//   InternalError    inconsistency, backend failure or an outcome that the
//                    inspection workflow makes unreachable (SPEC §17)
//
// Mapping notes (SPEC §8.5 wording)
//   Global RmseAboveBound -> NO_RANSAC_CONSENSUS: "RANSAC returns no valid
//     transform". The backend did find a candidate; it was rejected by the
//     configured coarse RMSE bound. `reason` states this explicitly.
//   Global DegenerateGeometry and the point-to-plane observability failure ->
//     ESTIMATOR_DEGENERATE: rank-deficient configurations (SPEC §8.3, §8.5).
//   Final-assessment FitnessBelowFloor / RmseAboveBound -> ICP_QUALITY_FAILED:
//     the ICP stopping rule was met and the independent final check failed.
//   Preprocessing NonFinite -> NON_FINITE (the inspection workflow passes
//     only finite coordinates, so only a non-finite intermediate value arises).
//   ICP InsufficientCorrespondences: unmapped (no §8.5 status exists).

#include <optional>
#include <string>

#include "registration/auto_registration.hpp"

namespace scan_to_cad::registration {

enum class RegistrationStatus {
    Success,
    NoFeatureCorrespondences,
    NoRansacConsensus,
    EstimatorDegenerate,
    IcpNotConverged,
    IcpQualityFailed,
    IcpDiverged,
    NonFinite
};

enum class FailureCategory { Success, SpecStatus, UnmappedFailure, ConfigError, InternalError };

struct RegistrationClassification {
    FailureCategory category = FailureCategory::InternalError;
    std::optional<RegistrationStatus> status;  // set for Success and SpecStatus
    std::string stage;              // failed_component_name(); "None" on success
    std::string component_outcome;  // exact outcome name of the deciding stage
    std::string reason;             // explicit reason; empty on success
};

// Stage classifiers: category, status, component outcome name and reason.
[[nodiscard]] RegistrationClassification classify_preprocessing_outcome(PreprocessingOutcome o);
[[nodiscard]] RegistrationClassification classify_global_outcome(GlobalRegistrationOutcome o);
[[nodiscard]] RegistrationClassification classify_icp_outcome(IcpOutcome o);
[[nodiscard]] RegistrationClassification classify_final_assessment_outcome(
    FinalAssessmentOutcome o, CorrespondenceOutcome correspondence);

// Classification of a complete run from its diagnostics (stage and outcome).
[[nodiscard]] RegistrationClassification classify_registration(
    const AutoRegistrationDiagnostics& d);

// "SUCCESS", "NO_FEATURE_CORRESPONDENCES", ... (SPEC §8.5 spelling).
[[nodiscard]] const char* registration_status_name(RegistrationStatus s);
[[nodiscard]] const char* failure_category_name(FailureCategory c);

}  // namespace scan_to_cad::registration

#endif  // SCAN_TO_CAD_REGISTRATION_REGISTRATION_STATUS_HPP
