#include "registration/registration_status.hpp"

namespace scan_to_cad::registration {

namespace {

using C = FailureCategory;
using S = RegistrationStatus;

RegistrationClassification make(C c, std::optional<S> s, const char* outcome, const char* reason) {
    RegistrationClassification r;
    r.category = c;
    r.status = s;
    r.component_outcome = outcome;
    r.reason = reason;
    return r;
}

}  // namespace

RegistrationClassification classify_preprocessing_outcome(PreprocessingOutcome o) {
    switch (o) {
        case PreprocessingOutcome::Success:
            return make(C::Success, S::Success, "Success", "");
        case PreprocessingOutcome::InvalidParameters:
            return make(C::ConfigError, std::nullopt, "InvalidParameters",
                        "preprocessing parameters rejected");
        case PreprocessingOutcome::InvalidInput:
            return make(C::UnmappedFailure, std::nullopt, "InvalidInput",
                        "empty or invalid cloud passed to preprocessing");
        case PreprocessingOutcome::NonFinite:
            return make(C::SpecStatus, S::NonFinite, "NonFinite",
                        "non-finite value encountered in preprocessing");
        case PreprocessingOutcome::InsufficientGeometry:
            return make(C::UnmappedFailure, std::nullopt, "InsufficientGeometry",
                        "insufficient geometry in the preprocessed cloud; SPEC §8.5 defines no "
                        "status for a preprocessing failure");
        case PreprocessingOutcome::InvalidNormals:
            return make(C::UnmappedFailure, std::nullopt, "InvalidNormals",
                        "estimated normals are not valid; SPEC §8.5 defines no status");
        case PreprocessingOutcome::InvalidDescriptors:
            return make(C::InternalError, std::nullopt, "InvalidDescriptors",
                        "invalid FPFH descriptors");
        case PreprocessingOutcome::BackendFailure:
            return make(C::InternalError, std::nullopt, "BackendFailure",
                        "preprocessing backend failure");
    }
    return make(C::InternalError, std::nullopt, "Unknown", "unknown preprocessing outcome");
}

RegistrationClassification classify_global_outcome(GlobalRegistrationOutcome o) {
    switch (o) {
        case GlobalRegistrationOutcome::Success:
            return make(C::Success, S::Success, "Success", "");
        case GlobalRegistrationOutcome::InvalidParameters:
            return make(C::ConfigError, std::nullopt, "InvalidParameters",
                        "global registration parameters rejected");
        case GlobalRegistrationOutcome::InvalidInput:
            return make(C::InternalError, std::nullopt, "InvalidInput",
                        "invalid cloud or descriptors passed to the global stage");
        case GlobalRegistrationOutcome::NonFinite:
            return make(C::SpecStatus, S::NonFinite, "NonFinite",
                        "non-finite value in the global stage");
        case GlobalRegistrationOutcome::InsufficientFeatureCorrespondences:
            return make(C::SpecStatus, S::NoFeatureCorrespondences,
                        "InsufficientFeatureCorrespondences",
                        "mutual feature correspondences below the configured minimum");
        case GlobalRegistrationOutcome::DegenerateGeometry:
            return make(C::SpecStatus, S::EstimatorDegenerate, "DegenerateGeometry",
                        "matched subset is coincident or collinear (rank-deficient "
                        "configuration, SPEC §8.3)");
        case GlobalRegistrationOutcome::NoConsensus:
            return make(C::SpecStatus, S::NoRansacConsensus, "NoConsensus",
                        "the RANSAC backend found no consensus");
        case GlobalRegistrationOutcome::InvalidTransformation:
            return make(C::InternalError, std::nullopt, "InvalidTransformation",
                        "the backend transformation failed rigid-transform validation");
        case GlobalRegistrationOutcome::InsufficientGeometricCorrespondences:
            return make(C::SpecStatus, S::NoRansacConsensus,
                        "InsufficientGeometricCorrespondences",
                        "the coarse transformation has too few geometric correspondences; no "
                        "valid consensus");
        case GlobalRegistrationOutcome::FitnessBelowFloor:
            return make(C::SpecStatus, S::NoRansacConsensus, "FitnessBelowFloor",
                        "coarse fitness below the configured floor");
        case GlobalRegistrationOutcome::RmseAboveBound:
            return make(C::SpecStatus, S::NoRansacConsensus, "RmseAboveBound",
                        "RANSAC produced a candidate transformation that was rejected because "
                        "its coarse inlier RMSE exceeds the configured bound; the backend did "
                        "find a candidate");
        case GlobalRegistrationOutcome::BackendFailure:
            return make(C::InternalError, std::nullopt, "BackendFailure",
                        "global registration backend failure");
    }
    return make(C::InternalError, std::nullopt, "Unknown", "unknown global outcome");
}

RegistrationClassification classify_icp_outcome(IcpOutcome o) {
    switch (o) {
        case IcpOutcome::Success:
            return make(C::Success, S::Success, "Success", "");
        case IcpOutcome::InvalidInput:
            return make(C::InternalError, std::nullopt, "InvalidInput",
                        "invalid ICP input after validated parameters");
        case IcpOutcome::NonFinite:
            return make(C::SpecStatus, S::NonFinite, "NonFinite",
                        "non-finite value in ICP");
        case IcpOutcome::InsufficientCorrespondences:
            return make(C::UnmappedFailure, std::nullopt, "InsufficientCorrespondences",
                        "too few correspondences within the maximum distance; SPEC §8.5 "
                        "defines no status");
        case IcpOutcome::EstimatorDegenerate:
            return make(C::SpecStatus, S::EstimatorDegenerate, "EstimatorDegenerate",
                        "rank-deficient estimator configuration (SPEC §8.3)");
        case IcpOutcome::NotConverged:
            return make(C::SpecStatus, S::IcpNotConverged, "NotConverged",
                        "maximum iteration count reached before the stopping rule was met");
        case IcpOutcome::QualityFailed:
            return make(C::SpecStatus, S::IcpQualityFailed, "QualityFailed",
                        "stopping rule met; final fitness or inlier RMSE failed its check");
        case IcpOutcome::Diverged:
            return make(C::SpecStatus, S::IcpDiverged, "Diverged",
                        "RMSE increase beyond tolerance or transform outside the configured "
                        "bounds");
        case IcpOutcome::InternalFailure:
            return make(C::InternalError, std::nullopt, "InternalFailure",
                        "ICP internal failure");
    }
    return make(C::InternalError, std::nullopt, "Unknown", "unknown ICP outcome");
}

RegistrationClassification classify_final_assessment_outcome(FinalAssessmentOutcome o,
                                                             CorrespondenceOutcome corr) {
    switch (o) {
        case FinalAssessmentOutcome::NotRun:
            return make(C::InternalError, std::nullopt, "NotRun",
                        "final assessment did not run");
        case FinalAssessmentOutcome::Success:
            return make(C::Success, S::Success, "Success", "");
        case FinalAssessmentOutcome::CorrespondenceFailed:
            if (corr == CorrespondenceOutcome::NonFinite) {
                return make(C::SpecStatus, S::NonFinite, "CorrespondenceFailed",
                            "non-finite value in the final correspondence search");
            }
            return make(C::InternalError, std::nullopt, "CorrespondenceFailed",
                        "final correspondence search failed");
        case FinalAssessmentOutcome::FitnessBelowFloor:
            return make(C::SpecStatus, S::IcpQualityFailed, "FitnessBelowFloor",
                        "stopping rule met; independent final fitness below the configured "
                        "floor");
        case FinalAssessmentOutcome::RmseAboveBound:
            return make(C::SpecStatus, S::IcpQualityFailed, "RmseAboveBound",
                        "stopping rule met; independent final inlier RMSE above the configured "
                        "bound");
        case FinalAssessmentOutcome::InconsistentWithLocal:
            return make(C::InternalError, std::nullopt, "InconsistentWithLocal",
                        "final assessment disagrees with the local method's own evaluation");
        case FinalAssessmentOutcome::InternalFailure:
            return make(C::InternalError, std::nullopt, "InternalFailure",
                        "final assessment internal failure");
    }
    return make(C::InternalError, std::nullopt, "Unknown", "unknown final-assessment outcome");
}

RegistrationClassification classify_registration(const AutoRegistrationDiagnostics& d) {
    RegistrationClassification r;
    switch (d.outcome) {
        case AutoRegistrationOutcome::Success:
            r = make(C::Success, S::Success, "Success", "");
            break;
        case AutoRegistrationOutcome::InvalidParameters:
            r = make(C::ConfigError, std::nullopt, "InvalidParameters",
                     "registration parameters rejected");
            break;
        case AutoRegistrationOutcome::InvalidInput:
            r = make(C::UnmappedFailure, std::nullopt, "InvalidInput",
                     "the scan or CAD registration cloud is empty (no finite scan point); "
                     "SPEC §8.1, §8.5 define no status");
            break;
        case AutoRegistrationOutcome::NonFiniteInput:
            r = make(C::InternalError, std::nullopt, "NonFiniteInput",
                     "non-finite coordinate reached registration although the workflow passes "
                     "finite points only");
            break;
        case AutoRegistrationOutcome::ScanPreprocessingFailed:
            r = classify_preprocessing_outcome(d.scan_preprocessing.outcome);
            break;
        case AutoRegistrationOutcome::CadPreprocessingFailed:
            r = classify_preprocessing_outcome(d.cad_preprocessing.outcome);
            break;
        case AutoRegistrationOutcome::GlobalRegistrationFailed:
            r = classify_global_outcome(d.global.outcome);
            break;
        case AutoRegistrationOutcome::TargetNormalsFailed:
            r = make(C::UnmappedFailure, std::nullopt, "TargetNormalsFailed",
                     "target normals could not be estimated; SPEC §8.5 defines no status");
            break;
        case AutoRegistrationOutcome::LocalRefinementFailed:
            r = classify_icp_outcome(d.icp().outcome);
            break;
        case AutoRegistrationOutcome::FinalAssessmentFailed:
            r = classify_final_assessment_outcome(d.final_assessment.outcome,
                                                  d.final_assessment.correspondence_outcome);
            break;
        case AutoRegistrationOutcome::InternalFailure:
            r = make(C::InternalError, std::nullopt, "InternalFailure",
                     "registration pipeline internal failure");
            break;
    }
    // A stage classifier that reports Success for a failed pipeline outcome is
    // an inconsistency, never a success.
    if (r.category == C::Success && d.outcome != AutoRegistrationOutcome::Success) {
        r = make(C::InternalError, std::nullopt, "Inconsistent",
                 "stage reported success for a failed pipeline outcome");
    }
    r.stage = failed_component_name(d.failed_component);
    if (!d.message.empty() && r.category != C::Success) r.reason += " [" + d.message + "]";
    return r;
}

const char* registration_status_name(RegistrationStatus s) {
    switch (s) {
        case RegistrationStatus::Success: return "SUCCESS";
        case RegistrationStatus::NoFeatureCorrespondences: return "NO_FEATURE_CORRESPONDENCES";
        case RegistrationStatus::NoRansacConsensus: return "NO_RANSAC_CONSENSUS";
        case RegistrationStatus::EstimatorDegenerate: return "ESTIMATOR_DEGENERATE";
        case RegistrationStatus::IcpNotConverged: return "ICP_NOT_CONVERGED";
        case RegistrationStatus::IcpQualityFailed: return "ICP_QUALITY_FAILED";
        case RegistrationStatus::IcpDiverged: return "ICP_DIVERGED";
        case RegistrationStatus::NonFinite: return "NON_FINITE";
    }
    return "";
}

const char* failure_category_name(FailureCategory c) {
    switch (c) {
        case FailureCategory::Success: return "SUCCESS";
        case FailureCategory::SpecStatus: return "SPEC_STATUS_FAILURE";
        case FailureCategory::UnmappedFailure: return "UNMAPPED_REGISTRATION_FAILURE";
        case FailureCategory::ConfigError: return "CONFIGURATION_ERROR";
        case FailureCategory::InternalError: return "INTERNAL_ERROR";
    }
    return "";
}

}  // namespace scan_to_cad::registration
