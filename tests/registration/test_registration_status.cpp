// Classification of registration outcomes (registration/registration_status.hpp,
// SPEC §6.5, §8.5, §17). Exhaustive tables over every enumerator of the mapped
// enums; the actual failure propagation is verified by the existing component
// and pipeline fixtures, which assert the classification of the failure they
// produce (test_icp_eigen.cpp, test_ransac_global.cpp, test_auto_registration.cpp).
// Numerical tolerances: none; the mapping is exact.

#include <gtest/gtest.h>

#include <string>
#include <vector>

#include "registration/registration_status.hpp"

namespace {

using namespace scan_to_cad::registration;
using Cat = FailureCategory;
using St = RegistrationStatus;

struct Expect {
    Cat category;
    std::optional<St> status;
};

void check(const RegistrationClassification& c, const Expect& e, const std::string& label) {
    EXPECT_EQ(c.category, e.category) << label;
    EXPECT_EQ(c.status, e.status) << label;
    EXPECT_FALSE(c.component_outcome.empty()) << label;
    if (c.category != Cat::Success) EXPECT_FALSE(c.reason.empty()) << label;
}

TEST(RegistrationStatus, PreprocessingOutcomesAreAllMapped) {
    using O = PreprocessingOutcome;
    const std::vector<std::pair<O, Expect>> t = {
        {O::Success, {Cat::Success, St::Success}},
        {O::InvalidParameters, {Cat::ConfigError, std::nullopt}},
        {O::InvalidInput, {Cat::UnmappedFailure, std::nullopt}},
        {O::NonFinite, {Cat::SpecStatus, St::NonFinite}},
        {O::InsufficientGeometry, {Cat::UnmappedFailure, std::nullopt}},
        {O::InvalidNormals, {Cat::UnmappedFailure, std::nullopt}},
        {O::InvalidDescriptors, {Cat::InternalError, std::nullopt}},
        {O::BackendFailure, {Cat::InternalError, std::nullopt}},
    };
    for (const auto& [o, e] : t) check(classify_preprocessing_outcome(o), e, "preprocessing");
}

TEST(RegistrationStatus, GlobalOutcomesAreAllMapped) {
    using O = GlobalRegistrationOutcome;
    const std::vector<std::pair<O, Expect>> t = {
        {O::Success, {Cat::Success, St::Success}},
        {O::InvalidParameters, {Cat::ConfigError, std::nullopt}},
        {O::InvalidInput, {Cat::InternalError, std::nullopt}},
        {O::NonFinite, {Cat::SpecStatus, St::NonFinite}},
        {O::InsufficientFeatureCorrespondences, {Cat::SpecStatus, St::NoFeatureCorrespondences}},
        {O::DegenerateGeometry, {Cat::SpecStatus, St::EstimatorDegenerate}},
        {O::NoConsensus, {Cat::SpecStatus, St::NoRansacConsensus}},
        {O::InvalidTransformation, {Cat::InternalError, std::nullopt}},
        {O::InsufficientGeometricCorrespondences, {Cat::SpecStatus, St::NoRansacConsensus}},
        {O::FitnessBelowFloor, {Cat::SpecStatus, St::NoRansacConsensus}},
        {O::RmseAboveBound, {Cat::SpecStatus, St::NoRansacConsensus}},
        {O::BackendFailure, {Cat::InternalError, std::nullopt}},
    };
    for (const auto& [o, e] : t) check(classify_global_outcome(o), e, "global");
}

TEST(RegistrationStatus, RmseRejectionIsNotReportedAsNoCandidate) {
    const auto c = classify_global_outcome(GlobalRegistrationOutcome::RmseAboveBound);
    EXPECT_EQ(c.component_outcome, "RmseAboveBound");
    EXPECT_NE(c.reason.find("rejected because its coarse inlier RMSE exceeds the configured bound"),
              std::string::npos);
    EXPECT_NE(c.reason.find("did find a candidate"), std::string::npos);
    EXPECT_NE(classify_global_outcome(GlobalRegistrationOutcome::NoConsensus).reason, c.reason);
}

TEST(RegistrationStatus, IcpOutcomesAreAllMapped) {
    using O = IcpOutcome;
    const std::vector<std::pair<O, Expect>> t = {
        {O::Success, {Cat::Success, St::Success}},
        {O::InvalidInput, {Cat::InternalError, std::nullopt}},
        {O::NonFinite, {Cat::SpecStatus, St::NonFinite}},
        {O::InsufficientCorrespondences, {Cat::UnmappedFailure, std::nullopt}},
        {O::EstimatorDegenerate, {Cat::SpecStatus, St::EstimatorDegenerate}},
        {O::NotConverged, {Cat::SpecStatus, St::IcpNotConverged}},
        {O::QualityFailed, {Cat::SpecStatus, St::IcpQualityFailed}},
        {O::Diverged, {Cat::SpecStatus, St::IcpDiverged}},
        {O::InternalFailure, {Cat::InternalError, std::nullopt}},
    };
    for (const auto& [o, e] : t) check(classify_icp_outcome(o), e, "icp");
}

TEST(RegistrationStatus, FinalAssessmentOutcomesAreAllMapped) {
    using O = FinalAssessmentOutcome;
    using K = CorrespondenceOutcome;
    check(classify_final_assessment_outcome(O::NotRun, K::Success),
          {Cat::InternalError, std::nullopt}, "not run");
    check(classify_final_assessment_outcome(O::Success, K::Success), {Cat::Success, St::Success},
          "success");
    check(classify_final_assessment_outcome(O::FitnessBelowFloor, K::Success),
          {Cat::SpecStatus, St::IcpQualityFailed}, "fitness");
    check(classify_final_assessment_outcome(O::RmseAboveBound, K::Success),
          {Cat::SpecStatus, St::IcpQualityFailed}, "rmse");
    check(classify_final_assessment_outcome(O::InconsistentWithLocal, K::Success),
          {Cat::InternalError, std::nullopt}, "inconsistent");
    check(classify_final_assessment_outcome(O::InternalFailure, K::Success),
          {Cat::InternalError, std::nullopt}, "internal");
    check(classify_final_assessment_outcome(O::CorrespondenceFailed, K::NonFinite),
          {Cat::SpecStatus, St::NonFinite}, "correspondence non-finite");
    for (K k : {K::Success, K::InvalidInput, K::QueryFailure, K::NoCorrespondences,
                K::InsufficientCorrespondences}) {
        check(classify_final_assessment_outcome(O::CorrespondenceFailed, k),
              {Cat::InternalError, std::nullopt}, "correspondence other");
    }
}

TEST(RegistrationStatus, PipelineOutcomesCoverEveryEnumeratorAndKeepTheStage) {
    using O = AutoRegistrationOutcome;
    struct Row {
        O outcome;
        FailedComponent stage;
        Expect e;
    };
    const std::vector<Row> rows = {
        {O::Success, FailedComponent::None, {Cat::Success, St::Success}},
        {O::InvalidParameters, FailedComponent::Parameters, {Cat::ConfigError, std::nullopt}},
        {O::InvalidInput, FailedComponent::Input, {Cat::UnmappedFailure, std::nullopt}},
        {O::NonFiniteInput, FailedComponent::Input, {Cat::InternalError, std::nullopt}},
        {O::TargetNormalsFailed, FailedComponent::TargetNormals,
         {Cat::UnmappedFailure, std::nullopt}},
        {O::InternalFailure, FailedComponent::LocalRefinement, {Cat::InternalError, std::nullopt}},
    };
    for (const Row& r : rows) {
        AutoRegistrationDiagnostics d;
        d.outcome = r.outcome;
        d.failed_component = r.stage;
        const RegistrationClassification c = classify_registration(d);
        check(c, r.e, auto_registration_outcome_name(r.outcome));
        EXPECT_EQ(c.stage, failed_component_name(r.stage));
    }
    // Stage-delegated outcomes read the stage diagnostics.
    AutoRegistrationDiagnostics d;
    d.outcome = O::ScanPreprocessingFailed;
    d.failed_component = FailedComponent::ScanPreprocessing;
    d.scan_preprocessing.outcome = PreprocessingOutcome::InsufficientGeometry;
    d.message = "too few points";
    RegistrationClassification c = classify_registration(d);
    check(c, {Cat::UnmappedFailure, std::nullopt}, "scan preprocessing");
    EXPECT_NE(c.reason.find("too few points"), std::string::npos);  // detail is preserved
    d.outcome = O::CadPreprocessingFailed;
    d.failed_component = FailedComponent::CadPreprocessing;
    d.cad_preprocessing.outcome = PreprocessingOutcome::NonFinite;
    check(classify_registration(d), {Cat::SpecStatus, St::NonFinite}, "cad preprocessing");
    d.outcome = O::GlobalRegistrationFailed;
    d.failed_component = FailedComponent::GlobalRegistration;
    d.global.outcome = GlobalRegistrationOutcome::InsufficientFeatureCorrespondences;
    check(classify_registration(d), {Cat::SpecStatus, St::NoFeatureCorrespondences}, "global");
    d.outcome = O::LocalRefinementFailed;
    d.failed_component = FailedComponent::LocalRefinement;
    d.method = LocalRefinementMethod::EigenPointToPoint;
    d.icp_eigen.outcome = IcpOutcome::Diverged;
    check(classify_registration(d), {Cat::SpecStatus, St::IcpDiverged}, "local eigen");
    d.method = LocalRefinementMethod::Open3dPointToPoint;
    d.icp_open3d.icp.outcome = IcpOutcome::QualityFailed;
    check(classify_registration(d), {Cat::SpecStatus, St::IcpQualityFailed}, "local open3d");
    d.method = LocalRefinementMethod::EigenTrimmedPointToPoint;
    d.icp_trimmed.icp.outcome = IcpOutcome::NotConverged;
    check(classify_registration(d), {Cat::SpecStatus, St::IcpNotConverged}, "local trimmed");
    d.outcome = O::FinalAssessmentFailed;
    d.failed_component = FailedComponent::FinalAssessment;
    d.final_assessment.outcome = FinalAssessmentOutcome::RmseAboveBound;
    check(classify_registration(d), {Cat::SpecStatus, St::IcpQualityFailed}, "final");
}

TEST(RegistrationStatus, AStageSuccessInsideAFailedPipelineIsNeverASuccess) {
    AutoRegistrationDiagnostics d;
    d.outcome = AutoRegistrationOutcome::GlobalRegistrationFailed;
    d.global.outcome = GlobalRegistrationOutcome::Success;  // inconsistent
    const RegistrationClassification c = classify_registration(d);
    EXPECT_EQ(c.category, Cat::InternalError);
    EXPECT_FALSE(c.status.has_value());
}

TEST(RegistrationStatus, NamesAreTheSpecSpellings) {
    EXPECT_STREQ(registration_status_name(St::Success), "SUCCESS");
    EXPECT_STREQ(registration_status_name(St::NoFeatureCorrespondences),
                 "NO_FEATURE_CORRESPONDENCES");
    EXPECT_STREQ(registration_status_name(St::NoRansacConsensus), "NO_RANSAC_CONSENSUS");
    EXPECT_STREQ(registration_status_name(St::EstimatorDegenerate), "ESTIMATOR_DEGENERATE");
    EXPECT_STREQ(registration_status_name(St::IcpNotConverged), "ICP_NOT_CONVERGED");
    EXPECT_STREQ(registration_status_name(St::IcpQualityFailed), "ICP_QUALITY_FAILED");
    EXPECT_STREQ(registration_status_name(St::IcpDiverged), "ICP_DIVERGED");
    EXPECT_STREQ(registration_status_name(St::NonFinite), "NON_FINITE");
}

}  // namespace
