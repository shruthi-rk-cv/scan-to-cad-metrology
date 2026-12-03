// Shared validation helpers, extracted unchanged from the former
// auto_registration_validation utility (removed; available in Git history at
// commit 17bd4de). The declared baseline configuration is documented in
// include/validation/validation_helpers.hpp.

#include "validation/validation_helpers.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>

#include <Eigen/Geometry>

#include "validation/icp_export.hpp"

namespace scan_to_cad::validation {

double max_abs_coordinate_mm(const PointCloud& a, const PointCloud& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s = std::max(s, a.point_mm(i).cwiseAbs().maxCoeff());
    for (std::size_t i = 0; i < b.size(); ++i) s = std::max(s, b.point_mm(i).cwiseAbs().maxCoeff());
    return s;
}

std::string format_shortest(double v) {
    char buf[64];
    const auto r = std::to_chars(buf, buf + sizeof buf, v);
    return std::string(buf, r.ptr);
}

std::string format_shortest(const std::optional<double>& v) {
    return v ? format_shortest(*v) : "NA";
}

namespace {

using registration::AutoRegistrationDiagnostics;
using registration::AutoRegistrationParameters;
using registration::FailedComponent;
using registration::LocalRefinementMethod;
using Eigen::Vector3d;

constexpr double kVoxelMm = 3.0;
constexpr double kEps = 2.220446049250313e-16;

const char* pre_name(registration::PreprocessingOutcome o) {
    using O = registration::PreprocessingOutcome;
    switch (o) {
        case O::Success: return "Success";
        case O::InvalidParameters: return "InvalidParameters";
        case O::InvalidInput: return "InvalidInput";
        case O::NonFinite: return "NonFinite";
        case O::InsufficientGeometry: return "InsufficientGeometry";
        case O::InvalidNormals: return "InvalidNormals";
        case O::InvalidDescriptors: return "InvalidDescriptors";
        case O::BackendFailure: return "BackendFailure";
    }
    return "Unknown";
}

const char* global_name(registration::GlobalRegistrationOutcome o) {
    using O = registration::GlobalRegistrationOutcome;
    switch (o) {
        case O::Success: return "Success";
        case O::InvalidParameters: return "InvalidParameters";
        case O::InvalidInput: return "InvalidInput";
        case O::NonFinite: return "NonFinite";
        case O::InsufficientFeatureCorrespondences:
            return "InsufficientFeatureCorrespondences";
        case O::DegenerateGeometry: return "DegenerateGeometry";
        case O::NoConsensus: return "NoConsensus";
        case O::InvalidTransformation: return "InvalidTransformation";
        case O::InsufficientGeometricCorrespondences:
            return "InsufficientGeometricCorrespondences";
        case O::FitnessBelowFloor: return "FitnessBelowFloor";
        case O::RmseAboveBound: return "RmseAboveBound";
        case O::BackendFailure: return "BackendFailure";
    }
    return "Unknown";
}

const char* final_name(registration::FinalAssessmentOutcome o) {
    using O = registration::FinalAssessmentOutcome;
    switch (o) {
        case O::NotRun: return "NotRun";
        case O::Success: return "Success";
        case O::CorrespondenceFailed: return "CorrespondenceFailed";
        case O::FitnessBelowFloor: return "FitnessBelowFloor";
        case O::RmseAboveBound: return "RmseAboveBound";
        case O::InconsistentWithLocal: return "InconsistentWithLocal";
        case O::InternalFailure: return "InternalFailure";
    }
    return "Unknown";
}

}  // namespace

std::string auto_component_outcome_name(const AutoRegistrationDiagnostics& d) {
    switch (d.failed_component) {
        case FailedComponent::None: return "Success";
        case FailedComponent::Parameters:
        case FailedComponent::Input: return "n/a";
        case FailedComponent::ScanPreprocessing:
            return pre_name(d.scan_preprocessing.outcome);
        case FailedComponent::CadPreprocessing:
            return pre_name(d.cad_preprocessing.outcome);
        case FailedComponent::GlobalRegistration:
            return global_name(d.global.outcome);
        case FailedComponent::TargetNormals:
            return pre_name(d.target_normals.outcome);
        case FailedComponent::LocalRefinement:
            return icp_outcome_name(d.icp().outcome);
        case FailedComponent::FinalAssessment:
            return final_name(d.final_assessment.outcome);
    }
    return "Unknown";
}

double rotation_error_rad(const RigidTransform& a, const RigidTransform& b) {
    const Eigen::Matrix3d R = a.rotation() * b.rotation().transpose();
    return Eigen::AngleAxisd(R).angle();
}

Displacement displacement(const RigidTransform& est, const RigidTransform& ref,
                          const std::vector<Vector3d>& pts) {
    Displacement r;
    double sum = 0.0;
    for (const Vector3d& p : pts) {
        const double x = (est.apply(p) - ref.apply(p)).norm();
        sum += x * x;
        r.max_mm = std::max(r.max_mm, x);
    }
    r.rms_mm = std::sqrt(sum / static_cast<double>(pts.size()));
    return r;
}

AutoRegistrationParameters make_baseline_auto_parameters(
    char configuration, LocalRefinementMethod m, std::uint32_t seed, double scale_mm) {
    AutoRegistrationParameters p{};
    registration::PreprocessingParameters& pre = p.preprocessing;
    pre.voxel_size_mm = kVoxelMm;
    pre.normal_radius_factor = 2.5;
    pre.normal_max_nn = 50;
    pre.fpfh_radius_factor = 5.0;
    pre.fpfh_max_nn = 300;
    pre.normal_radius_override_mm = std::nullopt;
    pre.fpfh_radius_override_mm = std::nullopt;
    pre.min_downsampled_points = 20;
    pre.rank_relative_tolerance = 0.01;
    pre.rank_absolute_tolerance = 0.01;
    pre.orientation_ambiguity_abs_cos = 0.05;

    registration::GlobalRegistrationParameters& g = p.global;
    g.voxel_size_mm = kVoxelMm;
    g.ransac_distance_factor = 1.5;
    g.evaluation_distance_factor = 1.0;
    g.ransac_distance_override_mm = std::nullopt;
    g.evaluation_distance_override_mm = std::nullopt;
    g.edge_length_similarity = 0.9;
    g.sample_size = 3;
    g.max_iterations = 100000;
    g.confidence = 0.999;
    g.seed = seed;
    g.min_mutual_correspondences = 20;
    g.kabsch.tau_rel = 1e-3;
    g.kabsch.tau_abs = 1e-6;
    g.kabsch.coordinate_scale_mm = 100.0;
    g.kabsch.rotation_tolerance = 1e-12;
    g.min_geometric_correspondences = 20;
    g.min_fitness = 0.5;
    g.max_inlier_rmse_mm = configuration == 'A' ? 1.5 : 3.0;

    p.method = m;
    registration::IcpParameters& i = p.icp;
    i.correspondence.max_distance_mm = 12.0;
    i.correspondence.min_correspondences = 3;
    i.kabsch.tau_rel = 1e-3;
    i.kabsch.tau_abs = 1e-3;
    i.kabsch.coordinate_scale_mm = scale_mm;
    i.kabsch.rotation_tolerance = 1e-12;
    i.max_iterations = 1000;
    i.rotation_threshold_rad = 1e-8;
    i.translation_threshold_mm = 1e-6;
    i.min_fitness = 0.5;
    i.max_inlier_rmse_mm = 2.0;
    i.max_translation_from_initial_mm = 100.0;
    i.max_rotation_from_initial_rad = 1.0;
    if (m == LocalRefinementMethod::Open3dPointToPlane) {
        i.rmse_increase_tolerance_mm = kVoxelMm / 20.0;
        registration::PointToPlaneSettings s{};
        s.target_normals.radius_mm = 2.5 * kVoxelMm;
        s.target_normals.max_nn = 50;
        s.target_normals.rank_relative_tolerance = 0.01;
        s.target_normals.rank_absolute_tolerance = 0.01;
        s.observability.tau_rel = 1e-4;
        s.observability.tau_abs = 1e-6;
        p.point_to_plane = s;
    } else {
        i.rmse_increase_tolerance_mm = 100.0 * kEps * scale_mm;
        p.point_to_plane = std::nullopt;
    }
    return p;
}

registration::AutoRegistrationParameters make_frozen_auto_parameters(
    LocalRefinementMethod method, std::uint32_t ransac_seed, double kabsch_scale_mm) {
    AutoRegistrationParameters p =
        make_baseline_auto_parameters('A', method, ransac_seed, kabsch_scale_mm);
    p.icp.correspondence.max_distance_mm = 6.0;
    p.preprocessing.max_unsupported_exclusion_fraction = 0.10;
    if (method == LocalRefinementMethod::EigenTrimmedPointToPoint) {
        registration::TrimmedSettings ts{};
        ts.retained_fraction = 0.90;
        ts.min_retained_correspondences = 20;
        p.trimmed = ts;
        p.icp.rmse_increase_tolerance_mm = 0.15;
    }
    return p;
}

}  // namespace scan_to_cad::validation
