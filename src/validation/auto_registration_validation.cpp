// Validation driver for the integrated global-to-local registration.
//
// =====================================================================
// DECLARED CONFIGURATION AND ACCEPTANCE CRITERIA
// Written before the first execution of this driver. Nothing below is
// adjusted after results are observed; failures are reported as observed.
// =====================================================================
//
// Status of the evidence. The L-prism, the samples, the transformation and
// the RANSAC configuration are those of the existing predeclared RANSAC
// validation (tests/registration/test_ransac_global.cpp, block I). Its
// recorded behaviour is KNOWN FIXTURE BEHAVIOUR: with coarse RMSE bound
// 1.5 mm, RANSAC seeds 101..110 gave Success for 101, 102, 104, 106, 107 and
// RmseAboveBound for 103, 105, 108, 109, 110. A scratch feasibility
// experiment (not in the repository) ran the existing Eigen point-to-point
// ICP from the coarse candidates with the ICP configuration declared below;
// its ICP configuration and accuracy criteria are reused unchanged for the
// Eigen method. Everything this driver prints beyond that is a NEW
// OBSERVATION on one fixture and one pair of samples. It is not an
// independent robustness benchmark and supports no success-rate claim
// (SPEC §8.6, §16.1, §22.13).
//
// Data. Fixture data/fixtures/l_prism_40x25x10.stl. CAD cloud =
// sample_surface(mesh, 6000, seed 301). Scan draw = sample_surface(mesh,
// 6000, seed 302), expressed in the scan frame by T_cad_to_scan = rotation
// 0.35 rad about (1, 2, 3)/sqrt(14), translation (30, -20, 12) mm.
// T_scan_to_cad_true = T_cad_to_scan^-1. The ground truth is used only to
// build the scan and, after the pipeline returns, to evaluate; it is never
// passed to the pipeline. The pipeline receives the full 6000-point clouds.
//
// Preprocessing (global stage only): voxel 3.0 mm, normal radius factor 2.5,
// normal max_nn 50, FPFH radius factor 5, FPFH max_nn 300, no overrides,
// min_downsampled_points 20, rank tolerances 0.01 / 0.01, orientation
// ambiguity |cos| 0.05.
//
// Global (RANSAC): voxel 3.0 mm; ransac distance factor 1.5 (4.5 mm);
// evaluation distance factor 1.0 (3.0 mm); edge-length similarity 0.9;
// sample size 3; max iterations 100000; confidence 0.999; min mutual
// correspondences 20; Kabsch {tau_rel 1e-3, tau_abs 1e-6, coordinate scale
// 100 mm, rotation tolerance 1e-12}; min geometric correspondences 20;
// min fitness 0.5. RANSAC seeds 101..110, all used, none selected.
//
// Coarse configurations (the only difference between A and B):
//   A  max_inlier_rmse_mm = 1.5 (existing baseline, unchanged).
//   B  max_inlier_rmse_mm = 3.0, equal to the 3.0 mm coarse evaluation
//      correspondence distance. Accepted correspondences all lie within that
//      distance, so their RMSE cannot exceed it: configuration B makes the
//      coarse RMSE gate NON-RESTRICTIVE BY CONSTRUCTION. It is an exploratory
//      admission configuration informed by the feasibility experiment, not a
//      validated production threshold. The RANSAC implementation and all
//      other coarse checks (fitness floor, minimum correspondences, valid
//      rigid transformation) are unchanged. A rejected transformation is
//      never used as an initialiser.
//
// Local refinement, all three methods on the original 6000-point clouds
// (identical common configuration, declared from the feasibility experiment):
//   correspondence distance 12 mm; min correspondences 3; max iterations
//   1000; tau_rot 1e-8 rad; tau_trans 1e-6 mm; min fitness 0.5; max inlier
//   RMSE 2.0 mm; cumulative limits 100 mm and 1 rad; Kabsch tau_rel =
//   tau_abs = 1e-3, rotation tolerance 1e-12.
//   Kabsch coordinate scale s = max |coordinate| over the original scan and
//   CAD clouds (derived from the inputs only). DEVIATION from the feasibility
//   experiment, which also included translations of the ground truth in s;
//   the pipeline must not depend on ground truth.
//   Method-specific, declared before execution:
//     Eigen and Open3D point-to-point: RMSE-increase tolerance 100 * eps * s
//       (the feasibility configuration; SPEC §15.1 slack).
//     Open3D point-to-plane: RMSE-increase tolerance 0.15 mm (v / 20, the
//       value of the existing L-prism Open3D validation in
//       tests/registration/test_icp_open3d.cpp; point-to-plane does not
//       minimise the geometric RMSE, so the conservative divergence rule needs
//       a looser tolerance than the point-to-point methods). Observability
//       tau_rel 1e-4, tau_abs 1e-6 (same existing validation). Target
//       normals: one per original CAD point, radius 7.5 mm (2.5 v, the
//       preprocessing normal radius), max_nn 50, rank tolerances 0.01 / 0.01.
//
// Counts per (configuration, method) over the ten seeds:
//   coarse accepted      GlobalRegistrationOutcome::Success;
//   ICP converged        local method outcome Success (stopping rule met and
//                        its fitness / RMSE gates passed);
//   accurate pose        integrated Success AND all of, with h = sqrt(CAD
//                        surface area / 6000) (sampling scale) and L = CAD
//                        bounding-box diagonal:
//                          final inlier RMSE <= h,
//                          maximum pose-induced displacement over the
//                            original scan points <= h,
//                          final rotation error (geodesic angle) <= h / L;
//   integrated success   AutoRegistrationOutcome::Success.
// Translation error is reported only: it depends on the coordinate origin
// whenever the rotation error is not zero.
//
// Equivalent initialisation: the pipeline is deterministic for a given seed
// when single-threaded (OMP_NUM_THREADS=1, set by the driver script), so the
// accepted coarse transformation of a (configuration, seed) pair is expected
// to be identical for the three methods; the driver checks and reports it.
//
// Artifacts (existing PLY writer, CAD frame unless stated): cad_reference,
// scan_original (scan frame), and for the representative seeds 101 (known
// accepted under A) and 103 (known rejected under A) and each configuration
// and method: scan_coarse_aligned (accepted coarse only) and
// scan_final_aligned (integrated success only).

#include "validation/auto_registration_validation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <utility>

#include <Eigen/Geometry>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/units.hpp"
#include "io/ply_writer.hpp"
#include "io/stl_loader.hpp"
#include "validation/icp_export.hpp"

namespace scan_to_cad::validation {

namespace {

using registration::AutoRegistrationDiagnostics;
using registration::AutoRegistrationOutcome;
using registration::AutoRegistrationParameters;
using registration::AutoRegistrationResult;
using registration::FailedComponent;
using registration::LocalRefinementMethod;
using Eigen::Vector3d;

constexpr std::uint64_t kCadSeed = 301;
constexpr std::uint64_t kScanSeed = 302;
constexpr std::size_t kSampleCount = 6000;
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

std::string component_outcome(const AutoRegistrationDiagnostics& d) {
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

struct Displacement {
    double rms_mm = 0.0;
    double max_mm = 0.0;
};

// ||T_est p - T_true p|| over the same points (origin independent).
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

std::string num(const std::optional<double>& v) {
    if (!v) return "";
    char buf[48];
    std::snprintf(buf, sizeof buf, "%.9g", *v);
    return buf;
}

std::string fnum(const std::optional<double>& v, const char* fmt = "%.4g") {
    if (!v) return "n/a";
    char buf[48];
    std::snprintf(buf, sizeof buf, fmt, *v);
    return buf;
}

Status write_cloud(const std::string& path, const RigidTransform* T,
                   const std::vector<Vector3d>& pts) {
    std::vector<Vector3d> v;
    v.reserve(pts.size());
    for (const Vector3d& p : pts) v.push_back(T ? T->apply(p) : p);
    PointCloud c;
    Status st = PointCloud::from_points(std::move(v), c);
    if (!st.is_ok()) return st;
    return write_ply_point_cloud(path, c);
}

AutoRegistrationParameters make_parameters(char configuration, LocalRefinementMethod m,
                                           std::uint32_t seed, double scale_mm) {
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

struct Counts {
    int coarse = 0, converged = 0, accurate = 0, success = 0, total = 0;
};

}  // namespace

Status run_auto_registration_validation(const std::string& cad_path,
                                        const std::string& out_root,
                                        AutoValidationReport& report) {
    namespace fs = std::filesystem;
    report = AutoValidationReport{};
    if (fs::exists(out_root)) {
        return Status::error("output root already exists: " + out_root);
    }

    TriangleMesh mesh;
    Status st = load_stl(cad_path, LengthUnit::Millimetre, mesh);
    if (!st.is_ok()) return st;
    SurfaceSamples cad_draw, scan_draw;
    st = sample_surface(mesh, kSampleCount, kCadSeed, cad_draw);
    if (!st.is_ok()) return st;
    st = sample_surface(mesh, kSampleCount, kScanSeed, scan_draw);
    if (!st.is_ok()) return st;

    // Ground truth: validation only.
    const Eigen::Matrix3d R_c2s =
        Eigen::AngleAxisd(0.35, Vector3d(1.0, 2.0, 3.0).normalized()).toRotationMatrix();
    RigidTransform T_cad_to_scan;
    st = RigidTransform::from_rotation_translation(R_c2s, Vector3d(30.0, -20.0, 12.0),
                                                   1e-12, T_cad_to_scan);
    if (!st.is_ok()) return st;
    const RigidTransform T_true = T_cad_to_scan.inverse();

    std::vector<Vector3d> scan_pts, cad_pts;
    for (std::size_t i = 0; i < scan_draw.points.size(); ++i) {
        scan_pts.push_back(T_cad_to_scan.apply(scan_draw.points.point_mm(i)));
    }
    for (std::size_t i = 0; i < cad_draw.points.size(); ++i) {
        cad_pts.push_back(cad_draw.points.point_mm(i));
    }
    PointCloud scan_cloud, cad_cloud;
    st = PointCloud::from_points(scan_pts, scan_cloud);
    if (!st.is_ok()) return st;
    st = PointCloud::from_points(cad_pts, cad_cloud);
    if (!st.is_ok()) return st;

    // Accuracy scales and the Kabsch coordinate scale (inputs only).
    const double h = std::sqrt(cad_draw.total_area_mm2 / static_cast<double>(kSampleCount));
    Vector3d lo = mesh.vertex_mm(0), hi = lo;
    for (std::size_t i = 0; i < mesh.vertex_count(); ++i) {
        lo = lo.cwiseMin(mesh.vertex_mm(i));
        hi = hi.cwiseMax(mesh.vertex_mm(i));
    }
    const double L = (hi - lo).norm();
    double scale_mm = 0.0;
    for (const Vector3d& p : scan_pts) scale_mm = std::max(scale_mm, p.cwiseAbs().maxCoeff());
    for (const Vector3d& p : cad_pts) scale_mm = std::max(scale_mm, p.cwiseAbs().maxCoeff());

    std::error_code ec;
    fs::create_directories(out_root, ec);
    if (ec) return Status::error("cannot create output root: " + ec.message());
    st = write_cloud(out_root + "/cad_reference.ply", nullptr, cad_pts);
    if (!st.is_ok()) return st;
    st = write_cloud(out_root + "/scan_original.ply", nullptr, scan_pts);
    if (!st.is_ok()) return st;

    const LocalRefinementMethod methods[] = {LocalRefinementMethod::EigenPointToPoint,
                                              LocalRefinementMethod::Open3dPointToPoint,
                                              LocalRefinementMethod::Open3dPointToPlane};
    const char configs[] = {'A', 'B'};
    std::map<std::string, Counts> counts;
    std::map<std::string, Eigen::Matrix4d> first_coarse;  // (config, seed) -> T
    int threads = 0;

    for (char cfg : configs) {
        for (std::uint32_t seed = 101; seed <= 110; ++seed) {
            for (LocalRefinementMethod m : methods) {
                AutoValidationRun run;
                run.coarse_configuration = cfg;
                run.method = m;
                run.ransac_seed = seed;

                const AutoRegistrationParameters params =
                    make_parameters(cfg, m, seed, scale_mm);
                AutoRegistrationResult result;
                AutoRegistrationDiagnostics d;
                const Status rs =
                    registration::run_auto_registration(scan_cloud, cad_cloud, params,
                                                        result, d);
                (void)rs;  // outcome and diagnostics carry every detail
                threads = d.global.backend_configured_max_threads;

                run.outcome = d.outcome;
                run.failed_component = d.failed_component;
                run.component_outcome = component_outcome(d);
                run.message = d.message;
                run.times = d.times;
                run.coarse_accepted = d.coarse_transform_valid;
                run.icp_converged = d.refined_transform_valid;
                run.integrated_success = d.outcome == AutoRegistrationOutcome::Success;
                run.iteration_count = d.local_ran ? d.icp().iterations.size() : 0;

                if (d.coarse_transform_valid) {
                    if (d.global.evaluation) {
                        run.coarse_fitness = d.global.evaluation->fitness;
                        run.coarse_rmse_mm = d.global.evaluation->inlier_rmse_mm;
                    }
                    const RigidTransform& Tc = d.T_scan_to_cad_coarse;
                    run.coarse_rotation_error_rad = rotation_error_rad(Tc, T_true);
                    run.coarse_translation_error_mm =
                        (Tc.translation_mm() - T_true.translation_mm()).norm();
                    const Displacement cd = displacement(Tc, T_true, scan_pts);
                    run.coarse_displacement_rms_mm = cd.rms_mm;
                    run.coarse_displacement_max_mm = cd.max_mm;

                    const std::string key = std::string(1, cfg) + std::to_string(seed);
                    auto it = first_coarse.find(key);
                    if (it == first_coarse.end()) {
                        first_coarse[key] = Tc.homogeneous();
                    } else {
                        run.coarse_identical_across_methods =
                            (it->second == Tc.homogeneous());
                    }
                }
                if (run.integrated_success) {
                    const RigidTransform& T = result.T_scan_to_cad_est;
                    run.final_rotation_error_rad = rotation_error_rad(T, T_true);
                    run.final_translation_error_mm =
                        (T.translation_mm() - T_true.translation_mm()).norm();
                    const Displacement fd = displacement(T, T_true, scan_pts);
                    run.final_displacement_rms_mm = fd.rms_mm;
                    run.final_displacement_max_mm = fd.max_mm;
                    run.final_fitness = result.final_evaluation.fitness;
                    run.final_rmse_mm = result.final_evaluation.inlier_rmse_mm;
                    run.accurate_pose = run.final_rmse_mm && *run.final_rmse_mm <= h &&
                                        fd.max_mm <= h &&
                                        *run.final_rotation_error_rad <= h / L;
                    if (m == LocalRefinementMethod::Open3dPointToPlane &&
                        d.icp_open3d.final_system) {
                        run.plane_residual_rms_mm = d.icp_open3d.final_system->plane_rms_mm;
                    }
                }

                // Artifacts for the representative seeds.
                if (seed == 101 || seed == 103) {
                    const std::string dir = out_root + "/seed_" + std::to_string(seed) +
                                            "/config_" + std::string(1, cfg) + "/" +
                                            registration::local_refinement_method_name(m);
                    fs::create_directories(dir, ec);
                    if (ec) return Status::error("cannot create " + dir);
                    if (d.coarse_transform_valid) {
                        st = write_cloud(dir + "/scan_coarse_aligned.ply",
                                         &d.T_scan_to_cad_coarse, scan_pts);
                        if (!st.is_ok()) return st;
                    }
                    if (run.integrated_success) {
                        st = write_cloud(dir + "/scan_final_aligned.ply",
                                         &result.T_scan_to_cad_est, scan_pts);
                        if (!st.is_ok()) return st;
                    }
                }

                Counts& c = counts[std::string(1, cfg) + "/" +
                                   registration::local_refinement_method_name(m)];
                ++c.total;
                c.coarse += run.coarse_accepted;
                c.converged += run.icp_converged;
                c.accurate += run.accurate_pose;
                c.success += run.integrated_success;
                report.runs.push_back(std::move(run));
            }
        }
    }

    // Per-run CSV.
    std::ostringstream csv;
    csv << "config,method,ransac_seed,outcome,failed_component,component_outcome,"
           "coarse_accepted,icp_converged,accurate_pose,integrated_success,"
           "coarse_fitness_3mm_downsampled,coarse_rmse_mm_3mm_downsampled,"
           "coarse_rotation_error_rad,coarse_translation_error_mm,"
           "coarse_disp_rms_mm,coarse_disp_max_mm,iterations,"
           "final_rotation_error_rad,final_translation_error_mm,final_disp_rms_mm,"
           "final_disp_max_mm,final_fitness_fullres_12mm,final_rmse_mm_fullres_12mm,"
           "plane_residual_rms_mm,t_scan_prep_s,t_cad_prep_s,t_global_s,t_normals_s,"
           "t_local_s,t_final_s,t_total_s,coarse_identical_across_methods,message\n";
    for (const AutoValidationRun& r : report.runs) {
        std::string msg = r.message;
        std::replace(msg.begin(), msg.end(), ',', ';');
        std::replace(msg.begin(), msg.end(), '\n', ' ');
        csv << r.coarse_configuration << ','
            << registration::local_refinement_method_name(r.method) << ','
            << r.ransac_seed << ',' << registration::auto_registration_outcome_name(r.outcome)
            << ',' << registration::failed_component_name(r.failed_component) << ','
            << r.component_outcome << ',' << r.coarse_accepted << ',' << r.icp_converged
            << ',' << r.accurate_pose << ',' << r.integrated_success << ','
            << num(r.coarse_fitness) << ',' << num(r.coarse_rmse_mm) << ','
            << num(r.coarse_rotation_error_rad) << ',' << num(r.coarse_translation_error_mm)
            << ',' << num(r.coarse_displacement_rms_mm) << ','
            << num(r.coarse_displacement_max_mm) << ',' << r.iteration_count << ','
            << num(r.final_rotation_error_rad) << ',' << num(r.final_translation_error_mm)
            << ',' << num(r.final_displacement_rms_mm) << ','
            << num(r.final_displacement_max_mm) << ',' << num(r.final_fitness) << ','
            << num(r.final_rmse_mm) << ',' << num(r.plane_residual_rms_mm) << ','
            << r.times.scan_preprocessing_s << ',' << r.times.cad_preprocessing_s << ','
            << r.times.global_registration_s << ',' << r.times.target_normals_s << ','
            << r.times.local_refinement_s << ',' << r.times.final_assessment_s << ','
            << r.times.total_s << ',' << r.coarse_identical_across_methods << ',' << msg
            << '\n';
    }
    report.per_run_csv = csv.str();

    // Summary.
    std::ostringstream sum;
    sum << "Integrated global-to-local registration: validation observations\n"
        << "Fixture l_prism_40x25x10.stl; CAD seed " << kCadSeed << ", scan seed "
        << kScanSeed << ", " << kSampleCount << " samples each; RANSAC seeds 101..110.\n"
        << "h = " << h << " mm (sampling scale), L = " << L
        << " mm (bounding-box diagonal), Kabsch coordinate scale = " << scale_mm
        << " mm, configured max threads = " << threads << ".\n"
        << "Accuracy criteria: final RMSE <= h, max displacement <= h, rotation <= h/L = "
        << h / L << " rad.\n"
        << "KNOWN fixture behaviour (existing record, configuration A): coarse accepted "
           "for seeds 101 102 104 106 107, RmseAboveBound for 103 105 108 109 110.\n"
        << "Everything below is a NEW observation on one fixture; not a robustness "
           "benchmark. Configuration B (coarse RMSE bound 3.0 mm) is non-restrictive by "
           "construction and is not a validated production threshold.\n\n";
    for (const auto& kv : counts) {
        sum << kv.first << ": coarse_accepted " << kv.second.coarse << "/" << kv.second.total
            << ", icp_converged " << kv.second.converged << "/" << kv.second.total
            << ", accurate_pose " << kv.second.accurate << "/" << kv.second.total
            << ", integrated_success " << kv.second.success << "/" << kv.second.total << "\n";
    }
    sum << "\nCoarse acceptance set per configuration (seeds):\n";
    for (char cfg : configs) {
        sum << "  " << cfg << ":";
        std::map<std::uint32_t, bool> acc;
        for (const AutoValidationRun& r : report.runs) {
            if (r.coarse_configuration == cfg &&
                r.method == LocalRefinementMethod::EigenPointToPoint) {
                acc[r.ransac_seed] = r.coarse_accepted;
            }
        }
        for (const auto& kv : acc) if (kv.second) sum << ' ' << kv.first;
        sum << "\n";
    }
    bool all_identical = true;
    for (const AutoValidationRun& r : report.runs) {
        all_identical = all_identical && r.coarse_identical_across_methods;
    }
    sum << "Coarse transformation identical across the three methods for every "
           "(configuration, seed): "
        << (all_identical ? "yes" : "NO") << "\n\nPer run:\n";
    for (const AutoValidationRun& r : report.runs) {
        sum << r.coarse_configuration << ' '
            << registration::local_refinement_method_name(r.method) << " seed "
            << r.ransac_seed << ": "
            << registration::auto_registration_outcome_name(r.outcome) << " ["
            << registration::failed_component_name(r.failed_component) << ": "
            << r.component_outcome << "] iters " << r.iteration_count;
        if (r.coarse_accepted) {
            sum << " | coarse rot " << fnum(r.coarse_rotation_error_rad) << " rad, trans "
                << fnum(r.coarse_translation_error_mm) << " mm, disp rms/max "
                << fnum(r.coarse_displacement_rms_mm) << "/"
                << fnum(r.coarse_displacement_max_mm) << " mm, fit "
                << fnum(r.coarse_fitness) << " rmse " << fnum(r.coarse_rmse_mm)
                << " mm (3 mm, downsampled)";
        }
        if (r.integrated_success) {
            sum << " | final rot " << fnum(r.final_rotation_error_rad) << " rad, trans "
                << fnum(r.final_translation_error_mm) << " mm, disp rms/max "
                << fnum(r.final_displacement_rms_mm) << "/"
                << fnum(r.final_displacement_max_mm) << " mm, fit " << fnum(r.final_fitness)
                << " rmse " << fnum(r.final_rmse_mm) << " mm (12 mm, full res)";
            if (r.plane_residual_rms_mm) {
                sum << ", plane rms " << fnum(r.plane_residual_rms_mm) << " mm";
            }
            sum << ", accurate " << (r.accurate_pose ? "yes" : "no");
        }
        char tbuf[160];
        std::snprintf(tbuf, sizeof tbuf,
                      " | t[s] prep %.2f/%.2f global %.2f normals %.2f local %.2f "
                      "final %.2f total %.2f",
                      r.times.scan_preprocessing_s, r.times.cad_preprocessing_s,
                      r.times.global_registration_s, r.times.target_normals_s,
                      r.times.local_refinement_s, r.times.final_assessment_s,
                      r.times.total_s);
        sum << tbuf;
        if (!r.integrated_success) sum << " | " << r.message;
        sum << "\n";
    }
    report.summary_text = sum.str();

    const std::pair<std::string, const std::string*> files[] = {
        {"/per_run.csv", &report.per_run_csv}, {"/summary.txt", &report.summary_text}};
    for (const auto& item : files) {
        std::ofstream f(out_root + item.first, std::ios::binary);
        f << *item.second;
        if (!f.good()) return Status::error("cannot write " + item.first);
    }
    return Status::ok();
}

}  // namespace scan_to_cad::validation
