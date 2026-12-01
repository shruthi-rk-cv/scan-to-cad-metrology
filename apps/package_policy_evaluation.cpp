// Validation-only evaluation of the candidate registration acceptance policy of the
// package demonstration (docs/package_policy_evaluation.md). Modes (run from the
// repository root; the raw outputs of the recorded run are in
// docs/package_policy_evaluation/):
//   package_policy_evaluation stress    16 ICP initialization stress tests (not end-to-end)
//   package_policy_evaluation package   24 independent package runs: original versus candidate
//                                       policy, emulated by the existing configuration
//   package_policy_evaluation fixtures  12 regression runs on the L-prism and box fixtures
//   package_policy_evaluation verify    5 runs of the PRODUCTION-CONFIGURED pipeline
//                                       (make_candidate_registration_parameters) on frozen
//                                       independent configurations, with flushed progress logging
// The stress, package and fixtures modes are the source as executed (candidate_policy_plan.md,
// frozen before execution); only this header and the verify mode were added afterwards.
// Ground truth is used only to construct initializations (stress) and to score.
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <Eigen/Geometry>
#include "adapters/nearest_neighbor_index.hpp"
#include "cad/surface_sampling.hpp"
#include "registration/auto_registration.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_trimmed.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"
#include "validation/benchmark_cases.hpp"
#include "validation/benchmark_metrics.hpp"
#include "validation/package_demo.hpp"
#include "validation/registration_metrology_experiments.hpp"
#include "validation/validation_helpers.hpp"

using namespace scan_to_cad; using namespace scan_to_cad::validation;
namespace pd = scan_to_cad::validation::package_demo;
using Eigen::Vector3d;
constexpr double kPi = 3.14159265358979323846;

static double final_bound(double n_c, double area, double sigma, double t) {
    return std::sqrt(1.0 / (kPi * (n_c / area)) + sigma * sigma + t * t);
}
struct Ev { double fit = 0, rmse = 0; };
static Ev eval_full(const PointCloud& s, const PointCloud& cad, const RigidTransform& T, double dist) {
    NearestNeighborIndex idx; NearestNeighborOutcome o; (void)NearestNeighborIndex::build(cad, idx, o);
    std::vector<Vector3d> v; for (std::size_t i = 0; i < s.size(); ++i) v.push_back(T.apply(s.point_mm(i)));
    PointCloud m; (void)PointCloud::from_points(std::move(v), m);
    registration::CorrespondenceParameters cp; cp.max_distance_mm = dist; cp.min_correspondences = 3;
    registration::CorrespondenceSet set; registration::CorrespondenceDiagnostics cd;
    (void)registration::build_correspondences(m, idx, cp, set, cd);
    return {double(cd.accepted_count) / cd.source_count, cd.rmse_mm().value_or(-1)};
}
static double scale_of(const PointCloud& a, const PointCloud& b) {
    double s = 0; for (std::size_t i = 0; i < a.size(); ++i) s = std::max(s, a.point_mm(i).cwiseAbs().maxCoeff());
    for (std::size_t i = 0; i < b.size(); ++i) s = std::max(s, b.point_mm(i).cwiseAbs().maxCoeff()); return s;
}
// Package pose score against the truth (ground truth: scoring only).
struct Score { double rot = 0, rms = 0, mx = 0; std::string corner; std::string label; };
static Score score_pkg(const RigidTransform& est, const RigidTransform& Tt, const PointCloud& cadc) {
    const RigidTransform Ti = Tt.inverse();
    std::vector<Vector3d> pts; for (std::size_t i = 0; i < cadc.size(); ++i) pts.push_back(Ti.apply(cadc.point_mm(i)));
    const Displacement d = displacement(est, Tt, pts);
    const Vector3d mid(18, 12, 2), c0(10, 7, 2);
    const Eigen::Matrix3d S[3] = {Vector3d(1,-1,-1).asDiagonal(), Vector3d(-1,1,-1).asDiagonal(), Vector3d(-1,-1,1).asDiagonal()};
    const Vector3d m = est.apply(Ti.apply(mid));
    double best = (m - mid).norm(); std::string corner = "correct";
    for (int k = 0; k < 3; ++k) { double dd = (m - (S[k] * (mid - c0) + c0)).norm(); if (dd < best) { best = dd; corner = "WRONG"; } }
    Score s; s.rot = rotation_error_rad(est, Tt); s.rms = d.rms_mm; s.mx = d.max_mm; s.corner = corner;
    s.label = corner == "WRONG" || d.max_mm > 0.5 ? "GROSS" : d.max_mm > 0.10 ? "TOL_EXCEEDING" : d.max_mm > 0.05 ? "DEGRADED" : "ACCURATE";
    return s;
}
static RigidTransform about(const Eigen::Matrix3d& R, const Vector3d& c, const Vector3d& dt) {
    RigidTransform D; (void)RigidTransform::from_rotation_translation(R, c - R * c + dt, 1e-12, D); return D;
}

static int stress() {
    ExperimentContext cad; (void)cad.build("data/fixtures/package_plcc_like_20x14x4.stl");
    SurfaceSamples sm; (void)sample_surface(cad.mesh, pd::kSampleCount, pd::kCadSeed, sm);
    const double B = final_bound(pd::kSampleCount, 806.627416997969522, pd::kNoiseSigmaMm, pd::kToleranceMm);
    std::cout << "candidate final bound B = " << B << " mm\n";
    const Vector3d c0(10, 7, 2);
    struct Init { const char* name; Eigen::Matrix3d R; Vector3d dt; };
    const Init inits[] = {
        {"wrong corner Rx180", Vector3d(1,-1,-1).asDiagonal(), {0,0,0}}, {"wrong corner Ry180", Vector3d(-1,1,-1).asDiagonal(), {0,0,0}},
        {"wrong corner Rz180", Vector3d(-1,-1,1).asDiagonal(), {0,0,0}},
        {"rot 30deg about z", Eigen::AngleAxisd(30 * kPi / 180, Vector3d::UnitZ()).toRotationMatrix(), {0,0,0}},
        {"rot 90deg about z", Eigen::AngleAxisd(90 * kPi / 180, Vector3d::UnitZ()).toRotationMatrix(), {0,0,0}},
        {"flip 180deg about (1,1,0)", Eigen::AngleAxisd(kPi, Vector3d(1,1,0).normalized()).toRotationMatrix(), {0,0,0}},
        {"translate 10 mm x", Eigen::Matrix3d::Identity(), {10,0,0}}, {"translate 30 mm x", Eigen::Matrix3d::Identity(), {30,0,0}}};
    for (int si : {0, 2}) {
        const pd::ScenarioSpec spec = pd::package_scenarios()[si];
        PointCloud scan; pd::ScenarioTruth tr; (void)pd::generate_scenario_scan(cad.mesh, spec, scan, tr);
        const auto params = pd::make_package_registration_parameters(pd::kRansacSeed, scale_of(scan, sm.points));
        registration::TrimmedIcpParameters tp{params.icp, params.trimmed->retained_fraction, params.trimmed->min_retained_correspondences};
        for (const Init& in : inits) {
            const RigidTransform Tinit = about(in.R, c0, in.dt).compose(tr.T_scan_to_cad_true);
            registration::IcpResult ir; registration::TrimmedIcpDiagnostics td;
            const Status s = registration::run_icp_trimmed_point_to_point(scan, sm.points, Tinit, tp, ir, td);
            const bool ok = s.is_ok() && td.icp.outcome == registration::IcpOutcome::Success;
            const Score si0 = score_pkg(Tinit, tr.T_scan_to_cad_true, sm.points);
            std::cout << "scan " << spec.id << " | " << in.name << " | init disp max " << si0.mx << " mm corner " << si0.corner << " | ICP outcome " << static_cast<int>(td.icp.outcome)
                      << " (0=Success) iters " << td.icp.iterations.size();
            if (td.icp.initial_evaluation) std::cout << " | init fit " << td.icp.initial_evaluation->fitness.value_or(-1) << " rmse " << td.icp.initial_evaluation->inlier_rmse_mm.value_or(-1);
            if (ok) {
                const Ev f = eval_full(scan, sm.points, ir.T_scan_to_cad_est, params.icp.correspondence.max_distance_mm);
                const bool existing = f.fit >= params.icp.min_fitness && f.rmse <= params.icp.max_inlier_rmse_mm;
                const bool cand = existing && f.rmse <= B;
                const Score sf = score_pkg(ir.T_scan_to_cad_est, tr.T_scan_to_cad_true, sm.points);
                std::cout << " | final fit " << f.fit << " rmse " << f.rmse << " | existing gates accept " << existing << " candidate accepts " << cand
                          << " | GT: rot " << sf.rot << " rad disp rms " << sf.rms << " max " << sf.mx << " mm (" << sf.mx / pd::kToleranceMm << " tol) corner " << sf.corner << " label " << sf.label
                          << " | class " << (sf.label == "GROSS" ? "INCORRECT_MINIMUM" : "RECOVERED") << (sf.label == "GROSS" && existing ? " ACCEPTED_BY_EXISTING" : "") << (sf.label == "GROSS" && cand ? " ACCEPTED_BY_CANDIDATE" : "");
            } else {
                std::cout << " | class REJECTED_OR_NOT_CONVERGED (" << s.message() << ")";
            }
            std::cout << "\n";
        }
    }
    return 0;
}

struct Cond { const char* id; pd::DefectShape shape; double amp, R; Vector3d target; bool partial; double outl; };
static Status make_pkg_scan(const TriangleMesh& mesh, const Cond& c, int k, PointCloud& scan, RigidTransform& T) {
    const std::uint64_t base = 93000 + 1000ull * k;
    TransformSamplingConfig tc; tc.seed = base + 5; tc.theta_max_rad = kPi / 2; tc.t_max_mm = 10.0; tc.max_rotation_attempts = 1000; tc.rotation_tolerance = 1e-12;
    SampledTransform pose; Status s = sample_rigid_transform(tc, pose); if (!s.is_ok()) return s;
    T = pose.T_scan_to_cad_true;
    SimulationConfig cfg; cfg.sample_count = pd::kSampleCount; cfg.seed = base + 1; cfg.T_scan_to_cad_true = T;
    if (c.shape != pd::DefectShape::None) {
        DefectSpec d; bool found = false;
        for (std::size_t f = 0; f < mesh.triangle_count() && !found; ++f) {
            const auto& tri = mesh.triangle(f); const Vector3d v0 = mesh.vertex_mm(tri[0]), v1 = mesh.vertex_mm(tri[1]), v2 = mesh.vertex_mm(tri[2]);
            if (std::fabs(v0.z() - 4) > 1e-9 || std::fabs(v1.z() - 4) > 1e-9 || std::fabs(v2.z() - 4) > 1e-9) continue;
            Eigen::Matrix3d A; A.col(0) = v1 - v0; A.col(1) = v2 - v0; A.col(2) = Vector3d::UnitZ();
            if (std::fabs(A.determinant()) < 1e-12) continue;
            const Vector3d x = A.inverse() * (c.target - v0); const double u = x[0], v = x[1], w = 1 - u - v;
            if (u > 1e-6 && v > 1e-6 && w > 1e-6) { d.centre_face = f; d.centre_barycentric = Barycentric{u, v, w}; found = true; }
        }
        if (!found) return Status::error("no placement");
        d.id = "d"; d.amplitude_mm = c.amp; d.support_radius_mm = c.R; d.coplanarity_angle_tolerance_rad = 1e-6; d.coplanarity_distance_tolerance_mm = 1e-9;
        if (c.shape == pd::DefectShape::FlatRecess) d.profile = DefectProfile::FLAT_POCKET; else { d.profile = DefectProfile::GAUSSIAN; d.sigma_mm = c.R / 2.5; }
        cfg.defects.push_back(d);
    }
    ScannerImperfections imp; imp.noise_sigma_mm = pd::kNoiseSigmaMm; imp.noise_seed = base + 3;
    if (c.partial) { imp.visibility.mode = VisibilityMode::VIEW_DIRECTION; imp.visibility.view_direction_scan = T.inverse().rotation() * Vector3d(-1,-1,-2).normalized(); imp.visibility.grazing_tolerance = 0.1; }
    if (c.outl > 0) { imp.outlier_fraction = c.outl; imp.outlier_seed = base + 4; }
    ScannerSimulationGroundTruth gt; return simulate_scan(mesh, cfg, imp, scan, gt);
}
static std::string verdict_of(const InspectionReportModel& m) { return m.result.decision.verdict ? to_string(*m.result.decision.verdict) : "null"; }

static int package() {
    ExperimentContext cad; (void)cad.build("data/fixtures/package_plcc_like_20x14x4.stl");
    const double B = final_bound(pd::kSampleCount, 806.627416997969522, pd::kNoiseSigmaMm, pd::kToleranceMm);
    const Cond conds[] = {{"P0_defect_free", pd::DefectShape::None, 0, 0, {}, false, 0}, {"P1_dent_-0.04", pd::DefectShape::GaussianDent, -0.04, 2, {6,6,4}, false, 0},
        {"P2_dent_-0.20", pd::DefectShape::GaussianDent, -0.20, 2, {6,6,4}, false, 0}, {"P3_bump_+0.20", pd::DefectShape::GaussianBump, 0.20, 2, {6,6,4}, false, 0},
        {"P4_recess_-0.20", pd::DefectShape::FlatRecess, -0.20, 13, {10,7,4}, false, 0}, {"P5_recess_-0.40", pd::DefectShape::FlatRecess, -0.40, 13, {10,7,4}, false, 0},
        {"P6_partial_view", pd::DefectShape::None, 0, 0, {}, true, 0}, {"P7_outliers_2pct", pd::DefectShape::None, 0, 0, {}, false, 0.02}};
    std::cout << "candidate final bound B = " << B << " mm\ncondition,k,orig_accept,pipeline_outcome,coarse_rmse,cand_accept,final_fit,final_rmse,rot_rad,disp_rms,disp_max,corner,label,verdict_est,verdict_true\n";
    for (const Cond& c : conds) for (int k = 1; k <= 3; ++k) {
        PointCloud scan; RigidTransform Tt; if (!make_pkg_scan(cad.mesh, c, k, scan, Tt).is_ok()) { std::cout << c.id << "," << k << ",SCAN_ERROR\n"; continue; }
        SurfaceSamples sm; (void)sample_surface(cad.mesh, pd::kSampleCount, 93000 + 1000ull * k + 2, sm);
        auto params = pd::make_package_registration_parameters(static_cast<std::uint32_t>(93000 + 1000ull * k + 7), scale_of(scan, sm.points));
        const double orig_bound = params.global.max_inlier_rmse_mm;
        params.global.max_inlier_rmse_mm = params.global.evaluation_distance_factor * params.global.voxel_size_mm;  // candidate: non-restrictive coarse bound
        registration::AutoRegistrationResult reg; registration::AutoRegistrationDiagnostics d;
        const Status rs = registration::run_auto_registration(scan, sm.points, params, reg, d);
        const bool success = rs.is_ok() && d.outcome == registration::AutoRegistrationOutcome::Success;
        const double coarse = d.global.evaluation ? d.global.evaluation->inlier_rmse_mm : -1;
        std::cout << c.id << "," << k << ",";
        const bool orig = success && coarse <= orig_bound;
        std::cout << orig << "," << registration::auto_registration_outcome_name(d.outcome) << (success ? "" : std::string(":") + d.message) << "," << coarse << ",";
        if (!success) { std::cout << "0,NA,NA,NA,NA,NA,NA,NA,NA,NA\n"; continue; }
        const double frm = reg.final_evaluation.inlier_rmse_mm.value_or(-1);
        const bool cand = frm <= B;
        const Score sc = score_pkg(reg.T_scan_to_cad_est, Tt, sm.points);
        std::string ve = "NA", vt = "NA";
        pd::OperationalConfig cfg; (void)pd::make_operational_config("eval", cfg);
        InspectionReportModel me, mt;
        if (pd::run_supplied_alignment_reference(cad, scan, reg.T_scan_to_cad_est, cfg, me).is_ok()) ve = verdict_of(me);
        if (pd::run_supplied_alignment_reference(cad, scan, Tt, cfg, mt).is_ok()) vt = verdict_of(mt);
        std::cout << cand << "," << reg.final_evaluation.fitness.value_or(-1) << "," << frm << "," << sc.rot << "," << sc.rms << "," << sc.mx << "," << sc.corner << "," << sc.label << "," << ve << "," << vt << "\n";
    }
    return 0;
}

static int fixtures() {
    AutoContexts ctxs; if (!ctxs.build("data/fixtures").is_ok()) return 1;
    std::cout << "fixture,sigma,k,orig_accept,pipeline_outcome,coarse_rmse,cand_bound,cand_accept,final_rmse,pose_label,raw_disp_max,adjusted_disp_max\n";
    for (int fx = 0; fx < 2; ++fx) for (double sigma : {0.0, 0.03}) for (int k = 1; k <= 3; ++k) {
        const ExperimentContext& cx = fx == 0 ? ctxs.lprism : ctxs.box; const FixtureGeometry& fg = fx == 0 ? ctxs.fixtures.lprism : ctxs.fixtures.box;
        const std::uint64_t base = 93000 + 1000ull * k; const std::size_t N = 24000;
        TransformSamplingConfig tc; tc.seed = base + 5; tc.theta_max_rad = kIntendedPoseThetaMaxRad; tc.t_max_mm = kIntendedPoseTranslationMaxMm; tc.max_rotation_attempts = 1000; tc.rotation_tolerance = 1e-12;
        SampledTransform pose; (void)sample_rigid_transform(tc, pose); const RigidTransform Tt = pose.T_scan_to_cad_true;
        SimulationConfig cfg; cfg.sample_count = N; cfg.seed = base + 1; cfg.T_scan_to_cad_true = Tt;
        ScannerImperfections imp; imp.noise_sigma_mm = sigma; imp.noise_seed = base + 3;
        PointCloud scan; ScannerSimulationGroundTruth gt; if (!simulate_scan(cx.mesh, cfg, imp, scan, gt).is_ok()) return 1;
        SurfaceSamples sm; (void)sample_surface(cx.mesh, N, base + 2, sm);
        auto params = make_frozen_auto_parameters(registration::LocalRefinementMethod::EigenTrimmedPointToPoint, static_cast<std::uint32_t>(base + 7), scale_of(scan, sm.points));
        const double orig_bound = params.global.max_inlier_rmse_mm;
        params.global.max_inlier_rmse_mm = params.global.evaluation_distance_factor * params.global.voxel_size_mm;
        registration::AutoRegistrationResult reg; registration::AutoRegistrationDiagnostics d;
        const Status rs = registration::run_auto_registration(scan, sm.points, params, reg, d);
        const bool success = rs.is_ok() && d.outcome == registration::AutoRegistrationOutcome::Success;
        const double coarse = d.global.evaluation ? d.global.evaluation->inlier_rmse_mm : -1;
        const double B = final_bound(N, fg.surface_area_mm2, sigma, kExpToleranceMm);
        std::cout << (fx == 0 ? "lprism" : "box") << "," << sigma << "," << k << "," << (success && coarse <= orig_bound) << "," << registration::auto_registration_outcome_name(d.outcome)
                  << "," << coarse << "," << B << ",";
        if (!success) { std::cout << "0,NA,NA,NA,NA\n"; continue; }
        const double frm = reg.final_evaluation.inlier_rmse_mm.value_or(-1);
        const RigidTransform Ti = Tt.inverse(); std::vector<Vector3d> whole;
        for (std::size_t i = 0; i < sm.points.size(); ++i) whole.push_back(Ti.apply(sm.points.point_mm(i)));
        AccuracyScales sc; sc.h_fixed_ref_mm = std::sqrt(fg.surface_area_mm2 / static_cast<double>(kReferenceSampleCount)); sc.h_sampling_relative_mm = std::sqrt(fg.surface_area_mm2 / N); sc.bbox_diagonal_mm = fg.bbox_diagonal_mm;
        const PoseAssessment pa = assess_pose(reg.T_scan_to_cad_est, Tt, fg.symmetry.poses, whole, whole, sc);
        std::cout << (frm <= B) << "," << frm << "," << pose_label_name(pa.label_fixed_ref) << "," << pa.raw_whole.disp_max_mm << "," << pa.adjusted_whole.disp_max_mm << "\n";
    }
    return 0;
}


// Production-path verification: the pipeline configured with the candidate policy
// (coarse bound at the evaluation distance, icp.max_inlier_rmse_mm = B) must reproduce the
// emulated decision of the recorded package run for the same frozen configurations.
static int verify() {
    ExperimentContext cad; (void)cad.build("data/fixtures/package_plcc_like_20x14x4.stl");
    const Cond conds[] = {{"P0_defect_free", pd::DefectShape::None, 0, 0, {}, false, 0},
        {"P2_dent_-0.20", pd::DefectShape::GaussianDent, -0.20, 2, {6,6,4}, false, 0},
        {"P4_recess_-0.20", pd::DefectShape::FlatRecess, -0.20, 13, {10,7,4}, false, 0},
        {"P5_recess_-0.40", pd::DefectShape::FlatRecess, -0.40, 13, {10,7,4}, false, 0},
        {"P7_outliers_2pct", pd::DefectShape::None, 0, 0, {}, false, 0.02}};
    std::cout << "production-path verification, k=1\ncondition,k,accepted,outcome,failed_component,message,final_fit,final_rmse,B,disp_max,corner,label" << std::endl;
    for (const Cond& c : conds) {
        const int k = 1;
        std::cout << "# running " << c.id << " k=" << k << std::endl;
        PointCloud scan; RigidTransform Tt; if (!make_pkg_scan(cad.mesh, c, k, scan, Tt).is_ok()) { std::cout << c.id << ",SCAN_ERROR" << std::endl; continue; }
        SurfaceSamples sm; (void)sample_surface(cad.mesh, pd::kSampleCount, 93000 + 1000ull * k + 2, sm);
        const double B = pd::sampling_aware_final_rmse_bound_mm(static_cast<double>(sm.points.size()), sm.total_area_mm2, pd::kNoiseSigmaMm, pd::kToleranceMm);
        const auto params = pd::make_candidate_registration_parameters(static_cast<std::uint32_t>(93000 + 1000ull * k + 7), scale_of(scan, sm.points), B);
        registration::AutoRegistrationResult reg; registration::AutoRegistrationDiagnostics d;
        const Status rs = registration::run_auto_registration(scan, sm.points, params, reg, d);
        const bool ok = rs.is_ok() && d.outcome == registration::AutoRegistrationOutcome::Success;
        std::cout << c.id << "," << k << "," << ok << "," << registration::auto_registration_outcome_name(d.outcome) << "," << registration::failed_component_name(d.failed_component) << "," << d.message << ",";
        if (ok) {
            const Score sc = score_pkg(reg.T_scan_to_cad_est, Tt, sm.points);
            std::cout << reg.final_evaluation.fitness.value_or(-1) << "," << reg.final_evaluation.inlier_rmse_mm.value_or(-1) << "," << B << "," << sc.mx << "," << sc.corner << "," << sc.label;
        } else {
            std::cout << "NA,NA," << B << ",NA,NA,NA";
        }
        std::cout << std::endl;
    }
    return 0;
}

int main(int argc, char** argv) {
    std::cout << std::setprecision(6);
    const std::string m = argc > 1 ? argv[1] : "";
    auto t0 = std::chrono::steady_clock::now(); int rc = 2;
    if (m == "stress") rc = stress(); else if (m == "package") rc = package(); else if (m == "fixtures") rc = fixtures(); else if (m == "verify") rc = verify();
    std::cout << "elapsed_s " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "\n"; return rc;
}
