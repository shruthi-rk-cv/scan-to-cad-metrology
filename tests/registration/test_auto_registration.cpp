// Integration tests for the global-to-local pipeline run_auto_registration
// (registration/auto_registration.hpp). Component behaviour (preprocessing,
// RANSAC, both ICP implementations, correspondences) is covered by the
// component tests and is not repeated: these tests cover the orchestration
// only - method selection, initialisation from the accepted coarse result
// only, failure propagation, direction and application to the original scan,
// final assessment, atomicity, diagnostic reset and repeatability.
//
// Fixture. data/fixtures/l_prism_40x25x10.stl; CAD cloud sample_surface(6000,
// seed 301); scan = sample_surface(6000, seed 302) mapped by T_cad_to_scan =
// rotation 0.35 rad about (1, 2, 3)/sqrt(14), translation (30, -20, 12) mm;
// T_scan_to_cad_true = its inverse. Ground truth is used by the TEST only,
// after the pipeline returns; the pipeline receives the two clouds and the
// configuration. Configuration: make_params below, RANSAC seed 101. The
// observations below were first recorded by the former
// auto_registration_validation driver, which has been removed and is available
// in Git history (commit 17bd4de).
//
// Fixture-specific accuracy criteria (SPEC §15.1; regression criteria, not
// manufacturing tolerances, SPEC §12). h = sqrt(area / 6000) = 0.674 mm,
// L = 48.22 mm (bounding-box diagonal):
//   final RMSE <= h; maximum pose-induced displacement <= h; rotation error
//   <= h / L (0.0140 rad).
// Observed in the first validation run for this seed (all three methods):
//   RMSE 0.3796-0.3798 mm (safety factor 1.8); max displacement 0.054 mm
//   (Eigen and Open3D point-to-point) and 0.0065 mm (point-to-plane)
//   (factors 12 and 100); rotation 0.0022 rad and 0.00027 rad (factors 6 and
//   52). The criteria were declared before the first run.
//
// Repeatability: bitwise equality is asserted only when the Open3D thread
// limit is 1 (registration_tests runs with OMP_NUM_THREADS=1); otherwise the
// test is skipped, as RANSAC is not deterministic across threads (SPEC §14).

#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "adapters/nearest_neighbor_index.hpp"
#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "registration/auto_registration.hpp"
#include "registration/correspondences.hpp"
#include "registration/registration_status.hpp"

namespace {

using Eigen::Vector3d;
using scan_to_cad::NearestNeighborIndex;
using scan_to_cad::NearestNeighborOutcome;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using namespace scan_to_cad::registration;
using Points = std::vector<Vector3d>;

constexpr double kEps = 2.220446049250313e-16;
constexpr double kC = 100.0;  // SPEC §15.1 multiplier
constexpr double kVoxel = 3.0;

struct Fixture {
    PointCloud scan, cad;
    Points scan_pts, cad_pts;
    RigidTransform T_true;  // scan -> CAD; test only
    double h = 0.0, L = 0.0, scale = 0.0;
};

const Fixture& fixture() {
    static const Fixture f = [] {
        Fixture x;
        scan_to_cad::TriangleMesh mesh;
        EXPECT_TRUE(scan_to_cad::load_stl(std::string(SCAN_TO_CAD_FIXTURE_DIR) +
                                              "/l_prism_40x25x10.stl",
                                          scan_to_cad::LengthUnit::Millimetre, mesh)
                        .is_ok());
        scan_to_cad::SurfaceSamples cad_draw, scan_draw;
        EXPECT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 301, cad_draw).is_ok());
        EXPECT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 302, scan_draw).is_ok());
        RigidTransform T_c2s;
        EXPECT_TRUE(RigidTransform::from_rotation_translation(
                        Eigen::AngleAxisd(0.35, Vector3d(1, 2, 3).normalized())
                            .toRotationMatrix(),
                        Vector3d(30, -20, 12), 1e-12, T_c2s)
                        .is_ok());
        x.T_true = T_c2s.inverse();
        for (std::size_t i = 0; i < scan_draw.points.size(); ++i)
            x.scan_pts.push_back(T_c2s.apply(scan_draw.points.point_mm(i)));
        for (std::size_t i = 0; i < cad_draw.points.size(); ++i)
            x.cad_pts.push_back(cad_draw.points.point_mm(i));
        EXPECT_TRUE(PointCloud::from_points(x.scan_pts, x.scan).is_ok());
        EXPECT_TRUE(PointCloud::from_points(x.cad_pts, x.cad).is_ok());
        x.h = std::sqrt(cad_draw.total_area_mm2 / 6000.0);
        Vector3d lo = mesh.vertex_mm(0), hi = lo;
        for (std::size_t i = 0; i < mesh.vertex_count(); ++i) {
            lo = lo.cwiseMin(mesh.vertex_mm(i));
            hi = hi.cwiseMax(mesh.vertex_mm(i));
        }
        x.L = (hi - lo).norm();
        for (const Vector3d& p : x.scan_pts) x.scale = std::max(x.scale, p.cwiseAbs().maxCoeff());
        for (const Vector3d& p : x.cad_pts) x.scale = std::max(x.scale, p.cwiseAbs().maxCoeff());
        return x;
    }();
    return f;
}

AutoRegistrationParameters make_params(LocalRefinementMethod m, double coarse_rmse_bound_mm,
                                       std::uint32_t seed = 101) {
    const double s = fixture().scale;
    AutoRegistrationParameters p{};
    PreprocessingParameters& pre = p.preprocessing;
    pre.voxel_size_mm = kVoxel;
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
    GlobalRegistrationParameters& g = p.global;
    g.voxel_size_mm = kVoxel;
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
    g.kabsch = {1e-3, 1e-6, 100.0, 1e-12};
    g.min_geometric_correspondences = 20;
    g.min_fitness = 0.5;
    g.max_inlier_rmse_mm = coarse_rmse_bound_mm;
    p.method = m;
    IcpParameters& i = p.icp;
    i.correspondence = {12.0, 3};
    i.kabsch = {1e-3, 1e-3, s, 1e-12};
    i.max_iterations = 1000;
    i.rotation_threshold_rad = 1e-8;
    i.translation_threshold_mm = 1e-6;
    i.min_fitness = 0.5;
    i.max_inlier_rmse_mm = 2.0;
    i.max_translation_from_initial_mm = 100.0;
    i.max_rotation_from_initial_rad = 1.0;
    if (m == LocalRefinementMethod::Open3dPointToPlane) {
        i.rmse_increase_tolerance_mm = kVoxel / 20.0;
        PointToPlaneSettings ps{};
        ps.target_normals = {2.5 * kVoxel, 50, 0.01, 0.01};
        ps.observability = {1e-4, 1e-6};
        p.point_to_plane = ps;
    } else {
        i.rmse_increase_tolerance_mm = kC * kEps * s;
    }
    return p;
}

constexpr double kBoundA = 1.5;  // existing coarse RMSE bound
constexpr double kBoundB = 3.0;  // equals the 3.0 mm evaluation distance

struct PipelineRun {
    scan_to_cad::Status status;
    AutoRegistrationResult out;
    AutoRegistrationDiagnostics diag;
};

PipelineRun run_with(const AutoRegistrationParameters& p) {
    PipelineRun r;
    r.status = run_auto_registration(fixture().scan, fixture().cad, p, r.out, r.diag);
    return r;
}

// Cached successful runs (configuration A, RANSAC seed 101).
const PipelineRun& cached(LocalRefinementMethod m) {
    static std::vector<std::unique_ptr<PipelineRun>> runs(3);
    auto& slot = runs[static_cast<std::size_t>(m)];
    if (!slot) slot = std::make_unique<PipelineRun>(run_with(make_params(m, kBoundA)));
    return *slot;
}

// A recognisable output that failing calls must not touch.
AutoRegistrationResult sentinel_result() {
    AutoRegistrationResult r;
    EXPECT_TRUE(RigidTransform::from_rotation_translation(
                    Eigen::AngleAxisd(0.1, Vector3d::UnitZ()).toRotationMatrix(),
                    Vector3d(1, 2, 3), 1e-12, r.T_scan_to_cad_est)
                    .is_ok());
    r.final_evaluation.source_count = 123;
    r.final_evaluation.accepted_count = 45;
    return r;
}

void expect_unchanged(const AutoRegistrationResult& r) {
    const AutoRegistrationResult s = sentinel_result();
    EXPECT_EQ(r.T_scan_to_cad_est.homogeneous(), s.T_scan_to_cad_est.homogeneous());
    EXPECT_EQ(r.final_evaluation.source_count, 123u);
    EXPECT_EQ(r.final_evaluation.accepted_count, 45u);
}

PipelineRun failing_run(const PointCloud& scan, const PointCloud& cad,
                const AutoRegistrationParameters& p) {
    PipelineRun r;
    r.out = sentinel_result();
    r.status = run_auto_registration(scan, cad, p, r.out, r.diag);
    return r;
}

// With must_succeed == false a failed search yields an empty evaluation
// (used for the deliberately wrong inverse direction).
IcpEvaluation evaluate_at(const RigidTransform& T, bool must_succeed = true) {
    const Fixture& f = fixture();
    NearestNeighborIndex index;
    NearestNeighborOutcome o;
    EXPECT_TRUE(NearestNeighborIndex::build(f.cad, index, o).is_ok());
    Points moved;
    for (const Vector3d& p : f.scan_pts) moved.push_back(T.apply(p));
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(moved, c).is_ok());
    CorrespondenceSet set;
    CorrespondenceDiagnostics cd;
    const bool ok = build_correspondences(c, index, {12.0, 3}, set, cd).is_ok();
    if (must_succeed) {
        EXPECT_TRUE(ok);
    }
    IcpEvaluation e;
    e.source_count = cd.source_count;
    e.accepted_count = cd.accepted_count;
    e.rejected_by_distance_count = cd.rejected_by_distance_count;
    e.fitness = cd.fitness();
    e.inlier_rmse_mm = cd.rmse_mm();
    return e;
}

double geodesic(const RigidTransform& a, const RigidTransform& b) {
    return Eigen::AngleAxisd(a.rotation() * b.rotation().transpose()).angle();
}

double max_displacement(const RigidTransform& a, const RigidTransform& b) {
    double m = 0.0;
    for (const Vector3d& p : fixture().scan_pts) m = std::max(m, (a.apply(p) - b.apply(p)).norm());
    return m;
}

const LocalRefinementMethod kMethods[] = {LocalRefinementMethod::EigenPointToPoint,
                                          LocalRefinementMethod::Open3dPointToPoint,
                                          LocalRefinementMethod::Open3dPointToPlane};

// ----------------------------------------------------------------------------

TEST(AutoRegistrationSuccess, EachExplicitMethodRecoversThePoseWithoutGroundTruthInput) {
    const Fixture& f = fixture();
    for (LocalRefinementMethod m : kMethods) {
        SCOPED_TRACE(local_refinement_method_name(m));
        const PipelineRun& r = cached(m);
        const AutoRegistrationDiagnostics& d = r.diag;
        ASSERT_TRUE(r.status.is_ok()) << r.status.message();
        EXPECT_EQ(d.outcome, AutoRegistrationOutcome::Success);
        EXPECT_EQ(d.failed_component, FailedComponent::None);
        EXPECT_TRUE(d.message.empty());
        EXPECT_TRUE(d.method_recorded);
        EXPECT_EQ(d.method, m);

        // Resolutions: global stage downsampled, local stage original.
        EXPECT_EQ(d.scan_input_count, 6000u);
        EXPECT_EQ(d.cad_input_count, 6000u);
        EXPECT_LT(d.scan_preprocessing.downsampled_point_count, 6000u);
        EXPECT_LT(d.cad_preprocessing.downsampled_point_count, 6000u);
        EXPECT_EQ(d.local_source_count, 6000u);
        EXPECT_EQ(d.local_target_count, 6000u);

        // Component outcomes preserved.
        EXPECT_EQ(d.scan_preprocessing.outcome, PreprocessingOutcome::Success);
        EXPECT_EQ(d.cad_preprocessing.outcome, PreprocessingOutcome::Success);
        EXPECT_EQ(d.global.outcome, GlobalRegistrationOutcome::Success);
        EXPECT_TRUE(d.coarse_transform_valid);
        EXPECT_EQ(d.icp().outcome, IcpOutcome::Success);
        EXPECT_TRUE(d.refined_transform_valid);
        EXPECT_GT(d.icp().iterations.size(), 0u);

        // Normals only for point-to-plane, one per original CAD point.
        const bool plane = m == LocalRefinementMethod::Open3dPointToPlane;
        EXPECT_EQ(d.target_normals_ran, plane);
        if (plane) {
            EXPECT_EQ(d.target_normals.outcome, PreprocessingOutcome::Success);
            EXPECT_EQ(d.target_normals.input_point_count, 6000u);
            EXPECT_TRUE(d.icp_open3d.final_system.has_value());
        }

        // Initialisation exclusively from the accepted coarse transformation:
        // the ICP initial evaluation equals an independent evaluation at it.
        ASSERT_TRUE(d.icp().initial_evaluation.has_value());
        EXPECT_TRUE(evaluations_agree(*d.icp().initial_evaluation,
                                      evaluate_at(d.T_scan_to_cad_coarse)));

        // Final assessment: independent, agrees with the local evaluation.
        EXPECT_EQ(d.final_assessment.outcome, FinalAssessmentOutcome::Success);
        EXPECT_TRUE(d.final_assessment.compared_with_local);
        EXPECT_EQ(d.final_assessment.max_distance_mm, 12.0);
        ASSERT_TRUE(d.final_assessment.evaluation.has_value());
        EXPECT_TRUE(evaluations_agree(*d.final_assessment.evaluation, d.local_final_evaluation));
        EXPECT_TRUE(evaluations_agree(r.out.final_evaluation,
                                      evaluate_at(r.out.T_scan_to_cad_est)));

        // Result is the refined transformation, not the coarse one.
        EXPECT_EQ(r.out.T_scan_to_cad_est.homogeneous(), d.T_scan_to_cad_refined.homogeneous());
        EXPECT_NE(r.out.T_scan_to_cad_est.homogeneous(), d.T_scan_to_cad_coarse.homogeneous());

        // Rigid-transform invariants (SPEC §13, §15.1).
        const RigidTransform& T = r.out.T_scan_to_cad_est;
        EXPECT_LE((T.rotation().transpose() * T.rotation() - Eigen::Matrix3d::Identity())
                      .cwiseAbs().maxCoeff(), kC * kEps);
        EXPECT_LE(std::abs(T.rotation().determinant() - 1.0), kC * kEps);
        const Eigen::Matrix4d I = T.homogeneous() * T.inverse().homogeneous();
        const Eigen::Matrix3d I_rot = (I - Eigen::Matrix4d::Identity()).topLeftCorner(3, 3);
        EXPECT_LE(I_rot.cwiseAbs().maxCoeff(), kC * kEps);
        EXPECT_LE(std::abs(I(0, 3)) + std::abs(I(1, 3)) + std::abs(I(2, 3)),
                  3.0 * kC * kEps * f.scale);

        // Direction and application to the ORIGINAL scan: against ground
        // truth (test only), and the inverse direction is clearly worse.
        const double rmse = *r.out.final_evaluation.inlier_rmse_mm;
        EXPECT_LE(rmse, f.h);
        EXPECT_LE(max_displacement(T, f.T_true), f.h);
        EXPECT_LE(geodesic(T, f.T_true), f.h / f.L);
        const IcpEvaluation inv = evaluate_at(T.inverse(), false);
        EXPECT_FALSE(inv.fitness.has_value() && *inv.fitness > 0.9);

        // Times: finite, non-negative, total covers the stages.
        const AutoRegistrationTimes& t = d.times;
        const double stages = t.scan_preprocessing_s + t.cad_preprocessing_s +
                              t.global_registration_s + t.target_normals_s +
                              t.local_refinement_s + t.final_assessment_s;
        EXPECT_GT(t.total_s, 0.0);
        EXPECT_GE(t.total_s, stages);
        EXPECT_EQ(t.target_normals_s > 0.0, plane);
    }
}

TEST(AutoRegistrationSuccess, MethodsAreInitialisedWithTheSameCoarseTransformation) {
    const PipelineRun& a = cached(LocalRefinementMethod::EigenPointToPoint);
    const PipelineRun& b = cached(LocalRefinementMethod::Open3dPointToPoint);
    const PipelineRun& c = cached(LocalRefinementMethod::Open3dPointToPlane);
    if (a.diag.global.backend_configured_max_threads != 1) {
        GTEST_SKIP() << "RANSAC repeatability requires a single Open3D thread";
    }
    EXPECT_EQ(a.diag.T_scan_to_cad_coarse.homogeneous(), b.diag.T_scan_to_cad_coarse.homogeneous());
    EXPECT_EQ(a.diag.T_scan_to_cad_coarse.homogeneous(), c.diag.T_scan_to_cad_coarse.homogeneous());
}

TEST(AutoRegistrationPolicy, OnlyAnAcceptedCoarseResultInitialisesRefinement) {
    // Known fixture behaviour (test_ransac_global.cpp, seed 103): rejected by
    // the 1.5 mm coarse RMSE bound, accepted by the 3.0 mm bound.
    const PipelineRun a = run_with(make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA, 103));
    if (a.diag.global.backend_configured_max_threads != 1) {
        GTEST_SKIP() << "RANSAC repeatability requires a single Open3D thread";
    }
    EXPECT_FALSE(a.status.is_ok());
    EXPECT_EQ(a.diag.outcome, AutoRegistrationOutcome::GlobalRegistrationFailed);
    EXPECT_EQ(a.diag.failed_component, FailedComponent::GlobalRegistration);
    EXPECT_EQ(a.diag.global.outcome, GlobalRegistrationOutcome::RmseAboveBound);
    // The rejected backend transformation exists only as a diagnostic.
    EXPECT_TRUE(a.diag.global.backend_ran);
    EXPECT_FALSE(a.diag.coarse_transform_valid);
    EXPECT_FALSE(a.diag.local_ran);
    EXPECT_FALSE(a.diag.refined_transform_valid);
    EXPECT_EQ(a.diag.final_assessment.outcome, FinalAssessmentOutcome::NotRun);

    const PipelineRun b = run_with(make_params(LocalRefinementMethod::EigenPointToPoint, kBoundB, 103));
    EXPECT_TRUE(b.status.is_ok()) << b.status.message();
    EXPECT_EQ(b.diag.outcome, AutoRegistrationOutcome::Success);
    EXPECT_TRUE(b.diag.coarse_transform_valid);
}

// ---- Failure propagation: each failing stage, no result, correct component --

TEST(AutoRegistrationFailure, InvalidParametersAreRejectedBeforeAnyStageRuns) {
    const Fixture& f = fixture();
    struct Case { const char* name; AutoRegistrationParameters p; };
    std::vector<Case> cases;
    {
        auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
        p.global.voxel_size_mm = kVoxel * 1.0000001;
        cases.push_back({"voxel size mismatch", p});
    }
    {
        auto p = make_params(LocalRefinementMethod::Open3dPointToPlane, kBoundA);
        p.point_to_plane.reset();
        cases.push_back({"plane method without settings", p});
    }
    {
        auto p = make_params(LocalRefinementMethod::Open3dPointToPoint, kBoundA);
        p.point_to_plane = PointToPlaneSettings{{7.5, 50, 0.01, 0.01}, {1e-4, 1e-6}};
        cases.push_back({"point-to-point with plane settings", p});
    }
    {
        auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
        p.method = static_cast<LocalRefinementMethod>(99);
        cases.push_back({"invalid method enumerator", p});
    }
    for (const Case& c : cases) {
        SCOPED_TRACE(c.name);
        const PipelineRun r = failing_run(f.scan, f.cad, c.p);
        EXPECT_FALSE(r.status.is_ok());
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::InvalidParameters);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::Parameters);
        EXPECT_FALSE(r.diag.message.empty());
        EXPECT_FALSE(r.diag.scan_preprocessing_ran);
        EXPECT_FALSE(r.diag.global_ran);
        EXPECT_FALSE(r.diag.local_ran);
        expect_unchanged(r.out);
    }
}

TEST(AutoRegistrationFailure, InvalidInputsAreRejectedWithoutFiltering) {
    const Fixture& f = fixture();
    const auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    {
        const PipelineRun r = failing_run(PointCloud{}, f.cad, p);
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::InvalidInput);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::Input);
        expect_unchanged(r.out);
    }
    {
        const PipelineRun r = failing_run(f.scan, PointCloud{}, p);
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::InvalidInput);
        expect_unchanged(r.out);
    }
    Points bad = f.scan_pts;
    bad[17].z() = std::numeric_limits<double>::quiet_NaN();
    PointCloud nan_scan;
    ASSERT_TRUE(PointCloud::from_points(bad, nan_scan).is_ok());
    {
        const PipelineRun r = failing_run(nan_scan, f.cad, p);
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::NonFiniteInput);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::Input);
        EXPECT_NE(r.diag.message.find("17"), std::string::npos);
        EXPECT_FALSE(r.diag.scan_preprocessing_ran);
        expect_unchanged(r.out);
    }
    {
        const PipelineRun r = failing_run(f.scan, nan_scan, p);
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::NonFiniteInput);
        expect_unchanged(r.out);
    }
}

TEST(AutoRegistrationFailure, PreprocessingFailuresNameTheFailingCloud) {
    const Fixture& f = fixture();
    {
        auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
        p.preprocessing.min_downsampled_points = 1000000;
        const PipelineRun r = failing_run(f.scan, f.cad, p);
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::ScanPreprocessingFailed);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::ScanPreprocessing);
        EXPECT_EQ(r.diag.scan_preprocessing.outcome, PreprocessingOutcome::InsufficientGeometry);
        {
            // SPEC §8.5 note: a preprocessing failure has no status; it is a failure.
            const auto c = scan_to_cad::registration::classify_registration(r.diag);
            EXPECT_EQ(c.category, scan_to_cad::registration::FailureCategory::UnmappedFailure);
            EXPECT_FALSE(c.status.has_value());
            EXPECT_EQ(c.stage, "ScanPreprocessing");
            EXPECT_EQ(c.component_outcome, "InsufficientGeometry");
        }
        EXPECT_FALSE(r.diag.cad_preprocessing_ran);
        EXPECT_FALSE(r.diag.global_ran);
        expect_unchanged(r.out);
    }
    {
        // A CAD cloud that is a sparse line: the scan prepares, the CAD does not.
        Points line;
        for (int i = 0; i < 100; ++i) line.emplace_back(10.0 * i, 0.0, 0.0);
        PointCloud cad_line;
        ASSERT_TRUE(PointCloud::from_points(line, cad_line).is_ok());
        const PipelineRun r = failing_run(f.scan, cad_line,
                                  make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA));
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::CadPreprocessingFailed);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::CadPreprocessing);
        EXPECT_EQ(r.diag.scan_preprocessing.outcome, PreprocessingOutcome::Success);
        EXPECT_NE(r.diag.cad_preprocessing.outcome, PreprocessingOutcome::Success);
        EXPECT_FALSE(r.diag.global_ran);
        expect_unchanged(r.out);
    }
}

// Registration-only exclusion of unsupported scan points (SPEC §8.1, §11.2).
// Three isolated points, each in its own voxel, are appended to the scan. They
// are bounding-box corners of the cloud, inset by 0.01 mm, that lie more than
// 10 mm from every cloud point (normal radius 7.5 mm), so the bounding box,
// and therefore the voxel grid anchored at its minimum, is unchanged and the
// points have no neighbour support.
Points isolated_points(const Points& cloud) {
    Vector3d lo = cloud[0], hi = cloud[0];
    for (const Vector3d& p : cloud) {
        lo = lo.cwiseMin(p);
        hi = hi.cwiseMax(p);
    }
    Points out;
    for (int m = 0; m < 8 && out.size() < 3; ++m) {
        Vector3d c;
        for (int k = 0; k < 3; ++k) {
            c[k] = (m >> k & 1) ? hi[k] - 0.01 : lo[k] + 0.01;
        }
        double dmin = std::numeric_limits<double>::infinity();
        for (const Vector3d& p : cloud) dmin = std::min(dmin, (p - c).norm());
        if (dmin > 10.0) out.push_back(c);
    }
    return out;
}

TEST(AutoRegistrationExclusion, StrictPolicyRejectsAndCapRegistersWithOriginalScanPreserved) {
    const Fixture& f = fixture();
    Points pts = f.scan_pts;
    const Points iso = isolated_points(f.scan_pts);
    ASSERT_EQ(iso.size(), 3u);
    for (const Vector3d& q : iso) pts.push_back(q);
    PointCloud scan;
    ASSERT_TRUE(PointCloud::from_points(pts, scan).is_ok());

    auto strict = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    const PipelineRun rs = failing_run(scan, f.cad, strict);
    EXPECT_EQ(rs.diag.outcome, AutoRegistrationOutcome::ScanPreprocessingFailed);
    EXPECT_EQ(rs.diag.scan_preprocessing.outcome, PreprocessingOutcome::InsufficientGeometry);
    expect_unchanged(rs.out);

    auto corrected = strict;
    corrected.preprocessing.max_unsupported_exclusion_fraction = 0.10;
    PipelineRun r;
    r.status = run_auto_registration(scan, f.cad, corrected, r.out, r.diag);
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    const PreprocessingDiagnostics& sp = r.diag.scan_preprocessing;
    EXPECT_EQ(sp.excluded_unsupported_count, 3u);
    EXPECT_EQ(sp.downsampled_point_count, sp.excluded_unsupported_count + sp.retained_point_count);
    // The CAD cloud is never subject to exclusion.
    EXPECT_EQ(r.diag.cad_preprocessing.excluded_unsupported_count, 0u);
    // Local ICP and the final assessment use the original, unfiltered scan.
    EXPECT_EQ(r.diag.scan_input_count, 6003u);
    EXPECT_EQ(r.diag.local_source_count, 6003u);
    EXPECT_EQ(r.diag.final_assessment.evaluation->source_count, 6003u);
    ASSERT_EQ(scan.size(), pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) EXPECT_EQ(scan.point_mm(i), pts[i]);
    // Pose accuracy against ground truth (test only), same criteria as above.
    const RigidTransform& T = r.out.T_scan_to_cad_est;
    EXPECT_LE(max_displacement(T, f.T_true), f.h);
    EXPECT_LE(geodesic(T, f.T_true), f.h / f.L);
}

TEST(AutoRegistrationExclusion, CleanControlIsIdenticalWithExclusionEnabled) {
    const Fixture& f = fixture();
    const PipelineRun& base = cached(LocalRefinementMethod::EigenPointToPoint);
    ASSERT_TRUE(base.status.is_ok());
    auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    p.preprocessing.max_unsupported_exclusion_fraction = 0.10;
    const PipelineRun r = run_with(p);
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    EXPECT_EQ(r.diag.scan_preprocessing.excluded_unsupported_count, 0u);
    EXPECT_EQ(r.diag.scan_preprocessing.exclusion_passes, 0u);
    // With no exclusion the pipeline is the strict pipeline. Bitwise equality
    // holds with one Open3D thread; with several threads the reduction order
    // may differ at rounding level, so the transforms are compared by maximum
    // displacement of the scan points. Fixture: L-prism 6000/6000 samples,
    // seed 101. Bound 1e-6 mm; observed residual 8.9e-14 mm (rounding on
    // coordinates of order 1e2 mm), a safety factor above 1e7.
    const double dev = max_displacement(r.out.T_scan_to_cad_est, base.out.T_scan_to_cad_est);
    std::cout << "[residual] clean-control max displacement difference " << dev << " mm\n";
    if (r.diag.global.backend_configured_max_threads == 1) {
        EXPECT_EQ(r.out.T_scan_to_cad_est.homogeneous(),
                  base.out.T_scan_to_cad_est.homogeneous());
    }
    EXPECT_LE(dev, 1e-6);
    EXPECT_LE(max_displacement(r.out.T_scan_to_cad_est, f.T_true), f.h);
}

TEST(AutoRegistrationExclusion, CadCloudKeepsTheStrictPolicy) {
    const Fixture& f = fixture();
    Points pts = f.cad_pts;
    const Points iso = isolated_points(f.cad_pts);
    ASSERT_GE(iso.size(), 1u);
    for (const Vector3d& q : iso) pts.push_back(q);
    PointCloud cad;
    ASSERT_TRUE(PointCloud::from_points(pts, cad).is_ok());
    auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    p.preprocessing.max_unsupported_exclusion_fraction = 0.10;
    const PipelineRun r = failing_run(f.scan, cad, p);
    EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::CadPreprocessingFailed);
    EXPECT_EQ(r.diag.cad_preprocessing.excluded_unsupported_count, 0u);
    expect_unchanged(r.out);
}

TEST(AutoRegistrationFailure, GlobalRejectionStopsThePipeline) {
    // A coarse RMSE bound of 0 rejects every candidate deterministically.
    const Fixture& f = fixture();
    for (LocalRefinementMethod m : kMethods) {
        SCOPED_TRACE(local_refinement_method_name(m));
        const PipelineRun r = failing_run(f.scan, f.cad, make_params(m, 0.0));
        EXPECT_FALSE(r.status.is_ok());
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::GlobalRegistrationFailed);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::GlobalRegistration);
        EXPECT_EQ(r.diag.global.outcome, GlobalRegistrationOutcome::RmseAboveBound);
        {
            // Mapped to NO_RANSAC_CONSENSUS; the explicit RMSE rejection is kept.
            const auto c = scan_to_cad::registration::classify_registration(r.diag);
            EXPECT_EQ(c.category, scan_to_cad::registration::FailureCategory::SpecStatus);
            EXPECT_EQ(c.status, scan_to_cad::registration::RegistrationStatus::NoRansacConsensus);
            EXPECT_EQ(c.stage, "GlobalRegistration");
            EXPECT_EQ(c.component_outcome, "RmseAboveBound");
            EXPECT_NE(c.reason.find("coarse inlier RMSE exceeds the configured bound"),
                      std::string::npos);
            EXPECT_NE(c.reason.find("did find a candidate"), std::string::npos);
        }
        EXPECT_FALSE(r.diag.coarse_transform_valid);
        EXPECT_FALSE(r.diag.target_normals_ran);
        EXPECT_FALSE(r.diag.local_ran);
        EXPECT_FALSE(r.diag.refined_transform_valid);
        EXPECT_GT(r.diag.times.global_registration_s, 0.0);
        EXPECT_EQ(r.diag.times.local_refinement_s, 0.0);
        expect_unchanged(r.out);
    }
}

TEST(AutoRegistrationFailure, LocalFailureIsNeverReportedAsRegistration) {
    // One update cannot satisfy the stopping rule: NotConverged, for each method.
    const Fixture& f = fixture();
    for (LocalRefinementMethod m : kMethods) {
        SCOPED_TRACE(local_refinement_method_name(m));
        auto p = make_params(m, kBoundA);
        p.icp.max_iterations = 1;
        const PipelineRun r = failing_run(f.scan, f.cad, p);
        EXPECT_FALSE(r.status.is_ok());
        EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::LocalRefinementFailed);
        EXPECT_EQ(r.diag.failed_component, FailedComponent::LocalRefinement);
        EXPECT_EQ(r.diag.icp().outcome, IcpOutcome::NotConverged);
        {
            const auto c = scan_to_cad::registration::classify_registration(r.diag);
            EXPECT_EQ(c.category, scan_to_cad::registration::FailureCategory::SpecStatus);
            EXPECT_EQ(c.status, scan_to_cad::registration::RegistrationStatus::IcpNotConverged);
            EXPECT_EQ(c.stage, "LocalRefinement");
            EXPECT_EQ(c.component_outcome, "NotConverged");
        }
        EXPECT_TRUE(r.diag.coarse_transform_valid);  // coarse was accepted ...
        EXPECT_TRUE(r.diag.local_ran);
        EXPECT_FALSE(r.diag.refined_transform_valid);  // ... refinement was not
        EXPECT_EQ(r.diag.final_assessment.outcome, FinalAssessmentOutcome::NotRun);
        expect_unchanged(r.out);
    }
}

TEST(AutoRegistrationFailure, TargetNormalFailureStopsPointToPlane) {
    const Fixture& f = fixture();
    auto p = make_params(LocalRefinementMethod::Open3dPointToPlane, kBoundA);
    p.point_to_plane->target_normals.radius_mm = 0.01;  // < 3 neighbours
    const PipelineRun r = failing_run(f.scan, f.cad, p);
    EXPECT_FALSE(r.status.is_ok());
    EXPECT_EQ(r.diag.outcome, AutoRegistrationOutcome::TargetNormalsFailed);
    EXPECT_EQ(r.diag.failed_component, FailedComponent::TargetNormals);
    EXPECT_EQ(r.diag.target_normals.outcome, PreprocessingOutcome::InsufficientGeometry);
    {
        const auto c = scan_to_cad::registration::classify_registration(r.diag);
        EXPECT_EQ(c.category, scan_to_cad::registration::FailureCategory::UnmappedFailure);
        EXPECT_FALSE(c.status.has_value());
        EXPECT_EQ(c.stage, "TargetNormals");
    }
    EXPECT_TRUE(r.diag.coarse_transform_valid);
    EXPECT_FALSE(r.diag.local_ran);
    expect_unchanged(r.out);
}

TEST(AutoRegistrationFinalAssessment, AgreementPredicate) {
    IcpEvaluation a;
    a.source_count = 100;
    a.accepted_count = 90;
    a.rejected_by_distance_count = 10;
    a.fitness = 0.9;
    a.inlier_rmse_mm = 0.4;
    EXPECT_TRUE(evaluations_agree(a, a));
    IcpEvaluation b = a;
    b.inlier_rmse_mm = 0.4 * (1.0 + 0.5 * kAgreementRelativeTolerance);
    EXPECT_TRUE(evaluations_agree(a, b));
    b.inlier_rmse_mm = 0.4 * (1.0 + 4.0 * kAgreementRelativeTolerance);
    EXPECT_FALSE(evaluations_agree(a, b));
    b = a;
    b.accepted_count = 91;
    EXPECT_FALSE(evaluations_agree(a, b));
    b = a;
    b.fitness = 0.9 + 1e-9;
    EXPECT_FALSE(evaluations_agree(a, b));
    b = a;
    b.inlier_rmse_mm.reset();
    EXPECT_FALSE(evaluations_agree(a, b));
    IcpEvaluation z = a;
    z.inlier_rmse_mm = 0.0;
    EXPECT_TRUE(evaluations_agree(z, z));
}

// ---- Atomicity, reset, repeatability ---------------------------------------

TEST(AutoRegistrationContract, FailureAfterSuccessKeepsOutputAndResetsDiagnostics) {
    const Fixture& f = fixture();
    const PipelineRun& ok = cached(LocalRefinementMethod::EigenPointToPoint);
    ASSERT_TRUE(ok.status.is_ok());
    AutoRegistrationResult out = ok.out;
    AutoRegistrationDiagnostics diag = ok.diag;  // dirty with a full success
    auto p = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    p.global.voxel_size_mm = 99.0;
    EXPECT_FALSE(run_auto_registration(f.scan, f.cad, p, out, diag).is_ok());
    EXPECT_EQ(out.T_scan_to_cad_est.homogeneous(), ok.out.T_scan_to_cad_est.homogeneous());
    EXPECT_EQ(diag.outcome, AutoRegistrationOutcome::InvalidParameters);
    EXPECT_FALSE(diag.scan_preprocessing_ran);
    EXPECT_FALSE(diag.global_ran);
    EXPECT_FALSE(diag.coarse_transform_valid);
    EXPECT_FALSE(diag.local_ran);
    EXPECT_FALSE(diag.refined_transform_valid);
    EXPECT_EQ(diag.local_source_count, 0u);
    EXPECT_TRUE(diag.icp_eigen.iterations.empty());
    EXPECT_EQ(diag.final_assessment.outcome, FinalAssessmentOutcome::NotRun);
    EXPECT_FALSE(diag.final_assessment.evaluation.has_value());
    EXPECT_EQ(diag.times.global_registration_s, 0.0);
    EXPECT_EQ(diag.scan_input_count, 6000u);  // current call's inputs

    // A later successful call resets the failure state.
    AutoRegistrationParameters good = make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA);
    ASSERT_TRUE(run_auto_registration(f.scan, f.cad, good, out, diag).is_ok());
    EXPECT_EQ(diag.outcome, AutoRegistrationOutcome::Success);
    EXPECT_TRUE(diag.message.empty());
    EXPECT_EQ(diag.failed_component, FailedComponent::None);
}

TEST(AutoRegistrationContract, SameBuildRepeatability) {
    const PipelineRun& a = cached(LocalRefinementMethod::EigenPointToPoint);
    const PipelineRun b = run_with(make_params(LocalRefinementMethod::EigenPointToPoint, kBoundA));
    ASSERT_TRUE(a.status.is_ok());
    ASSERT_TRUE(b.status.is_ok());
    if (a.diag.global.backend_configured_max_threads != 1) {
        GTEST_SKIP() << "bitwise repeatability is asserted only with one Open3D thread";
    }
    EXPECT_EQ(a.out.T_scan_to_cad_est.homogeneous(), b.out.T_scan_to_cad_est.homogeneous());
    EXPECT_EQ(a.diag.T_scan_to_cad_coarse.homogeneous(), b.diag.T_scan_to_cad_coarse.homogeneous());
    EXPECT_EQ(a.diag.icp().iterations.size(), b.diag.icp().iterations.size());
    EXPECT_TRUE(evaluations_agree(a.out.final_evaluation, b.out.final_evaluation));
}

}  // namespace
