// Focused checks of the package demonstration (validation/package_demo.hpp):
// nominal geometry and signed-distance eligibility, the committed fixture,
// the declared alignment and registration parameters, defect placement, the
// operational data flow and failure semantics, and the accounting identities
// of a supplied-alignment reference. Numerical bounds follow SPEC §15.1; no
// manufacturing tolerance appears here. No scenario outcome is asserted: the
// measured results are reported, not enforced (docs/package_inspection_demo.md).

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <type_traits>

#include <Eigen/Geometry>  // Vector3d::cross

#include <gtest/gtest.h>

#include "cad/mesh_validation.hpp"
#include "cad/surface_sampling.hpp"
#include "io/stl_loader.hpp"
#include "registration/icp_trimmed.hpp"
#include "sim/scan_simulator.hpp"
#include "report/inspection_publish.hpp"
#include "validation/package_demo.hpp"
#include "validation/validation_helpers.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::validation;
namespace pd = scan_to_cad::validation::package_demo;
namespace fs = std::filesystem;

constexpr double kEps = std::numeric_limits<double>::epsilon();
const std::string kFixture = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/" + pd::kFixtureName;

std::string slurp(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), {});
}

TEST(PackageDemoGeometry, MeshIsValidOutwardAndSignedEligible) {
    TriangleMesh m;
    ASSERT_TRUE(pd::build_package_mesh(m).is_ok());
    EXPECT_EQ(m.vertex_count(), pd::kVertexCount);
    EXPECT_EQ(m.triangle_count(), pd::kTriangleCount);
    MeshValidationReport r;
    ASSERT_TRUE(validate_mesh(m, r).is_ok());
    EXPECT_TRUE(r.watertight);
    EXPECT_TRUE(r.orientation_consistent);
    EXPECT_TRUE(r.outward_oriented);
    EXPECT_TRUE(r.topology_prerequisites_met);
    EXPECT_EQ(r.component_count, 1u);
    EXPECT_EQ(r.zero_area_triangle_count, 0u);
    const double s = 20.0;  // largest coordinate magnitude
    EXPECT_NEAR(r.signed_volume_mm3, pd::kExpectedVolumeMm3, 100.0 * kEps * s * s * s);
    EXPECT_NEAR(r.total_area_mm2, pd::kExpectedAreaMm2, 100.0 * kEps * s * s);
    EXPECT_EQ(r.bounds.min_mm, Eigen::Vector3d(0, 0, 0));
    EXPECT_EQ(r.bounds.max_mm, Eigen::Vector3d(20, 14, 4));
}

TEST(PackageDemoGeometry, CommittedFixtureIsReproducedAndLoadedThroughTheProductionPath) {
    std::string text;
    ASSERT_TRUE(pd::serialize_package_stl(text).is_ok());
    EXPECT_EQ(slurp(kFixture), text);

    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());  // load_stl, validation, index, SIGNED mode
    EXPECT_EQ(cad.decision.mode, DeviationMode::Signed);
    EXPECT_EQ(cad.decision.sign_verification, CheckResult::Pass);
    TriangleMesh built;
    ASSERT_TRUE(pd::build_package_mesh(built).is_ok());
    ASSERT_EQ(cad.mesh.vertex_count(), built.vertex_count());
    ASSERT_EQ(cad.mesh.triangle_count(), built.triangle_count());
    // The loader welds vertices in first-occurrence order (indices differ);
    // triangle order and coordinates are unchanged.
    for (std::size_t f = 0; f < built.triangle_count(); ++f) {
        for (int k = 0; k < 3; ++k) {
            EXPECT_EQ(cad.mesh.vertex_mm(cad.mesh.triangle(f)[k]),
                      built.vertex_mm(built.triangle(f)[k]));
        }
    }
}

TEST(PackageDemoGeometry, BevelBreaksTheRectangleRotationalSymmetries) {
    // The bevel midpoint (18, 12, 2) lies on the surface. Under each proper
    // rotation of the bounding rectangle about its centre it maps to an
    // interior point 2 mm from the nearest face plane (for a convex body the
    // distance of an interior point to the surface is the minimum distance to
    // the face planes), so the rotated part does not coincide with the part.
    TriangleMesh m;
    ASSERT_TRUE(pd::build_package_mesh(m).is_ok());
    const Eigen::Vector3d c(10.0, 7.0, 2.0);
    const Eigen::Vector3d mid(18.0, 12.0, 2.0);
    auto distance_to_planes = [&m](const Eigen::Vector3d& p) {
        double best = 1e300;
        for (std::size_t f = 0; f < m.triangle_count(); ++f) {
            const auto& t = m.triangle(f);
            const Eigen::Vector3d a = m.vertex_mm(t[0]);
            const Eigen::Vector3d n =
                (m.vertex_mm(t[1]) - a).cross(m.vertex_mm(t[2]) - a).normalized();
            best = std::min(best, std::fabs((p - a).dot(n)));
        }
        return best;
    };
    EXPECT_NEAR(distance_to_planes(mid), 0.0, 1e-12);
    const Eigen::Matrix3d rots[3] = {Eigen::Vector3d(1, -1, -1).asDiagonal(),
                                     Eigen::Vector3d(-1, 1, -1).asDiagonal(),
                                     Eigen::Vector3d(-1, -1, 1).asDiagonal()};
    for (const Eigen::Matrix3d& R : rots) {
        EXPECT_NEAR(distance_to_planes(R * (mid - c) + c), 2.0, 1e-12);
    }
}

TEST(PackageDemoAlignment, TrueAlignmentIsRigidAndInvertible) {
    RigidTransform T;
    ASSERT_TRUE(pd::make_true_alignment(T).is_ok());
    EXPECT_LE((T.rotation().transpose() * T.rotation() - Eigen::Matrix3d::Identity())
                  .cwiseAbs().maxCoeff(), 1e-12);
    EXPECT_NEAR(T.rotation().determinant(), 1.0, 1e-12);
    const RigidTransform I = T.compose(T.inverse());
    EXPECT_LE((I.rotation() - Eigen::Matrix3d::Identity()).cwiseAbs().maxCoeff(), 1e-12);
    EXPECT_LE(I.translation_mm().cwiseAbs().maxCoeff(), 1e-12);
    // The rotation angle is 70 degrees about (1,2,2)/3.
    const double angle = std::acos((T.rotation().trace() - 1.0) / 2.0);
    EXPECT_NEAR(angle, 70.0 * M_PI / 180.0, 1e-12);
    EXPECT_EQ(T.translation_mm(), Eigen::Vector3d(6.0, -4.0, 3.0));
}

TEST(PackageDemoParameters, ScaledDistancesAndPreservedConstants) {
    const double s = 40.0;
    const auto f = make_frozen_auto_parameters(
        registration::LocalRefinementMethod::EigenTrimmedPointToPoint, pd::kRansacSeed, s);
    const auto p = pd::make_package_registration_parameters(pd::kRansacSeed, s);
    const double L = pd::kLengthScale;
    EXPECT_NEAR(p.preprocessing.voxel_size_mm, 1.2, 1e-12);
    EXPECT_NEAR(p.global.voxel_size_mm, 1.2, 1e-12);
    EXPECT_NEAR(p.global.max_inlier_rmse_mm, 0.6, 1e-12);
    EXPECT_NEAR(p.icp.correspondence.max_distance_mm, 2.4, 1e-12);
    EXPECT_NEAR(p.icp.max_inlier_rmse_mm, 0.8, 1e-12);
    EXPECT_NEAR(p.icp.rmse_increase_tolerance_mm, 0.06, 1e-12);
    EXPECT_NEAR(p.icp.max_translation_from_initial_mm, 40.0, 1e-12);
    EXPECT_NEAR(p.global.kabsch.coordinate_scale_mm, s, 0.0);
    // Dimensionless factors, counts, fractions, rotation bound and numerical
    // thresholds are preserved.
    EXPECT_EQ(p.preprocessing.normal_radius_factor, f.preprocessing.normal_radius_factor);
    EXPECT_EQ(p.preprocessing.fpfh_radius_factor, f.preprocessing.fpfh_radius_factor);
    EXPECT_EQ(p.global.ransac_distance_factor, f.global.ransac_distance_factor);
    EXPECT_EQ(p.global.min_fitness, f.global.min_fitness);
    EXPECT_EQ(p.icp.min_fitness, f.icp.min_fitness);
    EXPECT_EQ(p.icp.max_rotation_from_initial_rad, f.icp.max_rotation_from_initial_rad);
    EXPECT_EQ(p.icp.translation_threshold_mm, f.icp.translation_threshold_mm);
    EXPECT_EQ(p.icp.rotation_threshold_rad, f.icp.rotation_threshold_rad);
    EXPECT_EQ(p.icp.kabsch.tau_rel, f.icp.kabsch.tau_rel);
    EXPECT_EQ(p.icp.kabsch.tau_abs, f.icp.kabsch.tau_abs);
    EXPECT_EQ(p.global.kabsch.tau_abs, f.global.kabsch.tau_abs);
    EXPECT_EQ(p.trimmed->retained_fraction, f.trimmed->retained_fraction);
    EXPECT_EQ(p.preprocessing.max_unsupported_exclusion_fraction,
              f.preprocessing.max_unsupported_exclusion_fraction);
    EXPECT_EQ(p.global.seed, pd::kRansacSeed);
    EXPECT_NEAR(p.preprocessing.voxel_size_mm, L * f.preprocessing.voxel_size_mm, 1e-12);
}

TEST(PackageDemoCandidatePolicy, BoundsAreAppliedThroughTheExistingConfigurationOnly) {
    const double scale = 20.0;
    const auto orig = pd::make_package_registration_parameters(pd::kRansacSeed, scale);
    const double B = pd::sampling_aware_final_rmse_bound_mm(
        static_cast<double>(pd::kSampleCount), pd::kExpectedAreaMm2, pd::kNoiseSigmaMm,
        pd::kToleranceMm);
    // Independent evaluation of B^2 = 1/(pi rho) + sigma^2 + t^2.
    const double rho = 36000.0 / 806.627416997969522;
    EXPECT_NEAR(B, std::sqrt(1.0 / (M_PI * rho) + 0.012 * 0.012 + 0.10 * 0.10), 1e-15);
    EXPECT_NEAR(B, 0.131439, 5e-7);
    const auto c = pd::make_candidate_registration_parameters(pd::kRansacSeed, scale, B);
    EXPECT_NEAR(c.global.max_inlier_rmse_mm, 1.2, 1e-12);  // the coarse evaluation distance
    EXPECT_EQ(c.icp.max_inlier_rmse_mm, B);
    // Nothing else differs from the original scaled configuration.
    EXPECT_EQ(c.preprocessing.voxel_size_mm, orig.preprocessing.voxel_size_mm);
    EXPECT_EQ(c.global.min_fitness, orig.global.min_fitness);
    EXPECT_EQ(c.global.seed, orig.global.seed);
    EXPECT_EQ(c.icp.min_fitness, orig.icp.min_fitness);
    EXPECT_EQ(c.icp.correspondence.max_distance_mm, orig.icp.correspondence.max_distance_mm);
    EXPECT_EQ(c.icp.rmse_increase_tolerance_mm, orig.icp.rmse_increase_tolerance_mm);
    EXPECT_EQ(c.icp.max_translation_from_initial_mm, orig.icp.max_translation_from_initial_mm);
    EXPECT_EQ(c.trimmed->retained_fraction, orig.trimmed->retained_fraction);
    // The original package factory keeps its bounds (0.6 mm coarse, 0.8 mm final).
    EXPECT_NEAR(orig.global.max_inlier_rmse_mm, 0.6, 1e-12);
    EXPECT_NEAR(orig.icp.max_inlier_rmse_mm, 0.8, 1e-12);
}

TEST(PackageDemoCandidatePolicy, ReferenceSamplingQuantitiesMatchTheFormulaInputs) {
    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    SurfaceSamples s;
    ASSERT_TRUE(sample_surface(cad.mesh, pd::kSampleCount, pd::kCadSeed, s).is_ok());
    EXPECT_EQ(s.points.size(), pd::kSampleCount);
    EXPECT_NEAR(s.total_area_mm2, pd::kExpectedAreaMm2, 1e-9);
    pd::OperationalConfig cfg;
    ASSERT_TRUE(pd::make_operational_config("test_policy", cfg).is_ok());
    EXPECT_EQ(cfg.policy, pd::RegistrationPolicy::OriginalScaled);  // library default unchanged
    EXPECT_EQ(cfg.noise_sigma_mm, 0.012);
    EXPECT_EQ(cfg.tolerance_mm, 0.10);
    cfg.policy = pd::RegistrationPolicy::SamplingAwareCandidate;
    PointCloud tiny;
    ASSERT_TRUE(PointCloud::from_points({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
                                        tiny).is_ok());
    pd::OperationalOutcome out;
    ASSERT_TRUE(pd::run_operational_inspection(cad, tiny, cfg, out).is_ok());
    EXPECT_EQ(out.policy, pd::RegistrationPolicy::SamplingAwareCandidate);
    EXPECT_NEAR(out.final_rmse_bound_mm, 0.131439, 5e-7);
    EXPECT_NEAR(out.reference_density_per_mm2, 36000.0 / 806.627416997969522, 1e-9);
    EXPECT_FALSE(out.registration_accepted);  // failure semantics unchanged
    EXPECT_FALSE(out.model.result.decision.verdict.has_value());
}

TEST(PackageDemoCandidatePolicy, IcpFinalRmseBoundOnlyDecidesTheOutcome) {
    // icp.max_inlier_rmse_mm is evaluated when the stopping rule is met (and again in
    // the final assessment): it must not change the iterations or the transform.
    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    RigidTransform T;
    ASSERT_TRUE(pd::make_true_alignment(T).is_ok());
    SimulationConfig sc;
    sc.sample_count = 3000;
    sc.seed = 11;
    sc.T_scan_to_cad_true = T;
    ScannerImperfections imp;
    imp.noise_sigma_mm = 0.012;
    imp.noise_seed = 12;
    PointCloud scan;
    ScannerSimulationGroundTruth gt;
    ASSERT_TRUE(simulate_scan(cad.mesh, sc, imp, scan, gt).is_ok());
    SurfaceSamples ref;
    ASSERT_TRUE(sample_surface(cad.mesh, 3000, 13, ref).is_ok());

    auto run = [&](double bound, registration::IcpResult& r, registration::TrimmedIcpDiagnostics& d) {
        auto p = pd::make_package_registration_parameters(pd::kRansacSeed, 20.0);
        p.icp.max_inlier_rmse_mm = bound;
        const registration::TrimmedIcpParameters tp{p.icp, p.trimmed->retained_fraction,
                                                    p.trimmed->min_retained_correspondences};
        return registration::run_icp_trimmed_point_to_point(scan, ref.points, T, tp, r, d);
    };
    registration::IcpResult loose_r, tight_r;
    registration::TrimmedIcpDiagnostics loose_d, tight_d;
    (void)run(0.8, loose_r, loose_d);
    (void)run(0.01, tight_r, tight_d);
    ASSERT_EQ(loose_d.icp.outcome, registration::IcpOutcome::Success);
    EXPECT_EQ(tight_d.icp.outcome, registration::IcpOutcome::QualityFailed);
    ASSERT_EQ(loose_d.icp.iterations.size(), tight_d.icp.iterations.size());
    for (std::size_t i = 0; i < loose_d.icp.iterations.size(); ++i) {
        EXPECT_EQ(loose_d.icp.iterations[i].rotation_increment_rad,
                  tight_d.icp.iterations[i].rotation_increment_rad);
        EXPECT_EQ(loose_d.icp.iterations[i].translation_increment_mm,
                  tight_d.icp.iterations[i].translation_increment_mm);
    }
}

TEST(PackageDemoCandidatePolicy, PoseClassesFollowTheDeclaredBudget) {
    EXPECT_EQ(pd::classify_pose_error(0.0049, true), "ACCURATE");
    EXPECT_EQ(pd::classify_pose_error(0.05, true), "ACCURATE");
    EXPECT_EQ(pd::classify_pose_error(0.08, true), "DEGRADED");
    EXPECT_EQ(pd::classify_pose_error(0.104, true), "TOLERANCE_EXCEEDING");  // above the tolerance
    EXPECT_EQ(pd::classify_pose_error(0.6, true), "GROSS");
    EXPECT_EQ(pd::classify_pose_error(0.001, false), "GROSS");               // wrong corner
}

// Compile-time check: the static_assert statements below are the verification;
// they fail the build, not the run. SUCCEED() only records that the test body,
// which has no run-time assertion, was reached.
TEST(PackageDemoDataFlow, OperationalEntryPointSignatureIsCheckedAtCompileTime) {
    static_assert(std::is_same_v<decltype(&pd::run_operational_inspection),
                                 Status (*)(const ExperimentContext&, const PointCloud&,
                                            const pd::OperationalConfig&,
                                            pd::OperationalOutcome&)>);
    static_assert(!std::is_constructible_v<pd::OperationalConfig, RigidTransform>);
    // No member of the operational configuration or outcome is a transform
    // supplied to the registration (the outcome only records the estimate).
    SUCCEED();
}

TEST(PackageDemoScenarios, DefectsFitTheTopFaceAndScansAreAccounted) {
    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    for (const pd::ScenarioSpec& spec : pd::package_scenarios()) {
        PointCloud scan;
        pd::ScenarioTruth truth;
        ASSERT_TRUE(pd::generate_scenario_scan(cad.mesh, spec, scan, truth).is_ok()) << spec.id;
        EXPECT_EQ(scan.size(), truth.visible_count + truth.outlier_count) << spec.id;
        EXPECT_EQ(truth.sample_count, pd::kSampleCount) << spec.id;
        if (spec.shape == pd::DefectShape::None) continue;
        ASSERT_TRUE(truth.has_defect) << spec.id;
        const Eigen::Vector3d c = truth.defect_centre_cad_mm;
        EXPECT_NEAR(c.z(), pd::kHeightMm, 1e-9) << spec.id;
        if (spec.shape == pd::DefectShape::FlatRecess) {
            // Every top-face vertex lies within the support radius.
            for (std::size_t v = 0; v < cad.mesh.vertex_count(); ++v) {
                const Eigen::Vector3d p = cad.mesh.vertex_mm(v);
                if (std::fabs(p.z() - pd::kHeightMm) < 1e-9) {
                    EXPECT_LE((p - c).norm(), spec.support_radius_mm) << spec.id;
                }
            }
        } else {
            // The support disc stays inside the top face: distance to the
            // side planes x = 0, y = 0 and to the bevel plane x + y = 30.
            EXPECT_GE(c.x(), spec.support_radius_mm);
            EXPECT_GE(c.y(), spec.support_radius_mm);
            EXPECT_GE((30.0 - c.x() - c.y()) / std::sqrt(2.0), spec.support_radius_mm);
            EXPECT_GE(pd::kWidthMm - c.y(), spec.support_radius_mm);
        }
    }
}

TEST(PackageDemoReference, SuppliedAlignmentReferenceAccountsEveryPoint) {
    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    const pd::ScenarioSpec spec = pd::package_scenarios()[2];  // C
    PointCloud scan;
    pd::ScenarioTruth truth;
    ASSERT_TRUE(pd::generate_scenario_scan(cad.mesh, spec, scan, truth).is_ok());
    pd::OperationalConfig cfg;
    ASSERT_TRUE(pd::make_operational_config("test_reference", cfg).is_ok());
    InspectionReportModel model;
    ASSERT_TRUE(pd::run_supplied_alignment_reference(cad, scan, truth.T_scan_to_cad_true, cfg,
                                                     model).is_ok());
    ASSERT_TRUE(model.has_results);
    EXPECT_EQ(model.registration.source, RegistrationSource::SuppliedAlignment);
    const InspectionLedger& l = model.result.population.ledger;
    EXPECT_EQ(l.input_points, scan.size());
    EXPECT_EQ(l.input_points, l.excluded_non_finite + l.excluded_outside_roi + l.evaluated);
    EXPECT_GT(l.excluded_outside_roi, 0u);  // the seating surface is outside the ROI
    EXPECT_EQ(l.evaluated, l.query_failed + l.in_tolerance + l.out_of_tolerance + l.indeterminate);

    const fs::path dir = fs::temp_directory_path() / "package_demo_test_reference";
    fs::remove_all(dir);
    fs::create_directories(dir);
    PublicationResult pub;
    ASSERT_TRUE(publish_inspection_artifacts(dir.string(), model, pub).is_ok());
    EXPECT_TRUE(pub.complete);
    for (const char* f : {"deviations.csv", "heatmap.ply", "report.html", "result.json"}) {
        EXPECT_TRUE(fs::exists(dir / f)) << f;
    }
    fs::remove_all(dir);
}

TEST(PackageDemoOperational, RegistrationFailureIsRetainedWithoutMeasurements) {
    ExperimentContext cad;
    ASSERT_TRUE(cad.build(kFixture).is_ok());
    // Five points cannot be registered (scan preprocessing needs enough
    // downsampled points); the failure must be explicit.
    PointCloud tiny;
    ASSERT_TRUE(PointCloud::from_points({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}},
                                        tiny).is_ok());
    pd::OperationalConfig cfg;
    ASSERT_TRUE(pd::make_operational_config("test_failure", cfg).is_ok());
    pd::OperationalOutcome out;
    ASSERT_TRUE(pd::run_operational_inspection(cad, tiny, cfg, out).is_ok());
    EXPECT_FALSE(out.registration_accepted);
    EXPECT_FALSE(out.result.has_value());
    EXPECT_FALSE(out.model.has_results);
    EXPECT_FALSE(out.model.result.decision.verdict.has_value());
    EXPECT_FALSE(out.model.registration.succeeded);
    EXPECT_FALSE(out.model.registration.failed_component.empty());

    const fs::path dir = fs::temp_directory_path() / "package_demo_test_failure";
    fs::remove_all(dir);
    fs::create_directories(dir);
    PublicationResult pub;
    ASSERT_TRUE(publish_inspection_artifacts(dir.string(), out.model, pub).is_ok());
    EXPECT_TRUE(fs::exists(dir / "report.html"));
    EXPECT_TRUE(fs::exists(dir / "result.json"));
    EXPECT_FALSE(fs::exists(dir / "deviations.csv"));
    EXPECT_FALSE(fs::exists(dir / "heatmap.ply"));
    fs::remove_all(dir);
}

}  // namespace
