// Ideal synthetic scan generation (SPEC §6.4, §10.1 steps 1 and 3, §10.2
// explicit transform, §14, §15.1) through simulate_ideal_scan(). Surface
// sampling and RigidTransform are covered by their own tests; these tests
// check only their integration in the simulator. All seeds are fixed
// literals; std::random_device is not used.
//
// Bounds (SPEC §15.1): c = 100, eps = DBL_EPSILON, s = 100 mm. s bounds the
// maximum coordinate magnitude of every fixture here: the box extends to
// 40 mm, its diagonal is 48 mm, and the largest translation norm is below
// 40 mm, so every CAD or scan coordinate is below 100 mm. Bound for lengths:
// c*eps*s = 2.2e-12 mm. Bound for dimensionless quantities: c*eps = 2.2e-14.
// Observed residuals are printed as "[residual]" lines and recorded as XML
// properties; the safety factor is bound / observed.
//
//   quantity                                  bound      observed   factor
//   translation, max |scan - (cad - t)| mm    2.2e-12    0          exact
//   rotation, max |scan - R^T cad| mm         2.2e-12    7.1e-15    156
//   rotation, max distance change mm          2.2e-12    1.4e-14    156
//   combined, max |scan - R^T (cad - t)| mm   2.2e-12    1.4e-14    156
//   combined, T*Tinv rotation block           2.2e-14    2.2e-16    100
//   combined, T*Tinv translation block mm     2.2e-12    3.6e-15    625
//   recovery, max |T_scan_to_cad(scan)-cad|   2.2e-12    1.4e-14    156
//   barycentric reproduction / forward map    2.2e-12    0          exact
//   barycentric sum |u+v+w-1|                 2.2e-14    1.1e-16    200
// (observed on the project toolchain, box 40x25x10 mm, seed 4242, N = 2000)
//
// Overflow fixture: R = motion_rotation() (columns (0.6, 0.8, 0)-like) and
// t = (1.7e308, 1.7e308, 0) mm. Both entries of t are finite, but the first
// translation component of the inverse, -(R^T t), contains 0.6*1.7e308 +
// 0.8*1.7e308 = 2.38e308 > DBL_MAX, which is not finite. The test first
// verifies this precondition directly, so it cannot pass vacuously.
// These are numerical-test bounds only, unrelated to any manufacturing
// tolerance (SPEC §12).
//
// Defect integration (SPEC §10.1 step 2): the tests at the end of this file
// check only how defect injection is wired into simulate_ideal_scan();
// the displacement profiles are covered in test_defect_injection.cpp. The
// defect fixture is a Gaussian bump (amplitude 0.5 mm, support radius 8 mm,
// sigma 3 mm) centred on the 40x25x10 mm box top face. CAD-frame ordering
// bound (SPEC §15.1): c*eps*s = 2.2e-12 mm with s = 100 mm. Reference: the
// same fixture without defects has a recovery residual of 1.4e-14 mm (table
// above); injection adds one rounding of a displacement of at most 0.5 mm
// (about 1e-16 mm), so the same bound keeps a safety factor of about 156.
// Observed: 1.4e-14 mm for both CAD-frame residuals (factor 156), printed as
// "[residual]" lines.

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Geometry>  // Vector3d::cross

#include <gtest/gtest.h>

#include "cad/surface_sampling.hpp"
#include "core/rigid_transform.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::Barycentric;
using scan_to_cad::DefectProfile;
using scan_to_cad::DefectSpec;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::ScannerImperfections;
using scan_to_cad::ScannerSimulationGroundTruth;
using scan_to_cad::ScanPointRole;
using scan_to_cad::SimulationConfig;
using scan_to_cad::SimulationGroundTruth;
using scan_to_cad::Status;
using scan_to_cad::VisibilityConfig;
using scan_to_cad::VisibilityMode;
using scan_to_cad::simulate_ideal_scan;
using scan_to_cad::simulate_scan;

constexpr std::uint64_t kSeed = 4242;
constexpr std::size_t kN = 2000;
constexpr double kS = 100.0;  // mm, see header comment

constexpr double kLenBound = kC * kEps * kS;
constexpr double kDimBound = kC * kEps;

// 40 x 25 x 10 mm box from the unit-cube topology.
TriangleMesh box() {
    std::vector<Vector3d> v = cube_vertices();
    for (Vector3d& p : v) {
        p = Vector3d(p.x() * 40.0, p.y() * 25.0, p.z() * 10.0);
    }
    return make_mesh(std::move(v), cube_triangles());
}

RigidTransform make_transform(const Matrix3d& R, const Vector3d& t_mm) {
    RigidTransform T;
    const Status st =
        RigidTransform::from_rotation_translation(R, t_mm, kDimBound, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return T;
}

struct Result {
    PointCloud scan;
    SimulationGroundTruth truth;
};

Result run(const TriangleMesh& mesh, std::size_t n, std::uint64_t seed,
           const RigidTransform& T) {
    SimulationConfig cfg;
    cfg.sample_count = n;
    cfg.seed = seed;
    cfg.T_scan_to_cad_true = T;
    Result r;
    const Status st = simulate_ideal_scan(mesh, cfg, r.scan, r.truth);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return r;
}

void report(::testing::Test*, const char* name, double observed,
            double bound) {
    std::cout << "[residual] " << name << " = " << observed
              << " (bound " << bound << ")\n";
    ::testing::Test::RecordProperty(name, std::to_string(observed));
}

// Max |scan[k] - expected(nominal[k])| over all points.
template <typename F>
double max_mapping_residual(const Result& r, F expected_scan_from_cad) {
    double worst = 0.0;
    for (std::size_t k = 0; k < r.scan.size(); ++k) {
        const Vector3d e =
            expected_scan_from_cad(r.truth.nominal_cad.points.point_mm(k));
        worst = std::max(worst, (r.scan.point_mm(k) - e).cwiseAbs().maxCoeff());
    }
    return worst;
}

// Max |T_scan_to_cad_true(scan[k]) - nominal[k]|.
double max_recovery_residual(const Result& r) {
    double worst = 0.0;
    for (std::size_t k = 0; k < r.scan.size(); ++k) {
        const Vector3d back =
            r.truth.T_scan_to_cad_true.apply(r.scan.point_mm(k));
        worst = std::max(
            worst, (back - r.truth.nominal_cad.points.point_mm(k))
                       .cwiseAbs()
                       .maxCoeff());
    }
    return worst;
}

bool identical(const PointCloud& a, const PointCloud& b) {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t k = 0; k < a.size(); ++k) {
        if (a.point_mm(k) != b.point_mm(k)) {
            return false;
        }
    }
    return true;
}

class ScanSimulatorTest : public ::testing::Test {};

TEST_F(ScanSimulatorTest, IdentityLeavesScanEqualToNominalCad) {
    const Result r = run(box(), kN, kSeed, RigidTransform());
    ASSERT_EQ(r.scan.size(), kN);
    EXPECT_TRUE(identical(r.scan, r.truth.nominal_cad.points));
    EXPECT_EQ(r.truth.T_scan_to_cad_true.homogeneous(),
              Eigen::Matrix4d::Identity());
    EXPECT_EQ(r.truth.T_cad_to_scan_true.homogeneous(),
              Eigen::Matrix4d::Identity());
}

TEST_F(ScanSimulatorTest, KnownTranslation) {
    const Vector3d t(30.0, -20.0, 15.0);
    const Result r = run(box(), kN, kSeed, make_transform(Matrix3d::Identity(), t));
    const double worst =
        max_mapping_residual(r, [&](const Vector3d& p) { return p - t; });
    report(this, "translation_max_mapping_mm", worst, kLenBound);
    EXPECT_LE(worst, kLenBound);
}

TEST_F(ScanSimulatorTest, KnownRotation) {
    const Matrix3d R = motion_rotation();
    const Result r = run(box(), kN, kSeed, make_transform(R, Vector3d::Zero()));
    const double worst = max_mapping_residual(
        r, [&](const Vector3d& p) { return Vector3d(R.transpose() * p); });
    report(this, "rotation_max_mapping_mm", worst, kLenBound);
    EXPECT_LE(worst, kLenBound);

    // A rotation preserves distances between consecutive samples.
    double worst_dist = 0.0;
    for (std::size_t k = 0; k + 1 < r.scan.size(); ++k) {
        const double ds = (r.scan.point_mm(k + 1) - r.scan.point_mm(k)).norm();
        const double dc = (r.truth.nominal_cad.points.point_mm(k + 1) -
                           r.truth.nominal_cad.points.point_mm(k))
                              .norm();
        worst_dist = std::max(worst_dist, std::abs(ds - dc));
    }
    report(this, "rotation_max_distance_change_mm", worst_dist, kLenBound);
    EXPECT_LE(worst_dist, kLenBound);
}

TEST_F(ScanSimulatorTest, CombinedRotationAndTranslation) {
    const Matrix3d R = motion_rotation();
    const Vector3d t(-12.5, 7.25, 22.0);
    const RigidTransform T = make_transform(R, t);
    const Result r = run(box(), kN, kSeed, T);
    // Closed form R^T (p_cad - t).
    const double worst = max_mapping_residual(r, [&](const Vector3d& p) {
        return Vector3d(R.transpose() * (p - t));
    });
    report(this, "combined_max_mapping_mm", worst, kLenBound);
    EXPECT_LE(worst, kLenBound);

    // Derived transform is the inverse of the authoritative one.
    const Eigen::Matrix4d prod =
        r.truth.T_scan_to_cad_true.homogeneous() *
        r.truth.T_cad_to_scan_true.homogeneous();
    const double rot_res =
        (prod.topLeftCorner<3, 3>() - Matrix3d::Identity()).cwiseAbs().maxCoeff();
    const double trans_res = prod.topRightCorner<3, 1>().cwiseAbs().maxCoeff();
    report(this, "combined_TTinv_rotation_block", rot_res, kDimBound);
    report(this, "combined_TTinv_translation_mm", trans_res, kLenBound);
    EXPECT_LE(rot_res, kDimBound);
    EXPECT_LE(trans_res, kLenBound);
}

TEST_F(ScanSimulatorTest, CadCorrespondenceRecoveredWithTScanToCad) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const Result r = run(mesh, kN, kSeed, T);

    EXPECT_EQ(r.truth.T_scan_to_cad_true.homogeneous(), T.homogeneous());
    const double recovery = max_recovery_residual(r);
    report(this, "recovery_max_mm", recovery, kLenBound);
    EXPECT_LE(recovery, kLenBound);

    // The recorded face and barycentric coordinates reproduce the nominal
    // CAD point, and mapping that point gives the scan point.
    double bary_res = 0.0;
    double forward_res = 0.0;
    for (std::size_t k = 0; k < r.scan.size(); ++k) {
        Vector3d p;
        const Status st = scan_to_cad::point_from_barycentric(
            mesh, r.truth.nominal_cad.face_index[k],
            r.truth.nominal_cad.barycentric[k], p);
        ASSERT_TRUE(st.is_ok()) << st.message();
        bary_res = std::max(
            bary_res, (p - r.truth.nominal_cad.points.point_mm(k))
                          .cwiseAbs()
                          .maxCoeff());
        forward_res = std::max(
            forward_res,
            (r.truth.T_cad_to_scan_true.apply(p) - r.scan.point_mm(k))
                .cwiseAbs()
                .maxCoeff());
    }
    report(this, "barycentric_reproduction_mm", bary_res, kLenBound);
    report(this, "forward_map_from_barycentric_mm", forward_res, kLenBound);
    EXPECT_LE(bary_res, kLenBound);
    EXPECT_LE(forward_res, kLenBound);
}

TEST_F(ScanSimulatorTest, RequestedCountAndCorrespondenceConsistency) {
    const TriangleMesh mesh = box();
    const Result r = run(
        mesh, kN, kSeed,
        make_transform(motion_rotation(), Vector3d(1.0, 2.0, 3.0)));
    const auto& cad = r.truth.nominal_cad;
    ASSERT_EQ(r.scan.size(), kN);
    EXPECT_EQ(cad.points.size(), kN);
    EXPECT_EQ(cad.face_index.size(), kN);
    EXPECT_EQ(cad.barycentric.size(), kN);
    EXPECT_EQ(r.truth.seed, kSeed);
    EXPECT_EQ(cad.seed, kSeed);
    EXPECT_EQ(r.truth.rng_engine_id, "std::mt19937_64");

    double worst_sum = 0.0;
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_LT(cad.face_index[k], mesh.triangle_count());
        const auto& b = cad.barycentric[k];
        EXPECT_GE(b.u, 0.0);
        EXPECT_GE(b.v, 0.0);
        EXPECT_GE(b.w, 0.0);
        worst_sum = std::max(worst_sum, std::abs(b.u + b.v + b.w - 1.0));
        EXPECT_TRUE(r.scan.is_finite(k));
    }
    report(this, "barycentric_sum_residual", worst_sum, kDimBound);
    EXPECT_LE(worst_sum, kDimBound);

    // Prefix property: the first N points of a longer run equal an N run.
    const Result longer = run(
        mesh, 2 * kN, kSeed,
        make_transform(motion_rotation(), Vector3d(1.0, 2.0, 3.0)));
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_EQ(longer.scan.point_mm(k), r.scan.point_mm(k));
        EXPECT_EQ(longer.truth.nominal_cad.face_index[k], cad.face_index[k]);
    }
}

TEST_F(ScanSimulatorTest, SameSeedIsReproducibleAndDifferentSeedIsNot) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const Result a = run(mesh, kN, kSeed, T);
    const Result b = run(mesh, kN, kSeed, T);
    EXPECT_TRUE(identical(a.scan, b.scan));  // 0 difference (SPEC §15.1)
    EXPECT_TRUE(identical(a.truth.nominal_cad.points, b.truth.nominal_cad.points));
    EXPECT_EQ(a.truth.nominal_cad.face_index, b.truth.nominal_cad.face_index);
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_EQ(a.truth.nominal_cad.barycentric[k].u,
                  b.truth.nominal_cad.barycentric[k].u);
        EXPECT_EQ(a.truth.nominal_cad.barycentric[k].v,
                  b.truth.nominal_cad.barycentric[k].v);
        EXPECT_EQ(a.truth.nominal_cad.barycentric[k].w,
                  b.truth.nominal_cad.barycentric[k].w);
    }

    const Result c = run(mesh, kN, kSeed + 1, T);
    EXPECT_FALSE(identical(a.scan, c.scan));
}

// Sentinel contents, so that "unchanged" is observable after a failure.
Result sentinel() {
    return run(box(), 7, 99, RigidTransform());
}

void expect_unchanged(const Result& after, const Result& before) {
    EXPECT_TRUE(identical(after.scan, before.scan));
    EXPECT_TRUE(identical(after.truth.nominal_cad.points,
                          before.truth.nominal_cad.points));
    EXPECT_EQ(after.truth.nominal_cad.face_index,
              before.truth.nominal_cad.face_index);
    EXPECT_EQ(after.truth.seed, before.truth.seed);
    EXPECT_EQ(after.truth.rng_engine_id, before.truth.rng_engine_id);
    EXPECT_EQ(after.truth.T_scan_to_cad_true.homogeneous(),
              before.truth.T_scan_to_cad_true.homogeneous());
    EXPECT_EQ(after.truth.T_cad_to_scan_true.homogeneous(),
              before.truth.T_cad_to_scan_true.homogeneous());
}

Status run_expecting_failure(const TriangleMesh& mesh, SimulationConfig cfg) {
    Result r = sentinel();
    // Make the sentinel distinguishable from a default result.
    const Result before = sentinel();
    const Status st = simulate_ideal_scan(mesh, cfg, r.scan, r.truth);
    expect_unchanged(r, before);
    return st;
}

TEST_F(ScanSimulatorTest, InvalidInputsAreRejectedWithoutChangingOutputs) {
    SimulationConfig cfg;
    cfg.sample_count = 100;
    cfg.seed = kSeed;

    SimulationConfig zero = cfg;
    zero.sample_count = 0;
    EXPECT_FALSE(run_expecting_failure(box(), zero).is_ok());

    EXPECT_FALSE(run_expecting_failure(scan_to_cad::TriangleMesh(), cfg).is_ok());

    // Zero total area: every triangle is degenerate (collinear vertices).
    const TriangleMesh flat = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(2, 0, 0)}, {{0, 1, 2}});
    EXPECT_FALSE(run_expecting_failure(flat, cfg).is_ok());
}

TEST_F(ScanSimulatorTest, NumericalOverflowInInverseFailsWithoutChangingOutputs) {
    const Matrix3d R = motion_rotation();
    const Vector3d t(1.7e308, 1.7e308, 0.0);

    // Precondition: the supplied transform is finite, but the inverse
    // translation -(R^T t) overflows. Without this the test is vacuous.
    ASSERT_TRUE(t.allFinite());
    ASSERT_FALSE(Vector3d(R.transpose() * t).allFinite());

    SimulationConfig cfg;
    cfg.sample_count = 100;
    cfg.seed = kSeed;
    cfg.T_scan_to_cad_true = make_transform(R, t);
    ASSERT_TRUE(cfg.T_scan_to_cad_true.translation_mm().allFinite());
    ASSERT_FALSE(cfg.T_scan_to_cad_true.inverse().translation_mm().allFinite());

    const Status st = run_expecting_failure(box(), cfg);
    EXPECT_FALSE(st.is_ok());
    EXPECT_NE(st.message().find("not finite"), std::string::npos)
        << st.message();
}

// ---------------------------------------------------------------------------
// Defect injection in the simulator (SPEC §10.1 step 2, §10.3).

// Gaussian bump on the top face (z = 10 mm, normal +z) of box(); centre
// (20, 6.25, 10) mm on triangle 2. The two top triangles are coplanar, so the
// patch spans the whole top face. Patch parameters are selection
// configuration, not numerical bounds.
DefectSpec top_bump(const std::string& id = "bump") {
    DefectSpec d;
    d.id = id;
    d.centre_face = 2;
    d.centre_barycentric = Barycentric{0.25, 0.25, 0.5};
    d.profile = DefectProfile::GAUSSIAN;
    d.amplitude_mm = 0.5;
    d.support_radius_mm = 8.0;
    d.sigma_mm = 3.0;
    d.coplanarity_angle_tolerance_rad = 1.0e-6;
    d.coplanarity_distance_tolerance_mm = 1.0e-6;
    return d;
}

Result run_with_defects(const TriangleMesh& mesh, std::size_t n,
                        std::uint64_t seed, const RigidTransform& T,
                        const std::vector<DefectSpec>& defects) {
    SimulationConfig cfg;
    cfg.sample_count = n;
    cfg.seed = seed;
    cfg.T_scan_to_cad_true = T;
    cfg.defects = defects;
    Result r;
    const Status st = simulate_ideal_scan(mesh, cfg, r.scan, r.truth);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return r;
}

bool same_points(const std::vector<Vector3d>& a, const std::vector<Vector3d>& b) {
    return a == b;
}

bool same_nominal(const scan_to_cad::SurfaceSamples& a,
                  const scan_to_cad::SurfaceSamples& b) {
    if (!identical(a.points, b.points) || a.face_index != b.face_index ||
        a.barycentric.size() != b.barycentric.size()) {
        return false;
    }
    for (std::size_t k = 0; k < a.barycentric.size(); ++k) {
        if (a.barycentric[k].u != b.barycentric[k].u ||
            a.barycentric[k].v != b.barycentric[k].v ||
            a.barycentric[k].w != b.barycentric[k].w) {
            return false;
        }
    }
    return true;
}

bool same_defect_spec(const DefectSpec& a, const DefectSpec& b) {
    return a.id == b.id && a.centre_face == b.centre_face &&
           a.centre_barycentric.u == b.centre_barycentric.u &&
           a.centre_barycentric.v == b.centre_barycentric.v &&
           a.centre_barycentric.w == b.centre_barycentric.w &&
           a.profile == b.profile && a.amplitude_mm == b.amplitude_mm &&
           a.support_radius_mm == b.support_radius_mm &&
           a.sigma_mm == b.sigma_mm &&
           a.coplanarity_angle_tolerance_rad == b.coplanarity_angle_tolerance_rad &&
           a.coplanarity_distance_tolerance_mm == b.coplanarity_distance_tolerance_mm;
}

bool same_defect_specs(const std::vector<DefectSpec>& a,
                       const std::vector<DefectSpec>& b) {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t k = 0; k < a.size(); ++k) {
        if (!same_defect_spec(a[k], b[k])) {
            return false;
        }
    }
    return true;
}

bool same_defected(const scan_to_cad::DefectedSurface& a,
                   const scan_to_cad::DefectedSurface& b) {
    return same_points(a.defected_cad_mm, b.defected_cad_mm) &&
           a.displacement_mm == b.displacement_mm && a.defect_id == b.defect_id;
}

std::size_t displaced_count(const Result& r) {
    return static_cast<std::size_t>(std::count_if(
        r.truth.defected.displacement_mm.begin(),
        r.truth.defected.displacement_mm.end(),
        [](double d) { return d != 0.0; }));
}

TEST_F(ScanSimulatorTest, DisabledDefectsLeaveScanBitIdenticalToDirectSampling) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const Result r = run(mesh, kN, kSeed, T);  // SimulationConfig::defects empty

    // Reference: the sampler and the transform applied directly.
    scan_to_cad::SurfaceSamples ref;
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, kN, kSeed, ref).is_ok());
    const RigidTransform T_cad_to_scan = T.inverse();
    ASSERT_EQ(r.scan.size(), kN);
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_EQ(r.scan.point_mm(k), T_cad_to_scan.apply(ref.points.point_mm(k)))
            << "scan point " << k;
    }
    EXPECT_TRUE(same_nominal(r.truth.nominal_cad, ref));

    const auto& d = r.truth.defected;
    ASSERT_EQ(d.defected_cad_mm.size(), kN);
    ASSERT_EQ(d.displacement_mm.size(), kN);
    ASSERT_EQ(d.defect_id.size(), kN);
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_EQ(d.defected_cad_mm[k], ref.points.point_mm(k));
        EXPECT_EQ(d.displacement_mm[k], 0.0);
        EXPECT_FALSE(std::signbit(d.displacement_mm[k]));
        EXPECT_TRUE(d.defect_id[k].empty());
    }
    EXPECT_TRUE(r.truth.defects.empty());
}

TEST_F(ScanSimulatorTest, DefectsDoNotChangeTheSamplingStreamOrUndisplacedPoints) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const Result plain = run(mesh, kN, kSeed, T);
    const Result defect = run_with_defects(mesh, kN, kSeed, T, {top_bump()});

    // Injection consumes no random draws: the nominal samples are identical.
    EXPECT_TRUE(same_nominal(defect.truth.nominal_cad, plain.truth.nominal_cad));
    EXPECT_EQ(defect.truth.seed, plain.truth.seed);
    EXPECT_EQ(defect.truth.rng_engine_id, plain.truth.rng_engine_id);

    // Non-vacuous: the fixture displaces a sizeable number of samples, and
    // only those scan points differ from the defect-free run.
    const std::size_t displaced = displaced_count(defect);
    EXPECT_GT(displaced, 20u);
    EXPECT_LT(displaced, kN);
    for (std::size_t k = 0; k < kN; ++k) {
        const bool moved = defect.truth.defected.displacement_mm[k] != 0.0;
        EXPECT_EQ(defect.scan.point_mm(k) != plain.scan.point_mm(k), moved)
            << "point " << k;
    }

    // Prefix property survives injection.
    const Result longer =
        run_with_defects(mesh, 2 * kN, kSeed, T, {top_bump()});
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_EQ(longer.scan.point_mm(k), defect.scan.point_mm(k));
        EXPECT_EQ(longer.truth.defected.displacement_mm[k],
                  defect.truth.defected.displacement_mm[k]);
        EXPECT_EQ(longer.truth.defected.defect_id[k],
                  defect.truth.defected.defect_id[k]);
    }
}

TEST_F(ScanSimulatorTest, DefectsAreInjectedInCadFrameBeforeTheTransform) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const Result r = run_with_defects(mesh, kN, kSeed, T, {top_bump()});
    const auto& d = r.truth.defected;
    ASSERT_GT(displaced_count(r), 20u);

    double recovery = 0.0;       // |T_scan_to_cad(scan) - defected|
    double along_normal = 0.0;   // |T_scan_to_cad(scan) - nominal - (0,0,delta)|
    for (std::size_t k = 0; k < kN; ++k) {
        const Vector3d back = r.truth.T_scan_to_cad_true.apply(r.scan.point_mm(k));
        recovery = std::max(recovery,
                            (back - d.defected_cad_mm[k]).cwiseAbs().maxCoeff());
        // Every displaced sample lies on the top face, whose outward CAD
        // normal is +z; applying the displacement in the scan frame instead
        // would rotate this vector by R^T.
        const Vector3d shift = back - r.truth.nominal_cad.points.point_mm(k);
        along_normal = std::max(
            along_normal,
            (shift - Vector3d(0.0, 0.0, d.displacement_mm[k])).cwiseAbs().maxCoeff());
    }
    report(this, "defect_cad_frame_recovery_mm", recovery, kLenBound);
    report(this, "defect_cad_frame_normal_residual_mm", along_normal, kLenBound);
    EXPECT_LE(recovery, kLenBound);
    EXPECT_LE(along_normal, kLenBound);
}

TEST_F(ScanSimulatorTest, DefectRunsAreReproducibleAndRecordTheConfiguration) {
    const TriangleMesh mesh = box();
    const RigidTransform T =
        make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
    const std::vector<DefectSpec> defects = {top_bump()};
    const Result a = run_with_defects(mesh, kN, kSeed, T, defects);
    const Result b = run_with_defects(mesh, kN, kSeed, T, defects);
    EXPECT_TRUE(identical(a.scan, b.scan));  // 0 difference (SPEC §15.1)
    EXPECT_TRUE(same_nominal(a.truth.nominal_cad, b.truth.nominal_cad));
    EXPECT_TRUE(same_defected(a.truth.defected, b.truth.defected));
    EXPECT_TRUE(same_defect_specs(a.truth.defects, defects));
    EXPECT_TRUE(same_defect_specs(b.truth.defects, defects));

    const Result other = run_with_defects(mesh, kN, kSeed + 1, T, defects);
    EXPECT_FALSE(identical(a.scan, other.scan));
}

TEST_F(ScanSimulatorTest, InvalidDefectConfigurationFailsWithoutChangingOutputs) {
    SimulationConfig cfg;
    cfg.sample_count = 100;
    cfg.seed = kSeed;
    DefectSpec bad = top_bump();
    bad.support_radius_mm = -1.0;
    cfg.defects = {bad};

    // Sentinel with its own defect records, so unchanged is observable for
    // the new fields as well.
    Result r = run_with_defects(box(), 7, 99, RigidTransform(), {top_bump("old")});
    const Result before =
        run_with_defects(box(), 7, 99, RigidTransform(), {top_bump("old")});
    ASSERT_EQ(r.truth.defects.size(), 1u);
    const Status st = simulate_ideal_scan(box(), cfg, r.scan, r.truth);
    EXPECT_FALSE(st.is_ok());
    expect_unchanged(r, before);
    EXPECT_TRUE(same_nominal(r.truth.nominal_cad, before.truth.nominal_cad));
    EXPECT_TRUE(same_defected(r.truth.defected, before.truth.defected));
    EXPECT_TRUE(same_defect_specs(r.truth.defects, before.truth.defects));
    EXPECT_EQ(r.truth.defects[0].id, "old");
}

// ---------------------------------------------------------------------------
// Scanner imperfections: visibility, noise and outliers (SPEC §10.1 steps 4
// to 6) through simulate_scan().
//
// Ground truth of simulate_scan() is SAMPLE-indexed (sample_truth,
// visible_by_sample) plus SCAN-indexed (scan_points). All seeds are fixed
// literals; std::random_device is not used. The RNG engine is
// std::mt19937_64 (SeededRng), recorded as sample_truth.rng_engine_id.
//
// Numerical bounds: lengths c*eps*s = kLenBound with s = 100 mm (every scan
// coordinate of these fixtures, including noise of at most a few tenths of a
// millimetre and the 0.5 mm defect, stays below 100 mm); dimensionless
// quantities c*eps = kDimBound. Statistical bounds are 5 theoretical standard
// errors of the estimator for the stated fixture and fixed seed (precedent:
// tests/core/test_rng.cpp). Fixture-specific tolerances state fixture,
// observed residual and safety factor in the test body. These are numerical
// test bounds only, unrelated to any manufacturing tolerance (SPEC §12).
//
// Seeds separate pseudorandom streams for control; they do not guarantee
// statistical independence of the streams.

constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// Scan-frame view direction used by several tests (non-axis-aligned) and its
// grazing tolerance. With R = motion_rotation() the nominal normals rotated
// into the scan frame give, for d = (0.1, 1, -0.2)/|.|: +x face -0.386,
// -y face -0.411, -z face -0.826 (front-facing), the opposite faces positive;
// all front-facing margins to -kViewTol exceed 0.3.
const Vector3d kViewDir(0.1, 1.0, -0.2);
constexpr double kViewTol = 0.05;

struct ScanResult {
    PointCloud scan;
    ScannerSimulationGroundTruth truth;
};

SimulationConfig make_config(std::size_t n, std::uint64_t seed,
                             const RigidTransform& T,
                             const std::vector<DefectSpec>& defects = {}) {
    SimulationConfig cfg;
    cfg.sample_count = n;
    cfg.seed = seed;
    cfg.T_scan_to_cad_true = T;
    cfg.defects = defects;
    return cfg;
}

ScanResult run_scan(const TriangleMesh& mesh, const SimulationConfig& cfg,
                    const ScannerImperfections& imp) {
    ScanResult r;
    const Status st = simulate_scan(mesh, cfg, imp, r.scan, r.truth);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return r;
}

ScannerImperfections view_imp(const Vector3d& d, double tol) {
    ScannerImperfections imp;
    imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
    imp.visibility.view_direction_scan = d;
    imp.visibility.grazing_tolerance = tol;
    return imp;
}

RigidTransform motion_transform() {
    return make_transform(motion_rotation(), Vector3d(-12.5, 7.25, 22.0));
}

std::uint64_t bits_of(double d) {
    std::uint64_t u = 0;
    static_assert(sizeof(u) == sizeof(d), "double must be 64 bit");
    std::memcpy(&u, &d, sizeof u);
    return u;
}

// Bitwise comparison: distinguishes +0.0 from -0.0 (SPEC §14, 0 difference).
bool bits_equal(const Vector3d& a, const Vector3d& b) {
    return bits_of(a.x()) == bits_of(b.x()) && bits_of(a.y()) == bits_of(b.y()) &&
           bits_of(a.z()) == bits_of(b.z());
}

bool bit_identical(const PointCloud& a, const PointCloud& b) {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t k = 0; k < a.size(); ++k) {
        if (!bits_equal(a.point_mm(k), b.point_mm(k))) {
            return false;
        }
    }
    return true;
}

bool contains_face(const std::vector<std::size_t>& faces, std::size_t f) {
    return std::find(faces.begin(), faces.end(), f) != faces.end();
}

// Scan-frame position of sample k before noise: T_cad_to_scan(defected).
Vector3d pre_noise_scan(const ScanResult& r, std::size_t sample) {
    const SimulationGroundTruth& st = r.truth.sample_truth;
    return st.T_cad_to_scan_true.apply(st.defected.defected_cad_mm[sample]);
}

// Scan-frame nominal normal of the source triangle of sample k. All fixtures
// used with it are cube-topology meshes (12 triangles per cube).
Vector3d nominal_normal_scan(const ScanResult& r, std::size_t sample) {
    static const std::vector<Vector3d> normals = cube_outward_normals();
    const SimulationGroundTruth& st = r.truth.sample_truth;
    return st.T_cad_to_scan_true.rotation() *
           normals[st.nominal_cad.face_index[sample] % 12];
}

// Accounting and index-space invariants (SPEC §11.2 style exact equality).
void check_invariants(const ScanResult& r, std::size_t sample_count,
                      const ScannerImperfections& imp) {
    const ScannerSimulationGroundTruth& t = r.truth;
    const auto& re = t.realization;
    EXPECT_EQ(re.sample_count, sample_count);
    EXPECT_EQ(re.sample_count, re.visible_count + re.removed_by_visibility);
    EXPECT_EQ(r.scan.size(), re.visible_count + re.outlier_count);
    ASSERT_EQ(t.scan_points.size(), r.scan.size());
    ASSERT_EQ(t.visible_by_sample.size(), sample_count);
    ASSERT_EQ(t.sample_truth.nominal_cad.points.size(), sample_count);
    ASSERT_EQ(t.sample_truth.defected.defected_cad_mm.size(), sample_count);

    std::size_t sum = 0;
    for (const std::uint8_t v : t.visible_by_sample) {
        EXPECT_TRUE(v == 0 || v == 1);
        sum += v;
    }
    EXPECT_EQ(sum, re.visible_count);
    EXPECT_DOUBLE_EQ(re.visible_fraction_by_count,
                     static_cast<double>(re.visible_count) /
                         static_cast<double>(sample_count));
    const std::size_t total = re.visible_count + re.outlier_count;
    ASSERT_GT(total, 0u);
    EXPECT_DOUBLE_EQ(re.realized_outlier_fraction,
                     static_cast<double>(re.outlier_count) /
                         static_cast<double>(total));
    EXPECT_EQ(re.requested_outlier_fraction, imp.outlier_fraction);

    // The imperfections are recorded as supplied, including every seed.
    EXPECT_EQ(t.imperfections.noise_sigma_mm, imp.noise_sigma_mm);
    EXPECT_EQ(t.imperfections.noise_seed, imp.noise_seed);
    EXPECT_EQ(t.imperfections.outlier_fraction, imp.outlier_fraction);
    EXPECT_EQ(t.imperfections.outlier_seed, imp.outlier_seed);
    EXPECT_EQ(t.imperfections.visibility.mode, imp.visibility.mode);

    std::vector<std::uint8_t> seen(sample_count, 0);
    std::size_t prev = 0;
    for (std::size_t j = 0; j < r.scan.size(); ++j) {
        const auto& sp = t.scan_points[j];
        EXPECT_TRUE(r.scan.is_finite(j)) << "scan point " << j;
        if (j < re.visible_count) {
            EXPECT_TRUE(sp.role == ScanPointRole::INLIER);
            ASSERT_TRUE(sp.source_sample_index.has_value());
            const std::size_t src = *sp.source_sample_index;
            ASSERT_LT(src, sample_count);
            if (j > 0) {
                EXPECT_GT(src, prev) << "sources must strictly increase";
            }
            prev = src;
            EXPECT_EQ(t.visible_by_sample[src], 1);
            seen[src] = 1;
            ASSERT_TRUE(sp.realized_noise_mm.has_value());
            EXPECT_TRUE(sp.realized_noise_mm->allFinite());
        } else {
            EXPECT_TRUE(sp.role == ScanPointRole::OUTLIER);
            EXPECT_FALSE(sp.source_sample_index.has_value());
            EXPECT_FALSE(sp.realized_noise_mm.has_value());
        }
    }
    EXPECT_EQ(seen, t.visible_by_sample);
}

// Sample-indexed ground truth equality (bitwise nominal and defected).
void expect_same_sample_truth(const SimulationGroundTruth& a,
                              const SimulationGroundTruth& b) {
    EXPECT_TRUE(same_nominal(a.nominal_cad, b.nominal_cad));
    EXPECT_TRUE(same_defected(a.defected, b.defected));
    EXPECT_TRUE(same_defect_specs(a.defects, b.defects));
    EXPECT_EQ(a.seed, b.seed);
    EXPECT_EQ(a.rng_engine_id, b.rng_engine_id);
    EXPECT_EQ(a.T_scan_to_cad_true.homogeneous(), b.T_scan_to_cad_true.homogeneous());
    EXPECT_EQ(a.T_cad_to_scan_true.homogeneous(), b.T_cad_to_scan_true.homogeneous());
}

// ---------------------------------------------------------------------------
// 1. All-disabled settings reproduce simulate_ideal_scan exactly.

TEST_F(ScanSimulatorTest, AllDisabledScanIsBitIdenticalToIdealScan) {
    const TriangleMesh mesh = box();
    const RigidTransform T = motion_transform();
    std::vector<std::vector<DefectSpec>> defect_cases;
    defect_cases.emplace_back();
    defect_cases.emplace_back(1, top_bump());

    for (std::size_t c = 0; c < defect_cases.size(); ++c) {
        SCOPED_TRACE("defect case " + std::to_string(c));
        const SimulationConfig cfg = make_config(kN, kSeed, T, defect_cases[c]);
        PointCloud ideal_scan;
        SimulationGroundTruth ideal_truth;
        ASSERT_TRUE(simulate_ideal_scan(mesh, cfg, ideal_scan, ideal_truth).is_ok());

        // Visibility is DISABLED: its other fields are ignored, even when
        // invalid. Seeds are set but unused because sigma and f are zero.
        ScannerImperfections imp;
        imp.visibility.view_direction_scan = Vector3d(kNaN, kNaN, kNaN);
        imp.visibility.cone_half_angle_rad = -1.0;
        imp.noise_seed = 77;
        imp.outlier_seed = 78;
        const ScanResult r = run_scan(mesh, cfg, imp);

        // Bytes, not ==, so +0.0 and -0.0 would be distinguished.
        EXPECT_TRUE(bit_identical(r.scan, ideal_scan));
        expect_same_sample_truth(r.truth.sample_truth, ideal_truth);
        check_invariants(r, kN, imp);

        ASSERT_EQ(r.truth.scan_points.size(), kN);
        for (std::size_t k = 0; k < kN; ++k) {
            const auto& sp = r.truth.scan_points[k];
            EXPECT_TRUE(sp.role == ScanPointRole::INLIER);
            ASSERT_TRUE(sp.source_sample_index.has_value());
            EXPECT_EQ(*sp.source_sample_index, k);
            ASSERT_TRUE(sp.realized_noise_mm.has_value());
            // Exactly +0.0 components.
            EXPECT_EQ(bits_of(sp.realized_noise_mm->x()), 0u);
            EXPECT_EQ(bits_of(sp.realized_noise_mm->y()), 0u);
            EXPECT_EQ(bits_of(sp.realized_noise_mm->z()), 0u);
            EXPECT_EQ(r.truth.visible_by_sample[k], 1);
        }
        EXPECT_EQ(r.truth.realization.visible_count, kN);
        EXPECT_EQ(r.truth.realization.removed_by_visibility, 0u);
        EXPECT_EQ(r.truth.realization.outlier_count, 0u);
        EXPECT_EQ(r.truth.realization.visible_fraction_by_count, 1.0);
        EXPECT_EQ(r.truth.realization.requested_outlier_fraction, 0.0);
        EXPECT_EQ(r.truth.realization.realized_outlier_fraction, 0.0);
        EXPECT_FALSE(r.truth.realization.nominal_facing_area_fraction.has_value());
    }
}

// ---------------------------------------------------------------------------
// 2. VIEW_DIRECTION: scan-frame semantics, normalization, facing fraction.

TEST_F(ScanSimulatorTest, ViewDirectionSelectsFacesInTheScanFrame) {
    const TriangleMesh mesh = box();
    const RigidTransform T = motion_transform();
    const double tol = kViewTol;
    const std::vector<std::size_t> scan_frame_faces = {0, 1, 4, 5, 10, 11};
    const std::vector<std::size_t> cad_frame_faces = {2, 3, 4, 5, 8, 9};

    // Preconditions, computed independently of the simulator: the expected
    // face set in the scan frame, the (different) set obtained when the same
    // direction is wrongly read in the CAD frame, and non-grazing margins.
    const Matrix3d R_cad_to_scan = T.inverse().rotation();
    const Vector3d d_hat = kViewDir / kViewDir.stableNorm();
    const std::vector<Vector3d> normals = cube_outward_normals();
    std::vector<std::size_t> pre_scan;
    std::vector<std::size_t> pre_cad;
    for (std::size_t f = 0; f < normals.size(); ++f) {
        const double ds = Vector3d(R_cad_to_scan * normals[f]).dot(d_hat);
        const double dc = normals[f].dot(d_hat);
        ASSERT_GT(std::abs(ds + tol), 0.2) << "face " << f;
        ASSERT_GT(std::abs(dc + tol), 0.04) << "face " << f;
        if (ds < -tol) {
            pre_scan.push_back(f);
        }
        if (dc < -tol) {
            pre_cad.push_back(f);
        }
    }
    ASSERT_EQ(pre_scan, scan_frame_faces);
    ASSERT_EQ(pre_cad, cad_frame_faces);

    const SimulationConfig cfg = make_config(kN, kSeed, T);
    // A scaled direction must give the same result (normalization).
    const ScannerImperfections imp = view_imp(kViewDir, tol);
    const ScannerImperfections imp_scaled = view_imp(7.5 * kViewDir, tol);
    const ScanResult r = run_scan(mesh, cfg, imp);
    const ScanResult scaled = run_scan(mesh, cfg, imp_scaled);
    check_invariants(r, kN, imp);

    std::size_t visible = 0;
    std::size_t differs_from_cad_frame = 0;
    for (std::size_t k = 0; k < kN; ++k) {
        const std::size_t f = r.truth.sample_truth.nominal_cad.face_index[k];
        const bool expect = contains_face(scan_frame_faces, f);
        EXPECT_EQ(r.truth.visible_by_sample[k] == 1, expect)
            << "sample " << k << " face " << f;
        visible += expect ? 1u : 0u;
        differs_from_cad_frame +=
            (expect != contains_face(cad_frame_faces, f)) ? 1u : 0u;
    }
    EXPECT_GT(visible, 0u);
    EXPECT_LT(visible, kN);
    EXPECT_GT(differs_from_cad_frame, 0u) << "frame check would be vacuous";
    EXPECT_EQ(r.truth.realization.visible_count, visible);

    EXPECT_EQ(scaled.truth.visible_by_sample, r.truth.visible_by_sample);
    EXPECT_TRUE(bit_identical(scaled.scan, r.scan));

    // Nominal facing area: +x (250) + -y (400) + -z (1000) of 3300 mm^2 is
    // exactly 1/2. Triangle areas of this fixture are exact in double; the
    // dimensionless bound c*eps covers the sums and the quotient.
    ASSERT_TRUE(r.truth.realization.nominal_facing_area_fraction.has_value());
    EXPECT_NEAR(*r.truth.realization.nominal_facing_area_fraction, 0.5, kDimBound);
}

// ---------------------------------------------------------------------------
// 3. CONE: front-facing is evaluated against the apex-to-sample vector.

// Reference implementation of the contract predicate (SPEC §10.1 step 4),
// evaluated per sample on the scan-frame position and nominal normal.
bool cone_keeps(const Vector3d& p, const Vector3d& n, const VisibilityConfig& v) {
    const Vector3d w = p - v.cone_apex_mm;
    const double wn = w.stableNorm();
    if (wn == 0.0) {
        return false;
    }
    const Vector3d w_hat = w / wn;
    const Vector3d a_hat = v.cone_axis_scan / v.cone_axis_scan.stableNorm();
    const double angle =
        std::atan2(Vector3d(a_hat.cross(w_hat)).norm(), a_hat.dot(w_hat));
    return angle <= v.cone_half_angle_rad && n.dot(w_hat) < -v.grazing_tolerance;
}

VisibilityConfig cone_visibility(const Vector3d& apex, const Vector3d& axis,
                                 double half_angle_rad, double tol) {
    VisibilityConfig v;
    v.mode = VisibilityMode::CONE;
    v.cone_apex_mm = apex;
    v.cone_axis_scan = axis;
    v.cone_half_angle_rad = half_angle_rad;
    v.grazing_tolerance = tol;
    return v;
}

TEST_F(ScanSimulatorTest, ConeFrontFacingUsesApexVectorNotAxis) {
    const TriangleMesh mesh = box();
    // Identity transform: scan frame equals CAD frame, so face geometry is
    // known by inspection. Apex beside the box at (60, 12.5, 5) mm, below the
    // top plane z = 10 mm, looking along (-1, 0, -1).
    //   right face x = 40 (+x normal): viewer is on its outer side -> front;
    //   top face (+z normal): apex_z < 10, so n . w_hat > 0 -> BACK-facing,
    //     although n . a_hat = -0.707 < 0 (an axis-only test would keep it);
    //   every other face is back-facing (viewer on its inner side).
    // Angle from the axis: right face 30.8 to 63.9 degrees, top face at most
    // 63.3 degrees, so all of both faces are inside an 80 degree cone.
    const Vector3d apex(60.0, 12.5, 5.0);
    const Vector3d axis(-1.0, 0.0, -1.0);
    const SimulationConfig cfg = make_config(kN, kSeed, RigidTransform());

    ScannerImperfections wide;
    wide.visibility = cone_visibility(apex, axis, 80.0 * kPi / 180.0, 0.05);
    const ScanResult r = run_scan(mesh, cfg, wide);
    check_invariants(r, kN, wide);

    const Vector3d a_hat = axis / axis.stableNorm();
    std::size_t top_in_cone_axis_front = 0;  // would be kept by an axis-only test
    for (std::size_t k = 0; k < kN; ++k) {
        const std::size_t f = r.truth.sample_truth.nominal_cad.face_index[k];
        const bool expect = (f == 10 || f == 11);
        EXPECT_EQ(r.truth.visible_by_sample[k] == 1, expect) << "sample " << k;
        EXPECT_EQ(r.truth.visible_by_sample[k] == 1,
                  cone_keeps(pre_noise_scan(r, k), nominal_normal_scan(r, k),
                             wide.visibility))
            << "sample " << k;
        if (f == 2 || f == 3) {
            const Vector3d n = nominal_normal_scan(r, k);
            const Vector3d w = pre_noise_scan(r, k) - apex;
            const double ang = std::atan2(Vector3d(a_hat.cross(w / w.stableNorm())).norm(),
                                          a_hat.dot(w / w.stableNorm()));
            if (n.dot(a_hat) < -0.05 && ang <= 80.0 * kPi / 180.0) {
                ++top_in_cone_axis_front;
            }
        }
    }
    EXPECT_GT(top_in_cone_axis_front, 0u) << "axis-only contrast would be vacuous";

    // Narrow cone (45 degrees): some right-face samples are outside the cone.
    ScannerImperfections narrow;
    narrow.visibility = cone_visibility(apex, axis, 45.0 * kPi / 180.0, 0.05);
    const ScanResult rn = run_scan(mesh, cfg, narrow);
    check_invariants(rn, kN, narrow);
    std::size_t front_but_outside = 0;
    std::size_t front_and_inside = 0;
    for (std::size_t k = 0; k < kN; ++k) {
        const std::size_t f = rn.truth.sample_truth.nominal_cad.face_index[k];
        EXPECT_EQ(rn.truth.visible_by_sample[k] == 1,
                  cone_keeps(pre_noise_scan(rn, k), nominal_normal_scan(rn, k),
                             narrow.visibility))
            << "sample " << k;
        if (f == 10 || f == 11) {
            (rn.truth.visible_by_sample[k] == 1 ? front_and_inside : front_but_outside)++;
        } else {
            EXPECT_EQ(rn.truth.visible_by_sample[k], 0) << "sample " << k;
        }
    }
    EXPECT_GT(front_and_inside, 0u);
    EXPECT_GT(front_but_outside, 0u);
}

TEST_F(ScanSimulatorTest, ConeApexCoincidentSampleIsNotVisibleAndNeverNaN) {
    // Two disjoint unit cubes, B shifted by +3 mm in x. The apex is placed
    // exactly on sample k of cube A (taken from the ideal scan of the same
    // configuration, which shares the sampling stream), so w = 0 for that
    // sample. From a point on the surface of convex cube A no face of A is
    // front-facing, and the -x face of cube B (x = 3 mm) is front-facing for
    // every apex with x <= 1 mm. grazing_tolerance 1e-6 separates the
    // coplanar same-face samples (n . w_hat of order eps) from front-facing
    // ones (n . w_hat < -0.5). Half-angle pi keeps the whole scene inside.
    const TriangleMesh mesh = two_cubes(Vector3d(3.0, 0.0, 0.0));
    constexpr std::size_t n = 400;
    const SimulationConfig cfg = make_config(n, kSeed, RigidTransform());
    PointCloud ideal;
    SimulationGroundTruth ideal_truth;
    ASSERT_TRUE(simulate_ideal_scan(mesh, cfg, ideal, ideal_truth).is_ok());
    std::size_t k_apex = n;
    for (std::size_t k = 0; k < n; ++k) {
        if (ideal_truth.nominal_cad.face_index[k] < 12) {
            k_apex = k;
            break;
        }
    }
    ASSERT_LT(k_apex, n);
    const Vector3d apex = ideal.point_mm(k_apex);
    const Vector3d axis = Vector3d(3.5, 0.5, 0.5) - apex;
    ASSERT_GT(axis.stableNorm(), 0.0);

    ScannerImperfections imp;
    imp.visibility = cone_visibility(apex, axis, kPi, 1.0e-6);
    const ScanResult r = run_scan(mesh, cfg, imp);
    check_invariants(r, n, imp);

    EXPECT_EQ(r.truth.visible_by_sample[k_apex], 0);
    std::size_t coincident = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const bool at_apex = bits_equal(ideal.point_mm(k), apex);
        coincident += at_apex ? 1u : 0u;
        if (at_apex) {
            EXPECT_EQ(r.truth.visible_by_sample[k], 0) << "sample " << k;
        }
        const std::size_t f = ideal_truth.nominal_cad.face_index[k];
        EXPECT_EQ(r.truth.visible_by_sample[k] == 1,
                  cone_keeps(pre_noise_scan(r, k), nominal_normal_scan(r, k),
                             imp.visibility))
            << "sample " << k;
        if (f < 12) {
            EXPECT_EQ(r.truth.visible_by_sample[k], 0) << "cube A sample " << k;
        } else if (f == 20 || f == 21) {
            EXPECT_EQ(r.truth.visible_by_sample[k], 1) << "cube B -x sample " << k;
        }
    }
    EXPECT_GE(coincident, 1u);
    EXPECT_GT(r.truth.realization.visible_count, 0u);
    for (std::size_t j = 0; j < r.scan.size(); ++j) {
        EXPECT_TRUE(r.scan.is_finite(j));
    }
}

// ---------------------------------------------------------------------------
// 4. Grazing tolerance: strict inequality and rotation stability.

TEST_F(ScanSimulatorTest, GrazingToleranceIsStrict) {
    // Identity transform and axis-aligned normals make n . d_hat exactly a
    // signed component of d_hat (the other terms are exact zeros), so the
    // boundary value is representable: the -y face has n . d_hat = -d_hat.y
    // exactly. The test computes d_hat with the contract's formula.
    const TriangleMesh mesh = box();
    const Vector3d d(0.3, 0.2, -0.9);
    const Vector3d d_hat = d / d.stableNorm();
    ASSERT_GT(d_hat.y(), 0.0);
    const double boundary = d_hat.y();
    const SimulationConfig cfg = make_config(kN, kSeed, RigidTransform());

    auto face_visibility = [&](double tol) {
        const ScannerImperfections imp = view_imp(d, tol);
        const ScanResult r = run_scan(mesh, cfg, imp);
        check_invariants(r, kN, imp);
        // 1 = all samples of the face kept, 0 = all removed, 2 = mixed/none.
        std::array<int, 12> state;
        std::array<std::size_t, 12> count{};
        std::array<std::size_t, 12> kept{};
        for (std::size_t k = 0; k < kN; ++k) {
            const std::size_t f = r.truth.sample_truth.nominal_cad.face_index[k];
            ++count[f];
            kept[f] += r.truth.visible_by_sample[k];
        }
        for (std::size_t f = 0; f < 12; ++f) {
            state[f] = (count[f] == 0) ? 2 : (kept[f] == count[f] ? 1 : (kept[f] == 0 ? 0 : 2));
        }
        return state;
    };
    auto expect_faces = [&](const std::array<int, 12>& s, int minus_y,
                            const char* label) {
        SCOPED_TRACE(label);
        EXPECT_EQ(s[2], 1);  // +z face: n . d_hat = -0.928
        EXPECT_EQ(s[3], 1);
        EXPECT_EQ(s[8], 1);  // -x face: n . d_hat = -0.309
        EXPECT_EQ(s[9], 1);
        EXPECT_EQ(s[4], minus_y);  // -y face: n . d_hat = -0.206
        EXPECT_EQ(s[5], minus_y);
        for (std::size_t f : {0u, 1u, 6u, 7u, 10u, 11u}) {  // back-facing
            EXPECT_EQ(s[f], 0) << "face " << f;
        }
    };

    // n . d_hat == -tol exactly: removed (strict inequality).
    expect_faces(face_visibility(boundary), 0, "tol == |n.d_hat|");
    // One ulp below: n . d_hat < -tol, kept.
    expect_faces(face_visibility(std::nextafter(boundary, 0.0)), 1, "tol one ulp below");
    // One ulp above: removed.
    expect_faces(face_visibility(std::nextafter(boundary, 1.0)), 0, "tol one ulp above");
}

TEST_F(ScanSimulatorTest, ViewAlongFaceAxisIsStableUnderRotation) {
    // Looking straight down onto the top face in the CAD frame. Side faces
    // are exactly edge-on, so after a rotation n . d_hat is a rounding
    // residual of order eps (checked below), far inside the tolerance 1e-6;
    // with tol > 0 the membership is exactly the top face {2, 3} for both
    // the identity and a rotated scan frame.
    const TriangleMesh mesh = box();
    const double tol = 1.0e-6;
    const RigidTransform T = motion_transform();
    const Vector3d d_scan = T.inverse().rotation() * Vector3d(0.0, 0.0, -1.0);

    const Matrix3d R_cad_to_scan = T.inverse().rotation();
    const std::vector<Vector3d> normals = cube_outward_normals();
    for (std::size_t f = 0; f < normals.size(); ++f) {
        const double dot = Vector3d(R_cad_to_scan * normals[f]).dot(d_scan / d_scan.stableNorm());
        if (f == 2 || f == 3) {
            ASSERT_LT(dot, -0.99);
        } else if (f == 0 || f == 1) {
            ASSERT_GT(dot, 0.99);
        } else {
            ASSERT_LT(std::abs(dot), kDimBound) << "face " << f;  // edge-on
        }
    }

    const ScannerImperfections imp_rot = view_imp(d_scan, tol);
    const ScannerImperfections imp_id = view_imp(Vector3d(0.0, 0.0, -1.0), tol);
    const ScanResult rot = run_scan(mesh, make_config(kN, kSeed, T), imp_rot);
    const ScanResult id =
        run_scan(mesh, make_config(kN, kSeed, RigidTransform()), imp_id);
    check_invariants(rot, kN, imp_rot);
    for (std::size_t k = 0; k < kN; ++k) {
        const std::size_t f = rot.truth.sample_truth.nominal_cad.face_index[k];
        EXPECT_EQ(rot.truth.visible_by_sample[k] == 1, f == 2 || f == 3) << "sample " << k;
    }
    EXPECT_EQ(rot.truth.visible_by_sample, id.truth.visible_by_sample);
}

// ---------------------------------------------------------------------------
// 5. Realized coverage: count invariants and agreement with the exact area
// fraction.

TEST_F(ScanSimulatorTest, VisibleCountFractionAgreesWithNominalFacingArea) {
    // Fixture: box 40x25x10 mm, motion transform, view direction kViewDir with
    // tolerance kViewTol, N = 20000, sampling seed 4242 (area-weighted
    // sampling). The facing area fraction is exactly 1/2, so the visible count
    // is Binomial(N, 1/2): standard error sqrt(p (1 - p) / N) = 3.54e-3, bound
    // 5 SE = 1.77e-2.
    constexpr std::size_t n = 20000;
    const ScannerImperfections imp = view_imp(kViewDir, kViewTol);
    const ScanResult r =
        run_scan(box(), make_config(n, kSeed, motion_transform()), imp);
    check_invariants(r, n, imp);

    const auto& re = r.truth.realization;
    ASSERT_TRUE(re.nominal_facing_area_fraction.has_value());
    const double se = std::sqrt(0.25 / static_cast<double>(n));
    const double observed =
        std::abs(re.visible_fraction_by_count - *re.nominal_facing_area_fraction);
    std::cout << "[residual] count_vs_area_fraction = " << observed << " (bound "
              << 5.0 * se << ")\n";
    // Observed residual: 2.55e-3 against the 1.77e-2 bound (0.14 of the bound), safety factor 6.9.
    EXPECT_LE(observed, 5.0 * se);
    EXPECT_EQ(re.sample_count, re.visible_count + re.removed_by_visibility);
    EXPECT_EQ(r.scan.size(), re.visible_count);  // no outliers in this run
}

// ---------------------------------------------------------------------------
// 6. Source-index validity and scan-frame reconstruction.

TEST_F(ScanSimulatorTest, ScanPointsMapBackToSamplesAndNoiseIsRecorded) {
    // Fixture: box, motion transform, top-face Gaussian bump, view direction
    // kViewDir (removes about half of the samples, so scan and sample index
    // spaces differ), sampling seed 4242, N = 2000, noise sigma 0.05 mm.
    // sigma = 0 case: scan point equals T_cad_to_scan(defected) exactly.
    // sigma > 0 case: realized_noise_mm is by definition post - pre, compared
    // exactly with the same subtraction; pre + noise reconstructs the scan
    // point to within one rounding of a value below 100 mm: bound
    // c*eps*s = kLenBound (expected residual about one ulp(40 mm) = 7e-15 mm).
    const TriangleMesh mesh = box();
    const SimulationConfig cfg = make_config(kN, kSeed, motion_transform(), {top_bump()});

    ScannerImperfections quiet = view_imp(kViewDir, kViewTol);
    const ScanResult r0 = run_scan(mesh, cfg, quiet);
    check_invariants(r0, kN, quiet);
    ASSERT_LT(r0.truth.realization.visible_count, kN);
    ASSERT_GT(r0.truth.realization.visible_count, 0u);
    for (std::size_t j = 0; j < r0.scan.size(); ++j) {
        const std::size_t src = *r0.truth.scan_points[j].source_sample_index;
        EXPECT_TRUE(bits_equal(r0.scan.point_mm(j), pre_noise_scan(r0, src)));
        EXPECT_TRUE(bits_equal(*r0.truth.scan_points[j].realized_noise_mm,
                               Vector3d::Zero()));
    }

    ScannerImperfections noisy = quiet;
    noisy.noise_sigma_mm = 0.05;
    noisy.noise_seed = 2024;
    const ScanResult r = run_scan(mesh, cfg, noisy);
    check_invariants(r, kN, noisy);
    // Same retained set and order as the noise-free run: noise does not
    // affect visibility.
    EXPECT_EQ(r.truth.visible_by_sample, r0.truth.visible_by_sample);

    double worst = 0.0;
    for (std::size_t j = 0; j < r.scan.size(); ++j) {
        const std::size_t src = *r.truth.scan_points[j].source_sample_index;
        EXPECT_EQ(src, *r0.truth.scan_points[j].source_sample_index);
        const Vector3d pre = pre_noise_scan(r, src);
        const Vector3d noise = *r.truth.scan_points[j].realized_noise_mm;
        EXPECT_TRUE(bits_equal(noise, r.scan.point_mm(j) - pre));
        worst = std::max(worst,
                         (r.scan.point_mm(j) - (pre + noise)).cwiseAbs().maxCoeff());
    }
    std::cout << "[residual] scan_minus_pre_plus_noise_mm = " << worst
              << " (bound " << kLenBound << ")\n";
    // Observed residual: 0 (exact; bound 2.22e-12), safety factor: not applicable (exact equality).
    EXPECT_LE(worst, kLenBound);
}

// ---------------------------------------------------------------------------
// 7. Gaussian noise.

TEST_F(ScanSimulatorTest, GaussianNoiseMomentsAndCrossAxisCovariance) {
    // Fixture: box, motion transform, no visibility, N = 20000 inliers,
    // sigma = 0.05 mm, noise seed 1234, sampling seed 4242. realized_noise_mm
    // = post - pre equals the drawn Gaussian up to one rounding (< 1e-14 mm),
    // negligible against the bounds below. With n = 20000 per axis:
    //   mean         SE = sigma / sqrt(n)            = 3.54e-4 mm
    //   variance     SE = sigma^2 sqrt(2 / (n - 1))  = 2.50e-5 mm^2
    //   covariance   SE = sigma^2 / sqrt(n)          = 1.77e-5 mm^2
    // Bounds are 5 SE. Three means, three variances and three covariances.
    constexpr std::size_t n = 20000;
    constexpr double sigma = 0.05;
    ScannerImperfections imp;
    imp.noise_sigma_mm = sigma;
    imp.noise_seed = 1234;
    const ScanResult r = run_scan(box(), make_config(n, kSeed, motion_transform()), imp);
    check_invariants(r, n, imp);
    ASSERT_EQ(r.truth.scan_points.size(), n);

    std::array<std::vector<double>, 3> v;
    for (auto& a : v) {
        a.reserve(n);
    }
    for (const auto& sp : r.truth.scan_points) {
        for (int a = 0; a < 3; ++a) {
            v[static_cast<std::size_t>(a)].push_back((*sp.realized_noise_mm)[a]);
        }
    }
    const double dn = static_cast<double>(n);
    std::array<double, 3> mean{};
    for (std::size_t a = 0; a < 3; ++a) {
        double s = 0.0;
        for (const double x : v[a]) {
            s += x;
        }
        mean[a] = s / dn;
    }
    auto cov = [&](std::size_t a, std::size_t b) {
        double s = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            s += (v[a][k] - mean[a]) * (v[b][k] - mean[b]);
        }
        return s / (dn - 1.0);
    };

    const double mean_bound = 5.0 * sigma / std::sqrt(dn);
    const double var_bound = 5.0 * sigma * sigma * std::sqrt(2.0 / (dn - 1.0));
    const double cov_bound = 5.0 * sigma * sigma / std::sqrt(dn);
    // Observed residuals: mean max 3.44e-4 (bound 1.77e-3, factor 5.1); variance max 7.14e-5 (bound 1.25e-4, factor 1.75); covariance max 1.68e-5 (bound 8.84e-5, factor 5.3).
    for (std::size_t a = 0; a < 3; ++a) {
        EXPECT_LE(std::abs(mean[a]), mean_bound) << "axis " << a;
        EXPECT_LE(std::abs(cov(a, a) - sigma * sigma), var_bound) << "axis " << a;
        std::cout << "[residual] noise axis " << a << " mean = " << mean[a]
                  << " (bound " << mean_bound << "), var - sigma^2 = "
                  << cov(a, a) - sigma * sigma << " (bound " << var_bound << ")\n";
    }
    const std::array<std::pair<std::size_t, std::size_t>, 3> pairs = {
        {{0, 1}, {0, 2}, {1, 2}}};
    for (const auto& pr : pairs) {
        const double c = cov(pr.first, pr.second);
        std::cout << "[residual] noise cov(" << pr.first << "," << pr.second
                  << ") = " << c << " (bound " << cov_bound << ")\n";
        EXPECT_LE(std::abs(c), cov_bound) << pr.first << "," << pr.second;
    }
}

TEST_F(ScanSimulatorTest, ZeroNoiseIsExactAndSeedIndependent) {
    const TriangleMesh mesh = box();
    const SimulationConfig cfg = make_config(kN, kSeed, motion_transform(), {top_bump()});
    ScannerImperfections a;
    a.noise_seed = 1;
    ScannerImperfections b;
    b.noise_seed = 987654321;
    const ScanResult ra = run_scan(mesh, cfg, a);
    const ScanResult rb = run_scan(mesh, cfg, b);
    EXPECT_TRUE(bit_identical(ra.scan, rb.scan));
    for (std::size_t k = 0; k < kN; ++k) {
        EXPECT_TRUE(bits_equal(ra.scan.point_mm(k), pre_noise_scan(ra, k)));
        EXPECT_TRUE(bits_equal(*ra.truth.scan_points[k].realized_noise_mm,
                               Vector3d::Zero()));
    }
}

TEST_F(ScanSimulatorTest, NoiseSeedControlsOnlyTheNoise) {
    const TriangleMesh mesh = box();
    const SimulationConfig cfg = make_config(kN, kSeed, motion_transform(), {top_bump()});
    ScannerImperfections imp = view_imp(kViewDir, kViewTol);
    imp.noise_sigma_mm = 0.05;
    imp.noise_seed = 11;
    const ScanResult a = run_scan(mesh, cfg, imp);
    const ScanResult b = run_scan(mesh, cfg, imp);
    EXPECT_TRUE(bit_identical(a.scan, b.scan));  // 0 difference (SPEC §15.1)
    ASSERT_EQ(a.truth.scan_points.size(), b.truth.scan_points.size());
    for (std::size_t j = 0; j < a.truth.scan_points.size(); ++j) {
        EXPECT_TRUE(bits_equal(*a.truth.scan_points[j].realized_noise_mm,
                               *b.truth.scan_points[j].realized_noise_mm));
    }

    imp.noise_seed = 12;
    const ScanResult c = run_scan(mesh, cfg, imp);
    EXPECT_FALSE(bit_identical(a.scan, c.scan));
    std::size_t differing = 0;
    for (std::size_t j = 0; j < a.truth.scan_points.size(); ++j) {
        differing += bits_equal(*a.truth.scan_points[j].realized_noise_mm,
                                *c.truth.scan_points[j].realized_noise_mm)
                         ? 0u
                         : 1u;
    }
    EXPECT_GT(differing, a.truth.scan_points.size() / 2);
    // Sample-indexed truth and visibility do not depend on the noise seed.
    expect_same_sample_truth(a.truth.sample_truth, c.truth.sample_truth);
    EXPECT_EQ(a.truth.visible_by_sample, c.truth.visible_by_sample);
}

// ---------------------------------------------------------------------------
// 8. Outliers.

std::size_t round_half_up(double x) {
    const double fl = std::floor(x);
    return static_cast<std::size_t>(fl) + ((x - fl) >= 0.5 ? 1u : 0u);
}

void expect_outliers_in_inlier_box(const ScanResult& r) {
    const std::size_t n_in = r.truth.realization.visible_count;
    ASSERT_GT(n_in, 0u);
    Vector3d lo = r.scan.point_mm(0);
    Vector3d hi = lo;
    for (std::size_t j = 1; j < n_in; ++j) {
        lo = lo.cwiseMin(r.scan.point_mm(j));
        hi = hi.cwiseMax(r.scan.point_mm(j));
    }
    for (std::size_t j = n_in; j < r.scan.size(); ++j) {
        const Vector3d p = r.scan.point_mm(j);
        for (int a = 0; a < 3; ++a) {
            EXPECT_GE(p[a], lo[a]) << "outlier " << j << " axis " << a;
            EXPECT_LE(p[a], hi[a]) << "outlier " << j << " axis " << a;
        }
    }
}

TEST_F(ScanSimulatorTest, OutlierCountRoundsHalfUpAndOutliersStayInInlierBox) {
    struct Case {
        std::size_t n_in;
        double f;
        std::size_t expected;
    };
    // x = f n_in / (1 - f): 100; 33.33; exactly 0.5 in double arithmetic
    // (round half up gives 1, half-to-even would give 0); 0.101 (no
    // outliers); 111.1. The half case is verified below before use.
    const Case cases[] = {{100, 0.5, 100}, {100, 0.25, 33}, {2, 0.2, 1},
                          {10, 0.01, 0},   {1000, 0.1, 111}};
    const TriangleMesh mesh = box();
    for (const Case& c : cases) {
        SCOPED_TRACE("n_in " + std::to_string(c.n_in) + " f " + std::to_string(c.f));
        const double x = (c.f * static_cast<double>(c.n_in)) / (1.0 - c.f);
        ASSERT_EQ(round_half_up(x), c.expected);
        if (c.n_in == 2) {
            ASSERT_EQ(x, 0.5);
        }
        const SimulationConfig cfg = make_config(c.n_in, kSeed, motion_transform());
        ScannerImperfections base;
        base.noise_sigma_mm = 0.05;
        base.noise_seed = 31;
        ScannerImperfections imp = base;
        imp.outlier_fraction = c.f;
        imp.outlier_seed = 32;

        const ScanResult r = run_scan(mesh, cfg, imp);
        const ScanResult clean = run_scan(mesh, cfg, base);
        check_invariants(r, c.n_in, imp);
        EXPECT_EQ(r.truth.realization.outlier_count, c.expected);
        EXPECT_EQ(r.truth.realization.visible_count, c.n_in);
        EXPECT_EQ(r.truth.realization.requested_outlier_fraction, c.f);
        EXPECT_EQ(r.scan.size(), c.n_in + c.expected);
        EXPECT_EQ(r.truth.realization.realized_outlier_fraction,
                  static_cast<double>(c.expected) /
                      static_cast<double>(c.n_in + c.expected));
        if (c.expected == 0) {
            EXPECT_EQ(r.truth.realization.realized_outlier_fraction, 0.0);
        }

        // Appended after unchanged inliers (same run with f = 0).
        ASSERT_EQ(clean.scan.size(), c.n_in);
        for (std::size_t j = 0; j < c.n_in; ++j) {
            EXPECT_TRUE(bits_equal(r.scan.point_mm(j), clean.scan.point_mm(j)));
            EXPECT_TRUE(bits_equal(*r.truth.scan_points[j].realized_noise_mm,
                                   *clean.truth.scan_points[j].realized_noise_mm));
            EXPECT_EQ(*r.truth.scan_points[j].source_sample_index, j);
        }
        expect_outliers_in_inlier_box(r);

        // Same seed reproduces bitwise; another outlier seed moves only the
        // outliers.
        const ScanResult again = run_scan(mesh, cfg, imp);
        EXPECT_TRUE(bit_identical(again.scan, r.scan));
        if (c.expected >= 30) {
            ScannerImperfections other = imp;
            other.outlier_seed = 33;
            const ScanResult ro = run_scan(mesh, cfg, other);
            EXPECT_FALSE(bit_identical(ro.scan, r.scan));
            for (std::size_t j = 0; j < c.n_in; ++j) {
                EXPECT_TRUE(bits_equal(ro.scan.point_mm(j), r.scan.point_mm(j)));
            }
            expect_outliers_in_inlier_box(ro);
        }
    }
}

TEST_F(ScanSimulatorTest, OutliersOnDegenerateAxisStayConstant) {
    // Planar fixture: a 40 x 25 mm rectangle in z = 0, identity transform,
    // no noise. The inlier z range is a single value, so a degenerate-axis
    // outlier coordinate equals that value exactly (no margin is added).
    const TriangleMesh plate = make_mesh(
        {Vector3d(0, 0, 0), Vector3d(40, 0, 0), Vector3d(40, 25, 0), Vector3d(0, 25, 0)},
        {{0, 1, 2}, {0, 2, 3}});
    constexpr std::size_t n = 200;
    ScannerImperfections imp;
    imp.outlier_fraction = 0.25;  // 0.25 * 200 / 0.75 = 66.67 -> 67
    imp.outlier_seed = 5;
    const ScanResult r = run_scan(plate, make_config(n, kSeed, RigidTransform()), imp);
    check_invariants(r, n, imp);
    ASSERT_EQ(r.truth.realization.outlier_count, 67u);
    const std::uint64_t z_bits = bits_of(r.scan.point_mm(0).z());
    for (std::size_t j = 1; j < n; ++j) {
        ASSERT_EQ(bits_of(r.scan.point_mm(j).z()), z_bits) << "precondition";
    }
    for (std::size_t j = n; j < r.scan.size(); ++j) {
        EXPECT_EQ(bits_of(r.scan.point_mm(j).z()), z_bits) << "outlier " << j;
    }
    expect_outliers_in_inlier_box(r);
    // The non-degenerate axes are actually spread.
    double min_x = 1e300;
    double max_x = -1e300;
    for (std::size_t j = n; j < r.scan.size(); ++j) {
        min_x = std::min(min_x, r.scan.point_mm(j).x());
        max_x = std::max(max_x, r.scan.point_mm(j).x());
    }
    EXPECT_GT(max_x - min_x, 10.0);
}

// ---------------------------------------------------------------------------
// 9. Preservation of sample-indexed ground truth.

TEST_F(ScanSimulatorTest, ImperfectionsDoNotChangeSampleTruthAndHiddenDefectsAreRecorded) {
    const TriangleMesh mesh = box();
    const SimulationConfig cfg = make_config(kN, kSeed, motion_transform(), {top_bump()});
    // Baseline: all disabled. The defect displaces samples of the top face.
    const ScannerImperfections off;
    const ScanResult base = run_scan(mesh, cfg, off);
    const auto& base_disp = base.truth.sample_truth.defected.displacement_mm;
    const std::size_t displaced = static_cast<std::size_t>(std::count_if(
        base_disp.begin(), base_disp.end(), [](double d) { return d != 0.0; }));
    ASSERT_GT(displaced, 20u);

    // Hide the top face: looking along +z (n_top . d = +1, back-facing); the
    // bottom face (-1) stays visible; side faces are edge-on (0) and removed.
    // Scan frame equals CAD frame for the identity transform below.
    const SimulationConfig cfg_id =
        make_config(kN, kSeed, RigidTransform(), {top_bump()});
    const ScanResult base_id = run_scan(mesh, cfg_id, off);
    ScannerImperfections on = view_imp(Vector3d(0.0, 0.0, 1.0), 0.1);
    on.noise_sigma_mm = 0.05;
    on.noise_seed = 9;
    on.outlier_fraction = 0.1;
    on.outlier_seed = 10;
    const ScanResult r = run_scan(mesh, cfg_id, on);
    check_invariants(r, kN, on);

    expect_same_sample_truth(r.truth.sample_truth, base_id.truth.sample_truth);
    std::size_t hidden_displaced = 0;
    for (std::size_t k = 0; k < kN; ++k) {
        const double disp = r.truth.sample_truth.defected.displacement_mm[k];
        if (disp != 0.0) {
            ++hidden_displaced;
            EXPECT_EQ(r.truth.visible_by_sample[k], 0) << "displaced sample " << k;
            // The sample-indexed defect record remains.
            EXPECT_FALSE(r.truth.sample_truth.defected.defect_id[k].empty());
            EXPECT_EQ(disp, base_id.truth.sample_truth.defected.displacement_mm[k]);
        }
    }
    EXPECT_GT(hidden_displaced, 20u);
    EXPECT_LT(r.truth.realization.visible_count, kN);
    EXPECT_GT(r.truth.realization.visible_count, 0u);
    // Removed from the scan: no scan point maps back to a displaced sample.
    for (std::size_t j = 0; j < r.truth.realization.visible_count; ++j) {
        const std::size_t src = *r.truth.scan_points[j].source_sample_index;
        EXPECT_EQ(r.truth.sample_truth.defected.displacement_mm[src], 0.0);
    }

    // A noise-only and an outlier-only run also leave sample truth untouched.
    ScannerImperfections noise_only;
    noise_only.noise_sigma_mm = 0.1;
    noise_only.noise_seed = 3;
    expect_same_sample_truth(run_scan(mesh, cfg, noise_only).truth.sample_truth,
                             base.truth.sample_truth);
    ScannerImperfections outlier_only;
    outlier_only.outlier_fraction = 0.3;
    outlier_only.outlier_seed = 4;
    expect_same_sample_truth(run_scan(mesh, cfg, outlier_only).truth.sample_truth,
                             base.truth.sample_truth);
}

// ---------------------------------------------------------------------------
// 10. Invalid configurations leave the outputs unchanged.

void expect_scan_unchanged(const ScanResult& after, const ScanResult& before) {
    EXPECT_TRUE(bit_identical(after.scan, before.scan));
    expect_same_sample_truth(after.truth.sample_truth, before.truth.sample_truth);
    EXPECT_EQ(after.truth.visible_by_sample, before.truth.visible_by_sample);
    ASSERT_EQ(after.truth.scan_points.size(), before.truth.scan_points.size());
    for (std::size_t j = 0; j < after.truth.scan_points.size(); ++j) {
        const auto& a = after.truth.scan_points[j];
        const auto& b = before.truth.scan_points[j];
        EXPECT_TRUE(a.role == b.role);
        EXPECT_EQ(a.source_sample_index, b.source_sample_index);
        EXPECT_EQ(a.realized_noise_mm.has_value(), b.realized_noise_mm.has_value());
        if (a.realized_noise_mm.has_value() && b.realized_noise_mm.has_value()) {
            EXPECT_TRUE(bits_equal(*a.realized_noise_mm, *b.realized_noise_mm));
        }
    }
    const auto& ra = after.truth.realization;
    const auto& rb = before.truth.realization;
    EXPECT_EQ(ra.sample_count, rb.sample_count);
    EXPECT_EQ(ra.visible_count, rb.visible_count);
    EXPECT_EQ(ra.removed_by_visibility, rb.removed_by_visibility);
    EXPECT_EQ(ra.outlier_count, rb.outlier_count);
    EXPECT_EQ(ra.nominal_facing_area_fraction, rb.nominal_facing_area_fraction);
    EXPECT_EQ(ra.requested_outlier_fraction, rb.requested_outlier_fraction);
    EXPECT_EQ(ra.realized_outlier_fraction, rb.realized_outlier_fraction);
    EXPECT_EQ(after.truth.imperfections.noise_sigma_mm,
              before.truth.imperfections.noise_sigma_mm);
    EXPECT_EQ(after.truth.imperfections.noise_seed, before.truth.imperfections.noise_seed);
    EXPECT_EQ(after.truth.imperfections.outlier_fraction,
              before.truth.imperfections.outlier_fraction);
    EXPECT_EQ(after.truth.imperfections.outlier_seed,
              before.truth.imperfections.outlier_seed);
}

ScanResult scan_sentinel() {
    ScannerImperfections imp = view_imp(kViewDir, kViewTol);
    imp.noise_sigma_mm = 0.01;
    imp.noise_seed = 5;
    imp.outlier_fraction = 0.2;
    imp.outlier_seed = 6;
    return run_scan(box(), make_config(50, 99, RigidTransform()), imp);
}

TEST_F(ScanSimulatorTest, InvalidImperfectionsFailWithoutChangingOutputs) {
    const TriangleMesh mesh = box();
    const SimulationConfig cfg = make_config(100, kSeed, RigidTransform());

    ScannerImperfections valid_view = view_imp(kViewDir, kViewTol);
    ScannerImperfections valid_cone;
    valid_cone.visibility =
        cone_visibility(Vector3d(60.0, 12.5, 5.0), Vector3d(-1.0, 0.0, -1.0), 1.4, 0.05);

    // Every case starts from a configuration that is accepted, so a failure
    // is attributable to the single modified field.
    {
        ScanResult ok;
        ASSERT_TRUE(simulate_scan(mesh, cfg, valid_view, ok.scan, ok.truth).is_ok());
        ASSERT_TRUE(simulate_scan(mesh, cfg, valid_cone, ok.scan, ok.truth).is_ok());
    }

    std::vector<std::pair<std::string, ScannerImperfections>> bad;
    auto add = [&](const std::string& name, ScannerImperfections imp) {
        bad.emplace_back(name, std::move(imp));
    };
    auto with = [](ScannerImperfections base, auto&& f) {
        f(base);
        return base;
    };

    add("sigma NaN", with(ScannerImperfections(), [](auto& i) { i.noise_sigma_mm = kNaN; }));
    add("sigma inf", with(ScannerImperfections(), [](auto& i) { i.noise_sigma_mm = kInf; }));
    add("sigma negative", with(ScannerImperfections(), [](auto& i) { i.noise_sigma_mm = -0.1; }));
    add("sigma overflows coordinates",
        with(ScannerImperfections(), [](auto& i) { i.noise_sigma_mm = 1.0e308; }));
    for (const double f : {1.0, -0.1, 1.5, kNaN, kInf}) {
        add("fraction " + std::to_string(f),
            with(ScannerImperfections(), [f](auto& i) { i.outlier_fraction = f; }));
    }
    // x = f n / (1 - f) is about 9e17 for n = 100, above 2^53.
    add("fraction near 1 (unrepresentable count)",
        with(ScannerImperfections(),
             [](auto& i) { i.outlier_fraction = std::nextafter(1.0, 0.0); }));

    for (const double g : {kNaN, -0.01, 1.0, 1.5, kInf}) {
        add("view grazing " + std::to_string(g),
            with(valid_view, [g](auto& i) { i.visibility.grazing_tolerance = g; }));
    }
    add("view direction zero",
        with(valid_view, [](auto& i) { i.visibility.view_direction_scan = Vector3d::Zero(); }));
    add("view direction NaN", with(valid_view, [](auto& i) {
            i.visibility.view_direction_scan = Vector3d(0.0, kNaN, 1.0);
        }));
    add("view direction inf", with(valid_view, [](auto& i) {
            i.visibility.view_direction_scan = Vector3d(kInf, 0.0, 1.0);
        }));
    add("invalid enum value",
        with(valid_view, [](auto& i) { i.visibility.mode = static_cast<VisibilityMode>(99); }));
    add("view everything invisible",
        with(valid_view, [](auto& i) { i.visibility.grazing_tolerance = 0.99; }));

    add("cone grazing NaN",
        with(valid_cone, [](auto& i) { i.visibility.grazing_tolerance = kNaN; }));
    add("cone axis zero",
        with(valid_cone, [](auto& i) { i.visibility.cone_axis_scan = Vector3d::Zero(); }));
    add("cone axis NaN", with(valid_cone, [](auto& i) {
            i.visibility.cone_axis_scan = Vector3d(kNaN, 0.0, -1.0);
        }));
    add("cone apex NaN", with(valid_cone, [](auto& i) {
            i.visibility.cone_apex_mm = Vector3d(0.0, kNaN, 0.0);
        }));
    add("cone apex inf", with(valid_cone, [](auto& i) {
            i.visibility.cone_apex_mm = Vector3d(kInf, 0.0, 0.0);
        }));
    for (const double h : {0.0, -0.5, kPi + 0.1, kNaN, kInf}) {
        add("cone half angle " + std::to_string(h),
            with(valid_cone, [h](auto& i) { i.visibility.cone_half_angle_rad = h; }));
    }
    // Narrow cone pointing away from the box: nothing is inside.
    add("cone everything invisible", with(valid_cone, [](auto& i) {
            i.visibility.cone_axis_scan = Vector3d(1.0, 0.0, 0.0);
            i.visibility.cone_half_angle_rad = 0.1;
        }));

    for (const auto& entry : bad) {
        SCOPED_TRACE(entry.first);
        ScanResult r = scan_sentinel();
        const ScanResult before = scan_sentinel();
        const Status st = simulate_scan(mesh, cfg, entry.second, r.scan, r.truth);
        EXPECT_FALSE(st.is_ok());
        expect_scan_unchanged(r, before);
        if (entry.first.find("everything invisible") != std::string::npos) {
            std::string msg = st.message();
            std::transform(msg.begin(), msg.end(), msg.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            EXPECT_NE(msg.find("visib"), std::string::npos) << st.message();
        }
    }
}

// ---------------------------------------------------------------------------
// 11. All imperfections together, with a defect.

TEST_F(ScanSimulatorTest, CompleteSimulationWithVisibilityNoiseOutliersAndDefect) {
    // Fixture: box, motion transform, top-face bump, sigma 0.05 mm, f = 0.1.
    // The CAD-frame viewing direction (0.2, 0.1, -1) is mapped into the scan
    // frame; the top face (n . d_hat = -0.97), the -x face (-0.19) and the -y
    // face (-0.097) are front-facing with margins above 0.04 to the tolerance,
    // so the bump region stays visible.
    const TriangleMesh mesh = box();
    const RigidTransform T = motion_transform();
    const SimulationConfig cfg = make_config(kN, kSeed, T, {top_bump()});
    const Vector3d d_scan = T.inverse().rotation() * Vector3d(0.2, 0.1, -1.0);
    ScannerImperfections imp = view_imp(d_scan, kViewTol);
    imp.noise_sigma_mm = 0.05;
    imp.noise_seed = 101;
    imp.outlier_fraction = 0.1;
    imp.outlier_seed = 102;
    const ScanResult r = run_scan(mesh, cfg, imp);
    check_invariants(r, kN, imp);

    const auto& re = r.truth.realization;
    EXPECT_GT(re.visible_count, 0u);
    EXPECT_LT(re.visible_count, kN);
    ASSERT_TRUE(re.nominal_facing_area_fraction.has_value());
    EXPECT_GE(*re.nominal_facing_area_fraction, 0.0);
    EXPECT_LE(*re.nominal_facing_area_fraction, 1.0);
    // x = 0.1 n / 0.9 rounded half up.
    EXPECT_EQ(re.outlier_count,
              round_half_up((0.1 * static_cast<double>(re.visible_count)) / (1.0 - 0.1)));
    EXPECT_GT(re.outlier_count, 0u);
    expect_outliers_in_inlier_box(r);

    // Visible displaced samples exist and keep their defect records.
    std::size_t visible_displaced = 0;
    for (std::size_t j = 0; j < re.visible_count; ++j) {
        const std::size_t src = *r.truth.scan_points[j].source_sample_index;
        if (r.truth.sample_truth.defected.displacement_mm[src] != 0.0) {
            ++visible_displaced;
            EXPECT_FALSE(r.truth.sample_truth.defected.defect_id[src].empty());
        }
        EXPECT_TRUE(r.truth.realization.sample_count == kN);
    }
    EXPECT_GT(visible_displaced, 0u);
    for (std::size_t j = 0; j < r.scan.size(); ++j) {
        EXPECT_TRUE(r.scan.point_mm(j).allFinite());
    }
    const Eigen::Matrix4d prod = r.truth.sample_truth.T_scan_to_cad_true.homogeneous() *
                                 r.truth.sample_truth.T_cad_to_scan_true.homogeneous();
    const double rot_dev =
        (prod.topLeftCorner<3, 3>() - Matrix3d::Identity()).cwiseAbs().maxCoeff();
    const double trans_dev = prod.topRightCorner<3, 1>().cwiseAbs().maxCoeff();
    EXPECT_LE(rot_dev, kDimBound);
    EXPECT_LE(trans_dev, kLenBound);
}

}  // namespace
