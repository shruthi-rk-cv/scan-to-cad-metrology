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

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "cad/surface_sampling.hpp"
#include "core/rigid_transform.hpp"
#include "sim/scan_simulator.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SimulationConfig;
using scan_to_cad::SimulationGroundTruth;
using scan_to_cad::Status;
using scan_to_cad::simulate_ideal_scan;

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

}  // namespace
