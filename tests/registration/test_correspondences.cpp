// Unit tests for scan_to_cad::registration::build_correspondences
// (SPEC §8.1, §8.2, §11.2, §15.1).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s       = maximum coordinate magnitude (mm) over the fixture, computed
//             from the fixture, not assumed.
//
// Exact fixtures. The threshold, count, duplicate-target, rmse and
// diagnostics fixtures use coordinates that are multiples of 0.25 mm with
// small magnitude, so every difference, square and sum is exactly
// representable. Counts, indices and squared distances are asserted with
// exact equality. The hand-computed rmse (four accepted pairs of d2 = 0.25
// mm^2, sum 1 mm^2, rmse 0.5 mm) and fitness (4/5) are compared with the
// relative bound c * eps * |value|.
//
// Kabsch integration fixture (noise-free). Target: 5 x 4 x 3 lattice, spacing
// 10 mm, centred on the origin, shuffled with SeededRng (std::mt19937_64,
// fixed seed). The source is the target moved by a known rigid motion
// (rotation 0.02 rad, translation of about 0.5 mm), so every moved point lies
// less than 2 mm from its own lattice point and more than 8 mm from any
// other; the nearest-neighbour pairing therefore recovers the identity
// pairing, which is asserted. Kabsch then recovers the inverse motion. The
// bounds follow test_kabsch.cpp with s the maximum coordinate magnitude over
// source, target and translations:
//     lambda = covariance eigenvalues of the centred source (analytic for the
//              lattice: 200, 125, 200/3 mm^2; verified with Eigen)
//     k       = s^2 / (lambda2 - lambda3)                          [1]
//     B_angle = c * eps * (1 + k)                                  [rad]
//     B_t     = c * eps * s + B_angle * |c_s|                      [mm]
//     fit     : |R_est p_i + t_est - q_i| <= B_angle * max|p_i| + B_t   [mm]
// The geodesic angle is atan2(|vee(skew(A^T B))|, (tr(A^T B) - 1) / 2).
//
// Safety factor. Bounds are stated before measurement and are not tuned to
// observed values. c = 100 is the SPEC §15.1 multiplier; the (1 + k) term is
// the conservative constant of test_kabsch.cpp. Observed residuals are printed
// as "[residual]" lines for review (observed values: see test output); no
// assertion uses them as a tolerance. tau_rel, tau_abs, the scale, the
// rotation tolerance, max_distance_mm and min_correspondences are test
// inputs, not SPEC constants, and are unrelated to the numerical bounds.
//
// Determinism. Only SeededRng with a fixed seed is used; no
// std::random_device. No sim headers are used.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>

#include "adapters/nearest_neighbor_index.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/kabsch.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using scan_to_cad::NearestNeighborIndex;
using scan_to_cad::NearestNeighborOutcome;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;
using scan_to_cad::registration::build_correspondences;
using scan_to_cad::registration::Correspondence;
using scan_to_cad::registration::CorrespondenceDiagnostics;
using scan_to_cad::registration::CorrespondenceOutcome;
using scan_to_cad::registration::CorrespondenceParameters;
using scan_to_cad::registration::CorrespondenceSet;
using scan_to_cad::registration::estimate_rigid_kabsch;
using scan_to_cad::registration::KabschDiagnostics;
using scan_to_cad::registration::KabschOutcome;
using scan_to_cad::registration::KabschParameters;

using Points = std::vector<Vector3d>;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr std::uint64_t kSeed = 20240612u;  // fixed fixture seed

void report(const std::string& name, double residual, double bound) {
    std::cout << "[residual] " << name << " = " << residual << " (bound "
              << bound << ")\n";
}

PointCloud make_cloud(const Points& pts) {
    PointCloud cloud;
    const Status st = PointCloud::from_points(pts, cloud);
    EXPECT_TRUE(st.is_ok());
    return cloud;
}

void build_index(const Points& pts, NearestNeighborIndex& index) {
    const PointCloud cloud = make_cloud(pts);
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    const Status st = NearestNeighborIndex::build(cloud, index, outcome);
    ASSERT_TRUE(st.is_ok());
    ASSERT_EQ(outcome, NearestNeighborOutcome::Success);
}

CorrespondenceParameters params(double max_mm, std::size_t min_corr) {
    CorrespondenceParameters p;
    p.max_distance_mm = max_mm;
    p.min_correspondences = min_corr;
    return p;
}

// Content that a failing call must leave untouched.
CorrespondenceSet sentinel_set() {
    CorrespondenceSet s;
    s.pairs.push_back(Correspondence{99, 98, 97.0});
    s.source_mm.push_back(Vector3d(1.5, 2.5, 3.5));
    s.target_mm.push_back(Vector3d(-1.5, -2.5, -3.5));
    return s;
}

bool is_sentinel(const CorrespondenceSet& s) {
    return s.pairs.size() == 1 && s.pairs[0].source_index == 99 &&
           s.pairs[0].target_index == 98 &&
           s.pairs[0].squared_distance_mm2 == 97.0 &&
           s.source_mm.size() == 1 &&
           s.source_mm[0] == Vector3d(1.5, 2.5, 3.5) &&
           s.target_mm.size() == 1 &&
           s.target_mm[0] == Vector3d(-1.5, -2.5, -3.5);
}

// Non-default diagnostics; a call must reset every field.
CorrespondenceDiagnostics dirty_diagnostics() {
    CorrespondenceDiagnostics d;
    d.outcome = CorrespondenceOutcome::Success;
    d.source_count = 123;
    d.processed_count = 456;
    d.accepted_count = 78;
    d.rejected_by_distance_count = 9;
    d.search_completed = true;
    d.sum_squared_distance_mm2 = 3.25;
    return d;
}

bool diagnostics_all_zero_invalid(const CorrespondenceDiagnostics& d) {
    return d.outcome == CorrespondenceOutcome::InvalidInput &&
           d.source_count == 0 && d.processed_count == 0 &&
           d.accepted_count == 0 && d.rejected_by_distance_count == 0 &&
           !d.search_completed && d.sum_squared_distance_mm2 == 0.0;
}

bool same_diagnostics(const CorrespondenceDiagnostics& a,
                      const CorrespondenceDiagnostics& b) {
    return a.outcome == b.outcome && a.source_count == b.source_count &&
           a.processed_count == b.processed_count &&
           a.accepted_count == b.accepted_count &&
           a.rejected_by_distance_count == b.rejected_by_distance_count &&
           a.search_completed == b.search_completed &&
           a.sum_squared_distance_mm2 == b.sum_squared_distance_mm2;
}

// Three well separated targets, shared by several tests.
Points three_targets() {
    return {Vector3d(0, 0, 0), Vector3d(1000, 0, 0), Vector3d(0, 1000, 0)};
}

double rotation_angle_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A.transpose() * B;
    const Vector3d v(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * v.norm(), 0.5 * (D.trace() - 1.0));
}

// ---- Tests ---------------------------------------------------------------

TEST(CorrespondencesTest, PreservesSourceAndTargetIndicesOnShuffledTarget) {
    // Target order is deliberately not sorted.
    const Points target = {Vector3d(10, 0, 0), Vector3d(0, 0, 0),
                           Vector3d(0, 10, 0), Vector3d(0, 0, 10),
                           Vector3d(10, 10, 10)};
    // Sources 0..3 are 0.5 mm from targets 1, 0, 3, 2; source 4 is far away.
    const Points source = {Vector3d(0.5, 0, 0), Vector3d(10, 0.5, 0),
                           Vector3d(0, 0, 9.5), Vector3d(0, 10, 0.5),
                           Vector3d(100, 100, 100)};
    const std::size_t expected_target[4] = {1, 0, 3, 2};

    NearestNeighborIndex index;
    build_index(target, index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet out;
    CorrespondenceDiagnostics diag;
    const Status st =
        build_correspondences(src_cloud, index, params(1.0, 3), out, diag);
    ASSERT_TRUE(st.is_ok());
    EXPECT_EQ(diag.outcome, CorrespondenceOutcome::Success);

    ASSERT_EQ(out.pairs.size(), 4u);
    ASSERT_EQ(out.source_mm.size(), 4u);
    ASSERT_EQ(out.target_mm.size(), 4u);
    for (std::size_t k = 0; k < 4; ++k) {
        EXPECT_EQ(out.pairs[k].source_index, k);  // ascending source order
        EXPECT_EQ(out.pairs[k].target_index, expected_target[k]);
        EXPECT_EQ(out.pairs[k].squared_distance_mm2, 0.25);
        EXPECT_TRUE(out.source_mm[k] == source[out.pairs[k].source_index]);
        EXPECT_TRUE(out.target_mm[k] == target[out.pairs[k].target_index]);
    }

    // Diagnostics: 4 accepted, 1 rejected of 5; fitness keeps the rejected
    // point in the denominator; rmse = sqrt(1 / 4) = 0.5 mm.
    EXPECT_EQ(diag.source_count, 5u);
    EXPECT_EQ(diag.processed_count, 5u);
    EXPECT_EQ(diag.accepted_count, 4u);
    EXPECT_EQ(diag.rejected_by_distance_count, 1u);
    EXPECT_EQ(diag.source_count,
              diag.accepted_count + diag.rejected_by_distance_count);
    EXPECT_TRUE(diag.search_completed);
    EXPECT_EQ(diag.sum_squared_distance_mm2, 1.0);
    ASSERT_TRUE(diag.fitness().has_value());
    ASSERT_TRUE(diag.rmse_mm().has_value());
    const double fitness_err = std::abs(*diag.fitness() - 0.8);
    const double rmse_err = std::abs(*diag.rmse_mm() - 0.5);
    report("corr_fitness_error", fitness_err, kC * kEpsilon * 0.8);
    report("corr_rmse_error_mm", rmse_err, kC * kEpsilon * 0.5);
    EXPECT_LE(fitness_err, kC * kEpsilon * 0.8);
    EXPECT_LE(rmse_err, kC * kEpsilon * 0.5);
}

TEST(CorrespondencesTest, ThresholdIsInclusiveDistanceInMillimetres) {
    // Sources 0..2 are exactly 2 mm (d2 = 4 mm^2) from their targets. Source 3
    // is the next representable x offset above 2 mm from target 2's neighbour
    // (0, 1000, 0). max_distance_mm = 2 must accept d2 == 4 (inclusive) and
    // reject d2 > 4; comparing d2 with max (2) instead of max^2 (4) would
    // reject the first three and fail this test.
    const double over = std::nextafter(2.0, kInf);
    const Points source = {Vector3d(2, 0, 0), Vector3d(1002, 0, 0),
                           Vector3d(2, 1000, 0), Vector3d(over, 1000, 0)};
    ASSERT_GT(over * over, 4.0);  // precondition: strictly beyond the limit

    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet out;
    CorrespondenceDiagnostics diag;
    const Status st =
        build_correspondences(src_cloud, index, params(2.0, 3), out, diag);
    ASSERT_TRUE(st.is_ok());
    EXPECT_EQ(diag.outcome, CorrespondenceOutcome::Success);
    EXPECT_EQ(diag.accepted_count, 3u);
    EXPECT_EQ(diag.rejected_by_distance_count, 1u);
    EXPECT_EQ(diag.source_count, 4u);
    ASSERT_EQ(out.pairs.size(), 3u);
    for (std::size_t k = 0; k < 3; ++k) {
        EXPECT_EQ(out.pairs[k].source_index, k);
        EXPECT_EQ(out.pairs[k].squared_distance_mm2, 4.0);
    }
    EXPECT_EQ(diag.sum_squared_distance_mm2, 12.0);
    ASSERT_TRUE(diag.fitness().has_value());
    EXPECT_EQ(*diag.fitness(), 0.75);
}

TEST(CorrespondencesTest, DuplicateTargetHitsAreAllKeptInSourceOrder) {
    const Points source = {Vector3d(0.5, 0, 0), Vector3d(-0.5, 0, 0),
                           Vector3d(0, 0.5, 0), Vector3d(0, 0, 0.5),
                           Vector3d(1000, 0.5, 0)};
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet out;
    CorrespondenceDiagnostics diag;
    ASSERT_TRUE(
        build_correspondences(src_cloud, index, params(1.0, 3), out, diag)
            .is_ok());
    ASSERT_EQ(out.pairs.size(), 5u);
    const std::size_t expected_target[5] = {0, 0, 0, 0, 1};
    for (std::size_t k = 0; k < 5; ++k) {
        EXPECT_EQ(out.pairs[k].source_index, k);
        EXPECT_EQ(out.pairs[k].target_index, expected_target[k]);
        EXPECT_EQ(out.pairs[k].squared_distance_mm2, 0.25);
    }
    EXPECT_EQ(diag.accepted_count, 5u);
    EXPECT_EQ(diag.rejected_by_distance_count, 0u);
}

TEST(CorrespondencesTest, KabschRecoversInverseMotionFromLatticeCorrespondences) {
    // Shuffled 5 x 4 x 3 lattice, spacing 10 mm, centred on the origin.
    Points target;
    for (int ix = 0; ix < 5; ++ix)
        for (int iy = 0; iy < 4; ++iy)
            for (int iz = 0; iz < 3; ++iz)
                target.emplace_back(10.0 * (ix - 2), 10.0 * (iy - 1.5),
                                    10.0 * (iz - 1));
    SeededRng rng(kSeed);
    for (std::size_t i = target.size() - 1; i > 0; --i) {  // Fisher-Yates
        const std::size_t j =
            static_cast<std::size_t>(rng.next_u64() % (i + 1));
        std::swap(target[i], target[j]);
    }

    // Known motion applied to the target-derived cloud (source = M(target)).
    const Vector3d axis = Vector3d(1, 2, 3).normalized();
    const Matrix3d R_m = Eigen::AngleAxisd(0.02, axis).toRotationMatrix();
    const Vector3d t_m(0.3, -0.2, 0.4);
    Points source;
    for (const Vector3d& q : target) source.push_back(R_m * q + t_m);

    NearestNeighborIndex index;
    build_index(target, index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet corr;
    CorrespondenceDiagnostics diag;
    ASSERT_TRUE(
        build_correspondences(src_cloud, index, params(3.0, 3), corr, diag)
            .is_ok());
    ASSERT_EQ(corr.pairs.size(), target.size());
    EXPECT_EQ(diag.accepted_count, target.size());
    EXPECT_EQ(diag.rejected_by_distance_count, 0u);
    for (std::size_t k = 0; k < corr.pairs.size(); ++k) {
        EXPECT_EQ(corr.pairs[k].source_index, k);
        EXPECT_EQ(corr.pairs[k].target_index, k);  // identity pairing recovered
    }

    // Fixture scale and spectrum.
    double s = t_m.cwiseAbs().maxCoeff();
    double max_p = 0.0;
    Vector3d c_s = Vector3d::Zero();
    for (std::size_t i = 0; i < target.size(); ++i) {
        s = std::max({s, target[i].cwiseAbs().maxCoeff(),
                      source[i].cwiseAbs().maxCoeff()});
        max_p = std::max(max_p, source[i].norm());
        c_s += source[i];
    }
    c_s /= static_cast<double>(source.size());
    Matrix3d C = Matrix3d::Zero();
    for (const Vector3d& p : source) C += (p - c_s) * (p - c_s).transpose();
    C /= static_cast<double>(source.size());
    Eigen::SelfAdjointEigenSolver<Matrix3d> solver(C);
    const Vector3d ev = solver.eigenvalues();  // ascending
    const double k_cond = s * s / (ev(1) - ev(0));
    const double b_angle = kC * kEpsilon * (1.0 + k_cond);
    const double b_t = kC * kEpsilon * s + b_angle * c_s.norm();
    const double b_fit = b_angle * max_p + b_t;

    KabschParameters kp;
    kp.tau_rel = 1e-3;
    kp.tau_abs = 1e-3;
    kp.coordinate_scale_mm = s;
    kp.rotation_tolerance = 1e-9;
    RigidTransform est;
    KabschDiagnostics kdiag;
    const Status kst =
        estimate_rigid_kabsch(corr.source_mm, corr.target_mm, kp, est, kdiag);
    ASSERT_TRUE(kst.is_ok());
    ASSERT_EQ(kdiag.outcome, KabschOutcome::Success);

    const Matrix3d R_inv = R_m.transpose();
    const Vector3d t_inv = -(R_inv * t_m);
    const double angle_err = rotation_angle_rad(est.rotation(), R_inv);
    const double t_err = (est.translation_mm() - t_inv).norm();
    double fit_err = 0.0;
    for (std::size_t i = 0; i < source.size(); ++i) {
        fit_err = std::max(fit_err, (est.apply(corr.source_mm[i]) -
                                     corr.target_mm[i]).norm());
    }
    const double ortho =
        (est.rotation().transpose() * est.rotation() - Matrix3d::Identity())
            .cwiseAbs()
            .maxCoeff();
    const double det_err = std::abs(est.rotation().determinant() - 1.0);
    report("corr_kabsch_rotation_angle_rad", angle_err, b_angle);
    report("corr_kabsch_translation_mm", t_err, b_t);
    report("corr_kabsch_point_fit_mm", fit_err, b_fit);
    EXPECT_LE(angle_err, b_angle);
    EXPECT_LE(t_err, b_t);
    EXPECT_LE(fit_err, b_fit);
    EXPECT_LE(ortho, kC * kEpsilon);
    EXPECT_LE(det_err, kC * kEpsilon);
}

TEST(CorrespondencesTest, NoCorrespondencesReportsCompleteDiagnostics) {
    const Points source = {Vector3d(500, 500, 500), Vector3d(500, 500, 0),
                           Vector3d(0, 500, 500)};
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet out = sentinel_set();
    CorrespondenceDiagnostics diag = dirty_diagnostics();
    const Status st =
        build_correspondences(src_cloud, index, params(1.0, 3), out, diag);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(diag.outcome, CorrespondenceOutcome::NoCorrespondences);
    EXPECT_TRUE(is_sentinel(out));
    EXPECT_TRUE(diag.search_completed);
    EXPECT_EQ(diag.source_count, 3u);
    EXPECT_EQ(diag.processed_count, 3u);
    EXPECT_EQ(diag.accepted_count, 0u);
    EXPECT_EQ(diag.rejected_by_distance_count, 3u);
    EXPECT_EQ(diag.sum_squared_distance_mm2, 0.0);
    ASSERT_TRUE(diag.fitness().has_value());
    EXPECT_EQ(*diag.fitness(), 0.0);
    EXPECT_FALSE(diag.rmse_mm().has_value());
}

TEST(CorrespondencesTest, InsufficientCorrespondencesLeavesOutUnchanged) {
    // Two accepted (0.25 mm^2 each), one rejected; minimum is 3.
    const Points source = {Vector3d(0.5, 0, 0), Vector3d(1000, 0.5, 0),
                           Vector3d(500, 500, 500)};
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud src_cloud = make_cloud(source);
    CorrespondenceSet out = sentinel_set();
    CorrespondenceDiagnostics diag = dirty_diagnostics();
    const Status st =
        build_correspondences(src_cloud, index, params(1.0, 3), out, diag);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(diag.outcome, CorrespondenceOutcome::InsufficientCorrespondences);
    EXPECT_TRUE(is_sentinel(out));
    EXPECT_TRUE(diag.search_completed);
    EXPECT_EQ(diag.source_count, 3u);
    EXPECT_EQ(diag.processed_count, 3u);
    EXPECT_EQ(diag.accepted_count, 2u);
    EXPECT_EQ(diag.rejected_by_distance_count, 1u);
    EXPECT_EQ(diag.source_count,
              diag.accepted_count + diag.rejected_by_distance_count);
    EXPECT_EQ(diag.sum_squared_distance_mm2, 0.5);
    ASSERT_TRUE(diag.fitness().has_value());
    EXPECT_LE(std::abs(*diag.fitness() - 2.0 / 3.0), kC * kEpsilon);
    ASSERT_TRUE(diag.rmse_mm().has_value());
    EXPECT_LE(std::abs(*diag.rmse_mm() - 0.5), kC * kEpsilon * 0.5);
}

TEST(CorrespondencesTest, NonFiniteSourceFailsWholeCallWithoutSkipping) {
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const std::vector<Vector3d> bad = {Vector3d(kNaN, 0, 0),
                                       Vector3d(0, kInf, 0),
                                       Vector3d(0, 0, -kInf)};
    for (const Vector3d& b : bad) {
        const Points source = {Vector3d(0.5, 0, 0), b,
                               Vector3d(1000, 0.5, 0), Vector3d(0, 1000.5, 0)};
        const PointCloud src_cloud = make_cloud(source);
        CorrespondenceSet out = sentinel_set();
        CorrespondenceDiagnostics diag = dirty_diagnostics();
        const Status st =
            build_correspondences(src_cloud, index, params(1.0, 3), out, diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(diag.outcome, CorrespondenceOutcome::NonFinite);
        EXPECT_TRUE(is_sentinel(out));
        EXPECT_EQ(diag.processed_count, 0u);
        EXPECT_EQ(diag.accepted_count, 0u);
        EXPECT_EQ(diag.rejected_by_distance_count, 0u);
        EXPECT_EQ(diag.sum_squared_distance_mm2, 0.0);
        EXPECT_FALSE(diag.search_completed);
        EXPECT_FALSE(diag.fitness().has_value());
        EXPECT_FALSE(diag.rmse_mm().has_value());
    }
}

TEST(CorrespondencesTest, InvalidInputsLeaveOutUnchangedAndResetDiagnostics) {
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud valid_source =
        make_cloud({Vector3d(0.5, 0, 0), Vector3d(1000, 0.5, 0),
                    Vector3d(0, 1000.5, 0)});

    struct Case {
        const char* name;
        double max_mm;
        std::size_t min_corr;
    };
    const std::vector<Case> param_cases = {
        {"max_zero", 0.0, 3},
        {"max_negative", -1.0, 3},
        {"max_nan", kNaN, 3},
        {"max_inf", kInf, 3},
        // (1e200)^2 = 1e400 overflows double.
        {"max_square_overflows", 1e200, 3},
        // (1e-200)^2 = 1e-400 underflows to 0 (below the denormal range).
        {"max_square_underflows", 1e-200, 3},
        {"min_correspondences_two", 1.0, 2},
        {"min_correspondences_zero", 1.0, 0},
    };
    for (const Case& c : param_cases) {
        SCOPED_TRACE(c.name);
        CorrespondenceSet out = sentinel_set();
        CorrespondenceDiagnostics diag = dirty_diagnostics();
        const Status st = build_correspondences(
            valid_source, index, params(c.max_mm, c.min_corr), out, diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_TRUE(is_sentinel(out));
        EXPECT_TRUE(diagnostics_all_zero_invalid(diag));
    }

    {
        SCOPED_TRACE("default_constructed_source");
        const PointCloud empty;
        CorrespondenceSet out = sentinel_set();
        CorrespondenceDiagnostics diag = dirty_diagnostics();
        EXPECT_FALSE(
            build_correspondences(empty, index, params(1.0, 3), out, diag)
                .is_ok());
        EXPECT_TRUE(is_sentinel(out));
        EXPECT_TRUE(diagnostics_all_zero_invalid(diag));
    }
    {
        SCOPED_TRACE("unbuilt_index");
        const NearestNeighborIndex unbuilt;
        CorrespondenceSet out = sentinel_set();
        CorrespondenceDiagnostics diag = dirty_diagnostics();
        EXPECT_FALSE(build_correspondences(valid_source, unbuilt,
                                           params(1.0, 3), out, diag)
                         .is_ok());
        EXPECT_TRUE(is_sentinel(out));
        EXPECT_TRUE(diagnostics_all_zero_invalid(diag));
    }
}

TEST(CorrespondencesTest, SquaredDistanceSumOverflowIsNonFinite) {
    // Single target at the origin. Each source is 1e154 mm from it:
    //   d2 = (1e154)^2 = 1e308 < DBL_MAX (1.797e308)  -> finite;
    //   sum of two = 2e308 > DBL_MAX                  -> overflows to Inf.
    // max_distance_mm = 1.2e154: max^2 = 1.44e308 is finite and >= d2, so all
    // three points are accepted by the threshold and the accumulated sum is
    // the first quantity to overflow. Diagnostics are partial after the abort.
    NearestNeighborIndex index;
    build_index({Vector3d(0, 0, 0)}, index);
    const PointCloud src_cloud = make_cloud(
        {Vector3d(1e154, 0, 0), Vector3d(0, 1e154, 0), Vector3d(0, 0, 1e154)});
    ASSERT_TRUE(std::isfinite(1e154 * 1e154));
    ASSERT_FALSE(std::isfinite(1e154 * 1e154 + 1e154 * 1e154));
    ASSERT_TRUE(std::isfinite(1.2e154 * 1.2e154));

    CorrespondenceSet out = sentinel_set();
    CorrespondenceDiagnostics diag = dirty_diagnostics();
    const Status st =
        build_correspondences(src_cloud, index, params(1.2e154, 3), out, diag);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(diag.outcome, CorrespondenceOutcome::NonFinite);
    EXPECT_TRUE(is_sentinel(out));
    EXPECT_FALSE(diag.search_completed);
    // Partial diagnostics: only finiteness and bounds are asserted.
    EXPECT_TRUE(std::isfinite(diag.sum_squared_distance_mm2));
    EXPECT_LE(diag.processed_count, 3u);
    EXPECT_LT(diag.accepted_count, 3u);
    EXPECT_FALSE(diag.fitness().has_value());
    EXPECT_FALSE(diag.rmse_mm().has_value());
}

TEST(CorrespondencesTest, DiagnosticsAreFullyResetAndDeterministic) {
    const Points source = {Vector3d(0.5, 0, 0), Vector3d(1000, 0.5, 0),
                           Vector3d(0, 1000.5, 0), Vector3d(700, 700, 0)};
    NearestNeighborIndex index;
    build_index(three_targets(), index);
    const PointCloud src_cloud = make_cloud(source);

    CorrespondenceSet out_clean;
    CorrespondenceDiagnostics diag_clean;
    ASSERT_TRUE(
        build_correspondences(src_cloud, index, params(1.0, 3), out_clean,
                              diag_clean)
            .is_ok());

    CorrespondenceSet out_dirty;
    CorrespondenceDiagnostics diag_dirty = dirty_diagnostics();
    ASSERT_TRUE(
        build_correspondences(src_cloud, index, params(1.0, 3), out_dirty,
                              diag_dirty)
            .is_ok());

    EXPECT_TRUE(same_diagnostics(diag_clean, diag_dirty));
    EXPECT_EQ(diag_dirty.accepted_count, 3u);
    EXPECT_EQ(diag_dirty.rejected_by_distance_count, 1u);
    EXPECT_EQ(diag_dirty.source_count, 4u);

    ASSERT_EQ(out_clean.pairs.size(), out_dirty.pairs.size());
    for (std::size_t k = 0; k < out_clean.pairs.size(); ++k) {
        EXPECT_EQ(out_clean.pairs[k].source_index,
                  out_dirty.pairs[k].source_index);
        EXPECT_EQ(out_clean.pairs[k].target_index,
                  out_dirty.pairs[k].target_index);
        EXPECT_EQ(out_clean.pairs[k].squared_distance_mm2,
                  out_dirty.pairs[k].squared_distance_mm2);
        EXPECT_TRUE(out_clean.source_mm[k] == out_dirty.source_mm[k]);
        EXPECT_TRUE(out_clean.target_mm[k] == out_dirty.target_mm[k]);
    }
}

}  // namespace
