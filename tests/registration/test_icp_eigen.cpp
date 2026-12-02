// Unit tests for scan_to_cad::registration::run_icp_point_to_point
// (SPEC §8.2, §8.5, §13, §14, §15.1).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s, m    = fixture scale (mm). s is the maximum coordinate magnitude of the
//             fixture (SPEC §15.1); m is the larger maximum Euclidean norm
//             over every point and every translation involved. m >= s is used
//             wherever a norm (not a component) enters a bound, so every bound
//             is conservative. Both are computed from the fixture.
//
// Recovery bounds (noise-free, exact final pairing)
// -------------------------------------------------
// When the correspondences used by an update are exactly the geometric
// counterparts (source_i <-> its own CAD point), that update is a noise-free
// Kabsch problem, and the analysis of test_kabsch.cpp / test_correspondences.cpp
// applies. With lambda1 >= lambda2 >= lambda3 the eigenvalues of the covariance
// of the centred source points (computed with Eigen from the fixture):
//     k        = m^2 / (lambda2 - lambda3)                           [1]
//     B_angle  = c * eps * (1 + k)                                   [rad]
//     B_rot(u) = u * (B_angle + c * eps)                             [rad]
//     B_t(u)   = u * m * (3 * c * eps + 2 * B_angle)                 [mm]
//     B_fit    = B_angle * max|p_i| + B_t(1)                         [mm]
// for u Kabsch updates that each start from exact pairing. Per update the terms
// are: Kabsch rotation error B_angle; the rotation error acting on the previous
// translation (B_angle * m); the centroid rounding (c * eps * m) and the
// rotation error acting on the source centroid (B_angle * m); and the rounding
// of the composition Delta . T (c * eps for the rotation block, c * eps * m for
// the translation). The geodesic angle is
// atan2(|vee(A^T B - B^T A)| / 2, (tr(A^T B) - 1) / 2).
//
// Safety factor. c = 100 is the SPEC §15.1 multiplier; the (1 + k), 3 and 2
// terms are the conservative constants stated above. The bounds are derived
// before measurement and are never tuned. Observed residuals are printed as
// "[residual]" lines (name = observed (bound ...)); no assertion uses an
// observed value as a tolerance. Observed on a development run of the ICP
// implementation with a brute-force nearest-neighbour index substituted for
// the adapter (information only, to be confirmed by the [residual] lines of
// the registered build): rotation errors 1.2e-16 rad or less, translation
// errors 2.3e-14 mm or less, final RMSE 3.4e-14 mm or less. The bounds are
// 2.4e3 to 3.7e4 times larger for rotation, 5e3 to 2e4 times for translation
// and 1.5e3 to 5.7e3 times for the fit RMSE (safety factor of the stated
// bounds over the observed residuals).
//
// RMSE comparison against brute force (final-metric test). The transformed
// source points computed by the library and by the test can differ by a few
// ulps (about eps * m), so the inlier RMSE is compared with the absolute bound
// c * eps * m (the root-mean-square of the distances is 1-Lipschitz in the
// point positions), not with a relative bound c * eps * rmse. Fitness is a
// ratio of integers and is compared with the relative bound c * eps.
//
// Fixtures (SeededRng = std::mt19937_64, seed kSeed; no std::random_device)
// -------------------------------------------------------------------------
//   Lattice. 5 x 4 x 3 lattice, spacing 10 mm, plus a uniform jitter of
//     +-0.5 mm per coordinate (asymmetric; the nearest-neighbour separation of
//     any two target points is at least 9 mm), shuffled with the seeded
//     Fisher-Yates of test_correspondences.cpp. The truth T_true
//     (rotation 0.3 rad about (1,2,3), translation (-20,15,30) mm) maps the
//     source cloud p_i = T_true^-1 q_i onto the CAD points q_i. The initial pose
//     is T_0 = D_0 . T_true, where D_0 is a rotation of 0.02 rad about
//     (2,-1,1) through the fixture centre plus (0.3,-0.2,0.4) mm. T_0 is not the
//     truth. Every source point is then at most 0.02 * 26 + 0.54 < 1.1 mm from
//     its own CAD point and at least 9 - 1.1 mm from any other, so the
//     nearest-neighbour pairing is the identity pairing from update 1 on
//     (asserted by brute force). The "near" lattice is centred on the origin;
//     the "far" lattice is centred at (40,-30,50) mm so that rotation and
//     translation do not commute strongly.
//   Surface. 36 x 36 grid of pitch 3 mm with +-0.6 mm jitter over the smooth
//     asymmetric surface z = 10 sin(x/9 + 0.5) + 7 cos(y/7) + 0.004 x y
//     + 6 exp(-((x-15)^2 + (y+10)^2)/150), shuffled (1296 points); the source is
//     every second point (648) mapped by T_true^-1. T_0 offsets the truth by
//     (9,-7.2,5.4) mm (a 12.7 mm shift, about 4 pitches) and 0.05 rad, so
//     several updates are needed (asserted: wrong initial pairing, at least 3
//     updates). Point-to-point ICP can stall in a wrong local minimum on
//     smoother relief; this surface and offset were chosen so that the run
//     reaches the exact pairing, which the test verifies rather than assumes.
//   Noisy. The near lattice with per-point Gaussian noise (sigma 0.1 mm,
//     SeededRng::normal) added in the CAD frame to every source point and 6
//     points (every tenth) displaced a further 80 mm along x, which is more
//     than 39 mm from any lattice point.
//
// ICP configuration values (tau_*, thresholds, floors, max distance, bounds)
// are test inputs, are unrelated to SPEC constants and to the numerical bounds,
// and are chosen per fixture as documented at their definition.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>
#include <Eigen/LU>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"
#include "registration/kabsch.hpp"
#include "registration/registration_status.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;
using scan_to_cad::registration::CorrespondenceDiagnostics;
using scan_to_cad::registration::CorrespondenceOutcome;
using scan_to_cad::registration::estimate_rigid_kabsch;
using scan_to_cad::registration::IcpDiagnostics;
using scan_to_cad::registration::IcpEvaluation;
using scan_to_cad::registration::IcpIterationRecord;
using scan_to_cad::registration::IcpOutcome;
using scan_to_cad::registration::IcpParameters;
using scan_to_cad::registration::IcpResult;
using scan_to_cad::registration::KabschDiagnostics;
using scan_to_cad::registration::KabschOutcome;
using scan_to_cad::registration::run_icp_point_to_point;

using Points = std::vector<Vector3d>;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.14159265358979323846;
constexpr std::uint64_t kSeed = 20240618u;  // fixed fixture seed

// ICP test inputs shared by the fixtures (not SPEC constants).
// Stopping thresholds: at least 10 times the analytic bounds B_rot(1) and
// B_t(1) of the exact-pairing fixtures (asserted where used) and far below the
// first update increments (about 1e-2 rad and 1 mm).
constexpr double kTauTest = 1e-7;
// "Huge" threshold, larger than any rotation angle (<= pi) or translation
// increment of the fixtures.
constexpr double kHuge = 1e6;
// Cumulative rotation limit larger than pi, never exceeded (angle <= pi).
constexpr double kRotLimitNever = 4.0;
constexpr double kTransLimitNever = 1e4;  // mm, larger than every fixture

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

RigidTransform make_transform(const Matrix3d& R, const Vector3d& t,
                              double tolerance = 1e-12) {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(R, t, tolerance, T);
    EXPECT_TRUE(st.is_ok());
    return T;
}

Matrix3d rotation_about(const Vector3d& axis, double angle_rad) {
    return Eigen::AngleAxisd(angle_rad, axis.normalized()).toRotationMatrix();
}

// Geodesic angle of A^T B in [0, pi]; absolute error ~ eps at every angle.
double geodesic_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A.transpose() * B;
    const Vector3d v(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * v.norm(), 0.5 * (D.trace() - 1.0));
}

double draw_uniform(SeededRng& rng, double lo, double hi) {
    double v = 0.0;
    const Status st = rng.uniform(lo, hi, v);
    EXPECT_TRUE(st.is_ok());
    return v;
}

double draw_normal(SeededRng& rng, double sigma) {
    double v = 0.0;
    const Status st = rng.normal(0.0, sigma, v);
    EXPECT_TRUE(st.is_ok());
    return v;
}

void shuffle(Points& pts, SeededRng& rng) {  // Fisher-Yates
    for (std::size_t i = pts.size() - 1; i > 0; --i) {
        const std::size_t j = static_cast<std::size_t>(rng.next_u64() % (i + 1));
        std::swap(pts[i], pts[j]);
    }
}

// ---- Fixtures -----------------------------------------------------------

struct Fixture {
    Points target_pts;                       // CAD points q_j
    Points source_pts;                       // source p_i
    std::vector<std::size_t> target_of_source;  // own counterpart of p_i
    RigidTransform T_true;                   // maps source onto CAD
    PointCloud target;
    PointCloud source;
    double m = 0.0;  // maximum Euclidean norm over points and translations
};

RigidTransform truth_transform() {
    return make_transform(rotation_about(Vector3d(1, 2, 3), 0.3),
                          Vector3d(-20, 15, 30));
}

// source_i = T_true^-1 (q_{i*stride} + offset_i); offsets_cad is empty or has
// one entry per source point.
Fixture build_fixture(const Points& target_pts, std::size_t stride,
                      const RigidTransform& T_true,
                      const Points& offsets_cad = {}) {
    Fixture f;
    f.target_pts = target_pts;
    f.T_true = T_true;
    const RigidTransform inv = T_true.inverse();
    for (std::size_t j = 0, i = 0; j < target_pts.size(); j += stride, ++i) {
        const Vector3d off = offsets_cad.empty() ? Vector3d::Zero().eval()
                                                 : offsets_cad[i];
        f.source_pts.push_back(inv.apply(target_pts[j] + off));
        f.target_of_source.push_back(j);
    }
    f.target = make_cloud(f.target_pts);
    f.source = make_cloud(f.source_pts);
    f.m = T_true.translation_mm().norm();
    for (const Vector3d& p : f.target_pts) f.m = std::max(f.m, p.norm());
    for (const Vector3d& p : f.source_pts) f.m = std::max(f.m, p.norm());
    return f;
}

Points make_lattice_target(const Vector3d& center, SeededRng& rng) {
    Points target;
    for (int ix = 0; ix < 5; ++ix)
        for (int iy = 0; iy < 4; ++iy)
            for (int iz = 0; iz < 3; ++iz) {
                const Vector3d jitter(draw_uniform(rng, -0.5, 0.5),
                                      draw_uniform(rng, -0.5, 0.5),
                                      draw_uniform(rng, -0.5, 0.5));
                target.push_back(center + jitter +
                                 Vector3d(10.0 * (ix - 2), 10.0 * (iy - 1.5),
                                          10.0 * (iz - 1)));
            }
    shuffle(target, rng);
    return target;
}

Fixture make_lattice_fixture(const Vector3d& center, std::size_t stride = 1) {
    SeededRng rng(kSeed);
    return build_fixture(make_lattice_target(center, rng), stride,
                         truth_transform());
}

Fixture make_noisy_fixture() {
    SeededRng rng(kSeed);
    const Points target = make_lattice_target(Vector3d::Zero(), rng);
    Points offsets;
    for (std::size_t i = 0; i < target.size(); ++i) {
        Vector3d off(draw_normal(rng, 0.1), draw_normal(rng, 0.1),
                     draw_normal(rng, 0.1));
        if (i % 10 == 0) off += Vector3d(80.0, 0.0, 0.0);  // outlier
        offsets.push_back(off);
    }
    return build_fixture(target, 1, truth_transform(), offsets);
}

Fixture make_surface_fixture() {
    SeededRng rng(kSeed);
    Points target;
    for (int ix = 0; ix < 36; ++ix)
        for (int iy = 0; iy < 36; ++iy) {
            const double x = 3.0 * (ix - 17.5) + draw_uniform(rng, -0.6, 0.6);
            const double y = 3.0 * (iy - 17.5) + draw_uniform(rng, -0.6, 0.6);
            const double bump = std::exp(-((x - 15.0) * (x - 15.0) +
                                           (y + 10.0) * (y + 10.0)) / 150.0);
            const double z = 10.0 * std::sin(x / 9.0 + 0.5) +
                             7.0 * std::cos(y / 7.0) + 0.004 * x * y + 6.0 * bump;
            target.emplace_back(x, y, z);
        }
    shuffle(target, rng);
    return build_fixture(
        target, 2,
        make_transform(rotation_about(Vector3d(1, 1, 2), 0.15),
                       Vector3d(5, -8, 12)));
}

// p -> R (p - center) + center + t_mm, composed after the truth: T_0 = D_0 T_true.
RigidTransform pose_after_truth(const Fixture& f, const Matrix3d& R,
                                const Vector3d& center, const Vector3d& t_mm) {
    const RigidTransform D = make_transform(R, center - R * center + t_mm);
    return D.compose(f.T_true);
}

RigidTransform lattice_initial_pose(const Fixture& f, const Vector3d& center) {
    return pose_after_truth(f, rotation_about(Vector3d(2, -1, 1), 0.02), center,
                            Vector3d(0.3, -0.2, 0.4));
}

RigidTransform surface_initial_pose(const Fixture& f) {
    return pose_after_truth(f, rotation_about(Vector3d(0.3, -1, 0.5), 0.05),
                            Vector3d::Zero(), Vector3d(9.0, -7.2, 5.4));
}

double scale_with(const Fixture& f, const RigidTransform& T) {
    return std::max({f.m, T.translation_mm().norm(),
                     T.inverse().translation_mm().norm()});
}

// ---- Independent brute-force evaluation ----------------------------------

struct BruteEval {
    std::vector<std::size_t> nn;  // nearest CAD index per source point
    std::vector<double> d2;       // squared distance to it (mm^2)
    std::size_t accepted = 0;
    std::size_t rejected = 0;
    double sum_d2 = 0.0;          // over accepted
    double fitness = 0.0;
    double rmse = kNaN;           // NaN when nothing was accepted
};

BruteEval brute_eval(const Points& source, const Points& target,
                     const RigidTransform& T, double max_distance_mm) {
    BruteEval e;
    const double max2 = max_distance_mm * max_distance_mm;
    for (const Vector3d& p : source) {
        const Vector3d q = T.apply(p);
        std::size_t best = 0;
        double best_d2 = (q - target[0]).squaredNorm();
        for (std::size_t j = 1; j < target.size(); ++j) {
            const double d2 = (q - target[j]).squaredNorm();
            if (d2 < best_d2) {
                best_d2 = d2;
                best = j;
            }
        }
        e.nn.push_back(best);
        e.d2.push_back(best_d2);
        if (best_d2 <= max2) {
            ++e.accepted;
            e.sum_d2 += best_d2;
        } else {
            ++e.rejected;
        }
    }
    e.fitness = static_cast<double>(e.accepted) / static_cast<double>(source.size());
    if (e.accepted > 0) {
        e.rmse = std::sqrt(e.sum_d2 / static_cast<double>(e.accepted));
    }
    return e;
}

bool pairing_is_own(const Fixture& f, const RigidTransform& T, double max_mm) {
    const BruteEval e = brute_eval(f.source_pts, f.target_pts, T, max_mm);
    if (e.accepted != f.source_pts.size()) return false;
    for (std::size_t i = 0; i < e.nn.size(); ++i) {
        if (e.nn[i] != f.target_of_source[i]) return false;
    }
    return true;
}

// Kabsch increment from the brute-force pairs of T (independent of the ICP).
RigidTransform kabsch_increment(const Fixture& f, const RigidTransform& T,
                                const IcpParameters& p) {
    const BruteEval e = brute_eval(f.source_pts, f.target_pts, T,
                                   p.correspondence.max_distance_mm);
    std::vector<Vector3d> s;
    std::vector<Vector3d> t;
    const double max2 = p.correspondence.max_distance_mm *
                        p.correspondence.max_distance_mm;
    for (std::size_t i = 0; i < f.source_pts.size(); ++i) {
        if (e.d2[i] <= max2) {
            s.push_back(T.apply(f.source_pts[i]));
            t.push_back(f.target_pts[e.nn[i]]);
        }
    }
    RigidTransform delta;
    KabschDiagnostics kd;
    const Status st = estimate_rigid_kabsch(s, t, p.kabsch, delta, kd);
    EXPECT_TRUE(st.is_ok());
    return delta;
}

// ---- Analytic bounds -------------------------------------------------------

double angle_bound(const Points& pts, double m) {
    Vector3d c = Vector3d::Zero();
    for (const Vector3d& p : pts) c += p;
    c /= static_cast<double>(pts.size());
    Matrix3d C = Matrix3d::Zero();
    for (const Vector3d& p : pts) C += (p - c) * (p - c).transpose();
    C /= static_cast<double>(pts.size());
    Eigen::SelfAdjointEigenSolver<Matrix3d> solver(C);
    const Vector3d ev = solver.eigenvalues();  // ascending
    const double k = m * m / (ev(1) - ev(0));
    return kC * kEpsilon * (1.0 + k);
}

double rot_bound(double b_angle, std::size_t updates) {
    return static_cast<double>(updates) * (b_angle + kC * kEpsilon);
}

double trans_bound(double b_angle, double m, std::size_t updates) {
    return static_cast<double>(updates) * m *
           (3.0 * kC * kEpsilon + 2.0 * b_angle);
}

double max_point_norm(const Points& pts) {
    double r = 0.0;
    for (const Vector3d& p : pts) r = std::max(r, p.norm());
    return r;
}

// ---- Parameters, run helper, sentinels -----------------------------------

IcpParameters base_params(double scale_mm, double max_distance_mm) {
    IcpParameters p{};
    p.correspondence.max_distance_mm = max_distance_mm;
    p.correspondence.min_correspondences = 3;
    p.kabsch.tau_rel = 1e-3;
    p.kabsch.tau_abs = 1e-3;
    p.kabsch.coordinate_scale_mm = scale_mm;
    p.kabsch.rotation_tolerance = 1e-12;
    p.max_iterations = 200;
    p.rotation_threshold_rad = kTauTest;
    p.translation_threshold_mm = kTauTest;
    p.min_fitness = 0.5;
    p.max_inlier_rmse_mm = 1.0;
    // SPEC §15.1 per-iteration RMSE slack for noise-free fixtures.
    p.rmse_increase_tolerance_mm = kC * kEpsilon * scale_mm;
    p.max_translation_from_initial_mm = kTransLimitNever;
    p.max_rotation_from_initial_rad = kRotLimitNever;
    return p;
}

bool same_transform(const RigidTransform& a, const RigidTransform& b) {
    return a.rotation() == b.rotation() && a.translation_mm() == b.translation_mm();
}

bool same_eval(const IcpEvaluation& a, const IcpEvaluation& b) {
    return a.source_count == b.source_count &&
           a.accepted_count == b.accepted_count &&
           a.rejected_by_distance_count == b.rejected_by_distance_count &&
           a.fitness == b.fitness && a.inlier_rmse_mm == b.inlier_rmse_mm;
}

bool same_opt_eval(const std::optional<IcpEvaluation>& a,
                   const std::optional<IcpEvaluation>& b) {
    if (a.has_value() != b.has_value()) return false;
    return !a.has_value() || same_eval(*a, *b);
}

bool same_diag(const IcpDiagnostics& a, const IcpDiagnostics& b) {
    if (a.outcome != b.outcome || !same_opt_eval(a.initial_evaluation, b.initial_evaluation) ||
        a.iterations.size() != b.iterations.size() ||
        a.failure_iteration != b.failure_iteration ||
        a.has_last_evaluated_transform != b.has_last_evaluated_transform ||
        !same_transform(a.last_evaluated_transform, b.last_evaluated_transform) ||
        a.last_evaluated_met_min_correspondences !=
            b.last_evaluated_met_min_correspondences) {
        return false;
    }
    for (std::size_t k = 0; k < a.iterations.size(); ++k) {
        const IcpIterationRecord& x = a.iterations[k];
        const IcpIterationRecord& y = b.iterations[k];
        if (x.iteration != y.iteration || !same_eval(x.pre_update, y.pre_update) ||
            x.rotation_increment_rad != y.rotation_increment_rad ||
            x.translation_increment_mm != y.translation_increment_mm ||
            !same_opt_eval(x.post_update, y.post_update)) {
            return false;
        }
    }
    const KabschDiagnostics& ka = a.last_kabsch;
    const KabschDiagnostics& kb = b.last_kabsch;
    const CorrespondenceDiagnostics& ca = a.last_correspondence;
    const CorrespondenceDiagnostics& cb = b.last_correspondence;
    return ka.outcome == kb.outcome &&
           ka.correspondence_count == kb.correspondence_count &&
           ka.singular_values_available == kb.singular_values_available &&
           ka.sigma1 == kb.sigma1 && ka.sigma2 == kb.sigma2 &&
           ka.sigma3 == kb.sigma3 && ca.outcome == cb.outcome &&
           ca.source_count == cb.source_count &&
           ca.processed_count == cb.processed_count &&
           ca.accepted_count == cb.accepted_count &&
           ca.rejected_by_distance_count == cb.rejected_by_distance_count &&
           ca.search_completed == cb.search_completed &&
           ca.sum_squared_distance_mm2 == cb.sum_squared_distance_mm2;
}

IcpEvaluation bogus_evaluation() {
    IcpEvaluation e;
    e.source_count = 999;
    e.accepted_count = 998;
    e.rejected_by_distance_count = 997;
    e.fitness = 0.125;
    e.inlier_rmse_mm = 4.5;
    return e;
}

RigidTransform bogus_transform() {
    return make_transform(rotation_about(Vector3d(0.3, -0.5, 0.8), 0.7),
                          Vector3d(11, -12, 13));
}

// Content a failing call must leave untouched.
IcpResult sentinel_result() {
    IcpResult r;
    r.T_scan_to_cad_est = bogus_transform();
    r.iteration_count = 777;
    r.final_evaluation = bogus_evaluation();
    return r;
}

bool is_sentinel(const IcpResult& r) {
    const IcpResult s = sentinel_result();
    return same_transform(r.T_scan_to_cad_est, s.T_scan_to_cad_est) &&
           r.iteration_count == s.iteration_count &&
           same_eval(r.final_evaluation, s.final_evaluation);
}

// Non-default diagnostics; a call must reset every field.
IcpDiagnostics dirty_diagnostics() {
    IcpDiagnostics d;
    d.outcome = IcpOutcome::Success;
    d.initial_evaluation = bogus_evaluation();
    IcpIterationRecord rec;
    rec.iteration = 5;
    rec.pre_update = bogus_evaluation();
    rec.rotation_increment_rad = 0.5;
    rec.translation_increment_mm = 0.25;
    rec.post_update = bogus_evaluation();
    d.iterations = {rec, rec};
    d.failure_iteration = 9;
    d.has_last_evaluated_transform = true;
    d.last_evaluated_transform = bogus_transform();
    d.last_evaluated_met_min_correspondences = true;
    d.last_kabsch.outcome = KabschOutcome::Success;
    d.last_kabsch.correspondence_count = 42;
    d.last_kabsch.singular_values_available = true;
    d.last_kabsch.sigma1 = 5.0;
    d.last_kabsch.sigma2 = 4.0;
    d.last_kabsch.sigma3 = 3.0;
    d.last_correspondence.outcome = CorrespondenceOutcome::Success;
    d.last_correspondence.source_count = 123;
    d.last_correspondence.processed_count = 456;
    d.last_correspondence.accepted_count = 78;
    d.last_correspondence.rejected_by_distance_count = 9;
    d.last_correspondence.search_completed = true;
    d.last_correspondence.sum_squared_distance_mm2 = 3.25;
    return d;
}

struct IcpRun {
    Status status;
    IcpResult out;
    IcpDiagnostics diag;
};

// Every call starts from sentinel output and dirty diagnostics, so every test
// also exercises output preservation and diagnostic reset.
IcpRun run_icp(const PointCloud& source, const PointCloud& target,
            const RigidTransform& T0, const IcpParameters& p) {
    IcpRun r;
    r.out = sentinel_result();
    r.diag = dirty_diagnostics();
    r.status = run_icp_point_to_point(source, target, T0, p, r.out, r.diag);
    return r;
}

struct Scenario {
    std::string name;
    PointCloud source;
    PointCloud target;
    RigidTransform T0;
    IcpParameters params{};
    IcpOutcome expected = IcpOutcome::InvalidInput;
};

IcpRun run_icp(const Scenario& s) {
    return run_icp(s.source, s.target, s.T0, s.params);
}

// SPEC §8.5 mapping of the failure produced by an existing scenario
// (registration/registration_status.hpp).
void expect_failure_classification(IcpOutcome actual) {
    namespace reg = scan_to_cad::registration;
    const reg::RegistrationClassification c = reg::classify_icp_outcome(actual);
    EXPECT_NE(c.category, reg::FailureCategory::Success);
    EXPECT_FALSE(c.reason.empty());
    switch (actual) {
        case IcpOutcome::NonFinite: EXPECT_EQ(c.status, reg::RegistrationStatus::NonFinite); break;
        case IcpOutcome::EstimatorDegenerate:
            EXPECT_EQ(c.status, reg::RegistrationStatus::EstimatorDegenerate);
            break;
        case IcpOutcome::NotConverged:
            EXPECT_EQ(c.status, reg::RegistrationStatus::IcpNotConverged);
            break;
        case IcpOutcome::QualityFailed:
            EXPECT_EQ(c.status, reg::RegistrationStatus::IcpQualityFailed);
            break;
        case IcpOutcome::Diverged: EXPECT_EQ(c.status, reg::RegistrationStatus::IcpDiverged); break;
        case IcpOutcome::InsufficientCorrespondences:
            EXPECT_FALSE(c.status.has_value());
            EXPECT_EQ(c.category, reg::FailureCategory::UnmappedFailure);
            break;
        case IcpOutcome::Success:
        case IcpOutcome::InvalidInput:
        case IcpOutcome::InternalFailure: break;
    }
}

void expect_failure(const IcpRun& r, IcpOutcome expected) {
    EXPECT_FALSE(r.status.is_ok());
    EXPECT_EQ(r.diag.outcome, expected);
    expect_failure_classification(r.diag.outcome);
    EXPECT_TRUE(is_sentinel(r.out));
}

void expect_valid_rigid(const RigidTransform& T) {
    const Matrix3d& R = T.rotation();
    EXPECT_LE((R.transpose() * R - Matrix3d::Identity()).cwiseAbs().maxCoeff(),
              kC * kEpsilon);
    EXPECT_LE(std::abs(R.determinant() - 1.0), kC * kEpsilon);
    const Matrix4d P = T.homogeneous() * T.inverse().homogeneous();
    const double s_T = std::max(T.translation_mm().cwiseAbs().maxCoeff(),
                                T.inverse().translation_mm().cwiseAbs().maxCoeff());
    EXPECT_LE((P.topLeftCorner<3, 3>() - Matrix3d::Identity()).cwiseAbs().maxCoeff(),
              kC * kEpsilon);
    const double t_block = P.topRightCorner<3, 1>().cwiseAbs().maxCoeff();
    EXPECT_LE(t_block, kC * kEpsilon * std::max(1.0, s_T));
}

void expect_success_finite(const IcpRun& r) {
    EXPECT_TRUE(r.status.is_ok());
    EXPECT_EQ(r.diag.outcome, IcpOutcome::Success);
    EXPECT_FALSE(is_sentinel(r.out));
    EXPECT_FALSE(r.diag.failure_iteration.has_value());
    EXPECT_TRUE(r.out.T_scan_to_cad_est.homogeneous().allFinite());
    EXPECT_TRUE(r.out.final_evaluation.fitness.has_value());
    EXPECT_TRUE(r.out.final_evaluation.inlier_rmse_mm.has_value());
    if (r.out.final_evaluation.fitness) {
        EXPECT_TRUE(std::isfinite(*r.out.final_evaluation.fitness));
    }
    if (r.out.final_evaluation.inlier_rmse_mm) {
        EXPECT_TRUE(std::isfinite(*r.out.final_evaluation.inlier_rmse_mm));
    }
    for (const IcpIterationRecord& rec : r.diag.iterations) {
        EXPECT_TRUE(std::isfinite(rec.rotation_increment_rad));
        EXPECT_TRUE(std::isfinite(rec.translation_increment_mm));
    }
}

// ---- Scenario builders (shared by detailed tests and the reuse loops) ----

Scenario lattice_scenario(const std::string& name, IcpOutcome expected) {
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    const RigidTransform T0 = lattice_initial_pose(f, Vector3d::Zero());
    Scenario s;
    s.name = name;
    s.source = f.source;
    s.target = f.target;
    s.T0 = T0;
    s.params = base_params(scale_with(f, T0), 4.0);
    s.expected = expected;
    return s;
}

Scenario sc_none_accepted() {
    Scenario s = lattice_scenario("none_accepted", IcpOutcome::InsufficientCorrespondences);
    s.T0 = make_transform(Matrix3d::Identity(), Vector3d(500, 0, 0));
    s.params.kabsch.coordinate_scale_mm = 600.0;
    return s;
}

Scenario sc_below_min() {
    Scenario s = lattice_scenario("below_min", IcpOutcome::InsufficientCorrespondences);
    s.params.correspondence.min_correspondences = s.source.size() + 1;
    return s;
}

// Three sources 1e154 mm from a single target point: each d2 = 1e308 is
// finite, their sum overflows (see test_correspondences.cpp).
Scenario sc_aborted_search() {
    Scenario s;
    s.name = "aborted_search_overflow";
    s.source = make_cloud({Vector3d(1e154, 0, 0), Vector3d(0, 1e154, 0),
                           Vector3d(0, 0, 1e154)});
    s.target = make_cloud({Vector3d(0, 0, 0)});
    s.params = base_params(1e154, 1.2e154);
    s.expected = IcpOutcome::NonFinite;
    return s;
}

Scenario sc_collinear() {
    Points pts;
    for (int i = 0; i < 6; ++i) pts.emplace_back(10.0 * i, 5.0 * i, 2.5 * i);
    Scenario s;
    s.name = "collinear_source";
    s.source = make_cloud(pts);
    s.target = make_cloud(pts);
    s.params = base_params(60.0, 4.0);
    s.expected = IcpOutcome::EstimatorDegenerate;
    return s;
}

Scenario sc_coincident() {
    Scenario s;
    s.name = "coincident_source";
    s.source = make_cloud({Vector3d(3, 4, 5), Vector3d(3, 4, 5),
                           Vector3d(3, 4, 5), Vector3d(3, 4, 5)});
    s.target = make_cloud({Vector3d(3, 4, 5), Vector3d(60, 0, 0), Vector3d(0, 60, 0)});
    s.params = base_params(60.0, 4.0);
    s.expected = IcpOutcome::EstimatorDegenerate;
    return s;
}

Scenario sc_not_converged() {
    Scenario s = lattice_scenario("not_converged", IcpOutcome::NotConverged);
    s.params.rotation_threshold_rad = 0.0;  // strict "<" is never met
    s.params.translation_threshold_mm = 0.0;
    s.params.max_iterations = 3;
    return s;
}

struct Baseline {
    Fixture f;
    RigidTransform T0;
    IcpParameters p{};
    IcpRun run;
};

// Noisy fixture, max distance 6 mm, noise-driven final RMSE ~0.17 mm. All
// source points lie 80 mm from the lattice (outliers) or within ~0.5 mm.
Baseline noisy_baseline() {
    Baseline b;
    b.f = make_noisy_fixture();
    b.T0 = lattice_initial_pose(b.f, Vector3d::Zero());
    b.p = base_params(scale_with(b.f, b.T0), 6.0);
    b.run = run_icp(b.f.source, b.f.target, b.T0, b.p);
    return b;
}

Scenario sc_quality(bool rmse_branch) {
    const Baseline b = noisy_baseline();
    Scenario s;
    s.name = rmse_branch ? "quality_rmse" : "quality_fitness";
    s.source = b.f.source;
    s.target = b.f.target;
    s.T0 = b.T0;
    s.params = b.p;
    if (rmse_branch) {
        s.params.max_inlier_rmse_mm =
            std::nextafter(*b.run.out.final_evaluation.inlier_rmse_mm, 0.0);
    } else {
        s.params.min_fitness =
            std::nextafter(*b.run.out.final_evaluation.fitness, 2.0);
    }
    s.expected = IcpOutcome::QualityFailed;
    return s;
}

// Exact-arithmetic RMSE-increase fixture. CAD points Q0..Q3 are 100 mm apart.
// Sources 0..2 sit at Q + (0.5,0,0); source 3 at Q3 + (4.25,0,0). With maximum
// distance 4 mm, source 3 (4.25 mm) is initially rejected. The update is a pure
// translation (-0.5,0,0) (exact rigid offset of the three accepted pairs), after
// which source 3 is 3.75 mm from Q3 and accepted:
//   RMSE_pre  = sqrt(3 * 0.25 / 3)            = 0.5
//   RMSE_post = sqrt((0+0+0+3.75^2) / 4)      = 1.875   (3.75^2 = 14.0625)
//   D         = 1.375 mm (exact in double arithmetic)
constexpr double kRmseJump = 1.375;

Points rmse_fixture_targets() {
    return {Vector3d(0, 0, 0), Vector3d(100, 0, 0), Vector3d(0, 100, 0),
            Vector3d(0, 0, 100)};
}
Points rmse_fixture_sources() {
    return {Vector3d(0.5, 0, 0), Vector3d(100.5, 0, 0), Vector3d(0.5, 100, 0),
            Vector3d(4.25, 0, 100)};
}

Scenario rmse_scenario(const std::string& name, double tolerance_mm,
                       IcpOutcome expected) {
    Scenario s;
    s.name = name;
    s.source = make_cloud(rmse_fixture_sources());
    s.target = make_cloud(rmse_fixture_targets());
    s.params = base_params(150.0, 4.0);
    s.params.max_inlier_rmse_mm = 10.0;
    s.params.rmse_increase_tolerance_mm = tolerance_mm;
    s.expected = expected;
    return s;
}

// Lattice fixture around (40,-30,50) mm and a non-identity T_0 (far from the
// origin, with a non-axis rotation). Used for composition and bound tests.
struct FarCase {
    Fixture f;
    RigidTransform T0;
    IcpParameters p{};
};

FarCase far_case() {
    FarCase c;
    const Vector3d center(40, -30, 50);
    c.f = make_lattice_fixture(center);
    c.T0 = lattice_initial_pose(c.f, center);
    c.p = base_params(scale_with(c.f, c.T0), 4.0);
    return c;
}

Matrix4d product(const Matrix4d& A, const Matrix4d& B) { return A * B; }

struct UpdateOneExpectation {
    RigidTransform delta;
    Matrix4d T1;          // Delta . T0 (manual 4x4 product)
    double rel_angle;     // of T1 . T0^-1 (general 4x4 inverse)
    double rel_trans;     // |translation of T1 . T0^-1|
};

UpdateOneExpectation expect_update_one(const FarCase& c) {
    UpdateOneExpectation e;
    e.delta = kabsch_increment(c.f, c.T0, c.p);
    const Matrix4d T0 = c.T0.homogeneous();
    e.T1 = product(e.delta.homogeneous(), T0);
    const Matrix4d rel = product(e.T1, T0.inverse());
    e.rel_angle = geodesic_rad(Matrix3d(rel.topLeftCorner<3, 3>()), Matrix3d::Identity());
    e.rel_trans = rel.topRightCorner<3, 1>().norm();
    return e;
}

// Cumulative-bound divergence. Margin 1e-6 (relative) is far above the
// numerical discrepancy c * eps * m (asserted) and far below the difference
// to every alternative semantics (asserted in the test).
constexpr double kBoundMargin = 1e-6;

Scenario sc_bound(bool rotation_limit, bool below, IcpOutcome expected,
                  const std::string& name) {
    const FarCase c = far_case();
    const UpdateOneExpectation e = expect_update_one(c);
    Scenario s;
    s.name = name;
    s.source = c.f.source;
    s.target = c.f.target;
    s.T0 = c.T0;
    s.params = c.p;
    const double factor = below ? 1.0 - kBoundMargin : 1.0 + kBoundMargin;
    if (rotation_limit) {
        s.params.max_rotation_from_initial_rad = e.rel_angle * factor;
    } else {
        s.params.max_translation_from_initial_mm = e.rel_trans * factor;
    }
    s.expected = expected;
    return s;
}

// Six CAD points; sources are offset by +5.9 mm in x except the last, offset by
// -5.9 mm. Maximum distance 6 mm and minimum 6 correspondences: all six are
// accepted initially, and after the first update (least-squares compromise)
// at least one pair exceeds 6 mm (asserted by brute force in the test).
Points insufficient_targets() {
    return {Vector3d(0, 0, 0),   Vector3d(100, 0, 0),   Vector3d(0, 100, 0),
            Vector3d(0, 0, 100), Vector3d(100, 100, 0), Vector3d(100, 0, 100)};
}
Points insufficient_sources() {
    Points s = insufficient_targets();
    for (Vector3d& p : s) p += Vector3d(5.9, 0, 0);
    s.back() = insufficient_targets().back() + Vector3d(-5.9, 0, 0);
    return s;
}

Scenario sc_insufficient_after_update() {
    Scenario s;
    s.name = "insufficient_after_update";
    s.source = make_cloud(insufficient_sources());
    s.target = make_cloud(insufficient_targets());
    s.params = base_params(150.0, 6.0);
    s.params.correspondence.min_correspondences = 6;
    s.expected = IcpOutcome::InsufficientCorrespondences;
    return s;
}

Scenario sc_invalid_iterations() {
    Scenario s = lattice_scenario("max_iterations_zero", IcpOutcome::InvalidInput);
    s.params.max_iterations = 0;
    return s;
}

Scenario sc_cloud_case(const std::string& name, const PointCloud& source,
                       const PointCloud& target, IcpOutcome expected) {
    Scenario s = lattice_scenario(name, expected);
    s.source = source;
    s.target = target;
    return s;
}

Scenario sc_loose_initial() {
    Scenario s = lattice_scenario("loose_initial_transform", IcpOutcome::InvalidInput);
    // Scaling by (1 + 1e-5) gives |R^T R - I| ~ 2e-5: valid at 1e-3, invalid
    // at the ICP's kabsch.rotation_tolerance (1e-12).
    const Matrix3d R = s.T0.rotation() * (1.0 + 1e-5);
    s.T0 = make_transform(R, s.T0.translation_mm(), 1e-3);
    EXPECT_GT((R.transpose() * R - Matrix3d::Identity()).cwiseAbs().maxCoeff(),
              s.params.kabsch.rotation_tolerance);
    return s;
}

Scenario sc_overflow() {
    Scenario s;
    s.name = "transformed_points_overflow";
    s.source = make_cloud({Vector3d(1e308, 0, 0), Vector3d(0, 1e308, 0),
                           Vector3d(0, 0, 1e308)});
    s.target = make_cloud({Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0)});
    s.T0 = make_transform(Matrix3d::Identity(), Vector3d(1e308, 1e308, 1e308));
    // Scale 1: s^2 stays finite for Kabsch parameter validation; only the
    // transformed coordinates overflow.
    s.params = base_params(1.0, 1.0);
    s.expected = IcpOutcome::NonFinite;
    return s;
}

std::vector<Scenario> all_failure_scenarios() {
    std::vector<Scenario> v;
    v.push_back(sc_none_accepted());
    v.push_back(sc_below_min());
    v.push_back(sc_aborted_search());
    v.push_back(sc_insufficient_after_update());
    v.push_back(sc_collinear());
    v.push_back(sc_coincident());
    v.push_back(sc_not_converged());
    v.push_back(sc_quality(true));
    v.push_back(sc_quality(false));
    v.push_back(rmse_scenario("diverged_rmse", kRmseJump - 1e-6, IcpOutcome::Diverged));
    v.push_back(sc_bound(false, true, IcpOutcome::Diverged, "diverged_translation"));
    v.push_back(sc_bound(true, true, IcpOutcome::Diverged, "diverged_rotation"));
    v.push_back(sc_invalid_iterations());
    v.push_back(sc_loose_initial());
    v.push_back(sc_overflow());
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    v.push_back(sc_cloud_case("empty_source", PointCloud(), f.target, IcpOutcome::InvalidInput));
    v.push_back(sc_cloud_case("empty_target", f.source, PointCloud(), IcpOutcome::InvalidInput));
    Points bad_source = f.source_pts;
    bad_source[3].y() = kNaN;
    v.push_back(sc_cloud_case("nonfinite_source", make_cloud(bad_source), f.target,
                              IcpOutcome::NonFinite));
    Points bad_target = f.target_pts;
    bad_target[5].z() = kInf;
    v.push_back(sc_cloud_case("nonfinite_target", f.source, make_cloud(bad_target),
                              IcpOutcome::NonFinite));
    return v;
}

// ---- Tests ---------------------------------------------------------------

TEST(IcpEigenTest, IdentityAlignmentOfSubsetConvergesAtFullFitness) {
    // Fixture: near lattice, source = every third CAD point (T_true = identity
    // here), T_0 = identity; distances are exactly 0 and the first update is a
    // Kabsch problem with exact pairing (u = 1).
    SeededRng rng(kSeed);
    const Points target = make_lattice_target(Vector3d::Zero(), rng);
    const Fixture f = build_fixture(target, 3, RigidTransform());
    for (std::size_t i = 0; i < f.source_pts.size(); ++i) {
        ASSERT_TRUE(f.source_pts[i] == f.target_pts[3 * i]);  // exact subset
    }
    const double m = f.m;
    IcpParameters p = base_params(m, 4.0);
    const double b_angle = angle_bound(f.source_pts, m);
    ASSERT_GT(p.rotation_threshold_rad, 10.0 * rot_bound(b_angle, 1));
    ASSERT_GT(p.translation_threshold_mm, 10.0 * trans_bound(b_angle, m, 1));

    const IcpRun r = run_icp(f.source, f.target, RigidTransform(), p);
    expect_success_finite(r);
    EXPECT_EQ(r.out.iteration_count, 1u);
    ASSERT_TRUE(r.diag.initial_evaluation.has_value());
    EXPECT_EQ(*r.diag.initial_evaluation->fitness, 1.0);
    EXPECT_EQ(*r.diag.initial_evaluation->inlier_rmse_mm, 0.0);  // exact subset
    EXPECT_EQ(r.out.final_evaluation.source_count, f.source_pts.size());
    EXPECT_EQ(r.out.final_evaluation.accepted_count, f.source_pts.size());
    EXPECT_EQ(r.out.final_evaluation.rejected_by_distance_count, 0u);
    ASSERT_TRUE(r.out.final_evaluation.fitness.has_value());
    EXPECT_EQ(*r.out.final_evaluation.fitness, 1.0);

    const double b_fit = b_angle * max_point_norm(f.source_pts) + trans_bound(b_angle, m, 1);
    const double rmse = *r.out.final_evaluation.inlier_rmse_mm;
    report("identity_rmse_mm", rmse, b_fit);
    EXPECT_LE(rmse, b_fit);
    const double ang = geodesic_rad(r.out.T_scan_to_cad_est.rotation(), Matrix3d::Identity());
    const double tr = r.out.T_scan_to_cad_est.translation_mm().norm();
    report("identity_rotation_rad", ang, rot_bound(b_angle, 1));
    report("identity_translation_mm", tr, trans_bound(b_angle, m, 1));
    EXPECT_LE(ang, rot_bound(b_angle, 1));
    EXPECT_LE(tr, trans_bound(b_angle, m, 1));
    expect_valid_rigid(r.out.T_scan_to_cad_est);
}

TEST(IcpEigenTest, ExactPairingRecoversTruthAtNumericalPrecision) {
    // Near lattice, T_0 != truth. Pairing is the identity pairing from update 1
    // (asserted), so update 1 recovers the truth to the Kabsch bound and update
    // 2 is the identity increment: iteration_count == 2, u = 2 in the bounds.
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    const RigidTransform T0 = lattice_initial_pose(f, Vector3d::Zero());
    const double m = scale_with(f, T0);
    const IcpParameters p = base_params(m, 4.0);
    ASSERT_TRUE(pairing_is_own(f, T0, 4.0));
    ASSERT_TRUE(pairing_is_own(f, f.T_true, 4.0));
    ASSERT_GT(geodesic_rad(T0.rotation(), f.T_true.rotation()), 1e-3);  // not the truth

    const double b_angle = angle_bound(f.source_pts, m);
    ASSERT_GT(p.rotation_threshold_rad, 10.0 * rot_bound(b_angle, 1));
    ASSERT_GT(p.translation_threshold_mm, 10.0 * trans_bound(b_angle, m, 1));

    const IcpRun r = run_icp(f.source, f.target, T0, p);
    expect_success_finite(r);
    EXPECT_EQ(r.out.iteration_count, 2u);
    ASSERT_EQ(r.diag.iterations.size(), 2u);
    EXPECT_GT(r.diag.iterations[0].rotation_increment_rad, 1e-3);  // real first move

    const double rot_err = geodesic_rad(r.out.T_scan_to_cad_est.rotation(), f.T_true.rotation());
    const double t_err = (r.out.T_scan_to_cad_est.translation_mm() -
                          f.T_true.translation_mm()).norm();
    const double b_rot = rot_bound(b_angle, 2);
    const double b_t = trans_bound(b_angle, m, 2);
    report("exact_pairing_rotation_error_rad", rot_err, b_rot);
    report("exact_pairing_translation_error_mm", t_err, b_t);
    EXPECT_LE(rot_err, b_rot);
    EXPECT_LE(t_err, b_t);
    expect_valid_rigid(r.out.T_scan_to_cad_est);

    const double rmse = *r.out.final_evaluation.inlier_rmse_mm;
    const double b_fit = b_angle * max_point_norm(f.source_pts) + trans_bound(b_angle, m, 2);
    report("exact_pairing_final_rmse_mm", rmse, b_fit);
    EXPECT_LE(rmse, b_fit);
    EXPECT_EQ(*r.out.final_evaluation.fitness, 1.0);
    // RMSE falls from the initial evaluation (SPEC §15.1 slack c * eps * m).
    EXPECT_GT(*r.diag.initial_evaluation->inlier_rmse_mm, 1e3 * b_fit);
}

// Shared by the multi-update recovery and repeatability tests.
struct SurfaceCase {
    Fixture f;
    RigidTransform T0;
    IcpParameters p{};
};

SurfaceCase surface_case() {
    SurfaceCase c;
    c.f = make_surface_fixture();
    c.T0 = surface_initial_pose(c.f);
    c.p = base_params(scale_with(c.f, c.T0), 25.0);
    c.p.max_iterations = 5000;
    return c;
}

TEST(IcpEigenTest, MultiUpdateRecoveryOnCurvedSurfaceEndsInExactPairing) {
    // Derivation of the recovery tolerance (independent of the observed result).
    // The run needs n >= 3 updates (asserted). Re-running with
    // max_iterations = n - 1 yields T_{n-1} as last_evaluated_transform. The
    // test verifies by brute force that the pairing at T_{n-1} is the exact
    // pairing (source_i <-> its own CAD point, all accepted); update n is then
    // a noise-free Kabsch problem and, by the analysis in the header comment,
    // T_n = Delta_n T_{n-1} equals the truth to B_rot(1) and B_t(1) with
    // m including |t_{n-1}|. This bound comes from the exact-pairing end state
    // and double-precision analysis, not from the observed value; the surface
    // geometry only has to bring the iteration into the exact-pairing basin
    // (CAD point separation >= 1.8 mm), which is asserted, not assumed.
    const SurfaceCase c = surface_case();
    ASSERT_FALSE(pairing_is_own(c.f, c.T0, 25.0));  // update 1 cannot suffice
    const IcpRun r = run_icp(c.f.source, c.f.target, c.T0, c.p);
    expect_success_finite(r);
    const std::size_t n = r.out.iteration_count;
    EXPECT_GE(n, 3u);
    ASSERT_EQ(r.diag.iterations.size(), n);
    ASSERT_GE(n, 2u);

    // RMSE falls from the initial evaluation to the final one, and never rises
    // by more than the SPEC §15.1 slack between consecutive evaluations
    // (accepted set constant: everything is accepted at 25 mm).
    const double slack = kC * kEpsilon * scale_with(c.f, c.T0);
    ASSERT_TRUE(r.diag.initial_evaluation.has_value());
    const double rmse0 = *r.diag.initial_evaluation->inlier_rmse_mm;
    const double rmse_n = *r.out.final_evaluation.inlier_rmse_mm;
    std::cout << "[residual] surface_iterations = " << n << ", rmse_initial_mm = "
              << rmse0 << ", rmse_final_mm = " << rmse_n << "\n";
    EXPECT_GT(rmse0, rmse_n);
    for (const IcpIterationRecord& rec : r.diag.iterations) {
        ASSERT_TRUE(rec.post_update.has_value());
        EXPECT_EQ(rec.pre_update.accepted_count, c.f.source_pts.size());
        EXPECT_LE(*rec.post_update->inlier_rmse_mm,
                  *rec.pre_update.inlier_rmse_mm + slack);
    }

    IcpParameters p_prev = c.p;
    p_prev.max_iterations = n - 1;
    const IcpRun prev = run_icp(c.f.source, c.f.target, c.T0, p_prev);
    expect_failure(prev, IcpOutcome::NotConverged);
    ASSERT_TRUE(prev.diag.has_last_evaluated_transform);
    const RigidTransform T_prev = prev.diag.last_evaluated_transform;
    ASSERT_TRUE(pairing_is_own(c.f, T_prev, 25.0));
    EXPECT_EQ(brute_eval(c.f.source_pts, c.f.target_pts, T_prev, 25.0).accepted,
              c.f.source_pts.size());

    const double m = std::max(scale_with(c.f, c.T0), scale_with(c.f, T_prev));
    Points at_prev;
    for (const Vector3d& p : c.f.source_pts) at_prev.push_back(T_prev.apply(p));
    const double b_angle = angle_bound(at_prev, m);
    const double b_rot = rot_bound(b_angle, 1);
    const double b_t = trans_bound(b_angle, m, 1);
    const double rot_err = geodesic_rad(r.out.T_scan_to_cad_est.rotation(),
                                        c.f.T_true.rotation());
    const double t_err = (r.out.T_scan_to_cad_est.translation_mm() -
                          c.f.T_true.translation_mm()).norm();
    report("surface_rotation_error_rad", rot_err, b_rot);
    report("surface_translation_error_mm", t_err, b_t);
    EXPECT_LE(rot_err, b_rot);
    EXPECT_LE(t_err, b_t);
    const double b_fit = b_angle * max_point_norm(at_prev) + b_t;
    report("surface_final_rmse_mm", rmse_n, b_fit);
    EXPECT_LE(rmse_n, b_fit);
    expect_valid_rigid(r.out.T_scan_to_cad_est);
}

TEST(IcpEigenTest, CompositionOrderIsIncrementTimesCurrent) {
    // One update from a non-commuting T_0 (rotation 0.3 rad about (1,2,3) plus
    // 0.02 rad about (2,-1,1), far from the origin). The expected T_1 is
    // Delta . T_0 from brute-force pairs, Kabsch and a plain 4x4 product. The
    // library runs the same estimator on the same pairs, so the two agree to
    // rounding: rotation block c * eps, translation c * eps * m.
    const FarCase c = far_case();
    IcpParameters p = c.p;
    p.max_iterations = 1;
    p.rotation_threshold_rad = 0.0;
    p.translation_threshold_mm = 0.0;
    p.rmse_increase_tolerance_mm = 1e6;  // guard disabled for this test
    const UpdateOneExpectation e = expect_update_one(c);
    const IcpRun r = run_icp(c.f.source, c.f.target, c.T0, p);
    expect_failure(r, IcpOutcome::NotConverged);
    ASSERT_TRUE(r.diag.has_last_evaluated_transform);
    ASSERT_EQ(r.diag.iterations.size(), 1u);

    const double m = scale_with(c.f, c.T0);
    const Matrix4d got = r.diag.last_evaluated_transform.homogeneous();
    const Matrix4d swapped =
        product(c.T0.homogeneous(), e.delta.homogeneous());  // wrong order
    const double rot_diff =
        (got.topLeftCorner<3, 3>() - e.T1.topLeftCorner<3, 3>()).cwiseAbs().maxCoeff();
    const double t_diff =
        (got.topRightCorner<3, 1>() - e.T1.topRightCorner<3, 1>()).cwiseAbs().maxCoeff();
    report("composition_rotation_block", rot_diff, kC * kEpsilon);
    report("composition_translation_mm", t_diff, kC * kEpsilon * m);
    EXPECT_LE(rot_diff, kC * kEpsilon);
    EXPECT_LE(t_diff, kC * kEpsilon * m);

    // The swapped order differs by many orders of magnitude (factor 1e6 over
    // the comparison tolerance).
    const double swap_rot =
        (swapped.topLeftCorner<3, 3>() - e.T1.topLeftCorner<3, 3>()).cwiseAbs().maxCoeff();
    const double swap_t =
        (swapped.topRightCorner<3, 1>() - e.T1.topRightCorner<3, 1>()).cwiseAbs().maxCoeff();
    EXPECT_GT(swap_rot, 1e6 * kC * kEpsilon);
    EXPECT_GT(swap_t, 1e6 * kC * kEpsilon * m);

    // Increments of Delta (not of T_1): rotation angle (c * eps) and |t| of Delta.
    const double inc_rot = geodesic_rad(Matrix3d::Identity(), e.delta.rotation());
    const IcpIterationRecord& rec = r.diag.iterations[0];
    EXPECT_LE(std::abs(rec.rotation_increment_rad - inc_rot), kC * kEpsilon);
    EXPECT_LE(std::abs(rec.translation_increment_mm - e.delta.translation_mm().norm()),
              kC * kEpsilon * m);
}

TEST(IcpEigenTest, FinalMetricsMatchBruteForceAtReturnedTransform) {
    // Noisy fixture with 6 outliers 39+ mm from the CAD points and inliers
    // within ~0.5 mm; max distance 6 mm. All brute-force distances are asserted
    // to stay away from the boundary (<= max/4 or >= 4 max), so accepted and
    // rejected counts are insensitive to rounding and are compared exactly.
    const Baseline b = noisy_baseline();
    expect_success_finite(b.run);
    const double max_d = b.p.correspondence.max_distance_mm;
    const RigidTransform& T = b.run.out.T_scan_to_cad_est;
    const BruteEval e = brute_eval(b.f.source_pts, b.f.target_pts, T, max_d);
    for (const double d2 : e.d2) {
        const double d = std::sqrt(d2);
        EXPECT_TRUE(d <= 0.25 * max_d || d >= 4.0 * max_d) << "d = " << d;
    }
    const IcpEvaluation& fin = b.run.out.final_evaluation;
    EXPECT_EQ(fin.source_count, b.f.source_pts.size());
    EXPECT_EQ(fin.accepted_count, e.accepted);
    EXPECT_EQ(fin.rejected_by_distance_count, e.rejected);
    EXPECT_EQ(e.rejected, 6u);
    EXPECT_EQ(fin.accepted_count + fin.rejected_by_distance_count, fin.source_count);
    ASSERT_TRUE(fin.fitness.has_value());
    ASSERT_TRUE(fin.inlier_rmse_mm.has_value());
    const double fit_err = std::abs(*fin.fitness - e.fitness);
    const double m = scale_with(b.f, b.T0);
    const double rmse_err = std::abs(*fin.inlier_rmse_mm - e.rmse);
    report("final_fitness_error", fit_err, kC * kEpsilon * e.fitness);
    report("final_rmse_error_mm", rmse_err, kC * kEpsilon * m);
    EXPECT_LE(fit_err, kC * kEpsilon * e.fitness);
    EXPECT_LE(rmse_err, kC * kEpsilon * m);
    EXPECT_GT(*fin.inlier_rmse_mm, 0.01);  // noise-driven, far above rounding
}

TEST(IcpEigenTest, DiagnosticsAreConsistentAndStoppingRuleIsApplied) {
    const Baseline b = noisy_baseline();
    expect_success_finite(b.run);
    const IcpDiagnostics& d = b.run.diag;
    const std::size_t n = b.run.out.iteration_count;
    ASSERT_GE(n, 2u);
    ASSERT_EQ(d.iterations.size(), n);
    ASSERT_TRUE(d.initial_evaluation.has_value());
    EXPECT_TRUE(same_eval(*d.initial_evaluation, d.iterations[0].pre_update));
    EXPECT_EQ(d.initial_evaluation->accepted_count + d.initial_evaluation->rejected_by_distance_count,
              d.initial_evaluation->source_count);
    for (std::size_t k = 0; k < n; ++k) {
        const IcpIterationRecord& rec = d.iterations[k];
        EXPECT_EQ(rec.iteration, k + 1);
        EXPECT_TRUE(std::isfinite(rec.rotation_increment_rad));
        EXPECT_TRUE(std::isfinite(rec.translation_increment_mm));
        EXPECT_GE(rec.rotation_increment_rad, 0.0);
        EXPECT_LE(rec.rotation_increment_rad, kPi);
        EXPECT_GE(rec.translation_increment_mm, 0.0);
        ASSERT_TRUE(rec.post_update.has_value());
        EXPECT_EQ(rec.post_update->accepted_count + rec.post_update->rejected_by_distance_count,
                  rec.post_update->source_count);
        if (k + 1 < n) {
            EXPECT_TRUE(same_eval(*rec.post_update, d.iterations[k + 1].pre_update));
        }
        const bool both_below =
            rec.rotation_increment_rad < b.p.rotation_threshold_rad &&
            rec.translation_increment_mm < b.p.translation_threshold_mm;
        EXPECT_EQ(both_below, k + 1 == n) << "update " << (k + 1);
    }
    EXPECT_TRUE(same_eval(b.run.out.final_evaluation, *d.iterations.back().post_update));
    ASSERT_TRUE(d.has_last_evaluated_transform);
    EXPECT_TRUE(same_transform(d.last_evaluated_transform, b.run.out.T_scan_to_cad_est));
    EXPECT_TRUE(d.last_evaluated_met_min_correspondences);
    EXPECT_EQ(d.last_kabsch.outcome, KabschOutcome::Success);
    EXPECT_TRUE(d.last_correspondence.search_completed);
    EXPECT_EQ(d.last_correspondence.outcome, CorrespondenceOutcome::Success);
}

TEST(IcpEigenTest, StoppingRuleIsConjunctiveAndFinalIterationCanConverge) {
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    const RigidTransform T0 = lattice_initial_pose(f, Vector3d::Zero());
    IcpParameters p = base_params(scale_with(f, T0), 4.0);

    struct Case {
        const char* name;
        double tau_rot;
        double tau_trans;
        IcpOutcome expected;
    };
    const Case cases[] = {
        {"rotation_met_translation_never", kHuge, 0.0, IcpOutcome::NotConverged},
        {"translation_met_rotation_never", 0.0, kHuge, IcpOutcome::NotConverged},
        {"both_met_at_first_update", kHuge, kHuge, IcpOutcome::Success},
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.name);
        IcpParameters q = p;
        q.rotation_threshold_rad = c.tau_rot;
        q.translation_threshold_mm = c.tau_trans;
        q.max_iterations = 5;
        const IcpRun r = run_icp(f.source, f.target, T0, q);
        if (c.expected == IcpOutcome::Success) {
            expect_success_finite(r);
            EXPECT_EQ(r.out.iteration_count, 1u);
            EXPECT_EQ(r.diag.iterations.size(), 1u);
        } else {
            expect_failure(r, c.expected);
            EXPECT_EQ(r.diag.iterations.size(), 5u);
        }
    }

    // Convergence on the final permitted update.
    const IcpRun full = run_icp(f.source, f.target, T0, p);
    expect_success_finite(full);
    const std::size_t n = full.out.iteration_count;
    ASSERT_GE(n, 2u);
    IcpParameters exact = p;
    exact.max_iterations = n;
    const IcpRun last = run_icp(f.source, f.target, T0, exact);
    expect_success_finite(last);
    EXPECT_EQ(last.out.iteration_count, n);
    EXPECT_TRUE(same_transform(last.out.T_scan_to_cad_est, full.out.T_scan_to_cad_est));
    IcpParameters short_by_one = p;
    short_by_one.max_iterations = n - 1;
    const IcpRun short_run = run_icp(f.source, f.target, T0, short_by_one);
    expect_failure(short_run, IcpOutcome::NotConverged);
    EXPECT_EQ(short_run.diag.iterations.size(), n - 1);
}

TEST(IcpEigenTest, MaxIterationsAtSizeMaxDoesNotWrapOrPreallocate) {
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    const RigidTransform T0 = lattice_initial_pose(f, Vector3d::Zero());
    IcpParameters p = base_params(scale_with(f, T0), 4.0);
    const IcpRun baseline = run_icp(f.source, f.target, T0, p);
    expect_success_finite(baseline);
    p.max_iterations = std::numeric_limits<std::size_t>::max();
    const IcpRun r = run_icp(f.source, f.target, T0, p);
    expect_success_finite(r);
    EXPECT_EQ(r.out.iteration_count, baseline.out.iteration_count);
    EXPECT_LE(r.out.iteration_count, 10u);
}

TEST(IcpEigenTest, InsufficientCorrespondencesAreTypedAndKeepCompletedSearchMetrics) {
    const double m = 600.0;
    {
        SCOPED_TRACE("none accepted");
        const Scenario s = sc_none_accepted();
        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::InsufficientCorrespondences);
        ASSERT_TRUE(r.diag.initial_evaluation.has_value());
        EXPECT_EQ(r.diag.initial_evaluation->source_count, s.source.size());
        EXPECT_EQ(r.diag.initial_evaluation->accepted_count, 0u);
        EXPECT_EQ(r.diag.initial_evaluation->rejected_by_distance_count, s.source.size());
        ASSERT_TRUE(r.diag.initial_evaluation->fitness.has_value());
        EXPECT_EQ(*r.diag.initial_evaluation->fitness, 0.0);
        EXPECT_FALSE(r.diag.initial_evaluation->inlier_rmse_mm.has_value());
        EXPECT_TRUE(r.diag.iterations.empty());
        EXPECT_FALSE(r.diag.failure_iteration.has_value());
        EXPECT_TRUE(r.diag.has_last_evaluated_transform);
        EXPECT_TRUE(same_transform(r.diag.last_evaluated_transform, s.T0));
        EXPECT_FALSE(r.diag.last_evaluated_met_min_correspondences);
        EXPECT_TRUE(r.diag.last_correspondence.search_completed);
        EXPECT_EQ(r.diag.last_correspondence.outcome, CorrespondenceOutcome::NoCorrespondences);
        EXPECT_EQ(r.diag.last_kabsch.outcome, KabschOutcome::InvalidInput);  // never called
    }
    {
        SCOPED_TRACE("accepted below minimum, metrics retained");
        const Fixture f = make_lattice_fixture(Vector3d::Zero());
        const Scenario s = sc_below_min();
        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::InsufficientCorrespondences);
        ASSERT_TRUE(r.diag.initial_evaluation.has_value());
        const BruteEval e = brute_eval(f.source_pts, f.target_pts, s.T0, 4.0);
        EXPECT_EQ(r.diag.initial_evaluation->accepted_count, e.accepted);
        EXPECT_EQ(e.accepted, f.source_pts.size());
        EXPECT_EQ(r.diag.initial_evaluation->rejected_by_distance_count, 0u);
        EXPECT_EQ(*r.diag.initial_evaluation->fitness, 1.0);
        ASSERT_TRUE(r.diag.initial_evaluation->inlier_rmse_mm.has_value());
        EXPECT_LE(std::abs(*r.diag.initial_evaluation->inlier_rmse_mm - e.rmse),
                  kC * kEpsilon * scale_with(f, s.T0));
        EXPECT_TRUE(r.diag.iterations.empty());
        EXPECT_FALSE(r.diag.last_evaluated_met_min_correspondences);
        EXPECT_TRUE(r.diag.has_last_evaluated_transform);
    }
    {
        SCOPED_TRACE("aborted search");
        const IcpRun r = run_icp(sc_aborted_search());
        expect_failure(r, IcpOutcome::NonFinite);
        EXPECT_FALSE(r.diag.initial_evaluation.has_value());
        EXPECT_FALSE(r.diag.last_correspondence.search_completed);
        EXPECT_NE(r.diag.last_correspondence.outcome, CorrespondenceOutcome::Success);
        EXPECT_FALSE(r.diag.has_last_evaluated_transform);
        EXPECT_TRUE(r.diag.iterations.empty());
    }
    {
        SCOPED_TRACE("insufficient after first update");
        const Scenario s = sc_insufficient_after_update();
        const Points src = insufficient_sources();
        const Points tgt = insufficient_targets();
        // Independent expectation: all six accepted at T_0, fewer after Delta.
        const BruteEval pre = brute_eval(src, tgt, s.T0, 6.0);
        ASSERT_EQ(pre.accepted, 6u);
        std::vector<Vector3d> sv;
        std::vector<Vector3d> tv;
        for (std::size_t i = 0; i < src.size(); ++i) {
            sv.push_back(s.T0.apply(src[i]));
            tv.push_back(tgt[pre.nn[i]]);
        }
        RigidTransform delta;
        KabschDiagnostics kd;
        ASSERT_TRUE(estimate_rigid_kabsch(sv, tv, s.params.kabsch, delta, kd).is_ok());
        const RigidTransform T1 = make_transform(
            delta.rotation() * s.T0.rotation(),
            delta.rotation() * s.T0.translation_mm() + delta.translation_mm());
        const BruteEval post = brute_eval(src, tgt, T1, 6.0);
        ASSERT_LT(post.accepted, 6u);
        ASSERT_GT(post.accepted, 0u);
        for (const double d2 : post.d2) {  // away from the 6 mm boundary
            EXPECT_GT(std::abs(std::sqrt(d2) - 6.0), 0.05);
        }

        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::InsufficientCorrespondences);
        ASSERT_EQ(r.diag.iterations.size(), 1u);
        EXPECT_EQ(r.diag.failure_iteration, std::optional<std::size_t>(1u));
        const IcpIterationRecord& rec = r.diag.iterations[0];
        EXPECT_EQ(rec.pre_update.accepted_count, 6u);
        ASSERT_TRUE(rec.post_update.has_value());
        EXPECT_EQ(rec.post_update->accepted_count, post.accepted);
        EXPECT_EQ(rec.post_update->rejected_by_distance_count, post.rejected);
        ASSERT_TRUE(rec.post_update->fitness.has_value());
        EXPECT_EQ(*rec.post_update->fitness, post.fitness);
        ASSERT_TRUE(rec.post_update->inlier_rmse_mm.has_value());
        EXPECT_LE(std::abs(*rec.post_update->inlier_rmse_mm - post.rmse),
                  kC * kEpsilon * m);
        ASSERT_TRUE(r.diag.has_last_evaluated_transform);
        const Matrix4d got = r.diag.last_evaluated_transform.homogeneous();
        EXPECT_LE((got - T1.homogeneous()).cwiseAbs().maxCoeff(), kC * kEpsilon * m);
        EXPECT_FALSE(same_transform(r.diag.last_evaluated_transform, s.T0));
        EXPECT_FALSE(r.diag.last_evaluated_met_min_correspondences);
    }
}

TEST(IcpEigenTest, DegenerateGeometryIsReportedBeforeAnyRecord) {
    for (const Scenario& s : {sc_collinear(), sc_coincident()}) {
        SCOPED_TRACE(s.name);
        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::EstimatorDegenerate);
        EXPECT_EQ(r.diag.last_kabsch.outcome, KabschOutcome::Degenerate);
        EXPECT_EQ(r.diag.failure_iteration, std::optional<std::size_t>(1u));
        EXPECT_TRUE(r.diag.iterations.empty());
        ASSERT_TRUE(r.diag.initial_evaluation.has_value());
        EXPECT_EQ(r.diag.initial_evaluation->accepted_count, s.source.size());
        EXPECT_TRUE(r.diag.has_last_evaluated_transform);
    }
}

TEST(IcpEigenTest, QualityChecksAreInclusiveAndOnlyFollowConvergence) {
    const Baseline b = noisy_baseline();
    expect_success_finite(b.run);
    const double rmse = *b.run.out.final_evaluation.inlier_rmse_mm;
    const double fitness = *b.run.out.final_evaluation.fitness;
    const std::size_t n = b.run.out.iteration_count;

    // Same trajectory (quality is evaluated only after convergence): a bound
    // equal to the run's own final value passes (inclusive); the next
    // representable value on the failing side fails.
    {
        IcpParameters p = b.p;
        p.max_inlier_rmse_mm = rmse;
        expect_success_finite(run_icp(b.f.source, b.f.target, b.T0, p));
        p.min_fitness = fitness;
        expect_success_finite(run_icp(b.f.source, b.f.target, b.T0, p));
    }
    for (const Scenario& s : {sc_quality(true), sc_quality(false)}) {
        SCOPED_TRACE(s.name);
        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::QualityFailed);
        EXPECT_EQ(r.diag.iterations.size(), n);  // records retained
        ASSERT_TRUE(r.diag.has_last_evaluated_transform);
        EXPECT_TRUE(same_transform(r.diag.last_evaluated_transform,
                                   b.run.out.T_scan_to_cad_est));
        ASSERT_FALSE(r.diag.iterations.empty());
        EXPECT_TRUE(r.diag.iterations.back().post_update.has_value());
    }
    {
        SCOPED_TRACE("unconverged with failing quality");
        IcpParameters p = b.p;
        p.rotation_threshold_rad = 0.0;
        p.translation_threshold_mm = 0.0;
        p.max_iterations = 3;
        p.max_inlier_rmse_mm = 0.0;
        p.min_fitness = 1.0;
        expect_failure(run_icp(b.f.source, b.f.target, b.T0, p), IcpOutcome::NotConverged);
    }
}

TEST(IcpEigenTest, DivergenceOnCumulativeBoundsUsesRelativeTransformToInitial) {
    const FarCase c = far_case();
    const UpdateOneExpectation e = expect_update_one(c);
    const double m = scale_with(c.f, c.T0);
    // Preconditions: numerical agreement far below the margin, and alternative
    // semantics (absolute T_1, or t_1 - t_0 / angle of R_1 R_0^T difference of
    // translation parts) differ clearly from T_1 T_0^-1.
    ASSERT_LT(kC * kEpsilon * m, 1e-3 * kBoundMargin * e.rel_trans);
    ASSERT_LT(kC * kEpsilon, 1e-3 * kBoundMargin * e.rel_angle);
    const Vector3d t0 = c.T0.translation_mm();
    const Vector3d t1 = e.T1.topRightCorner<3, 1>();
    EXPECT_GT(std::abs(t1.norm() - e.rel_trans), 100.0 * kBoundMargin * e.rel_trans);
    EXPECT_GT(std::abs((t1 - t0).norm() - e.rel_trans), 100.0 * kBoundMargin * e.rel_trans);
    const Matrix3d R1 = e.T1.topLeftCorner<3, 3>();
    EXPECT_GT(std::abs(geodesic_rad(R1, Matrix3d::Identity()) - e.rel_angle),
              100.0 * kBoundMargin * e.rel_angle);
    report("bound_expected_rel_translation_mm", e.rel_trans, 0.0);
    report("bound_expected_rel_rotation_rad", e.rel_angle, 0.0);

    struct Case {
        bool rotation_limit;
        bool below;
    };
    for (const Case cs : {Case{false, true}, Case{false, false}, Case{true, true},
                          Case{true, false}}) {
        SCOPED_TRACE(std::string(cs.rotation_limit ? "rotation" : "translation") +
                     (cs.below ? " limit just below" : " limit just above"));
        const Scenario s = sc_bound(cs.rotation_limit, cs.below,
                                    cs.below ? IcpOutcome::Diverged : IcpOutcome::Success,
                                    "bound");
        const IcpRun r = run_icp(s);
        if (cs.below) {
            expect_failure(r, IcpOutcome::Diverged);
            EXPECT_EQ(r.diag.failure_iteration, std::optional<std::size_t>(1u));
            ASSERT_EQ(r.diag.iterations.size(), 1u);
            EXPECT_FALSE(r.diag.iterations[0].post_update.has_value());  // not built
            EXPECT_TRUE(same_eval(r.diag.iterations[0].pre_update, *r.diag.initial_evaluation));
            // The last completed search is the initial one, at T_0.
            ASSERT_TRUE(r.diag.has_last_evaluated_transform);
            EXPECT_TRUE(same_transform(r.diag.last_evaluated_transform, c.T0));
        } else {
            expect_success_finite(r);
            EXPECT_EQ(r.out.iteration_count, 2u);
        }
    }
}

TEST(IcpEigenTest, DivergenceOnRmseIncreaseWhenAcceptedSetGrows) {
    // Independent proof of D with the exact-arithmetic fixture (see
    // rmse_scenario): brute force at T_0 and at the exact translation -0.5 mm.
    const Points src = rmse_fixture_sources();
    const Points tgt = rmse_fixture_targets();
    const BruteEval pre = brute_eval(src, tgt, RigidTransform(), 4.0);
    const RigidTransform T1_exact =
        make_transform(Matrix3d::Identity(), Vector3d(-0.5, 0, 0));
    const BruteEval post = brute_eval(src, tgt, T1_exact, 4.0);
    ASSERT_EQ(pre.accepted, 3u);
    ASSERT_EQ(post.accepted, 4u);
    EXPECT_EQ(pre.rmse, 0.5);            // exact: sqrt(0.75 / 3)
    EXPECT_EQ(post.rmse, 1.875);         // exact: sqrt(14.0625 / 4)
    const double D = post.rmse - pre.rmse;
    ASSERT_EQ(D, kRmseJump);
    ASSERT_GT(D, 0.0);

    const double m = 150.0;
    const double num = 2.0 * kC * kEpsilon * m;  // two RMSE values, c * eps * m each
    const IcpRun below =
        run_icp(rmse_scenario("below", D - 1e-6, IcpOutcome::Diverged));
    expect_failure(below, IcpOutcome::Diverged);
    EXPECT_EQ(below.diag.failure_iteration, std::optional<std::size_t>(1u));
    ASSERT_EQ(below.diag.iterations.size(), 1u);
    const IcpIterationRecord& rec = below.diag.iterations[0];
    ASSERT_TRUE(rec.post_update.has_value());
    EXPECT_EQ(rec.pre_update.accepted_count, 3u);
    EXPECT_EQ(rec.post_update->accepted_count, 4u);
    EXPECT_LE(std::abs(*rec.pre_update.inlier_rmse_mm - pre.rmse), kC * kEpsilon * m);
    EXPECT_LE(std::abs(*rec.post_update->inlier_rmse_mm - post.rmse), kC * kEpsilon * m);
    EXPECT_GT(*rec.post_update->inlier_rmse_mm - *rec.pre_update.inlier_rmse_mm, D - num);
    ASSERT_TRUE(below.diag.has_last_evaluated_transform);
    EXPECT_LE((below.diag.last_evaluated_transform.homogeneous() - T1_exact.homogeneous())
                  .cwiseAbs().maxCoeff(),
              kC * kEpsilon * m);
    EXPECT_TRUE(below.diag.last_evaluated_met_min_correspondences);

    // At or above D (D plus the numerical bound on the difference of two
    // computed RMSEs; exact equality cannot be tested through rounding) the
    // RMSE rule does not fire and the non-monotone RMSE is tolerated. After
    // update 1 all four pairs are accepted, update 2 is the optimum for them,
    // and update 3 repeats the same pairs, so the run converges at update 3.
    const IcpRun above =
        run_icp(rmse_scenario("above", D + num, IcpOutcome::Success));
    expect_success_finite(above);
    EXPECT_EQ(above.out.iteration_count, 3u);
    ASSERT_GE(above.diag.iterations.size(), 1u);
    EXPECT_GT(*above.diag.iterations[0].post_update->inlier_rmse_mm,
              *above.diag.iterations[0].pre_update.inlier_rmse_mm);
    EXPECT_EQ(above.out.final_evaluation.accepted_count, 4u);
}

TEST(IcpEigenTest, InvalidConfigurationAndInputsAreRejectedWithoutSideEffects) {
    const Scenario base = lattice_scenario("base", IcpOutcome::InvalidInput);
    {  // sanity: the unmodified configuration is valid
        const IcpRun r = run_icp(base);
        expect_success_finite(r);
    }
    struct Case {
        const char* name;
        std::function<void(IcpParameters&)> mutate;
    };
    const std::vector<Case> cases = {
        {"max_distance_nan", [](IcpParameters& p) { p.correspondence.max_distance_mm = kNaN; }},
        {"max_distance_inf", [](IcpParameters& p) { p.correspondence.max_distance_mm = kInf; }},
        {"max_distance_zero", [](IcpParameters& p) { p.correspondence.max_distance_mm = 0.0; }},
        {"max_distance_negative", [](IcpParameters& p) { p.correspondence.max_distance_mm = -1.0; }},
        {"max_distance_square_overflows", [](IcpParameters& p) { p.correspondence.max_distance_mm = 1e200; }},
        {"min_correspondences_two", [](IcpParameters& p) { p.correspondence.min_correspondences = 2; }},
        {"min_correspondences_zero", [](IcpParameters& p) { p.correspondence.min_correspondences = 0; }},
        {"tau_rel_nan", [](IcpParameters& p) { p.kabsch.tau_rel = kNaN; }},
        {"tau_rel_negative", [](IcpParameters& p) { p.kabsch.tau_rel = -0.1; }},
        {"tau_rel_one", [](IcpParameters& p) { p.kabsch.tau_rel = 1.0; }},
        {"tau_abs_nan", [](IcpParameters& p) { p.kabsch.tau_abs = kNaN; }},
        {"tau_abs_negative", [](IcpParameters& p) { p.kabsch.tau_abs = -1.0; }},
        {"tau_abs_inf", [](IcpParameters& p) { p.kabsch.tau_abs = kInf; }},
        {"scale_nan", [](IcpParameters& p) { p.kabsch.coordinate_scale_mm = kNaN; }},
        {"scale_zero", [](IcpParameters& p) { p.kabsch.coordinate_scale_mm = 0.0; }},
        {"scale_negative", [](IcpParameters& p) { p.kabsch.coordinate_scale_mm = -1.0; }},
        {"scale_inf", [](IcpParameters& p) { p.kabsch.coordinate_scale_mm = kInf; }},
        {"rotation_tolerance_nan", [](IcpParameters& p) { p.kabsch.rotation_tolerance = kNaN; }},
        {"rotation_tolerance_negative", [](IcpParameters& p) { p.kabsch.rotation_tolerance = -1e-12; }},
        {"rotation_tolerance_inf", [](IcpParameters& p) { p.kabsch.rotation_tolerance = kInf; }},
        {"max_iterations_zero", [](IcpParameters& p) { p.max_iterations = 0; }},
        {"tau_rot_nan", [](IcpParameters& p) { p.rotation_threshold_rad = kNaN; }},
        {"tau_rot_negative", [](IcpParameters& p) { p.rotation_threshold_rad = -1.0; }},
        {"tau_rot_inf", [](IcpParameters& p) { p.rotation_threshold_rad = kInf; }},
        {"tau_trans_nan", [](IcpParameters& p) { p.translation_threshold_mm = kNaN; }},
        {"tau_trans_negative", [](IcpParameters& p) { p.translation_threshold_mm = -1.0; }},
        {"tau_trans_inf", [](IcpParameters& p) { p.translation_threshold_mm = kInf; }},
        {"min_fitness_nan", [](IcpParameters& p) { p.min_fitness = kNaN; }},
        {"min_fitness_negative", [](IcpParameters& p) { p.min_fitness = -0.1; }},
        {"min_fitness_above_one", [](IcpParameters& p) { p.min_fitness = 1.1; }},
        {"max_rmse_nan", [](IcpParameters& p) { p.max_inlier_rmse_mm = kNaN; }},
        {"max_rmse_negative", [](IcpParameters& p) { p.max_inlier_rmse_mm = -1.0; }},
        {"max_rmse_inf", [](IcpParameters& p) { p.max_inlier_rmse_mm = kInf; }},
        {"rmse_increase_nan", [](IcpParameters& p) { p.rmse_increase_tolerance_mm = kNaN; }},
        {"rmse_increase_negative", [](IcpParameters& p) { p.rmse_increase_tolerance_mm = -1.0; }},
        {"rmse_increase_inf", [](IcpParameters& p) { p.rmse_increase_tolerance_mm = kInf; }},
        {"max_translation_nan", [](IcpParameters& p) { p.max_translation_from_initial_mm = kNaN; }},
        {"max_translation_negative", [](IcpParameters& p) { p.max_translation_from_initial_mm = -1.0; }},
        {"max_translation_inf", [](IcpParameters& p) { p.max_translation_from_initial_mm = kInf; }},
        {"max_rotation_nan", [](IcpParameters& p) { p.max_rotation_from_initial_rad = kNaN; }},
        {"max_rotation_negative", [](IcpParameters& p) { p.max_rotation_from_initial_rad = -1.0; }},
        {"max_rotation_inf", [](IcpParameters& p) { p.max_rotation_from_initial_rad = kInf; }},
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.name);
        Scenario s = base;
        c.mutate(s.params);
        const IcpRun r = run_icp(s);
        expect_failure(r, IcpOutcome::InvalidInput);
        EXPECT_FALSE(r.diag.initial_evaluation.has_value());
        EXPECT_TRUE(r.diag.iterations.empty());
        EXPECT_FALSE(r.diag.failure_iteration.has_value());
        EXPECT_FALSE(r.diag.has_last_evaluated_transform);
        EXPECT_FALSE(r.diag.last_evaluated_met_min_correspondences);
        EXPECT_EQ(r.diag.last_kabsch.outcome, KabschOutcome::InvalidInput);
        EXPECT_EQ(r.diag.last_correspondence.outcome, CorrespondenceOutcome::InvalidInput);
        EXPECT_FALSE(r.diag.last_correspondence.search_completed);
    }

    // Cloud and transform inputs.
    const Fixture f = make_lattice_fixture(Vector3d::Zero());
    Points bad_source = f.source_pts;
    bad_source[3].y() = kNaN;
    Points bad_target = f.target_pts;
    bad_target[5].z() = kInf;
    const std::vector<Scenario> inputs = {
        sc_cloud_case("default_constructed_source", PointCloud(), f.target, IcpOutcome::InvalidInput),
        sc_cloud_case("default_constructed_target", f.source, PointCloud(), IcpOutcome::InvalidInput),
        sc_cloud_case("nonfinite_source", make_cloud(bad_source), f.target, IcpOutcome::NonFinite),
        sc_cloud_case("nonfinite_target", f.source, make_cloud(bad_target), IcpOutcome::NonFinite),
        sc_loose_initial(),
        sc_overflow(),
    };
    for (const Scenario& s : inputs) {
        SCOPED_TRACE(s.name);
        const IcpRun r = run_icp(s);
        expect_failure(r, s.expected);
        EXPECT_TRUE(r.diag.iterations.empty());
        EXPECT_FALSE(r.diag.failure_iteration.has_value());
        EXPECT_FALSE(r.diag.initial_evaluation.has_value());
    }
}

TEST(IcpEigenTest, OutputIsPreservedAndDiagnosticsAreResetOnEveryFailure) {
    const std::vector<Scenario> scenarios = all_failure_scenarios();
    ASSERT_GE(scenarios.size(), 15u);
    for (const Scenario& s : scenarios) {
        SCOPED_TRACE(s.name);
        const IcpRun dirty = run_icp(s);  // sentinel output, dirty diagnostics
        expect_failure(dirty, s.expected);
        EXPECT_FALSE(dirty.status.is_ok());
        EXPECT_NE(dirty.diag.outcome, IcpOutcome::Success);

        IcpResult fresh_out = sentinel_result();
        IcpDiagnostics fresh_diag;  // default-constructed
        const Status st = run_icp_point_to_point(s.source, s.target, s.T0, s.params,
                                                 fresh_out, fresh_diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_TRUE(is_sentinel(fresh_out));
        EXPECT_TRUE(same_diag(dirty.diag, fresh_diag));
    }
    {
        SCOPED_TRACE("success");
        const Scenario s = lattice_scenario("success", IcpOutcome::Success);
        const IcpRun dirty = run_icp(s);
        expect_success_finite(dirty);
        IcpResult fresh_out;
        IcpDiagnostics fresh_diag;
        ASSERT_TRUE(run_icp_point_to_point(s.source, s.target, s.T0, s.params, fresh_out,
                                           fresh_diag).is_ok());
        EXPECT_TRUE(same_diag(dirty.diag, fresh_diag));
        EXPECT_TRUE(same_transform(dirty.out.T_scan_to_cad_est, fresh_out.T_scan_to_cad_est));
        EXPECT_EQ(dirty.out.iteration_count, fresh_out.iteration_count);
        EXPECT_TRUE(same_eval(dirty.out.final_evaluation, fresh_out.final_evaluation));
    }
}

TEST(IcpEigenTest, RepeatedRunsAreBitwiseEqualInTheSameBuild) {
    const SurfaceCase c = surface_case();
    const IcpRun a = run_icp(c.f.source, c.f.target, c.T0, c.p);
    const IcpRun b = run_icp(c.f.source, c.f.target, c.T0, c.p);
    expect_success_finite(a);
    expect_success_finite(b);
    EXPECT_TRUE(same_transform(a.out.T_scan_to_cad_est, b.out.T_scan_to_cad_est));
    EXPECT_EQ(a.out.iteration_count, b.out.iteration_count);
    EXPECT_TRUE(same_eval(a.out.final_evaluation, b.out.final_evaluation));
    EXPECT_TRUE(same_diag(a.diag, b.diag));  // per-iteration metrics included
}

}  // namespace
