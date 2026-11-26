// Tests of the Open3D-backed local ICP (point-to-point and point-to-plane):
// adapters/local_registration.hpp and registration/icp_open3d.hpp
// (SPEC §8.2, §8.4, §8.5, §10.4, §13, §14, §15.1, §16).
//
// Fixtures
// --------
//   Three-face fixture ("faces"). Noise-free points on the three mutually
//     orthogonal faces z = 0, y = 0 and x = 0 of the box [0,40] x [0,25] x
//     [0,10] mm of the CAD frame, with the exact face normals, a margin of
//     3 mm from every box edge (so that a nearest target point always lies on
//     the same face for the small initial offsets used) and the source
//     INDEPENDENTLY sampled (different seed, no shared indices) and mapped into
//     the scan frame by T_true^-1. Used for point-to-plane (the objective is
//     zero at the truth, so exact recovery is expected) and for the
//     scenario-based failure tests.
//   Lattice fixture ("lattice"). 5 x 4 x 3 jittered lattice (spacing 10 mm,
//     jitter +-0.5 mm), source = a transformed copy of the target (exact
//     counterparts). Used for point-to-point exact recovery.
//   L-prism (data/fixtures/l_prism_40x25x10.stl): independently sampled clouds,
//     preprocessed independently, controlled initialization (representative
//     validation; its configuration and acceptance criteria are declared in
//     the test source before the first execution).
//
// Determinism: SeededRng (std::mt19937_64) with fixed seeds only; no
// std::random_device. The CTest registration sets OMP_NUM_THREADS=1. Bitwise
// equality of repeated runs is asserted only when that variable is "1"
// (SPEC §14).
//
// Fixture-specific tolerances (SPEC §15.1: fixture, observed residual, safety
// factor) are documented at the constants below.

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "adapters/local_registration.hpp"
#include "adapters/nearest_neighbor_index.hpp"
#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"
#include "registration/icp_open3d.hpp"
#include "registration/kabsch.hpp"
#include "registration/preprocessing.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using scan_to_cad::LocalBackendOutcome;
using scan_to_cad::LocalEstimationKind;
using scan_to_cad::LocalStepReport;
using scan_to_cad::NearestNeighborIndex;
using scan_to_cad::NearestNeighborOutcome;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;
using namespace scan_to_cad::registration;  // NOLINT: test-local convenience

using Points = std::vector<Vector3d>;

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// Stopping thresholds of the noise-free exact-recovery fixtures (tau_rot rad,
// tau_trans mm). Chosen far above the rounding level of the increments
// (observed final increments are below 1e-12) and far below the first
// increment (about 1e-2).
constexpr double kTauRot = 1e-9;
constexpr double kTauTrans = 1e-8;

// Exact-recovery tolerances (SPEC §15.1, fixture-specific).
//   Fixtures: three-face (point-to-plane) and lattice (point-to-point),
//   noise-free, s ~ 50 mm, exact solution reachable.
//   Observed final errors (first execution): point-to-plane 5.2e-17 rad and
//   1.4e-15 mm; point-to-point 3.8e-17 rad and 1.8e-14 mm.
//   Tolerances 1e-13 rad (safety factor >= 1.9e3) and 1e-11 mm (>= 5.5e2).
constexpr double kRecoveryRotTolRad = 1e-13;
constexpr double kRecoveryTransTolMm = 1e-11;

// RMSE-increase tolerance configured for the point-to-plane fixtures (mm).
//   Point-to-plane does not minimise the geometric NN RMSE; on the independent
//   faces fixture the RMSE rises by about 3.4e-5 mm between the last two
//   updates while the pose converges to the exact solution (observed, see
//   PointToPlaneConservativeRmseRuleRejectsLegitimateUpdates). 1e-3 mm is a
//   safety factor of about 30 over that observation. It is a configuration
//   value of the test fixture, not a specification constant.
constexpr double kPlaneRmseIncreaseTolMm = 1e-3;

// Step cross-check tolerance (backend step versus the project-side step on
// identical, unambiguous pairs). Observed (first execution): point-to-point
// max|dT| = 1.1e-14 (Kabsch); point-to-plane |dtheta| = 7.9e-17 rad and
// |dt| = 1.6e-15 mm against the Gauss-Newton step. The tolerance 1e-11 has a
// safety factor of about 9e2 over the largest observation; the translation
// comparison is scaled by s (50 mm).
constexpr double kStepAgreeTol = 1e-11;

// ---- Helpers --------------------------------------------------------------

PointCloud make_cloud(const Points& pts) {
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(pts, c).is_ok());
    return c;
}

RigidTransform make_transform(const Matrix3d& R, const Vector3d& t) {
    RigidTransform T;
    EXPECT_TRUE(RigidTransform::from_rotation_translation(R, t, 1e-12, T).is_ok());
    return T;
}

Matrix3d rot(const Vector3d& axis, double angle) {
    return Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
}

double geodesic_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A * B.transpose();
    Vector3d vee(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * vee.stableNorm(), 0.5 * (D.trace() - 1.0));
}

double draw(SeededRng& rng, double lo, double hi) { return lo + (hi - lo) * rng.uniform_01(); }

Points apply_all(const RigidTransform& T, const Points& pts) {
    Points out;
    out.reserve(pts.size());
    for (const Vector3d& p : pts) out.push_back(T.apply(p));
    return out;
}

// p -> R (p - c) + c + t, composed after T_true: T_0 = D T_true.
RigidTransform perturbed(const RigidTransform& T_true, const Matrix3d& R,
                         const Vector3d& center, const Vector3d& t_mm) {
    return make_transform(R, center - R * center + t_mm).compose(T_true);
}

struct Case {
    std::string name;
    IcpEstimationMethod method = IcpEstimationMethod::PointToPlane;
    Points scan;     // scan frame
    Points target;   // CAD frame
    Points normals;  // empty for point-to-point
    RigidTransform T_true;  // scan -> CAD (test-only)
    RigidTransform T0;
    double scale_mm = 100.0;
    double d_mm = 5.0;
};

// Three-face fixture. margin keeps samples away from the box edges.
void sample_faces(SeededRng& rng, std::size_t per_face, Points& pts, Points* normals) {
    const double m = 3.0;
    for (std::size_t i = 0; i < per_face; ++i) {
        pts.emplace_back(draw(rng, m, 40.0 - m), draw(rng, m, 25.0 - m), 0.0);
        if (normals) normals->emplace_back(0, 0, 1);
    }
    for (std::size_t i = 0; i < per_face; ++i) {
        pts.emplace_back(draw(rng, m, 40.0 - m), 0.0, draw(rng, m, 10.0 - m));
        if (normals) normals->emplace_back(0, 1, 0);
    }
    for (std::size_t i = 0; i < per_face; ++i) {
        pts.emplace_back(0.0, draw(rng, m, 25.0 - m), draw(rng, m, 10.0 - m));
        if (normals) normals->emplace_back(1, 0, 0);
    }
}

Case faces_case(IcpEstimationMethod method) {
    Case c;
    c.name = "faces";
    c.method = method;
    c.T_true = make_transform(rot(Vector3d(1, 2, 3), 0.25), Vector3d(3, -2, 4));
    SeededRng rt(20240801u);
    SeededRng rs(20240802u);  // independent source sampling
    sample_faces(rt, 900, c.target, &c.normals);
    Points cad_src;
    sample_faces(rs, 400, cad_src, nullptr);
    c.scan = apply_all(c.T_true.inverse(), cad_src);
    c.T0 = perturbed(c.T_true, rot(Vector3d(0.3, -1, 0.5), 0.02), Vector3d(20, 12, 5),
                     Vector3d(0.4, -0.3, 0.5));
    c.scale_mm = 50.0;
    c.d_mm = 5.0;
    if (method == IcpEstimationMethod::PointToPoint) c.normals.clear();
    return c;
}

Case lattice_case() {
    Case c;
    c.name = "lattice";
    c.method = IcpEstimationMethod::PointToPoint;
    SeededRng rng(20240803u);
    for (int ix = 0; ix < 5; ++ix)
        for (int iy = 0; iy < 4; ++iy)
            for (int iz = 0; iz < 3; ++iz)
                c.target.emplace_back(10.0 * ix + draw(rng, -0.5, 0.5),
                                      10.0 * iy + draw(rng, -0.5, 0.5),
                                      10.0 * iz + draw(rng, -0.5, 0.5));
    c.T_true = make_transform(rot(Vector3d(1, 2, 3), 0.3), Vector3d(-5, 4, 7));
    c.scan = apply_all(c.T_true.inverse(), c.target);  // exact counterparts
    c.T0 = perturbed(c.T_true, rot(Vector3d(2, -1, 1), 0.004), Vector3d(20, 15, 10),
                     Vector3d(0.3, -0.2, 0.25));
    c.scale_mm = 50.0;
    c.d_mm = 4.0;
    return c;
}

Open3dIcpParameters make_params(IcpEstimationMethod method, double scale_mm, double d_mm) {
    Open3dIcpParameters p{};
    p.method = method;
    p.observability.tau_rel = 1e-3;
    p.observability.tau_abs = 1e-6;
    IcpParameters& i = p.icp;
    i.correspondence.max_distance_mm = d_mm;
    i.correspondence.min_correspondences = 6;
    i.kabsch.tau_rel = 1e-3;
    i.kabsch.tau_abs = 1e-3;
    i.kabsch.coordinate_scale_mm = scale_mm;
    i.kabsch.rotation_tolerance = 1e-12;
    i.max_iterations = 50;
    i.rotation_threshold_rad = kTauRot;
    i.translation_threshold_mm = kTauTrans;
    i.min_fitness = 0.5;
    i.max_inlier_rmse_mm = 5.0;
    i.rmse_increase_tolerance_mm = method == IcpEstimationMethod::PointToPlane
                                       ? kPlaneRmseIncreaseTolMm
                                       : kC * kEps * scale_mm;  // SPEC §15.1 slack
    i.max_translation_from_initial_mm = 1e4;
    i.max_rotation_from_initial_rad = 4.0;
    return p;
}

struct IcpRun {
    Status status;
    IcpResult out;
    Open3dIcpDiagnostics diag;
};

IcpRun run_case(const Case& c, const Open3dIcpParameters& p, const RigidTransform& T0) {
    IcpRun r;
    r.status = run_icp_open3d(make_cloud(c.scan), make_cloud(c.target), c.normals, T0, p,
                              r.out, r.diag);
    return r;
}

IcpRun run_case(const Case& c, const Open3dIcpParameters& p) { return run_case(c, p, c.T0); }

Open3dIcpParameters case_params(const Case& c) {
    return make_params(c.method, c.scale_mm, c.d_mm);
}

struct PoseError {
    double rot_rad;
    double trans_mm;
};
PoseError pose_error(const RigidTransform& est, const RigidTransform& ref) {
    return {geodesic_rad(est.rotation(), ref.rotation()),
            (est.translation_mm() - ref.translation_mm()).norm()};
}

// Independent brute-force evaluation (no KD-tree, no project code).
struct Brute {
    std::size_t accepted = 0;
    double fitness = 0.0;
    double rmse = 0.0;
};
Brute brute_eval(const Points& src, const Points& tgt, const RigidTransform& T, double d) {
    Brute b;
    double sum = 0.0;
    for (const Vector3d& s : src) {
        const Vector3d p = T.apply(s);
        double best = std::numeric_limits<double>::infinity();
        for (const Vector3d& q : tgt) best = std::min(best, (p - q).squaredNorm());
        if (std::sqrt(best) <= d) {
            ++b.accepted;
            sum += best;
        }
    }
    b.fitness = static_cast<double>(b.accepted) / static_cast<double>(src.size());
    b.rmse = b.accepted ? std::sqrt(sum / static_cast<double>(b.accepted)) : 0.0;
    return b;
}

void expect_valid_rigid(const RigidTransform& T) {
    EXPECT_LE((T.rotation().transpose() * T.rotation() - Matrix3d::Identity())
                  .cwiseAbs().maxCoeff(),
              kC * kEps);
    EXPECT_LE(std::abs(T.rotation().determinant() - 1.0), kC * kEps);
    EXPECT_TRUE(T.translation_mm().allFinite());
}

void expect_success(const IcpRun& r) {
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    ASSERT_EQ(r.diag.icp.outcome, IcpOutcome::Success);
    expect_valid_rigid(r.out.T_scan_to_cad_est);
    EXPECT_TRUE(r.diag.icp.failure_iteration == std::nullopt);
}

void expect_failure(const IcpRun& r, IcpOutcome expected) {
    EXPECT_FALSE(r.status.is_ok());
    EXPECT_EQ(r.diag.icp.outcome, expected) << r.status.message();
}

std::string fmt(double v) {
    std::ostringstream o;
    o.precision(6);
    o << std::scientific << v;
    return o.str();
}

bool single_thread() {
    const char* v = std::getenv("OMP_NUM_THREADS");
    return v != nullptr && std::string(v) == "1";
}

// Project-side pairs of the source moved to T (independent of the backend).
struct Pairs {
    Points moved;
    CorrespondenceSet set;
    CorrespondenceDiagnostics cd;
};
Pairs project_pairs(const Case& c, const RigidTransform& T, double d_mm) {
    Pairs p;
    p.moved = apply_all(T, c.scan);
    NearestNeighborIndex idx;
    NearestNeighborOutcome o = NearestNeighborOutcome::BackendFailure;
    EXPECT_TRUE(NearestNeighborIndex::build(make_cloud(c.target), idx, o).is_ok());
    CorrespondenceParameters cp{d_mm, 3};
    EXPECT_TRUE(build_correspondences(make_cloud(p.moved), idx, cp, p.set, p.cd).is_ok());
    return p;
}

// ============================================================================
// Recovery of a known rigid transformation, both estimation methods.
// ============================================================================

TEST(IcpOpen3dTest, PointToPlaneRecoversKnownTransformFromIndependentSamples) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    const IcpRun r = run_case(c, case_params(c));
    ASSERT_NO_FATAL_FAILURE(expect_success(r));
    const PoseError e = pose_error(r.out.T_scan_to_cad_est, c.T_true);
    const PoseError e0 = pose_error(c.T0, c.T_true);
    std::cout << "[observed] point-to-plane recovery: initial rot=" << fmt(e0.rot_rad)
              << " rad trans=" << fmt(e0.trans_mm) << " mm; final rot=" << fmt(e.rot_rad)
              << " rad trans=" << fmt(e.trans_mm) << " mm; iterations="
              << r.out.iteration_count << "\n";
    EXPECT_LE(e.rot_rad, kRecoveryRotTolRad);
    EXPECT_LE(e.trans_mm, kRecoveryTransTolMm);
    // Direction: the inverse is not the answer (T_scan_to_cad, SPEC §2).
    const PoseError wrong = pose_error(r.out.T_scan_to_cad_est, c.T_true.inverse());
    EXPECT_GT(wrong.rot_rad + wrong.trans_mm, 1e-2);
    // Independent geometric evaluation at the result agrees with brute force.
    const Brute b = brute_eval(c.scan, c.target, r.out.T_scan_to_cad_est, c.d_mm);
    EXPECT_EQ(r.out.final_evaluation.accepted_count, b.accepted);
    EXPECT_NEAR(*r.out.final_evaluation.inlier_rmse_mm, b.rmse, kC * kEps * c.scale_mm);
    // Plane residual of the final pairs is far below its first value.
    ASSERT_TRUE(r.diag.final_system.has_value());
    ASSERT_TRUE(r.diag.details.front().system.has_value());
    EXPECT_LT(r.diag.final_system->plane_rms_mm,
              1e-3 * r.diag.details.front().system->plane_rms_mm);
}

TEST(IcpOpen3dTest, PointToPointRecoversKnownTransformWithExactCounterparts) {
    const Case c = lattice_case();
    const IcpRun r = run_case(c, case_params(c));
    ASSERT_NO_FATAL_FAILURE(expect_success(r));
    const PoseError e = pose_error(r.out.T_scan_to_cad_est, c.T_true);
    std::cout << "[observed] point-to-point recovery: final rot=" << fmt(e.rot_rad)
              << " rad trans=" << fmt(e.trans_mm) << " mm; iterations="
              << r.out.iteration_count << "\n";
    EXPECT_LE(e.rot_rad, kRecoveryRotTolRad);
    EXPECT_LE(e.trans_mm, kRecoveryTransTolMm);
    const PoseError wrong = pose_error(r.out.T_scan_to_cad_est, c.T_true.inverse());
    EXPECT_GT(wrong.rot_rad + wrong.trans_mm, 1e-2);
    EXPECT_EQ(r.out.final_evaluation.accepted_count, c.scan.size());
    EXPECT_LE(*r.out.final_evaluation.inlier_rmse_mm, kC * kEps * c.scale_mm);
}

TEST(IcpOpen3dTest, PlanarNonCollinearCorrespondencesAreAcceptedByPointToPoint) {
    // SPEC §8.3: coplanar, non-collinear pairs have rank 2 and are accepted.
    Case c;
    c.name = "planar";
    c.method = IcpEstimationMethod::PointToPoint;
    for (int ix = 0; ix < 6; ++ix)
        for (int iy = 0; iy < 5; ++iy) c.target.emplace_back(8.0 * ix, 8.0 * iy, 0.0);
    c.T_true = make_transform(rot(Vector3d(0, 0, 1), 0.2), Vector3d(2, -3, 0));
    c.scan = apply_all(c.T_true.inverse(), c.target);
    c.T0 = perturbed(c.T_true, rot(Vector3d(0, 0, 1), 0.01), Vector3d(20, 16, 0),
                     Vector3d(0.2, -0.1, 0.0));
    c.scale_mm = 50.0;
    c.d_mm = 3.0;
    const IcpRun r = run_case(c, case_params(c));
    ASSERT_NO_FATAL_FAILURE(expect_success(r));
    const PoseError e = pose_error(r.out.T_scan_to_cad_est, c.T_true);
    EXPECT_LE(e.rot_rad, kRecoveryRotTolRad);
    EXPECT_LE(e.trans_mm, kRecoveryTransTolMm);
}

// ============================================================================
// Backend step versus the project-side step on identical, unambiguous pairs.
// ============================================================================

TEST(IcpOpen3dTest, PointToPointBackendStepEqualsKabschStepOnUnambiguousPairs) {
    const Case c = lattice_case();
    const Pairs p = project_pairs(c, c.T0, c.d_mm);
    ASSERT_EQ(p.cd.accepted_count, c.scan.size());
    // Pair agreement precondition: every project pair is the point's own
    // counterpart, and the nearest competitor is far (spacing 10 mm, jitter
    // 0.5 mm, offset < 1 mm) relative to the pair distance, so no tie and no
    // boundary case exists for either search.
    double max_pair = 0.0;
    for (std::size_t k = 0; k < p.set.pairs.size(); ++k) {
        ASSERT_EQ(p.set.pairs[k].source_index, p.set.pairs[k].target_index);
        max_pair = std::max(max_pair, std::sqrt(p.set.pairs[k].squared_distance_mm2));
    }
    EXPECT_LT(max_pair, 1.0);
    EXPECT_LT(max_pair, 0.2 * c.d_mm);

    Matrix4d delta = Matrix4d::Identity();
    LocalStepReport rep;
    LocalBackendOutcome oc = LocalBackendOutcome::BackendFailure;
    ASSERT_TRUE(scan_to_cad::run_icp_single_step(p.moved, c.target, {},
                                                 LocalEstimationKind::PointToPoint, c.d_mm,
                                                 delta, rep, oc).is_ok());
    ASSERT_EQ(oc, LocalBackendOutcome::Success);
    EXPECT_TRUE(rep.backend_ran);

    RigidTransform kabsch;
    KabschDiagnostics kd;
    KabschParameters kp{1e-3, 1e-3, c.scale_mm, 1e-12};
    ASSERT_TRUE(estimate_rigid_kabsch(p.set.source_mm, p.set.target_mm, kp, kabsch, kd).is_ok());
    const double diff = (delta - kabsch.homogeneous()).cwiseAbs().maxCoeff();
    std::cout << "[observed] point-to-point step vs Kabsch max|dT| = " << fmt(diff) << "\n";
    EXPECT_LE(diff, kStepAgreeTol);
    // Non-identity step so the comparison is not vacuous.
    EXPECT_GT((delta - Matrix4d::Identity()).cwiseAbs().maxCoeff(), 1e-4);
}

TEST(IcpOpen3dTest, PointToPlaneBackendStepEqualsProjectGaussNewtonStep) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    const Pairs p = project_pairs(c, c.T0, c.d_mm);
    ASSERT_EQ(p.cd.accepted_count, c.scan.size());
    // Pair agreement precondition: the pair distance (the initial offset, about
    // 1.5 mm at most) is below the 3 mm margin to every other face, so the
    // nearest target point lies on the same face for either search; no
    // boundary case exists (d = 5 mm). Equidistant ties between samples of one
    // face are measure-zero for the random coordinates.
    double max_pair = 0.0;
    for (const Correspondence& k : p.set.pairs)
        max_pair = std::max(max_pair, std::sqrt(k.squared_distance_mm2));
    EXPECT_LT(max_pair, 2.0);

    PointToPlaneSystem sys;
    ASSERT_TRUE(analyze_point_to_plane_system(p.set, c.normals, c.scale_mm, sys).is_ok());
    ASSERT_TRUE(sys.step_established_nonzero);

    Matrix4d delta = Matrix4d::Identity();
    LocalStepReport rep;
    LocalBackendOutcome oc = LocalBackendOutcome::BackendFailure;
    ASSERT_TRUE(scan_to_cad::run_icp_single_step(p.moved, c.target, c.normals,
                                                 LocalEstimationKind::PointToPlane, c.d_mm,
                                                 delta, rep, oc).is_ok());
    ASSERT_EQ(oc, LocalBackendOutcome::Success);

    // Open3D builds the update as Rz(gamma) Ry(beta) Rx(alpha) with the
    // translation about the coordinate origin. Recover (alpha, beta, gamma, t)
    // and compare with the project step x = [s theta; t_c] expressed about the
    // origin: theta = x_rot / s, t_origin = t_c - theta x c.
    const Matrix3d R = delta.topLeftCorner<3, 3>();
    const double beta = -std::asin(R(2, 0));
    const double alpha = std::atan2(R(2, 1), R(2, 2));
    const double gamma = std::atan2(R(1, 0), R(0, 0));
    const Vector3d theta_backend(alpha, beta, gamma);
    const Vector3d t_backend = delta.topRightCorner<3, 1>();
    const Vector3d theta = sys.predicted_step_mm.head<3>() / c.scale_mm;
    const Vector3d t_origin = sys.predicted_step_mm.tail<3>() - theta.cross(sys.centroid_mm);
    const double d_theta = (theta_backend - theta).norm();
    const double d_t = (t_backend - t_origin).norm();
    std::cout << "[observed] point-to-plane step vs Gauss-Newton: |dtheta|=" << fmt(d_theta)
              << " rad (|theta|=" << fmt(theta.norm()) << "), |dt|=" << fmt(d_t)
              << " mm (|t|=" << fmt(t_origin.norm()) << ")\n";
    EXPECT_GT(theta.norm(), 1e-4);
    EXPECT_LE(d_theta, kStepAgreeTol);
    EXPECT_LE(d_t, kStepAgreeTol * c.scale_mm);
}

// ============================================================================
// Target normal validation.
// ============================================================================

TEST(IcpOpen3dTest, InvalidOrMissingTargetNormalsAreRejectedBeforeAnyBackendCall) {
    const Case base = faces_case(IcpEstimationMethod::PointToPlane);
    struct Variant {
        std::string name;
        std::function<void(Points&)> mutate;
        std::optional<std::size_t> bad_index;
    };
    const std::vector<Variant> variants = {
        {"missing (empty)", [](Points& n) { n.clear(); }, std::nullopt},
        {"too few", [](Points& n) { n.pop_back(); }, std::nullopt},
        {"too many", [](Points& n) { n.emplace_back(0, 0, 1); }, std::nullopt},
        {"NaN component", [](Points& n) { n[7] = Vector3d(kNaN, 0, 1); }, 7},
        {"Inf component", [](Points& n) { n[9] = Vector3d(0, kInf, 0); }, 9},
        {"zero vector", [](Points& n) { n[11] = Vector3d::Zero(); }, 11},
        {"length 2", [](Points& n) { n[13] = Vector3d(0, 0, 2); }, 13},
        {"length 1 + 1e-6", [](Points& n) { n[15] = Vector3d(0, 0, 1.0 + 1e-6); }, 15},
        {"length 1 - 1e-6", [](Points& n) { n[17] = Vector3d(0, 0, 1.0 - 1e-6); }, 17},
    };
    for (const Variant& v : variants) {
        SCOPED_TRACE(v.name);
        Case c = base;
        v.mutate(c.normals);
        const IcpRun r = run_case(c, case_params(c));
        expect_failure(r, IcpOutcome::InvalidInput);
        EXPECT_TRUE(r.diag.details.empty());  // no iteration, no backend call
        EXPECT_FALSE(r.diag.icp.initial_evaluation.has_value());
        EXPECT_EQ(r.diag.invalid_normal_index, v.bad_index);
    }
    // Rounding-level length error is accepted (kUnitNormTolerance = 16 eps).
    {
        Case c = base;
        c.normals[3] = Vector3d(0, 0, 1.0 + 4.0 * kEps);
        ASSERT_NO_FATAL_FAILURE(expect_success(run_case(c, case_params(c))));
    }
    // Sign is irrelevant to the point-to-plane objective: flipping every
    // normal gives a bitwise identical run.
    {
        Case c = base;
        for (Vector3d& n : c.normals) n = -n;
        const IcpRun a = run_case(base, case_params(base));
        const IcpRun b = run_case(c, case_params(c));
        ASSERT_NO_FATAL_FAILURE(expect_success(a));
        ASSERT_NO_FATAL_FAILURE(expect_success(b));
        EXPECT_EQ(a.out.iteration_count, b.out.iteration_count);
        EXPECT_LE((a.out.T_scan_to_cad_est.homogeneous() - b.out.T_scan_to_cad_est.homogeneous())
                      .cwiseAbs().maxCoeff(),
                  kC * kEps * base.scale_mm);
    }
    // Point-to-point: non-empty target normals are rejected.
    {
        Case c = faces_case(IcpEstimationMethod::PointToPoint);
        c.normals = base.normals;
        const IcpRun r = run_case(c, case_params(c));
        expect_failure(r, IcpOutcome::InvalidInput);
        EXPECT_TRUE(r.diag.details.empty());
    }
}

TEST(IcpOpen3dTest, AdapterValidatesInputsBeforeCallingTheBackend) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    Matrix4d delta = 7.0 * Matrix4d::Identity();  // sentinel
    const Matrix4d sentinel = delta;
    LocalStepReport rep;
    LocalBackendOutcome oc = LocalBackendOutcome::Success;
    auto call = [&](const Points& src, const Points& tgt, const Points& nrm,
                    LocalEstimationKind k, double d) {
        return scan_to_cad::run_icp_single_step(src, tgt, nrm, k, d, delta, rep, oc);
    };
    const Points moved = apply_all(c.T0, c.scan);
    const auto P = LocalEstimationKind::PointToPlane;
    const auto Q = LocalEstimationKind::PointToPoint;

    EXPECT_FALSE(call(moved, c.target, {}, P, c.d_mm).is_ok());  // missing normals
    EXPECT_EQ(oc, LocalBackendOutcome::InvalidInput);
    EXPECT_FALSE(rep.backend_ran);
    Points nan_normals = c.normals;
    nan_normals[2] = Vector3d(kNaN, 0, 1);
    EXPECT_FALSE(call(moved, c.target, nan_normals, P, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::NonFinite);
    EXPECT_FALSE(call(moved, c.target, c.normals, Q, c.d_mm).is_ok());  // normals for P2P
    EXPECT_EQ(oc, LocalBackendOutcome::InvalidInput);
    for (double d : {0.0, -1.0, kNaN, kInf, 1e200}) {
        SCOPED_TRACE(d);
        EXPECT_FALSE(call(moved, c.target, c.normals, P, d).is_ok());
        EXPECT_EQ(oc, LocalBackendOutcome::InvalidInput);
        EXPECT_FALSE(rep.backend_ran);
    }
    Points bad_src = moved;
    bad_src[4] = Vector3d(0, kNaN, 0);
    EXPECT_FALSE(call(bad_src, c.target, c.normals, P, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::NonFinite);
    Points bad_tgt = c.target;
    bad_tgt[5] = Vector3d(kInf, 0, 0);
    EXPECT_FALSE(call(moved, bad_tgt, c.normals, P, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::NonFinite);
    EXPECT_FALSE(call({}, c.target, c.normals, P, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::InvalidInput);
    EXPECT_FALSE(call(moved, {}, {}, Q, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::InvalidInput);
    EXPECT_EQ(delta, sentinel);  // never assigned on failure

    // Success path, and the report is reset on every call.
    rep.backend_correspondence_count = 12345;
    ASSERT_TRUE(call(moved, c.target, c.normals, P, c.d_mm).is_ok());
    EXPECT_EQ(oc, LocalBackendOutcome::Success);
    EXPECT_TRUE(rep.backend_ran);
    EXPECT_NE(rep.backend_correspondence_count, 12345u);
    EXPECT_NE(delta, sentinel);
}

// ============================================================================
// Degenerate and underconstrained geometry.
// ============================================================================

Case plane_case(IcpEstimationMethod method) {
    Case c;
    c.name = "plane";
    c.method = method;
    SeededRng rt(11), rs(12);
    for (int i = 0; i < 1500; ++i) {
        c.target.emplace_back(draw(rt, 0, 40), draw(rt, 0, 25), 0.0);
        if (method == IcpEstimationMethod::PointToPlane) c.normals.emplace_back(0, 0, 1);
    }
    Points cad_src;
    for (int i = 0; i < 700; ++i) cad_src.emplace_back(draw(rs, 5, 35), draw(rs, 5, 20), 0.0);
    c.T_true = make_transform(rot(Vector3d(0, 0, 1), 0.1), Vector3d(1, 2, 0));
    c.scan = apply_all(c.T_true.inverse(), cad_src);
    c.T0 = perturbed(c.T_true, rot(Vector3d(0, 0, 1), 0.01), Vector3d(20, 12, 0),
                     Vector3d(0.5, 0.4, 0.2));
    c.scale_mm = 50.0;
    c.d_mm = 3.0;
    return c;
}

Case cylinder_case() {
    Case c;
    c.name = "cylinder";
    c.method = IcpEstimationMethod::PointToPlane;
    SeededRng rt(21), rs(22);
    for (int i = 0; i < 2000; ++i) {
        const double a = draw(rt, 0, 2 * kPi);
        c.target.emplace_back(10 * std::cos(a), 10 * std::sin(a), draw(rt, 0, 40));
        c.normals.emplace_back(std::cos(a), std::sin(a), 0.0);
    }
    Points cad_src;
    for (int i = 0; i < 900; ++i) {
        const double a = draw(rs, 0, 2 * kPi);
        cad_src.emplace_back(10 * std::cos(a), 10 * std::sin(a), draw(rs, 5, 35));
    }
    c.T_true = RigidTransform();
    c.scan = cad_src;
    // Offsets along the cylinder axis and about it: both unobservable.
    c.T0 = make_transform(rot(Vector3d(0, 0, 1), 0.01), Vector3d(0.0, 0.0, 0.7));
    c.scale_mm = 50.0;
    c.d_mm = 3.0;
    return c;
}

TEST(IcpOpen3dTest, PointToPlaneObservabilityRejectsUnderconstrainedGeometry) {
    for (const Case& c : {plane_case(IcpEstimationMethod::PointToPlane), cylinder_case()}) {
        SCOPED_TRACE(c.name);
        const IcpRun r = run_case(c, case_params(c));
        expect_failure(r, IcpOutcome::EstimatorDegenerate);
        ASSERT_EQ(r.diag.details.size(), 1u);
        const Open3dIterationDetail& d = r.diag.details[0];
        EXPECT_FALSE(d.backend_ran);  // rejected before the backend step
        ASSERT_TRUE(d.system.has_value());
        const double l0 = d.system->eigenvalues_ascending(0);
        const double l5 = d.system->eigenvalues_ascending(5);
        std::cout << "[observed] " << c.name << ": lambda_0=" << fmt(l0)
                  << " lambda_5=" << fmt(l5) << " ratio=" << fmt(l0 / l5) << "\n";
        EXPECT_LE(l0, 1e-6);
        EXPECT_GE(l5, 1.0 / 6.0);  // trace(A) >= 1 for unit normals
        EXPECT_NEAR(d.system->weakest_direction.norm(), 1.0, kC * kEps);
        EXPECT_TRUE(r.diag.icp.iterations.empty());
    }
    // A well-conditioned fixture passes the same gate.
    const Case good = faces_case(IcpEstimationMethod::PointToPlane);
    const IcpRun g = run_case(good, case_params(good));
    ASSERT_NO_FATAL_FAILURE(expect_success(g));
    const PointToPlaneSystem& s = *g.diag.details.front().system;
    std::cout << "[observed] faces: lambda_0=" << fmt(s.eigenvalues_ascending(0))
              << " lambda_5=" << fmt(s.eigenvalues_ascending(5)) << "\n";
    EXPECT_GT(s.eigenvalues_ascending(0), 1e-3 * s.eigenvalues_ascending(5));
}

TEST(IcpOpen3dTest, PointToPlaneSystemUsesAscendingEigenvaluesAndScaleAwareCentredRows) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    const Pairs p = project_pairs(c, c.T0, c.d_mm);
    PointToPlaneSystem s1;
    PointToPlaneSystem s2;
    ASSERT_TRUE(analyze_point_to_plane_system(p.set, c.normals, c.scale_mm, s1).is_ok());
    for (int i = 0; i < 5; ++i) EXPECT_LE(s1.eigenvalues_ascending(i), s1.eigenvalues_ascending(i + 1));
    EXPECT_GE(s1.eigenvalues_ascending(0), 0.0);
    // Rigid motion of the pair set (centroid convention): eigenvalues are
    // invariant under a translation of both sets (rows use p - c).
    CorrespondenceSet shifted = p.set;
    const Vector3d shift(100.0, -50.0, 25.0);
    for (Vector3d& v : shifted.source_mm) v += shift;
    for (Vector3d& v : shifted.target_mm) v += shift;
    ASSERT_TRUE(analyze_point_to_plane_system(shifted, c.normals, c.scale_mm, s2).is_ok());
    EXPECT_LE((s1.eigenvalues_ascending - s2.eigenvalues_ascending).cwiseAbs().maxCoeff(),
              1e-9);
    // Dimensionless scaling: halving s scales the rotation block, so the
    // spectrum changes (the scale is used, not ignored).
    PointToPlaneSystem s3;
    ASSERT_TRUE(analyze_point_to_plane_system(p.set, c.normals, 0.5 * c.scale_mm, s3).is_ok());
    EXPECT_GT((s1.eigenvalues_ascending - s3.eigenvalues_ascending).cwiseAbs().maxCoeff(), 1e-3);
    // Plane RMS <= geometric RMS over the SAME pairs (unit normals).
    EXPECT_LE(s1.plane_rms_mm, s1.geometric_rms_mm * (1.0 + 4.0 * kEps));
    EXPECT_GT(s1.geometric_rms_mm, 0.0);
    // Errors and no output modification.
    PointToPlaneSystem keep = s1;
    CorrespondenceSet empty;
    EXPECT_FALSE(analyze_point_to_plane_system(empty, c.normals, c.scale_mm, keep).is_ok());
    EXPECT_FALSE(analyze_point_to_plane_system(p.set, c.normals, 0.0, keep).is_ok());
    EXPECT_FALSE(analyze_point_to_plane_system(p.set, Points(3), c.scale_mm, keep).is_ok());
    EXPECT_EQ(keep.pair_count, s1.pair_count);
}

TEST(IcpOpen3dTest, PointToPointDegenerateGeometryIsReportedBeforeTheBackendStep) {
    // Collinear source (and target): rank 1, SPEC §8.3.
    Case c;
    c.name = "collinear";
    c.method = IcpEstimationMethod::PointToPoint;
    for (int i = 0; i < 30; ++i) c.target.emplace_back(3.0 * i, 0.5 * i, -1.0 * i);
    c.T_true = RigidTransform();
    c.scan = c.target;
    c.T0 = make_transform(Matrix3d::Identity(), Vector3d(0.1, 0.0, 0.0));
    c.scale_mm = 100.0;
    c.d_mm = 2.0;
    const IcpRun r = run_case(c, case_params(c));
    expect_failure(r, IcpOutcome::EstimatorDegenerate);
    ASSERT_EQ(r.diag.details.size(), 1u);
    EXPECT_FALSE(r.diag.details[0].backend_ran);
    EXPECT_EQ(r.diag.icp.last_kabsch.outcome, KabschOutcome::Degenerate);
    EXPECT_TRUE(r.diag.icp.iterations.empty());
}

TEST(IcpOpen3dTest, ObservabilityThresholdsAreValidatedAndIgnoredForPointToPoint) {
    const Case plane = faces_case(IcpEstimationMethod::PointToPlane);
    const Case point = lattice_case();
    struct Bad {
        double rel, abs;
    };
    for (const Bad b : {Bad{kNaN, 1e-6}, Bad{-0.1, 1e-6}, Bad{1.0, 1e-6}, Bad{kInf, 1e-6},
                        Bad{1e-3, kNaN}, Bad{1e-3, -1e-9}, Bad{1e-3, kInf}}) {
        SCOPED_TRACE(std::to_string(b.rel) + "/" + std::to_string(b.abs));
        Open3dIcpParameters p = case_params(plane);
        p.observability.tau_rel = b.rel;
        p.observability.tau_abs = b.abs;
        const IcpRun r = run_case(plane, p);
        expect_failure(r, IcpOutcome::InvalidInput);
        EXPECT_TRUE(r.diag.details.empty());
        // Not used and not validated for point-to-point.
        Open3dIcpParameters q = case_params(point);
        q.observability.tau_rel = b.rel;
        q.observability.tau_abs = b.abs;
        ASSERT_NO_FATAL_FAILURE(expect_success(run_case(point, q)));
    }
    // Thresholds at the boundary of validity are accepted: tau_rel = 0, tau_abs = 0.
    Open3dIcpParameters p0 = case_params(plane);
    p0.observability.tau_rel = 0.0;
    p0.observability.tau_abs = 0.0;
    ASSERT_NO_FATAL_FAILURE(expect_success(run_case(plane, p0)));
    // A threshold above the actual conditioning rejects the same fixture.
    Open3dIcpParameters strict = case_params(plane);
    strict.observability.tau_rel = 0.999;
    expect_failure(run_case(plane, strict), IcpOutcome::EstimatorDegenerate);
}

// ============================================================================
// Silent identity update and stationary convergence.
// ============================================================================

TEST(IcpOpen3dTest, StationarityPredicateFlagsOnlyAnEstablishedNonZeroStep) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    // Exact pairing: sources equal to target points (zero residual, exactly).
    CorrespondenceSet exact;
    for (std::size_t k = 0; k < c.target.size(); k += 3) {
        exact.pairs.push_back({exact.pairs.size(), k, 0.0});
        exact.source_mm.push_back(c.target[k]);
        exact.target_mm.push_back(c.target[k]);
    }
    PointToPlaneSystem s;
    ASSERT_TRUE(analyze_point_to_plane_system(exact, c.normals, c.scale_mm, s).is_ok());
    EXPECT_EQ(s.gradient_mm.norm(), 0.0);
    EXPECT_FALSE(s.step_established_nonzero);
    EXPECT_FALSE(backend_identity_contradicts_system(s, Matrix4d::Identity()));

    // Rounding-level residuals around a stationary solution (+-1e-13 mm along
    // the normals; coordinates are of order 10 mm, rounding is ~1e-15 mm): the
    // predicted step is below its own rounding floor and is never flagged.
    SeededRng rng(77);
    CorrespondenceSet noisy = exact;
    for (std::size_t k = 0; k < noisy.pairs.size(); ++k) {
        noisy.source_mm[k] += c.normals[noisy.pairs[k].target_index] * draw(rng, -1e-13, 1e-13);
    }
    ASSERT_TRUE(analyze_point_to_plane_system(noisy, c.normals, c.scale_mm, s).is_ok());
    std::cout << "[observed] near-stationary: |x|=" << fmt(s.predicted_step_mm.norm())
              << " mm, rounding floor=" << fmt(s.step_noise_floor_mm) << " mm\n";
    EXPECT_GT(s.gradient_mm.norm(), 0.0);  // genuinely nonzero, at rounding level
    EXPECT_LT(s.predicted_step_mm.norm(), s.step_noise_floor_mm);
    EXPECT_FALSE(s.step_established_nonzero);
    EXPECT_FALSE(backend_identity_contradicts_system(s, Matrix4d::Identity()));

    // A clear offset (1e-3 mm along the normals, much above the floor) is an
    // established non-zero step: a bit-exact identity then contradicts it, a
    // non-identity update does not.
    CorrespondenceSet off = exact;
    for (std::size_t k = 0; k < off.pairs.size(); ++k)
        off.source_mm[k] += c.normals[off.pairs[k].target_index] * 1e-3 * (k % 2 ? 1.0 : 0.3);
    ASSERT_TRUE(analyze_point_to_plane_system(off, c.normals, c.scale_mm, s).is_ok());
    EXPECT_TRUE(s.step_established_nonzero);
    EXPECT_GT(s.predicted_step_mm.norm(), 1e3 * s.step_noise_floor_mm);
    EXPECT_TRUE(backend_identity_contradicts_system(s, Matrix4d::Identity()));
    Matrix4d almost = Matrix4d::Identity();
    almost(0, 3) = std::numeric_limits<double>::denorm_min();
    EXPECT_FALSE(backend_identity_contradicts_system(s, almost));
}

TEST(IcpOpen3dTest, BackendReturnsASilentIdentityUpdateForZeroNormals) {
    // Documents the Open3D 0.19.0 limitation that motivates the predicate: with
    // all-zero (finite) normals the backend returns the identity update
    // without any error, although the true Gauss-Newton step is non-zero. The
    // project-side system built from the genuine unit normals establishes the
    // step, so the predicate detects the inconsistency. If a future backend
    // changes this behaviour this test fails and the limitation text in
    // registration/icp_open3d.hpp must be revisited.
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    const Pairs p = project_pairs(c, c.T0, c.d_mm);
    PointToPlaneSystem sys;
    ASSERT_TRUE(analyze_point_to_plane_system(p.set, c.normals, c.scale_mm, sys).is_ok());
    ASSERT_TRUE(sys.step_established_nonzero);
    const Points zero_normals(c.normals.size(), Vector3d::Zero());
    Matrix4d delta = 3.0 * Matrix4d::Identity();
    LocalStepReport rep;
    LocalBackendOutcome oc = LocalBackendOutcome::BackendFailure;
    ASSERT_TRUE(scan_to_cad::run_icp_single_step(p.moved, c.target, zero_normals,
                                                 LocalEstimationKind::PointToPlane, c.d_mm,
                                                 delta, rep, oc).is_ok());
    EXPECT_EQ(delta, Matrix4d::Identity());
    EXPECT_TRUE(backend_identity_contradicts_system(sys, delta));
    EXPECT_EQ(rep.backend_correspondence_count, p.set.pairs.size());  // identity: pre == post
}

TEST(IcpOpen3dTest, LegitimateStationaryConvergenceIsNotRejected) {
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);

    // (a) Exactly zero residuals: sources are exact copies of target points and
    // the initial transform is the identity, so the gradient is exactly zero
    // and the backend returns a bit-exact identity update.
    Case exact = c;
    exact.scan.clear();
    for (std::size_t k = 0; k < c.target.size(); k += 3) exact.scan.push_back(c.target[k]);
    exact.T_true = RigidTransform();
    exact.T0 = RigidTransform();
    const IcpRun a = run_case(exact, case_params(exact));
    ASSERT_NO_FATAL_FAILURE(expect_success(a));
    EXPECT_EQ(a.out.iteration_count, 1u);
    ASSERT_EQ(a.diag.details.size(), 1u);
    const Open3dIterationDetail& d = a.diag.details[0];
    std::cout << "[observed] exact stationary: increments rot="
              << fmt(a.diag.icp.iterations[0].rotation_increment_rad)
              << " trans=" << fmt(a.diag.icp.iterations[0].translation_increment_mm)
              << " check_applied=" << d.stationarity_check_applied << "\n";
    ASSERT_TRUE(d.system.has_value());
    EXPECT_FALSE(d.system->step_established_nonzero);
    EXPECT_EQ(a.diag.icp.iterations[0].rotation_increment_rad, 0.0);
    EXPECT_EQ(a.diag.icp.iterations[0].translation_increment_mm, 0.0);
    EXPECT_TRUE(d.stationarity_check_applied);  // exact identity, counts agree: checked, passed

    // (b) Near-stationary start: the independent faces fixture started at the
    // truth (T_0 = T_true). The residuals are rounding level on the exact
    // planes, the run converges in one update and is not flagged.
    Case near = c;
    near.T0 = c.T_true;
    const IcpRun b = run_case(near, case_params(near));
    ASSERT_NO_FATAL_FAILURE(expect_success(b));
    EXPECT_EQ(b.out.iteration_count, 1u);
    const PoseError e = pose_error(b.out.T_scan_to_cad_est, c.T_true);
    EXPECT_LE(e.rot_rad, kRecoveryRotTolRad);
    EXPECT_LE(e.trans_mm, kRecoveryTransTolMm);
    EXPECT_FALSE(b.diag.details[0].system->step_established_nonzero);

    // (c) Point-to-point at the exact lattice solution converges in one update.
    Case lat = lattice_case();
    lat.T0 = lat.T_true;
    const IcpRun l = run_case(lat, case_params(lat));
    ASSERT_NO_FATAL_FAILURE(expect_success(l));
    EXPECT_EQ(l.out.iteration_count, 1u);
}

// ============================================================================
// Convergence, maximum iterations and composition.
// ============================================================================

std::vector<Case> both_cases() {
    return {faces_case(IcpEstimationMethod::PointToPlane), lattice_case()};
}

TEST(IcpOpen3dTest, StoppingRuleIsTheConjunctionOfTheTwoIncrements) {
    for (const Case& c : both_cases()) {
        SCOPED_TRACE(c.name + (c.method == IcpEstimationMethod::PointToPlane ? " p2l" : " p2p"));
        Open3dIcpParameters p = case_params(c);
        const IcpRun ref = run_case(c, p);
        ASSERT_NO_FATAL_FAILURE(expect_success(ref));
        const auto& it = ref.diag.icp.iterations;
        ASSERT_GE(it.size(), 2u);
        ASSERT_GT(it[0].rotation_increment_rad, 0.0);
        ASSERT_GT(it[0].translation_increment_mm, 0.0);

        auto first_index = [&](double tau_rot, double tau_trans) {
            for (std::size_t j = 0; j < it.size(); ++j)
                if (it[j].rotation_increment_rad < tau_rot &&
                    it[j].translation_increment_mm < tau_trans)
                    return j;
            return it.size();
        };
        struct T {
            double rot, trans;
            bool need_distinct;
        };
        // Rotation always satisfied (OR would stop at update 1); translation
        // satisfied only after the first update, and the mirror case.
        for (const T t : {T{1e3, 0.5 * it[0].translation_increment_mm, true},
                          T{0.5 * it[0].rotation_increment_rad, 1e3, true},
                          T{0.5 * it[0].rotation_increment_rad,
                            0.5 * it[0].translation_increment_mm, false}}) {
            p.icp.rotation_threshold_rad = t.rot;
            p.icp.translation_threshold_mm = t.trans;
            const std::size_t j = first_index(t.rot, t.trans);
            ASSERT_LT(j, it.size());
            ASSERT_GE(j, 1u);  // the first update never satisfies the rule here
            const IcpRun r = run_case(c, p);
            ASSERT_NO_FATAL_FAILURE(expect_success(r));
            EXPECT_EQ(r.out.iteration_count, j + 1);
            // Same trajectory as the reference run (thresholds do not alter it).
            for (std::size_t k = 0; k <= j; ++k) {
                EXPECT_EQ(r.diag.icp.iterations[k].rotation_increment_rad,
                          it[k].rotation_increment_rad);
                EXPECT_EQ(r.diag.icp.iterations[k].translation_increment_mm,
                          it[k].translation_increment_mm);
            }
        }
    }
}

TEST(IcpOpen3dTest, TransformIncrementsGovernNotBackendRelativeFitnessOrRmse) {
    // Open3D's default criteria stop when the relative changes of fitness and
    // RMSE are below 1e-6. With a tiny initial offset (rotation 1e-8 rad,
    // translation of about 7e-7 mm) both changes are below 1e-6 after the FIRST
    // update, while the increment of that update (above 1e-8 rad / 1e-8 mm) is
    // still above the configured thresholds. The project rule must not stop
    // there: it stops only when the increments themselves are below tau.
    for (Case c : both_cases()) {
        SCOPED_TRACE(c.name);
        c.T0 = perturbed(c.T_true, rot(Vector3d(2, -1, 1), 1e-8), Vector3d(20, 12, 5),
                         Vector3d(5e-7, -3e-7, 4e-7));
        const Open3dIcpParameters p = case_params(c);
        const IcpRun r = run_case(c, p);
        ASSERT_NO_FATAL_FAILURE(expect_success(r));
        const IcpIterationRecord& first = r.diag.icp.iterations.at(0);
        ASSERT_TRUE(first.post_update.has_value());
        const double d_fit = std::abs(*first.post_update->fitness - *first.pre_update.fitness);
        const double d_rmse =
            std::abs(*first.post_update->inlier_rmse_mm - *first.pre_update.inlier_rmse_mm);
        std::cout << "[observed] tiny offset: |dfitness|=" << fmt(d_fit) << " |dRMSE|=" << fmt(d_rmse)
                  << " mm after update 1 (backend criteria 1e-6 met); increments rot="
                  << fmt(first.rotation_increment_rad) << " rad trans="
                  << fmt(first.translation_increment_mm) << " mm; project stops at update "
                  << r.out.iteration_count << "\n";
        EXPECT_LT(d_fit, 1e-6);
        EXPECT_LT(d_rmse, 1e-6);
        EXPECT_GE(first.rotation_increment_rad, p.icp.rotation_threshold_rad);
        EXPECT_GE(first.translation_increment_mm, p.icp.translation_threshold_mm);
        EXPECT_GE(r.out.iteration_count, 2u);
        const IcpIterationRecord& last = r.diag.icp.iterations.back();
        EXPECT_LT(last.rotation_increment_rad, p.icp.rotation_threshold_rad);
        EXPECT_LT(last.translation_increment_mm, p.icp.translation_threshold_mm);
    }
}

TEST(IcpOpen3dTest, MaximumIterationsAndZeroThresholds) {
    for (const Case& c : both_cases()) {
        SCOPED_TRACE(c.name);
        Open3dIcpParameters p = case_params(c);
        const IcpRun ref = run_case(c, p);
        ASSERT_NO_FATAL_FAILURE(expect_success(ref));
        const std::size_t n = ref.out.iteration_count;
        ASSERT_GE(n, 2u);
        // Converging exactly on the last permitted update is a success.
        p.icp.max_iterations = n;
        const IcpRun last = run_case(c, p);
        ASSERT_NO_FATAL_FAILURE(expect_success(last));
        EXPECT_EQ(last.out.iteration_count, n);
        // One update fewer: NotConverged, always a failure.
        p.icp.max_iterations = n - 1;
        const IcpRun nc = run_case(c, p);
        expect_failure(nc, IcpOutcome::NotConverged);
        EXPECT_EQ(nc.diag.icp.iterations.size(), n - 1);
        EXPECT_EQ(nc.diag.icp.failure_iteration, std::optional<std::size_t>(n - 1));
        // Zero thresholds can never be met with the strict comparison.
        p.icp.max_iterations = 4;
        p.icp.rotation_threshold_rad = 0.0;
        p.icp.translation_threshold_mm = 0.0;
        expect_failure(run_case(c, p), IcpOutcome::NotConverged);
    }
}

TEST(IcpOpen3dTest, CumulativeTransformIsIncrementComposedAfterPreviousTransform) {
    for (const Case& c : both_cases()) {
        SCOPED_TRACE(c.name);
        Open3dIcpParameters p = case_params(c);
        p.icp.rotation_threshold_rad = 0.0;   // never converge: NotConverged
        p.icp.translation_threshold_mm = 0.0;
        const LocalEstimationKind kind = c.method == IcpEstimationMethod::PointToPlane
                                             ? LocalEstimationKind::PointToPlane
                                             : LocalEstimationKind::PointToPoint;
        RigidTransform T = c.T0;
        for (std::size_t m = 1; m <= 3; ++m) {
            // Independent step: one backend update from the source moved by T.
            const Points moved = apply_all(T, c.scan);
            Matrix4d dm = Matrix4d::Identity();
            LocalStepReport rep;
            LocalBackendOutcome oc = LocalBackendOutcome::BackendFailure;
            ASSERT_TRUE(scan_to_cad::run_icp_single_step(moved, c.target, c.normals, kind,
                                                         c.d_mm, dm, rep, oc).is_ok());
            RigidTransform delta;
            ASSERT_TRUE(RigidTransform::from_homogeneous(dm, 1e-12, delta).is_ok());
            const RigidTransform T_next = delta.compose(T);
            const RigidTransform wrong_order = T.compose(delta);

            p.icp.max_iterations = m;
            const IcpRun r = run_case(c, p);
            expect_failure(r, IcpOutcome::NotConverged);
            ASSERT_TRUE(r.diag.icp.has_last_evaluated_transform);
            const Matrix4d got = r.diag.icp.last_evaluated_transform.homogeneous();
            EXPECT_LE((got - T_next.homogeneous()).cwiseAbs().maxCoeff(),
                      kC * kEps * c.scale_mm);
            // The two composition orders differ, so the check discriminates.
            if (m == 1) {
                EXPECT_GT((T_next.homogeneous() - wrong_order.homogeneous()).cwiseAbs().maxCoeff(),
                          1e-6);
            }
            T = T_next;
        }
    }
}

// ============================================================================
// Quality gates on the independent geometric evaluation.
// ============================================================================

TEST(IcpOpen3dTest, QualityGatesUseTheIndependentGeometricEvaluationInclusively) {
    // Fixture: faces with a small correspondence distance so that the final
    // fitness is below 1 (some sources have no target within d) and the
    // geometric RMSE is limited by the sampling spacing while the plane
    // residual is ~0 (the independent samples lie exactly on the planes).
    Case c = faces_case(IcpEstimationMethod::PointToPlane);
    c.d_mm = 0.9;
    Open3dIcpParameters p = case_params(c);
    p.icp.rmse_increase_tolerance_mm = 1.0;  // accepted-set changes at small d
    const IcpRun ref = run_case(c, p);
    ASSERT_NO_FATAL_FAILURE(expect_success(ref));
    const double fit = *ref.out.final_evaluation.fitness;
    const double rmse = *ref.out.final_evaluation.inlier_rmse_mm;
    ASSERT_GT(fit, 0.0);
    ASSERT_LT(fit, 1.0);
    ASSERT_TRUE(ref.diag.final_system.has_value());
    const PointToPlaneSystem& fs = *ref.diag.final_system;
    std::cout << "[observed] quality fixture: fitness=" << fmt(fit) << " geometric RMSE="
              << fmt(rmse) << " mm, plane RMS=" << fmt(fs.plane_rms_mm) << " mm\n";
    // Plane residual and geometric RMSE are different quantities.
    EXPECT_LT(fs.plane_rms_mm, 1e-6 * rmse);
    EXPECT_GT(rmse, 1e-3);
    // Same pairs: the system's geometric RMS is the evaluation's RMSE.
    EXPECT_EQ(fs.pair_count, ref.out.final_evaluation.accepted_count);
    EXPECT_NEAR(fs.geometric_rms_mm, rmse, kC * kEps * c.scale_mm);
    EXPECT_LE(fs.plane_rms_mm, fs.geometric_rms_mm * (1.0 + 4.0 * kEps));

    // RMSE bound: inclusive; just below fails although the plane residual is far
    // below the bound.
    p.icp.max_inlier_rmse_mm = rmse;
    ASSERT_NO_FATAL_FAILURE(expect_success(run_case(c, p)));
    p.icp.max_inlier_rmse_mm = std::nextafter(rmse, 0.0);
    {
        const IcpRun r = run_case(c, p);
        expect_failure(r, IcpOutcome::QualityFailed);
        EXPECT_LT(fs.plane_rms_mm, p.icp.max_inlier_rmse_mm);
        EXPECT_EQ(r.diag.icp.failure_iteration, std::optional<std::size_t>(ref.out.iteration_count));
    }
    // Fitness floor: inclusive.
    p.icp.max_inlier_rmse_mm = 5.0;
    p.icp.min_fitness = fit;
    ASSERT_NO_FATAL_FAILURE(expect_success(run_case(c, p)));
    p.icp.min_fitness = std::nextafter(fit, 2.0);
    expect_failure(run_case(c, p), IcpOutcome::QualityFailed);
    // Quality is evaluated only after convergence: a run that does not converge
    // is NotConverged even if the (impossible) bound would also fail.
    p.icp.min_fitness = 0.0;
    p.icp.max_inlier_rmse_mm = 0.0;
    p.icp.max_iterations = 1;
    expect_failure(run_case(c, p), IcpOutcome::NotConverged);
}

// ============================================================================
// Divergence rules.
// ============================================================================

// Faces fixture plus a cluster of extra sources that lie 0.95 d from a face at
// the truth. At T_0 the cluster is just outside d (rejected); after the first
// update it is accepted at large distance, so the geometric RMSE rises.
Case cluster_case(IcpEstimationMethod method) {
    Case c = faces_case(method);
    c.d_mm = 2.0;
    c.T_true = make_transform(Matrix3d::Identity(), Vector3d::Zero());
    SeededRng rs(5150);
    Points cad_src;
    sample_faces(rs, 400, cad_src, nullptr);
    for (int i = 0; i < 120; ++i) {  // cluster above the z = 0 face
        cad_src.emplace_back(draw(rs, 10, 30), draw(rs, 8, 17), 0.95 * c.d_mm);
    }
    c.scan = cad_src;
    // Pure translation error along +z: pushes the cluster to 1.05 d.
    c.T0 = make_transform(Matrix3d::Identity(), Vector3d(0.0, 0.0, 0.1 * c.d_mm));
    return c;
}

TEST(IcpOpen3dTest, RmseDivergenceRuleIsRetainedForBothMethodsAndIsConservative) {
    for (IcpEstimationMethod m : {IcpEstimationMethod::PointToPlane,
                                  IcpEstimationMethod::PointToPoint}) {
        const Case c = cluster_case(m);
        SCOPED_TRACE(m == IcpEstimationMethod::PointToPlane ? "point-to-plane"
                                                            : "point-to-point");
        Open3dIcpParameters p = case_params(c);
        p.icp.rmse_increase_tolerance_mm = 1e3;  // observe the first update only
        p.icp.max_iterations = 1;
        const IcpRun probe = run_case(c, p);
        // NotConverged after one update; the record holds both evaluations.
        ASSERT_EQ(probe.diag.icp.iterations.size(), 1u);
        const IcpIterationRecord& rec = probe.diag.icp.iterations[0];
        ASSERT_TRUE(rec.post_update.has_value());
        ASSERT_GT(rec.post_update->accepted_count, rec.pre_update.accepted_count);
        const double D = *rec.post_update->inlier_rmse_mm - *rec.pre_update.inlier_rmse_mm;
        std::cout << "[observed] RMSE jump at update 1: " << fmt(D) << " mm\n";
        ASSERT_GT(D, 0.0);

        // Tolerance below the jump: Diverged at update 1, nothing returned.
        p.icp.max_iterations = 50;
        p.icp.rmse_increase_tolerance_mm = 0.5 * D;
        const IcpRun below = run_case(c, p);
        expect_failure(below, IcpOutcome::Diverged);
        EXPECT_EQ(below.diag.icp.failure_iteration, std::optional<std::size_t>(1u));
        // Tolerance above the jump: the rule does not fire at update 1.
        p.icp.rmse_increase_tolerance_mm = 2.0 * D;
        const IcpRun above = run_case(c, p);
        // At least two updates were completed: update 1 was not rejected.
        EXPECT_GE(above.diag.icp.iterations.size(), 2u);
    }
}

TEST(IcpOpen3dTest, PointToPlaneConservativeRmseRuleRejectsLegitimateUpdates) {
    // The provisional divergence rule (geometric RMSE, SPEC §8.5) is retained
    // for point-to-plane although the method does not minimise that quantity.
    // With the noise-free slack of SPEC §15.1 (c * eps * s) a legitimate update
    // that moves the pose closer to the truth is rejected as Diverged.
    const Case c = faces_case(IcpEstimationMethod::PointToPlane);
    Open3dIcpParameters p = case_params(c);
    p.icp.rmse_increase_tolerance_mm = kC * kEps * c.scale_mm;
    const IcpRun tight = run_case(c, p);
    expect_failure(tight, IcpOutcome::Diverged);
    ASSERT_GE(tight.diag.icp.iterations.size(), 2u);
    const IcpIterationRecord& rec = tight.diag.icp.iterations.back();
    ASSERT_TRUE(rec.post_update.has_value());
    const double rise = *rec.post_update->inlier_rmse_mm - *rec.pre_update.inlier_rmse_mm;
    std::cout << "[observed] geometric RMSE rise at update " << rec.iteration << ": "
              << fmt(rise) << " mm\n";
    EXPECT_GT(rise, p.icp.rmse_increase_tolerance_mm);
    EXPECT_LT(rise, kPlaneRmseIncreaseTolMm);
    // The rejected update is legitimate: the pose error does not increase.
    ASSERT_TRUE(tight.diag.icp.has_last_evaluated_transform);
    const RigidTransform T_rejected = tight.diag.icp.last_evaluated_transform;
    Open3dIcpParameters one = case_params(c);
    one.icp.max_iterations = rec.iteration - 1;
    one.icp.rotation_threshold_rad = 0.0;
    one.icp.translation_threshold_mm = 0.0;
    const IcpRun before = run_case(c, one);
    ASSERT_TRUE(before.diag.icp.has_last_evaluated_transform);
    const PoseError e_before = pose_error(before.diag.icp.last_evaluated_transform, c.T_true);
    const PoseError e_after = pose_error(T_rejected, c.T_true);
    EXPECT_LT(e_after.rot_rad, e_before.rot_rad);
    EXPECT_LT(e_after.trans_mm, e_before.trans_mm);
    // The configured tolerance, not a rule change, admits it.
    ASSERT_NO_FATAL_FAILURE(expect_success(run_case(c, case_params(c))));
}

TEST(IcpOpen3dTest, CumulativeBoundsAreRelativeToTheInitialTransform) {
    for (const Case& c : both_cases()) {
        SCOPED_TRACE(c.name);
        Open3dIcpParameters p = case_params(c);
        p.icp.max_iterations = 1;
        p.icp.max_translation_from_initial_mm = 1e4;
        p.icp.max_rotation_from_initial_rad = 4.0;
        const IcpRun probe = run_case(c, p);
        ASSERT_TRUE(probe.diag.icp.has_last_evaluated_transform);
        const RigidTransform rel =
            probe.diag.icp.last_evaluated_transform.compose(c.T0.inverse());
        const double angle = geodesic_rad(rel.rotation(), Matrix3d::Identity());
        const double trans = rel.translation_mm().norm();
        ASSERT_GT(angle, 1e-6);
        ASSERT_GT(trans, 1e-6);
        p.icp.max_iterations = 50;
        // Limits above the first relative transform (by a factor 2, since later
        // updates add to the cumulative transform) allow the run.
        p.icp.max_rotation_from_initial_rad = angle * 2.0;
        p.icp.max_translation_from_initial_mm = trans * 2.0;
        ASSERT_NO_FATAL_FAILURE(expect_success(run_case(c, p)));
        p.icp.max_rotation_from_initial_rad = angle * 0.5;
        {
            const IcpRun r = run_case(c, p);
            expect_failure(r, IcpOutcome::Diverged);
            EXPECT_EQ(r.diag.icp.failure_iteration, std::optional<std::size_t>(1u));
            ASSERT_EQ(r.diag.icp.iterations.size(), 1u);
            EXPECT_FALSE(r.diag.icp.iterations[0].post_update.has_value());
        }
        p.icp.max_rotation_from_initial_rad = 4.0;
        p.icp.max_translation_from_initial_mm = trans * 0.5;
        expect_failure(run_case(c, p), IcpOutcome::Diverged);
    }
}

// ============================================================================
// Failure atomicity and diagnostics reset.
// ============================================================================

IcpResult sentinel_result() {
    IcpResult r;
    r.T_scan_to_cad_est = make_transform(rot(Vector3d(1, 1, 1), 0.7), Vector3d(9, 8, 7));
    r.iteration_count = 777;
    r.final_evaluation.source_count = 11;
    r.final_evaluation.accepted_count = 5;
    r.final_evaluation.fitness = 0.25;
    r.final_evaluation.inlier_rmse_mm = 0.125;
    return r;
}

bool same_bits(const Vector3d& a, const Vector3d& b) {
    return std::memcmp(a.data(), b.data(), 3 * sizeof(double)) == 0;
}

bool same_result(const IcpResult& a, const IcpResult& b) {
    return a.T_scan_to_cad_est.rotation() == b.T_scan_to_cad_est.rotation() &&
           a.T_scan_to_cad_est.translation_mm() == b.T_scan_to_cad_est.translation_mm() &&
           a.iteration_count == b.iteration_count &&
           a.final_evaluation.source_count == b.final_evaluation.source_count &&
           a.final_evaluation.accepted_count == b.final_evaluation.accepted_count &&
           a.final_evaluation.fitness == b.final_evaluation.fitness &&
           a.final_evaluation.inlier_rmse_mm == b.final_evaluation.inlier_rmse_mm;
}

TEST(IcpOpen3dTest, EveryFailureLeavesOutputUntouchedAndDiagnosticsReset) {
    struct Scenario {
        std::string name;
        Case c;
        Open3dIcpParameters p;
        IcpOutcome expected;
        RigidTransform T0;
    };
    std::vector<Scenario> sc;
    auto add = [&](const std::string& n, const Case& c, const Open3dIcpParameters& p,
                   IcpOutcome e) { sc.push_back({n, c, p, e, c.T0}); };

    const Case f = faces_case(IcpEstimationMethod::PointToPlane);
    const Case l = lattice_case();
    {
        Open3dIcpParameters p = case_params(f);
        p.icp.max_iterations = 0;
        add("zero max iterations", f, p, IcpOutcome::InvalidInput);
    }
    {
        Open3dIcpParameters p = case_params(l);
        p.icp.rotation_threshold_rad = kNaN;
        add("NaN threshold", l, p, IcpOutcome::InvalidInput);
    }
    {
        Case c = f;
        c.scan[3] = Vector3d(kNaN, 0, 0);
        add("non-finite source", c, case_params(c), IcpOutcome::NonFinite);
    }
    {
        Case c = f;
        c.target[3] = Vector3d(0, kInf, 0);
        add("non-finite target", c, case_params(c), IcpOutcome::NonFinite);
    }
    {
        Case c = f;
        c.normals[5] = Vector3d::Zero();
        add("zero normal", c, case_params(c), IcpOutcome::InvalidInput);
    }
    {
        Case c = l;
        c.normals = f.normals;
        add("normals with point-to-point", c, case_params(c), IcpOutcome::InvalidInput);
    }
    add("plane degeneracy", plane_case(IcpEstimationMethod::PointToPlane),
        case_params(plane_case(IcpEstimationMethod::PointToPlane)),
        IcpOutcome::EstimatorDegenerate);
    {
        Case c = f;
        c.d_mm = 0.001;
        add("insufficient correspondences", c, case_params(c), IcpOutcome::InsufficientCorrespondences);
    }
    {
        Open3dIcpParameters p = case_params(f);
        p.icp.max_iterations = 1;
        add("not converged", f, p, IcpOutcome::NotConverged);
    }
    {
        Open3dIcpParameters p = case_params(f);
        p.icp.max_inlier_rmse_mm = 0.0;
        // Exact planes: RMSE is the sampling floor > 0, so the bound fails.
        add("quality failed", f, p, IcpOutcome::QualityFailed);
    }
    {
        Open3dIcpParameters p = case_params(l);
        p.icp.max_translation_from_initial_mm = 0.0;
        add("cumulative bound", l, p, IcpOutcome::Diverged);
    }
    {
        Scenario s{"loose initial transform", f, case_params(f), IcpOutcome::InvalidInput, f.T0};
        s.p.icp.kabsch.rotation_tolerance = 1e-12;
        // A rotation that is orthonormal only to ~1e-8 passes a loose
        // RigidTransform but not the 1e-12 tolerance of the parameters.
        Matrix3d R = f.T0.rotation();
        R(0, 0) += 1e-8;
        RigidTransform loose;
        EXPECT_TRUE(RigidTransform::from_rotation_translation(R, f.T0.translation_mm(), 1e-6, loose).is_ok());
        s.T0 = loose;
        sc.push_back(s);
    }

    for (const Scenario& s : sc) {
        SCOPED_TRACE(s.name);
        const PointCloud src = make_cloud(s.c.scan);
        const PointCloud tgt = make_cloud(s.c.target);
        const Points normals_before = s.c.normals;
        IcpResult out = sentinel_result();
        const IcpResult before = sentinel_result();
        Open3dIcpDiagnostics diag;
        // Dirty diagnostics: every field must be reset by the call.
        diag.icp.outcome = IcpOutcome::Success;
        diag.icp.iterations.resize(4);
        diag.icp.failure_iteration = 99;
        diag.details.resize(5);
        diag.invalid_normal_index = 123;
        diag.final_system = PointToPlaneSystem{};
        const Status st = run_icp_open3d(src, tgt, s.c.normals, s.T0, s.p, out, diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(diag.icp.outcome, s.expected) << st.message();
        EXPECT_TRUE(same_result(out, before));  // modified only on Success
        // The final system is set when convergence was reached, which includes
        // QualityFailed (and then it is a fresh value, not the dirty one).
        EXPECT_EQ(diag.final_system.has_value(), s.expected == IcpOutcome::QualityFailed);
        if (diag.final_system) {
            EXPECT_GT(diag.final_system->pair_count, 0u);
        }
        EXPECT_LT(diag.details.size(), 5u);
        EXPECT_NE(diag.icp.iterations.size(), 4u);
        EXPECT_NE(diag.icp.failure_iteration, std::optional<std::size_t>(99u));
        EXPECT_NE(diag.invalid_normal_index, std::optional<std::size_t>(123u));
        // Inputs untouched.
        for (std::size_t i = 0; i < s.c.scan.size(); ++i) ASSERT_TRUE(same_bits(src.point_mm(i), s.c.scan[i]));
        for (std::size_t i = 0; i < s.c.target.size(); ++i) ASSERT_TRUE(same_bits(tgt.point_mm(i), s.c.target[i]));
        ASSERT_EQ(s.c.normals.size(), normals_before.size());
        for (std::size_t i = 0; i < normals_before.size(); ++i)
            ASSERT_TRUE(same_bits(s.c.normals[i], normals_before[i]));
        // No intermediate transform is exposed as a result: the only transform
        // information is the labelled last evaluated transform.
        if (diag.icp.has_last_evaluated_transform) {
            EXPECT_TRUE(diag.icp.last_evaluated_transform.rotation().allFinite());
        }
    }

    // A successful call after failures overwrites the sentinel and resets state.
    IcpResult out = sentinel_result();
    Open3dIcpDiagnostics diag;
    diag.icp.iterations.resize(4);
    diag.details.resize(5);
    ASSERT_TRUE(run_icp_open3d(make_cloud(f.scan), make_cloud(f.target), f.normals, f.T0,
                               case_params(f), out, diag).is_ok());
    EXPECT_FALSE(same_result(out, sentinel_result()));
    EXPECT_EQ(diag.icp.iterations.size(), out.iteration_count);
    EXPECT_EQ(diag.details.size(), out.iteration_count);
}

// ============================================================================
// Same-build repeatability and module separation.
// ============================================================================

TEST(IcpOpen3dTest, RepeatedRunsAreRepeatableInTheSameBuild) {
    for (const Case& c : both_cases()) {
        SCOPED_TRACE(c.name);
        const IcpRun a = run_case(c, case_params(c));
        const IcpRun b = run_case(c, case_params(c));
        ASSERT_NO_FATAL_FAILURE(expect_success(a));
        ASSERT_NO_FATAL_FAILURE(expect_success(b));
        EXPECT_EQ(a.out.iteration_count, b.out.iteration_count);
        const double diff = (a.out.T_scan_to_cad_est.homogeneous() -
                             b.out.T_scan_to_cad_est.homogeneous()).cwiseAbs().maxCoeff();
        if (single_thread()) {
            // SPEC §14: bitwise equality is asserted for one thread only.
            EXPECT_EQ(diff, 0.0);
            ASSERT_EQ(a.diag.icp.iterations.size(), b.diag.icp.iterations.size());
            for (std::size_t k = 0; k < a.diag.icp.iterations.size(); ++k) {
                EXPECT_EQ(a.diag.icp.iterations[k].rotation_increment_rad,
                          b.diag.icp.iterations[k].rotation_increment_rad);
                EXPECT_EQ(a.diag.icp.iterations[k].translation_increment_mm,
                          b.diag.icp.iterations[k].translation_increment_mm);
            }
        } else {
            EXPECT_LE(diff, kC * kEps * c.scale_mm);
        }
    }
}

std::string read_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

TEST(IcpOpen3dTest, InspectionPathSourcesDoNotIncludeOpen3dSimOrGroundTruth) {
    const std::string root = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/../..";
    for (const char* rel : {"/include/registration/icp_open3d.hpp",
                            "/src/registration/icp_open3d.cpp",
                            "/src/registration/icp_internal.hpp",
                            "/include/adapters/local_registration.hpp"}) {
        SCOPED_TRACE(rel);
        const std::string text = read_file(root + rel);
        ASSERT_FALSE(text.empty());
        EXPECT_EQ(text.find("#include <open3d"), std::string::npos);
        EXPECT_EQ(text.find("#include \"sim/"), std::string::npos);
        EXPECT_EQ(text.find("simulation/"), std::string::npos);
        EXPECT_EQ(text.find("T_scan_to_cad_true"), std::string::npos);
        EXPECT_EQ(text.find("T_cad_to_scan_true"), std::string::npos);
    }
    // The adapter implementation is the only file here that includes Open3D.
    const std::string adapter = read_file(root + "/adapters/local_registration.cpp");
    EXPECT_NE(adapter.find("#include <open3d/"), std::string::npos);
}

// ============================================================================
// Representative validation: L-prism, independently sampled, controlled
// initialization (both methods).
//
// CONFIGURATION AND ACCEPTANCE CRITERIA, DECLARED BEFORE THE FIRST EXECUTION
// --------------------------------------------------------------------------
// Fixture: data/fixtures/l_prism_40x25x10.stl (asymmetric, concave). CAD draw:
//   sample_surface(6000, seed 301); scan draw: sample_surface(6000, seed 302);
//   scan = T_cad_to_scan applied to the scan draw, with T_cad_to_scan = rotation
//   0.35 rad about (1, 2, 3), translation (30, -20, 12) mm (the pose of the
//   RANSAC validation), so T_true = T_scan_to_cad = its inverse. Each cloud is
//   prepared independently by prepare_registration_cloud with voxel size
//   v = 3.0 mm and the preprocessing parameters of the RANSAC validation; the
//   prepared target points and normals are the ICP target, the prepared scan
//   points the source. No transform is passed to preprocessing.
// Controlled initialization (NOT the ground truth, not obtained from RANSAC):
//   T_0 = D T_true, D = rotation 0.03 rad about (1, -1, 2) through the target
//   centroid plus translation (1.5, -1.0, 0.8) mm. T_true is used only here and
//   in the evaluation below; the estimator receives T_0 and the clouds.
// ICP configuration (identical for both methods): correspondence distance
//   2 v = 6 mm, min_correspondences 20, Kabsch tau_rel 1e-3, tau_abs 1e-3,
//   coordinate scale s = 100 mm, rotation tolerance 1e-12, max_iterations 1000,
//   tau_rot 1e-5 rad, tau_trans 1e-3 mm, min_fitness 0.8, max inlier RMSE
//   1.5 mm (v / 2), RMSE increase tolerance 0.15 mm (v / 20), cumulative
//   bounds 20 mm and 0.5 rad; observability tau_rel 1e-4, tau_abs 1e-6.
// Acceptance criteria (per method; fixture-specific regression criteria, not
//   manufacturing tolerances, SPEC §12; the offsets and thresholds are
//   experimental settings, not convergence guarantees, SPEC §16.2):
//   A1 outcome Success;
//   A2 maximum pose-induced displacement over the prepared scan points,
//      max_i |T_est p_i - T_true p_i|, <= v / 2 = 1.5 mm;
//   A3 RMS pose-induced displacement <= v / 4 = 0.75 mm;
//   A4 rotation error <= (v / 2) / r_max, r_max the largest distance of a
//      prepared scan point from their centroid;
//   A5 final geometric RMSE <= initial geometric RMSE;
//   A6 point-to-plane only: plane RMS <= geometric RMS over the final pairs.
// Translation error is reported as a diagnostic (it depends on the origin when
// the rotation is non-zero) and is not a criterion.
// ============================================================================

TEST(IcpOpen3dValidation, LPrismIndependentSamplesBothMethods) {
    scan_to_cad::TriangleMesh mesh;
    ASSERT_TRUE(scan_to_cad::load_stl(std::string(SCAN_TO_CAD_FIXTURE_DIR) +
                                          "/l_prism_40x25x10.stl",
                                      scan_to_cad::LengthUnit::Millimetre, mesh)
                    .is_ok());
    scan_to_cad::SurfaceSamples cad_draw;
    scan_to_cad::SurfaceSamples scan_draw;
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 301, cad_draw).is_ok());
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 302, scan_draw).is_ok());

    const RigidTransform T_cad_to_scan =
        make_transform(rot(Vector3d(1, 2, 3), 0.35), Vector3d(30, -20, 12));
    const RigidTransform T_true = T_cad_to_scan.inverse();
    Points scan_in, cad_in;
    for (std::size_t i = 0; i < scan_draw.points.size(); ++i)
        scan_in.push_back(T_cad_to_scan.apply(scan_draw.points.point_mm(i)));
    for (std::size_t i = 0; i < cad_draw.points.size(); ++i)
        cad_in.push_back(cad_draw.points.point_mm(i));

    const double v = 3.0;
    PreprocessingParameters pre;
    pre.voxel_size_mm = v;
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
    RegistrationCloud scan, cad;
    PreprocessingDiagnostics spd, cpd;
    ASSERT_TRUE(prepare_registration_cloud(make_cloud(scan_in), pre, scan, spd).is_ok());
    ASSERT_TRUE(prepare_registration_cloud(make_cloud(cad_in), pre, cad, cpd).is_ok());

    Points val_pts, tgt_pts;
    for (std::size_t i = 0; i < scan.points_mm.size(); ++i) val_pts.push_back(scan.points_mm.point_mm(i));
    for (std::size_t i = 0; i < cad.points_mm.size(); ++i) tgt_pts.push_back(cad.points_mm.point_mm(i));
    Vector3d scan_centroid = Vector3d::Zero();
    for (const Vector3d& p : val_pts) scan_centroid += p;
    scan_centroid /= static_cast<double>(val_pts.size());
    double r_max = 0.0;
    for (const Vector3d& p : val_pts) r_max = std::max(r_max, (p - scan_centroid).norm());
    Vector3d cad_centroid = Vector3d::Zero();
    for (const Vector3d& p : tgt_pts) cad_centroid += p;
    cad_centroid /= static_cast<double>(tgt_pts.size());

    const RigidTransform T0 = perturbed(T_true, rot(Vector3d(1, -1, 2), 0.03), cad_centroid,
                                        Vector3d(1.5, -1.0, 0.8));

    const double max_disp_bound = 0.5 * v;
    const double rms_disp_bound = 0.25 * v;
    const double rot_bound = max_disp_bound / r_max;

    std::cout << "[validation] L-prism: cad samples=" << cad_draw.points.size()
              << " scan samples=" << scan_draw.points.size() << " prepared cad="
              << tgt_pts.size() << " scan=" << val_pts.size() << " r_max=" << fmt(r_max)
              << " mm\n  initial pose error: rot=" << fmt(pose_error(T0, T_true).rot_rad)
              << " rad, trans=" << fmt(pose_error(T0, T_true).trans_mm)
              << " mm\n  criteria: max displacement <= " << fmt(max_disp_bound)
              << " mm, RMS displacement <= " << fmt(rms_disp_bound) << " mm, rotation <= "
              << fmt(rot_bound) << " rad\n";

    for (IcpEstimationMethod m : {IcpEstimationMethod::PointToPoint,
                                  IcpEstimationMethod::PointToPlane}) {
        const bool plane = m == IcpEstimationMethod::PointToPlane;
        SCOPED_TRACE(plane ? "point-to-plane" : "point-to-point");
        Open3dIcpParameters p{};
        p.method = m;
        p.observability.tau_rel = 1e-4;
        p.observability.tau_abs = 1e-6;
        p.icp.correspondence.max_distance_mm = 2.0 * v;
        p.icp.correspondence.min_correspondences = 20;
        p.icp.kabsch.tau_rel = 1e-3;
        p.icp.kabsch.tau_abs = 1e-3;
        p.icp.kabsch.coordinate_scale_mm = 100.0;
        p.icp.kabsch.rotation_tolerance = 1e-12;
        p.icp.max_iterations = 1000;
        p.icp.rotation_threshold_rad = 1e-5;
        p.icp.translation_threshold_mm = 1e-3;
        p.icp.min_fitness = 0.8;
        p.icp.max_inlier_rmse_mm = 0.5 * v;
        p.icp.rmse_increase_tolerance_mm = v / 20.0;
        p.icp.max_translation_from_initial_mm = 20.0;
        p.icp.max_rotation_from_initial_rad = 0.5;

        IcpResult out;
        Open3dIcpDiagnostics diag;
        const auto t0 = std::chrono::steady_clock::now();
        const Status st = run_icp_open3d(scan.points_mm, cad.points_mm,
                                         plane ? cad.normals : Points{}, T0, p, out, diag);
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        ASSERT_TRUE(diag.icp.initial_evaluation.has_value());
        const IcpEvaluation& init_eval = *diag.icp.initial_evaluation;
        std::cout << "[validation] " << (plane ? "point-to-plane" : "point-to-point")
                  << ": outcome=" << static_cast<int>(diag.icp.outcome)
                  << " (0 = Success) updates=" << diag.icp.iterations.size()
                  << " runtime=" << fmt(seconds) << " s\n  initial: fitness="
                  << fmt(*init_eval.fitness) << " RMSE=" << fmt(*init_eval.inlier_rmse_mm)
                  << " mm\n";
        if (plane && !diag.details.empty() && diag.details[0].system) {
            std::cout << "  initial plane RMS=" << fmt(diag.details[0].system->plane_rms_mm)
                      << " mm (same pairs geometric " << fmt(diag.details[0].system->geometric_rms_mm)
                      << " mm), lambda_0=" << fmt(diag.details[0].system->eigenvalues_ascending(0))
                      << " lambda_5=" << fmt(diag.details[0].system->eigenvalues_ascending(5)) << "\n";
        }
        ASSERT_TRUE(st.is_ok()) << st.message() << " (outcome "
                                << static_cast<int>(diag.icp.outcome) << ")";  // A1
        ASSERT_EQ(diag.icp.outcome, IcpOutcome::Success);

        double sum_sq = 0.0, max_disp = 0.0;
        for (const Vector3d& pt : val_pts) {
            const double dd = (out.T_scan_to_cad_est.apply(pt) - T_true.apply(pt)).norm();
            sum_sq += dd * dd;
            max_disp = std::max(max_disp, dd);
        }
        const double rms_disp = std::sqrt(sum_sq / static_cast<double>(val_pts.size()));
        const PoseError e = pose_error(out.T_scan_to_cad_est, T_true);
        const IcpEvaluation& fin = out.final_evaluation;
        std::cout << "  final: rotation error=" << fmt(e.rot_rad) << " rad, translation error="
                  << fmt(e.trans_mm) << " mm (diagnostic), RMS displacement=" << fmt(rms_disp)
                  << " mm, max displacement=" << fmt(max_disp) << " mm\n  final: fitness="
                  << fmt(*fin.fitness) << " RMSE=" << fmt(*fin.inlier_rmse_mm)
                  << " mm, updates=" << out.iteration_count;
        if (plane && diag.final_system) {
            std::cout << ", plane RMS=" << fmt(diag.final_system->plane_rms_mm)
                      << " mm (geometric over the same pairs "
                      << fmt(diag.final_system->geometric_rms_mm) << " mm)";
        }
        std::cout << "\n";

        EXPECT_LE(max_disp, max_disp_bound);                      // A2
        EXPECT_LE(rms_disp, rms_disp_bound);                      // A3
        EXPECT_LE(e.rot_rad, rot_bound);                          // A4
        EXPECT_LE(*fin.inlier_rmse_mm, *init_eval.inlier_rmse_mm);  // A5
        if (plane) {                                              // A6
            ASSERT_TRUE(diag.final_system.has_value());
            EXPECT_LE(diag.final_system->plane_rms_mm,
                      diag.final_system->geometric_rms_mm * (1.0 + 4.0 * kEps));
        }
        // The independent evaluation of the result agrees with brute force.
        const Brute b = brute_eval(val_pts, tgt_pts, out.T_scan_to_cad_est, p.icp.correspondence.max_distance_mm);
        EXPECT_EQ(fin.accepted_count, b.accepted);
        EXPECT_NEAR(*fin.inlier_rmse_mm, b.rmse, kC * kEps * 100.0);
    }
}

}  // namespace
