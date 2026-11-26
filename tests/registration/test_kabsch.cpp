// Unit tests for scan_to_cad::registration::estimate_rigid_kabsch
// (SPEC §8.3, §8.5, §13, §15.1).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s       = maximum coordinate magnitude (mm) over the fixture: every source
//             point, target point, true or reference translation and estimated
//             translation. It is computed from the fixture, not assumed.
//
//   dimensionless rotation quantities (orthonormality, det, T*Tinv rotation
//   block)                                                  : <= c * epsilon
//   T*Tinv translation block (mm)                           : <= c * epsilon * s_T
//       with s_T the largest translation component magnitude of T and T^-1.
//
// Fixture-specific bounds (noise-free recovery)
// ---------------------------------------------
// For a rigid pair target_i = R source_i + t the cross-covariance
// H = (1/N) sum p_i q_i^T with p_i, q_i centred equals C R^T, where
// C = (1/N) sum p_i p_i^T is the symmetric positive semi-definite covariance
// of the centred source. Hence the singular values of H are exactly the
// eigenvalues lambda1 >= lambda2 >= lambda3 >= 0 of C; they are computed
// independently of the estimator (analytically for the planar and needle
// fixtures, with Eigen::SelfAdjointEigenSolver for the generic fixture).
//
//   sigma_i      : Weyl's inequality gives |sigma_i - lambda_i| <= ||dH||_2.
//                  Centred coordinates are bounded by 2 s, so each entry of
//                  H carries a rounding error of a few eps * 4 s^2 and
//                  ||dH||_2 is a small multiple of that. Bound used:
//                      B_sigma = c * eps * 4 s^2                       [mm^2]
//   rotation     : the sensitivity of R = V diag(1,1,d) U^T to dH is governed
//                  by the smaller of (sigma2 + sigma3) and (sigma2 - sigma3)
//                  (the second applies when the reflection guard is active).
//                  The conservative denominator lambda2 - lambda3 is used:
//                      k       = s^2 / (lambda2 - lambda3)             [1]
//                      B_angle = c * eps * (1 + k)                     [rad]
//                  where the geodesic angle is
//                  atan2(|vee(skew(A^T B))|, (tr(A^T B) - 1) / 2).
//   translation  : t = c_t - R c_s, so the error is the centroid rounding
//                  (eps * s per component) plus the rotation error acting on
//                  the source centroid:
//                      B_t = c * eps * s + B_angle * |c_s|             [mm]
//   point fit    : |R_est p_i + t_est - q_i| <= B_angle * max|p_i| + B_t [mm]
//
// For the reflected full-rank fixture the reference is the Horn quaternion
// solution (largest eigenvalue of the 4x4 Horn matrix). Its eigenvector error
// is bounded by the perturbation of the matrix over the eigenvalue gap, so
//      B_horn = c * eps * (1 + 2 s^2 / gap)                           [rad]
// and the estimator-versus-reference angle bound is B_angle + B_horn. The
// residual sum E = sum |R p_i + t - q_i|^2 is stationary at the optimum, so
// the difference of E between two near-optimal poses is rounding-dominated;
// each residual satisfies |r|^2 <= 27 s^2 (three vectors of norm <= sqrt(3) s),
// giving B_E = c * eps * 27 * N * s^2                               [mm^2].
//
// Safety factor. The bounds are stated before measurement and are not tuned
// to observed values. c = 100 is the SPEC §15.1 multiplier; the factor 4, 27
// and (1 + k) terms are the conservative constants derived above. Observed
// residuals are printed as "[residual]" lines for review; no assertion uses
// them as a tolerance.
//
// Degeneracy margins
// ------------------
// tau_rel, tau_abs, s and rotation_tolerance are test inputs, not SPEC
// constants. For every accept/reject decision the analytic sigma values are
// asserted to lie at least 10x on the correct side of the compared threshold
// (kMargin), so no case sits on a threshold and decisions are insensitive to
// rounding at the B_sigma level. The absolute criterion is
// sigma1 <= tau_abs * s^2 (header of kabsch.hpp).
//
// Fixtures contain no RNG; every coordinate is a fixed constant. No sim
// headers are used.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>

#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "registration/kabsch.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using scan_to_cad::RigidTransform;
using scan_to_cad::Status;
using scan_to_cad::registration::estimate_rigid_kabsch;
using scan_to_cad::registration::KabschDiagnostics;
using scan_to_cad::registration::KabschOutcome;
using scan_to_cad::registration::KabschParameters;

using Points = std::vector<Vector3d>;
using Spectrum = std::array<double, 3>;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kRotationBound = kC * kEpsilon;  // dimensionless
constexpr double kMargin = 10.0;  // required distance from any threshold

// Rotation tolerance handed to the estimator. Test input only; unrelated to
// the c*eps bounds checked below.
constexpr double kConstructionTolerance = 1e-9;

// Degeneracy thresholds used by accepted/rejected fixtures. Test inputs.
constexpr double kTauRel = 1e-3;
constexpr double kTauAbs = 1e-3;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

// ---- Small helpers -------------------------------------------------------

double max_abs_mm(const Points& v) {
    double s = 0.0;
    for (const Vector3d& p : v) s = std::max(s, p.cwiseAbs().maxCoeff());
    return s;
}

double max_abs_mm(const Vector3d& v) { return v.cwiseAbs().maxCoeff(); }

Vector3d centroid(const Points& v) {
    Vector3d c = Vector3d::Zero();
    for (const Vector3d& p : v) c += p;
    return c / static_cast<double>(v.size());
}

Points transformed(const Points& src, const Matrix3d& R, const Vector3d& t) {
    Points out;
    out.reserve(src.size());
    for (const Vector3d& p : src) out.push_back(R * p + t);
    return out;
}

Points scaled(const Points& v, double k) {
    Points out;
    out.reserve(v.size());
    for (const Vector3d& p : v) out.push_back(k * p);
    return out;
}

Points repeated(const Points& v, int times) {
    Points out;
    for (int i = 0; i < times; ++i) out.insert(out.end(), v.begin(), v.end());
    return out;
}

// Geodesic angle (rad) of A^T B, accurate for small angles.
double rotation_angle_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A.transpose() * B;
    const Vector3d v(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * v.norm(), 0.5 * (D.trace() - 1.0));
}

// Eigenvalues of the centred source covariance, descending (independent
// reference for the singular values of H).
Spectrum covariance_spectrum(const Points& src) {
    const Vector3d c = centroid(src);
    Matrix3d C = Matrix3d::Zero();
    for (const Vector3d& p : src) C += (p - c) * (p - c).transpose();
    C /= static_cast<double>(src.size());
    Eigen::SelfAdjointEigenSolver<Matrix3d> solver(C);
    const Vector3d ev = solver.eigenvalues();  // ascending
    return {ev(2), ev(1), ev(0)};
}

void report(const std::string& name, double residual, double bound) {
    std::cout << "[residual] " << name << " = " << residual << " (bound "
              << bound << ")\n";
}

KabschParameters make_params(double tau_rel, double tau_abs, double s_mm,
                             double rotation_tolerance =
                                 kConstructionTolerance) {
    KabschParameters p;
    p.tau_rel = tau_rel;
    p.tau_abs = tau_abs;
    p.coordinate_scale_mm = s_mm;
    p.rotation_tolerance = rotation_tolerance;
    return p;
}

// ---- Fixtures ------------------------------------------------------------

// Generic non-planar fixture, coordinates of order hundreds of mm. Centroid
// (78.75, 90, 41.25); eigenvalues of the covariance (mm^2) are about
// 25638, 23377 and 3382, so all gaps are large and the fixture is well
// conditioned.
Points source_full_rank() {
    return {Vector3d(0.0, 0.0, 0.0),     Vector3d(300.0, 0.0, 0.0),
            Vector3d(0.0, 200.0, 0.0),   Vector3d(0.0, 0.0, 100.0),
            Vector3d(300.0, 200.0, 50.0), Vector3d(150.0, -100.0, 250.0),
            Vector3d(-200.0, 120.0, 80.0), Vector3d(80.0, 300.0, -150.0)};
}

// Rotation about all three axes: Rz(0.6) Ry(-0.4) Rx(0.9).
Matrix3d rotation_all_axes() {
    return (Eigen::AngleAxisd(0.6, Vector3d::UnitZ()) *
            Eigen::AngleAxisd(-0.4, Vector3d::UnitY()) *
            Eigen::AngleAxisd(0.9, Vector3d::UnitX()))
        .toRotationMatrix();
}

Vector3d translation_full_rank() { return Vector3d(250.0, -400.0, 150.0); }

// Planar in-plane coordinates (u, v), mm. Centred: u in {-100,100,-100,100,0},
// v in {-50,-50,50,50,0}; cross term zero. Covariance eigenvalues (analytic):
// 8000, 2000, 0 mm^2.
std::vector<std::array<double, 2>> planar_uv() {
    return {{0.0, 0.0}, {200.0, 0.0}, {0.0, 100.0}, {200.0, 100.0},
            {100.0, 50.0}};
}
constexpr Spectrum kPlanarSpectrum = {8000.0, 2000.0, 0.0};

// Planar fixture lying in z = 0.
Points source_planar_z0() {
    Points pts;
    for (const auto& uv : planar_uv()) pts.emplace_back(uv[0], uv[1], 0.0);
    return pts;
}

// Same planar fixture embedded in a tilted plane through (100, -50, 200).
Points source_planar_tilted() {
    const Matrix3d R0 =
        Eigen::AngleAxisd(0.5, Vector3d(1.0, 1.0, 0.0).normalized())
            .toRotationMatrix();
    Points pts;
    for (const auto& uv : planar_uv()) {
        pts.push_back(Vector3d(100.0, -50.0, 200.0) +
                      R0 * Vector3d(uv[0], uv[1], 0.0));
    }
    return pts;
}

// Four points +-L e_x, +-w e_y about `origin`. Covariance eigenvalues
// (analytic): L^2/2, w^2/2, 0 mm^2, so sigma2/sigma1 = (w/L)^2.
Points source_needle(double L_mm, double ratio_sigma2_over_sigma1) {
    const double w = L_mm * std::sqrt(ratio_sigma2_over_sigma1);
    const Vector3d o(100.0, -50.0, 30.0);
    return {o + Vector3d(L_mm, 0.0, 0.0), o + Vector3d(-L_mm, 0.0, 0.0),
            o + Vector3d(0.0, w, 0.0), o + Vector3d(0.0, -w, 0.0)};
}
Spectrum needle_spectrum(double L_mm, double ratio) {
    return {0.5 * L_mm * L_mm, 0.5 * L_mm * L_mm * ratio, 0.0};
}

// Octahedron of half-extent a about (100, 200, 300): covariance a^2/3 I.
Points source_cluster(double a_mm) {
    const Vector3d c(100.0, 200.0, 300.0);
    return {c + Vector3d(a_mm, 0, 0), c + Vector3d(-a_mm, 0, 0),
            c + Vector3d(0, a_mm, 0), c + Vector3d(0, -a_mm, 0),
            c + Vector3d(0, 0, a_mm), c + Vector3d(0, 0, -a_mm)};
}

// Five points along a line through (10, 20, 30) with direction (60, 80, 0):
// lambda1 = |d|^2 * var{0..4} = 10000 * 2 = 20000, lambda2 = lambda3 = 0.
Points source_collinear() {
    Points pts;
    for (int i = 0; i < 5; ++i) {
        pts.push_back(Vector3d(10.0, 20.0, 30.0) +
                      i * Vector3d(60.0, 80.0, 0.0));
    }
    return pts;
}

RigidTransform make_sentinel() {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(
        Eigen::AngleAxisd(0.7, Vector3d(1.0, 2.0, 3.0).normalized())
            .toRotationMatrix(),
        Vector3d(11.5, -22.25, 33.125), kConstructionTolerance, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return T;
}

// ---- EstimateRun harness ---------------------------------------------------------

// Every run starts from a non-identity sentinel in `out` and from stale,
// non-zero diagnostics, so output preservation and diagnostics reset are
// exercised by every call.
struct EstimateRun {
    bool ok = false;
    std::string message;
    RigidTransform sentinel;
    RigidTransform out;
    KabschDiagnostics diag;

    bool out_unchanged() const {
        return out.rotation() == sentinel.rotation() &&
               out.translation_mm() == sentinel.translation_mm();
    }
};

EstimateRun run(const Points& src, const Points& tgt, const KabschParameters& params) {
    EstimateRun r;
    r.sentinel = make_sentinel();
    r.out = r.sentinel;
    r.diag.outcome = KabschOutcome::NumericalFailure;
    r.diag.correspondence_count = 99;
    r.diag.singular_values_available = true;
    r.diag.sigma1 = 7.0;
    r.diag.sigma2 = 5.0;
    r.diag.sigma3 = 3.0;
    const Status st = estimate_rigid_kabsch(src, tgt, params, r.out, r.diag);
    r.ok = st.is_ok();
    r.message = st.message();
    return r;
}

// ---- Bounds --------------------------------------------------------------

struct Bounds {
    double s;
    double sigma;
    double angle;
    double translation;
    double point;
};

Bounds bounds_for(double s, const Spectrum& lam, const Points& src,
                  double extra_angle = 0.0) {
    Bounds b;
    b.s = s;
    b.sigma = kC * kEpsilon * 4.0 * s * s;
    const double k = s * s / (lam[1] - lam[2]);
    b.angle = kC * kEpsilon * (1.0 + k) + extra_angle;
    b.translation = kC * kEpsilon * s + b.angle * centroid(src).norm();
    double rmax = 0.0;
    for (const Vector3d& p : src) rmax = std::max(rmax, p.norm());
    b.point = b.angle * rmax + b.translation;
    return b;
}

// ---- Invariant checks ----------------------------------------------------

void check_rigid_invariants(const std::string& label, const RigidTransform& T) {
    SCOPED_TRACE(label);
    ASSERT_TRUE(T.rotation().allFinite());
    ASSERT_TRUE(T.translation_mm().allFinite());
    const double ortho =
        (T.rotation().transpose() * T.rotation() - Matrix3d::Identity())
            .cwiseAbs()
            .maxCoeff();
    const double det = std::abs(T.rotation().determinant() - 1.0);
    EXPECT_LE(ortho, kRotationBound);
    EXPECT_LE(det, kRotationBound);
    report(label + " max|RtR-I|", ortho, kRotationBound);
    report(label + " |det R - 1|", det, kRotationBound);

    const RigidTransform Tinv = T.inverse();
    const double s_T = std::max(max_abs_mm(T.translation_mm()),
                                max_abs_mm(Tinv.translation_mm()));
    const double trans_bound = kC * kEpsilon * s_T;
    for (const RigidTransform& I : {T.compose(Tinv), Tinv.compose(T)}) {
        const double rot =
            (I.rotation() - Matrix3d::Identity()).cwiseAbs().maxCoeff();
        const double trans = I.translation_mm().cwiseAbs().maxCoeff();
        EXPECT_LE(rot, kRotationBound);
        EXPECT_LE(trans, trans_bound);
        report(label + " T*Tinv rotation block", rot, kRotationBound);
        report(label + " T*Tinv translation block (mm)", trans, trans_bound);
    }
}

void check_sigma(const std::string& label, const KabschDiagnostics& d,
                 const Spectrum& lam, double sigma_bound) {
    SCOPED_TRACE(label);
    EXPECT_TRUE(d.singular_values_available);
    EXPECT_GE(d.sigma1, d.sigma2);
    EXPECT_GE(d.sigma2, d.sigma3);
    EXPECT_GE(d.sigma3, 0.0);
    const std::array<double, 3> got = {d.sigma1, d.sigma2, d.sigma3};
    double worst = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double err = std::abs(got[i] - lam[i]);
        EXPECT_LE(err, sigma_bound) << "sigma" << (i + 1);
        worst = std::max(worst, err);
    }
    report(label + " |sigma - lambda| (mm^2)", worst, sigma_bound);
}

// Full recovery check against a reference pose (R_ref, t_ref).
void check_recovery(const std::string& label, const EstimateRun& r,
                    std::size_t n_expected, const Points& src,
                    const Points* tgt_for_point_fit, const Matrix3d& R_ref,
                    const Vector3d& t_ref, const Spectrum& lam, double s,
                    double extra_angle = 0.0) {
    SCOPED_TRACE(label);
    ASSERT_TRUE(r.ok) << r.message;
    EXPECT_EQ(r.diag.outcome, KabschOutcome::Success);
    EXPECT_EQ(r.diag.correspondence_count, n_expected);

    const double s_eff =
        std::max({s, max_abs_mm(r.out.translation_mm()), max_abs_mm(t_ref)});
    const Bounds b = bounds_for(s_eff, lam, src, extra_angle);

    check_sigma(label, r.diag, lam, b.sigma);
    check_rigid_invariants(label, r.out);

    const double angle = rotation_angle_rad(R_ref, r.out.rotation());
    const double terr = (r.out.translation_mm() - t_ref).cwiseAbs().maxCoeff();
    EXPECT_LE(angle, b.angle);
    EXPECT_LE(terr, b.translation);
    report(label + " rotation geodesic angle error (rad)", angle, b.angle);
    report(label + " translation error (mm)", terr, b.translation);

    if (tgt_for_point_fit != nullptr) {
        double worst = 0.0;
        for (std::size_t i = 0; i < src.size(); ++i) {
            worst = std::max(
                worst, (r.out.apply(src[i]) - (*tgt_for_point_fit)[i]).norm());
        }
        EXPECT_LE(worst, b.point);
        report(label + " max |apply(src)-tgt| (mm)", worst, b.point);
    }
}

// ---- Horn reference ------------------------------------------------------

struct HornResult {
    Matrix3d R;
    Vector3d t;
    double gap;  // largest minus second-largest eigenvalue of the Horn matrix
};

// Optimal proper rotation by Horn's unit-quaternion method (independent of
// SVD). S_ab = (1/N) sum p_a q_b with centred source p and target q.
HornResult horn_reference(const Points& src, const Points& tgt) {
    const Vector3d cs = centroid(src);
    const Vector3d ct = centroid(tgt);
    Matrix3d S = Matrix3d::Zero();
    for (std::size_t i = 0; i < src.size(); ++i) {
        S += (src[i] - cs) * (tgt[i] - ct).transpose();
    }
    S /= static_cast<double>(src.size());
    const double Sxx = S(0, 0), Sxy = S(0, 1), Sxz = S(0, 2);
    const double Syx = S(1, 0), Syy = S(1, 1), Syz = S(1, 2);
    const double Szx = S(2, 0), Szy = S(2, 1), Szz = S(2, 2);
    Matrix4d N;
    N << Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx,
        Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz,
        Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy,
        Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz;
    Eigen::SelfAdjointEigenSolver<Matrix4d> solver(N);
    const Eigen::Vector4d ev = solver.eigenvalues();  // ascending
    const Eigen::Vector4d q = solver.eigenvectors().col(3);
    HornResult h;
    h.R = Eigen::Quaterniond(q(0), q(1), q(2), q(3))
              .normalized()
              .toRotationMatrix();
    h.t = ct - h.R * cs;
    h.gap = ev(3) - ev(2);
    return h;
}

double residual_sum_mm2(const Points& src, const Points& tgt,
                        const Matrix3d& R, const Vector3d& t) {
    double e = 0.0;
    for (std::size_t i = 0; i < src.size(); ++i) {
        e += (R * src[i] + t - tgt[i]).squaredNorm();
    }
    return e;
}

// ---- 1. Known rigid recovery --------------------------------------------

TEST(KabschRecovery, FullRankKnownRigidTransform) {
    const Points src = source_full_rank();
    const Matrix3d R = rotation_all_axes();
    const Vector3d t = translation_full_rank();
    const Points tgt = transformed(src, R, t);
    const double s = std::max(max_abs_mm(src), std::max(max_abs_mm(tgt),
                                                        max_abs_mm(t)));
    const Spectrum lam = covariance_spectrum(src);
    ASSERT_GT(lam[1] - lam[2], 0.0);

    const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
    check_recovery("full-rank recovery", r, src.size(), src, &tgt, R, t, lam,
                   s);
}

// ---- 2. Identity and pure translation -----------------------------------

TEST(KabschRecovery, IdentityAndPureTranslation) {
    const Points src = source_full_rank();
    const Spectrum lam = covariance_spectrum(src);
    for (const Vector3d& t :
         {Vector3d(Vector3d::Zero()), Vector3d(-120.0, 80.0, 300.0)}) {
        const Points tgt = transformed(src, Matrix3d::Identity(), t);
        const double s = std::max(max_abs_mm(src),
                                  std::max(max_abs_mm(tgt), max_abs_mm(t)));
        const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
        check_recovery("identity/translation t=(" + std::to_string(t(0)) +
                           "," + std::to_string(t(1)) + "," +
                           std::to_string(t(2)) + ")",
                       r, src.size(), src, &tgt, Matrix3d::Identity(), t, lam,
                       s);
    }
}

TEST(KabschRecovery, ParameterBoundariesAreAccepted) {
    // tau_rel = 0 and tau_abs = 0 lie inside the valid ranges [0, 1) and
    // [0, inf) of kabsch.hpp.
    const Points src = source_full_rank();
    const Points tgt =
        transformed(src, rotation_all_axes(), translation_full_rank());
    const double s = std::max(max_abs_mm(src), max_abs_mm(tgt));
    const EstimateRun r = run(src, tgt, make_params(0.0, 0.0, s));
    ASSERT_TRUE(r.ok) << r.message;
    EXPECT_EQ(r.diag.outcome, KabschOutcome::Success);
}

// ---- 3. Planar, non-collinear, tilted plane ------------------------------

TEST(KabschPlanar, TiltedPlaneIsAcceptedAndRecovered) {
    const Points src = source_planar_tilted();
    const Matrix3d R = (Eigen::AngleAxisd(-1.1, Vector3d::UnitZ()) *
                        Eigen::AngleAxisd(0.35, Vector3d::UnitX()))
                           .toRotationMatrix();
    const Vector3d t(-300.0, 120.0, 260.0);
    const Points tgt = transformed(src, R, t);
    const double s = std::max(max_abs_mm(src),
                              std::max(max_abs_mm(tgt), max_abs_mm(t)));

    // Analytic spectrum (rotation of the in-plane frame preserves it):
    // {8000, 2000, 0}; sigma3 = 0 exactly, so the computed sigma3 is pure
    // rounding, bounded by B_sigma = c*eps*4*s^2 (Weyl, see header).
    const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
    check_recovery("tilted plane recovery", r, src.size(), src, &tgt, R, t,
                   kPlanarSpectrum, s);
    const Bounds b = bounds_for(s, kPlanarSpectrum, src);
    EXPECT_LE(r.diag.sigma3, b.sigma);
    EXPECT_LE(r.diag.sigma3 / r.diag.sigma1, b.sigma / kPlanarSpectrum[0]);
    report("tilted plane sigma3/sigma1", r.diag.sigma3 / r.diag.sigma1,
           b.sigma / kPlanarSpectrum[0]);
}

// ---- 4. Reflected correspondences ---------------------------------------

TEST(KabschReflection, FullRankMirrorMatchesHornProperRotation) {
    const Points src = source_full_rank();
    const Matrix3d mirror = Vector3d(1.0, -1.0, 1.0).asDiagonal();
    const Vector3d t(-120.0, 80.0, 300.0);
    const Points tgt = transformed(src, mirror, t);
    const double s = std::max(max_abs_mm(src),
                              std::max(max_abs_mm(tgt), max_abs_mm(t)));
    const Spectrum lam = covariance_spectrum(src);
    ASSERT_GT(lam[1] - lam[2], 0.0);

    // Validate the Horn reference first on a proper pair, so that a fault in
    // the reference cannot be attributed to the estimator.
    {
        const Matrix3d R = rotation_all_axes();
        const Points proper = transformed(src, R, translation_full_rank());
        const HornResult h0 = horn_reference(src, proper);
        ASSERT_GT(h0.gap, 0.0);
        const double bound = kC * kEpsilon * (1.0 + 2.0 * s * s / h0.gap);
        const double angle = rotation_angle_rad(R, h0.R);
        EXPECT_LE(angle, bound);
        report("Horn reference on proper pair (rad)", angle, bound);
    }

    const HornResult h = horn_reference(src, tgt);
    ASSERT_GT(h.gap, 1e-3 * lam[0]) << "fixture precondition: Horn gap";
    EXPECT_NEAR(h.R.determinant(), 1.0, kRotationBound);
    const double b_horn = kC * kEpsilon * (1.0 + 2.0 * s * s / h.gap);

    const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
    check_recovery("mirror vs Horn", r, src.size(), src, nullptr, h.R, h.t,
                   lam, s, b_horn);
    ASSERT_TRUE(r.ok);

    // Residual of the estimator equals the optimal proper-rotation residual.
    const double e_est =
        residual_sum_mm2(src, tgt, r.out.rotation(), r.out.translation_mm());
    const double e_ref = residual_sum_mm2(src, tgt, h.R, h.t);
    const double b_e = kC * kEpsilon * 27.0 * static_cast<double>(src.size()) *
                       s * s;
    EXPECT_GT(e_ref, 0.0);  // a mirror cannot be fitted exactly
    EXPECT_LE(std::abs(e_est - e_ref), b_e);
    report("mirror residual sum difference (mm^2)", std::abs(e_est - e_ref),
           b_e);
}

TEST(KabschReflection, PlanarInPlaneMirrorRecoversProperRotationRxPi) {
    // Points in z = 0 mirrored in y: p -> diag(1,-1,1) p + t coincides on
    // z = 0 with the proper rotation Rx(pi) = diag(1,-1,-1). For rank-2 data
    // the proper rotation is unique. This is a proper-rotation recovery
    // check only: with sigma3 = 0 the sign of det(V U^T) is not determined
    // by the data, so which branch of the SVD reflection guard is taken is
    // not guaranteed and is not asserted.
    const Points src = source_planar_z0();
    const Matrix3d mirror = Vector3d(1.0, -1.0, 1.0).asDiagonal();
    const Vector3d t(50.0, -30.0, 20.0);
    const Points tgt = transformed(src, mirror, t);
    const Matrix3d Rx_pi = Vector3d(1.0, -1.0, -1.0).asDiagonal();
    const double s = std::max(max_abs_mm(src),
                              std::max(max_abs_mm(tgt), max_abs_mm(t)));
    const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
    // Rx_pi * (p + 0) + t = mirror * p + t for z = 0, so t_ref = t.
    check_recovery("planar mirror", r, src.size(), src, &tgt, Rx_pi, t,
                   kPlanarSpectrum, s);
}

// ---- 5. Repeated correspondences ----------------------------------------

TEST(KabschNormalisation, DuplicatingCorrespondencesLeavesResultUnchanged) {
    const Points src = source_full_rank();
    const Matrix3d R = rotation_all_axes();
    const Vector3d t = translation_full_rank();
    const Points tgt = transformed(src, R, t);
    const double s = std::max(max_abs_mm(src),
                              std::max(max_abs_mm(tgt), max_abs_mm(t)));
    const Spectrum lam = covariance_spectrum(src);
    const KabschParameters params = make_params(kTauRel, kTauAbs, s);

    constexpr int kTimes = 3;
    const EstimateRun r1 = run(src, tgt, params);
    const EstimateRun rk = run(repeated(src, kTimes), repeated(tgt, kTimes), params);
    check_recovery("single", r1, src.size(), src, &tgt, R, t, lam, s);
    check_recovery("tripled", rk, kTimes * src.size(), src, &tgt, R, t, lam, s);
    ASSERT_TRUE(r1.ok);
    ASSERT_TRUE(rk.ok);

    EXPECT_EQ(rk.diag.correspondence_count,
              static_cast<std::size_t>(kTimes) * r1.diag.correspondence_count);

    // Bound: both runs are within B_sigma / B_angle / B_t of the same
    // reference, so they differ by at most twice those bounds.
    const Bounds b = bounds_for(s, lam, src);
    const double ds = std::max({std::abs(r1.diag.sigma1 - rk.diag.sigma1),
                                std::abs(r1.diag.sigma2 - rk.diag.sigma2),
                                std::abs(r1.diag.sigma3 - rk.diag.sigma3)});
    const double da = rotation_angle_rad(r1.out.rotation(), rk.out.rotation());
    const double dt =
        (r1.out.translation_mm() - rk.out.translation_mm()).cwiseAbs().maxCoeff();
    EXPECT_LE(ds, 2.0 * b.sigma);
    EXPECT_LE(da, 2.0 * b.angle);
    EXPECT_LE(dt, 2.0 * b.translation);
    report("duplicated vs single |dsigma| (mm^2)", ds, 2.0 * b.sigma);
    report("duplicated vs single angle (rad)", da, 2.0 * b.angle);
    report("duplicated vs single translation (mm)", dt, 2.0 * b.translation);
}

// ---- 6. Scale invariance of the degeneracy criteria ----------------------

TEST(KabschScaleInvariance, DecisionsAndSigmaScaling) {
    // Accepted fixture: generic full-rank cloud. Rejected fixture: octahedron
    // of half-extent a = 1 mm (all sigma = a^2/3 = 1/3 mm^2) in a fixture of
    // scale s = 500 mm, rejected by sigma1 <= tau_abs * s^2.
    const Points src_ok = source_full_rank();
    const Matrix3d R = rotation_all_axes();
    const Vector3d t = translation_full_rank();
    const Points tgt_ok = transformed(src_ok, R, t);
    const double s_ok = std::max(max_abs_mm(src_ok),
                                 std::max(max_abs_mm(tgt_ok), max_abs_mm(t)));
    const Spectrum lam_ok = covariance_spectrum(src_ok);

    const double a_mm = 1.0;
    const double s_cluster = 500.0;
    const Vector3d t_cluster(40.0, -30.0, 20.0);
    const Points src_bad = source_cluster(a_mm);
    const Points tgt_bad =
        transformed(src_bad, Matrix3d::Identity(), t_cluster);
    const double sigma_cluster = a_mm * a_mm / 3.0;

    // Margins: accepted fixture clears both thresholds by >= kMargin;
    // cluster is below the absolute threshold by >= kMargin and clears the
    // relative one (ratio 1), so only the absolute criterion rejects it.
    ASSERT_GE(lam_ok[1], kMargin * kTauRel * lam_ok[0]);
    ASSERT_GE(lam_ok[0], kMargin * kTauAbs * s_ok * s_ok);
    ASSERT_LE(kMargin * sigma_cluster, kTauAbs * s_cluster * s_cluster);

    for (const double k : {1e-3, 1.0, 1e3}) {
        SCOPED_TRACE("k = " + std::to_string(k));
        {
            const EstimateRun r = run(scaled(src_ok, k), scaled(tgt_ok, k),
                              make_params(kTauRel, kTauAbs, k * s_ok));
            ASSERT_TRUE(r.ok) << r.message;
            EXPECT_EQ(r.diag.outcome, KabschOutcome::Success);
            // sigma scales by k^2: compare sigma / k^2 with the base
            // spectrum; the base bound c*eps*4*s^2 scales identically.
            const double bound = kC * kEpsilon * 4.0 * s_ok * s_ok;
            const std::array<double, 3> got = {r.diag.sigma1 / (k * k),
                                               r.diag.sigma2 / (k * k),
                                               r.diag.sigma3 / (k * k)};
            double worst = 0.0;
            for (int i = 0; i < 3; ++i) {
                EXPECT_LE(std::abs(got[i] - lam_ok[i]), bound);
                worst = std::max(worst, std::abs(got[i] - lam_ok[i]));
            }
            report("scale accepted sigma/k^2 error (mm^2) k=" +
                       std::to_string(k),
                   worst, bound);
        }
        {
            const EstimateRun r = run(scaled(src_bad, k), scaled(tgt_bad, k),
                              make_params(kTauRel, kTauAbs, k * s_cluster));
            EXPECT_FALSE(r.ok);
            EXPECT_EQ(r.diag.outcome, KabschOutcome::Degenerate);
            EXPECT_TRUE(r.diag.singular_values_available);
            EXPECT_TRUE(r.out_unchanged());
            const double bound = kC * kEpsilon * 4.0 * 500.0 * 500.0;
            EXPECT_LE(std::abs(r.diag.sigma1 / (k * k) - sigma_cluster), bound);
            report("scale rejected sigma1/k^2 error (mm^2) k=" +
                       std::to_string(k),
                   std::abs(r.diag.sigma1 / (k * k) - sigma_cluster), bound);
        }
    }
}

// ---- 7. Degenerate configurations ---------------------------------------

TEST(KabschDegenerate, NeedleAboveAndBelowRelativeThreshold) {
    // Needle: sigma1 = L^2/2 = 45000 mm^2, sigma2/sigma1 = ratio (analytic).
    // tau_rel = 1e-4: ratio 1e-3 is 10x above (accepted), ratio 1e-5 is 10x
    // below (rejected). tau_abs = 1e-9 keeps the absolute criterion far from
    // the decision (sigma1 >> tau_abs * s^2).
    constexpr double kTauRelNeedle = 1e-4;
    constexpr double kTauAbsNeedle = 1e-9;
    constexpr double L = 300.0;
    constexpr double kAbove = 1e-3;
    constexpr double kBelow = 1e-5;
    ASSERT_GE(kAbove, kMargin * kTauRelNeedle);
    ASSERT_LE(kMargin * kBelow, kTauRelNeedle);

    const Matrix3d R = rotation_all_axes();
    const Vector3d t(60.0, -80.0, 40.0);

    for (const double ratio : {kAbove, kBelow}) {
        SCOPED_TRACE("ratio = " + std::to_string(ratio));
        const Points src = source_needle(L, ratio);
        const Points tgt = transformed(src, R, t);
        const double s = std::max(max_abs_mm(src),
                                  std::max(max_abs_mm(tgt), max_abs_mm(t)));
        const Spectrum lam = needle_spectrum(L, ratio);
        ASSERT_GE(lam[0], kMargin * kTauAbsNeedle * s * s);
        const Bounds b = bounds_for(s, lam, src);
        // sigma2 must be resolved from rounding by at least the margin.
        ASSERT_GE(lam[1], kMargin * b.sigma);

        const EstimateRun r = run(src, tgt, make_params(kTauRelNeedle, kTauAbsNeedle, s));
        if (ratio == kAbove) {
            check_recovery("needle accepted", r, src.size(), src, &tgt, R, t,
                           lam, s);
        } else {
            EXPECT_FALSE(r.ok);
            EXPECT_EQ(r.diag.outcome, KabschOutcome::Degenerate);
            EXPECT_EQ(r.diag.correspondence_count, src.size());
            check_sigma("needle rejected", r.diag, lam, b.sigma);
            EXPECT_TRUE(r.out_unchanged());
        }
    }
}

TEST(KabschDegenerate, TinyClusterRejectedByAbsoluteCriterion) {
    // Octahedron a = 1 mm: all sigma = a^2/3 = 1/3 mm^2 (analytic), so
    // sigma2/sigma1 = 1 and the relative criterion does not fire. With
    // s = 500 mm, tau_abs * s^2 = 250 mm^2, which exceeds sigma1 by 750x
    // (>= kMargin).
    const double a_mm = 1.0;
    const double s = 500.0;
    const double sigma = a_mm * a_mm / 3.0;
    ASSERT_LE(kMargin * sigma, kTauAbs * s * s);
    ASSERT_GE(sigma, kMargin * kC * kEpsilon * 4.0 * 320.0 * 320.0);

    const Points src = source_cluster(a_mm);
    const Points tgt = transformed(src, rotation_all_axes(), Vector3d(5, 6, 7));
    const EstimateRun r = run(src, tgt, make_params(kTauRel, kTauAbs, s));
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.diag.outcome, KabschOutcome::Degenerate);
    EXPECT_TRUE(r.diag.singular_values_available);
    check_sigma("tiny cluster", r.diag, {sigma, sigma, sigma},
                kC * kEpsilon * 4.0 * 500.0 * 500.0);
    EXPECT_TRUE(r.out_unchanged());
}

// ---- 8/9. Failure classes: classification, diagnostics, output ----------

enum class SvExpect { NotAvailable, Available, Unconstrained };

struct FailureCase {
    std::string name;
    Points src;
    Points tgt;
    KabschParameters params;
    KabschOutcome outcome;
    SvExpect sv;
    long expected_count;  // -1: not asserted
};

std::vector<FailureCase> failure_cases() {
    const Points src = source_full_rank();
    const Points tgt =
        transformed(src, rotation_all_axes(), translation_full_rank());
    const double s = std::max(max_abs_mm(src), max_abs_mm(tgt));
    const KabschParameters good = make_params(kTauRel, kTauAbs, s);
    const long n = static_cast<long>(src.size());

    std::vector<FailureCase> cases;
    const auto add = [&](const std::string& name, const Points& a,
                         const Points& b, const KabschParameters& p,
                         KabschOutcome o, SvExpect sv, long count) {
        cases.push_back({name, a, b, p, o, sv, count});
    };

    // InvalidInput: sizes.
    {
        Points shorter(tgt.begin(), tgt.end() - 1);
        add("size mismatch", src, shorter, good, KabschOutcome::InvalidInput,
            SvExpect::NotAvailable, 0);
    }

    // InvalidInput: each invalid parameter.
    const auto bad = [&](const std::string& name, KabschParameters p) {
        add(name, src, tgt, p, KabschOutcome::InvalidInput,
            SvExpect::NotAvailable, -1);
    };
    {
        KabschParameters p = good;
        p.tau_rel = kNaN;  bad("tau_rel NaN", p);
        p = good; p.tau_rel = -0.1; bad("tau_rel negative", p);
        p = good; p.tau_rel = 1.0;  bad("tau_rel == 1", p);
        p = good; p.tau_rel = 1.5;  bad("tau_rel > 1", p);
        p = good; p.tau_rel = kInf; bad("tau_rel inf", p);
        p = good; p.tau_abs = kNaN; bad("tau_abs NaN", p);
        p = good; p.tau_abs = -1.0; bad("tau_abs negative", p);
        p = good; p.tau_abs = kInf; bad("tau_abs inf", p);
        p = good; p.coordinate_scale_mm = 0.0;   bad("scale zero", p);
        p = good; p.coordinate_scale_mm = -1.0;  bad("scale negative", p);
        p = good; p.coordinate_scale_mm = kNaN;  bad("scale NaN", p);
        p = good; p.coordinate_scale_mm = kInf;  bad("scale inf", p);
        p = good; p.rotation_tolerance = -1e-9;  bad("rotation_tolerance negative", p);
        p = good; p.rotation_tolerance = kNaN;   bad("rotation_tolerance NaN", p);
        // tau_abs * s^2 overflows: 1 * (1e200)^2 = inf.
        p = good; p.tau_abs = 1.0; p.coordinate_scale_mm = 1e200;
        bad("tau_abs * s^2 overflow", p);
    }

    // NonFinite: NaN and Inf in source and in target.
    {
        const auto poison = [&](const std::string& name, bool in_source,
                                std::size_t idx, int comp, double value) {
            Points a = src, b = tgt;
            (in_source ? a : b)[idx](comp) = value;
            add(name, a, b, good, KabschOutcome::NonFinite,
                SvExpect::NotAvailable, n);
        };
        poison("source NaN", true, 3, 1, kNaN);
        poison("source +Inf", true, 5, 0, kInf);
        poison("source -Inf", true, 0, 2, -kInf);
        poison("target NaN", false, 2, 2, kNaN);
        poison("target +Inf", false, 6, 1, kInf);
        poison("target -Inf", false, 7, 0, -kInf);
    }

    // Degenerate: too few correspondences.
    for (std::size_t m = 0; m < 3; ++m) {
        Points a(src.begin(), src.begin() + static_cast<long>(m));
        Points b(tgt.begin(), tgt.begin() + static_cast<long>(m));
        add("N = " + std::to_string(m), a, b, good, KabschOutcome::Degenerate,
            SvExpect::Unconstrained, static_cast<long>(m));
    }

    // Degenerate: collinear (>= 3 points).
    {
        const Points a = source_collinear();
        const Points b =
            transformed(a, rotation_all_axes(), Vector3d(5.0, -6.0, 7.0));
        const double sc = std::max(max_abs_mm(a), max_abs_mm(b));
        // Analytic: sigma1 = 20000, sigma2 = 0 (rounding <= B_sigma);
        // tau_rel * sigma1 = 2 >> 10 * B_sigma.
        EXPECT_GE(kTauRel * 20000.0,
                  kMargin * kC * kEpsilon * 4.0 * sc * sc);
        add("collinear", a, b, make_params(kTauRel, kTauAbs, sc),
            KabschOutcome::Degenerate, SvExpect::Available,
            static_cast<long>(a.size()));
    }

    // Degenerate: coincident (4 identical points; centroid is exact).
    {
        const Points a(4, Vector3d(120.0, -80.0, 40.0));
        const Points b(4, Vector3d(-60.0, 90.0, 10.0));
        add("coincident", a, b, make_params(kTauRel, kTauAbs, 120.0),
            KabschOutcome::Degenerate, SvExpect::Available, 4);
    }

    // Degenerate: tiny cluster (absolute criterion).
    {
        const Points a = source_cluster(1.0);
        const Points b = transformed(a, Matrix3d::Identity(),
                                     Vector3d(5.0, 6.0, 7.0));
        add("tiny cluster", a, b, make_params(kTauRel, kTauAbs, 500.0),
            KabschOutcome::Degenerate, SvExpect::Available,
            static_cast<long>(a.size()));
    }

    // NumericalFailure: rotation_tolerance = 0 demands bit-exact
    // orthonormality and det = 1 from the SVD-built rotation of a generic
    // rotation about all three axes. Rounding makes that fail in practice;
    // it is not a mathematical guarantee and this case has not been verified
    // by execution at the time of writing.
    {
        KabschParameters p = good;
        p.rotation_tolerance = 0.0;
        add("rotation_tolerance zero", src, tgt, p,
            KabschOutcome::NumericalFailure, SvExpect::Unconstrained, n);
    }
    return cases;
}

TEST(KabschFailures, ClassificationDiagnosticsAndOutputPreservation) {
    for (const FailureCase& c : failure_cases()) {
        SCOPED_TRACE(c.name);
        const EstimateRun r = run(c.src, c.tgt, c.params);

        EXPECT_FALSE(r.ok);
        EXPECT_FALSE(r.message.empty());
        EXPECT_EQ(r.diag.outcome, c.outcome);

        // Output preservation: bitwise unchanged sentinel.
        EXPECT_TRUE(r.out_unchanged());
        EXPECT_EQ(r.out.rotation(), r.sentinel.rotation());
        EXPECT_EQ(r.out.translation_mm(), r.sentinel.translation_mm());

        // Diagnostics reset: no stale values survive.
        if (c.expected_count >= 0) {
            EXPECT_EQ(r.diag.correspondence_count,
                      static_cast<std::size_t>(c.expected_count));
        } else {
            EXPECT_NE(r.diag.correspondence_count, 99u);
        }
        if (c.sv == SvExpect::NotAvailable) {
            EXPECT_FALSE(r.diag.singular_values_available);
        } else if (c.sv == SvExpect::Available) {
            EXPECT_TRUE(r.diag.singular_values_available);
        }
        if (!r.diag.singular_values_available) {
            EXPECT_EQ(r.diag.sigma1, 0.0);
            EXPECT_EQ(r.diag.sigma2, 0.0);
            EXPECT_EQ(r.diag.sigma3, 0.0);
        } else {
            EXPECT_GE(r.diag.sigma1, r.diag.sigma2);
            EXPECT_GE(r.diag.sigma2, r.diag.sigma3);
            EXPECT_GE(r.diag.sigma3, 0.0);
            EXPECT_TRUE(std::isfinite(r.diag.sigma1));
        }
    }
}

}  // namespace
