// Unit tests for scan_to_cad::RigidTransform (SPEC §2, §6.1, §13, §15.1).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s       = maximum coordinate magnitude (mm) over the fixture: every
//             translation component, every input point and every
//             intermediate or result point used in the check. It is computed
//             from the fixture by max_abs_mm(), not assumed.
//
//   dimensionless rotation quantities : <= c * epsilon
//   translation / coordinate quantities (mm) : <= c * epsilon * s
//
// These are test-only thresholds. The rotation tolerance passed to
// RigidTransform::from_*() (kConstructionTolerance below) is an API input
// chosen for these fixtures; it is not a specification constant, not a
// production default and is unrelated to the bounds above.
//
// Observed residuals are printed as "[residual]" lines. They are recorded
// for review only; no assertion uses them as a tolerance.
//
// All rotations are built from fixed constants; there is no RNG.

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "core/rigid_transform.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using scan_to_cad::RigidTransform;
using scan_to_cad::Status;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;                  // SPEC §15.1 initial multiplier.
constexpr double kRotationBound = kC * kEpsilon;  // dimensionless

// Rotation tolerance handed to the validating factory functions. Test input
// only; deliberately distinct from kRotationBound.
constexpr double kConstructionTolerance = 1e-9;

constexpr double kPi = 3.14159265358979323846;

double translation_bound_mm(double s_mm) { return kC * kEpsilon * s_mm; }

double max_abs_mm(std::initializer_list<Vector3d> vectors) {
    double s = 0.0;
    for (const Vector3d& v : vectors) {
        s = std::max(s, v.cwiseAbs().maxCoeff());
    }
    return s;
}

// ---- Fixtures ------------------------------------------------------------

struct Pose {
    Matrix3d R;
    Vector3d t_mm;
};

Matrix3d rot_axis_angle(const Vector3d& axis, double angle_rad) {
    return Eigen::AngleAxisd(angle_rad, axis.normalized()).toRotationMatrix();
}

// Exact 90 degree rotation about +Z (entries are exactly 0, +1, -1).
Matrix3d rot_z_90_exact() {
    Matrix3d R;
    R << 0, -1, 0,
         1,  0, 0,
         0,  0, 1;
    return R;
}

std::vector<Pose> poses() {
    return {
        {Matrix3d::Identity(), Vector3d(0.0, 0.0, 0.0)},
        {rot_z_90_exact(), Vector3d(10.0, -20.0, 30.0)},
        {rot_axis_angle(Vector3d(1.0, 2.0, 3.0), 0.7),
         Vector3d(100.0, -250.0, 400.0)},
        {rot_axis_angle(Vector3d(0.0, 0.0, 1.0), kPi),
         Vector3d(-1200.0, 3.5, 75.25)},
        {rot_axis_angle(Vector3d(-2.0, 1.0, 0.5), 2.5),
         Vector3d(0.125, 987.5, -640.0)},
    };
}

std::vector<Vector3d> points_mm() {
    return {
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0),
        Vector3d(0.0, 1.0, 0.0),
        Vector3d(0.0, 0.0, 1.0),
        Vector3d(123.456, -78.9, 45.0),
        Vector3d(-500.0, 250.0, 375.5),
    };
}

RigidTransform make(const Pose& pose) {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(
        pose.R, pose.t_mm, kConstructionTolerance, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return T;
}

double rotation_block_residual(const RigidTransform& A,
                               const RigidTransform& B) {
    return (A.rotation() - B.rotation()).cwiseAbs().maxCoeff();
}

void report(const char* name, double residual, double bound) {
    std::cout << "[residual] " << name << " = " << residual
              << " (bound " << bound << ")\n";
}

// ---- Identity and accessors ---------------------------------------------

TEST(RigidTransform, DefaultIsIdentity) {
    const RigidTransform T;
    EXPECT_EQ(T.rotation(), Matrix3d::Identity());
    EXPECT_EQ(T.translation_mm(), Vector3d::Zero());
    EXPECT_EQ(T.homogeneous(), Matrix4d::Identity());
    const Vector3d p(1.5, -2.5, 3.5);
    EXPECT_EQ(T.apply(p), p);
}

TEST(RigidTransform, ConstructionRoundTripsAndSatisfiesInvariants) {
    double worst_ortho = 0.0;
    double worst_det = 0.0;
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        EXPECT_EQ(T.rotation(), pose.R);
        EXPECT_EQ(T.translation_mm(), pose.t_mm);

        const double ortho =
            (T.rotation().transpose() * T.rotation() - Matrix3d::Identity())
                .cwiseAbs()
                .maxCoeff();
        const double det = std::abs(T.rotation().determinant() - 1.0);
        EXPECT_LE(ortho, kRotationBound);
        EXPECT_LE(det, kRotationBound);
        worst_ortho = std::max(worst_ortho, ortho);
        worst_det = std::max(worst_det, det);
    }
    report("orthonormality max|RtR-I|", worst_ortho, kRotationBound);
    report("|det R - 1|", worst_det, kRotationBound);
}

TEST(RigidTransform, HomogeneousLayoutIsRotationTranslationAndUnitBottomRow) {
    const Pose pose = poses()[2];
    const RigidTransform T = make(pose);
    const Matrix4d H = T.homogeneous();
    EXPECT_EQ(Matrix3d(H.topLeftCorner<3, 3>()), pose.R);
    EXPECT_EQ(Vector3d(H.topRightCorner<3, 1>()), pose.t_mm);
    EXPECT_EQ(H(3, 0), 0.0);
    EXPECT_EQ(H(3, 1), 0.0);
    EXPECT_EQ(H(3, 2), 0.0);
    EXPECT_EQ(H(3, 3), 1.0);
}

// ---- Validation: acceptance ---------------------------------------------

TEST(RigidTransform, ZeroToleranceAcceptsExactIdentity) {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(
        Matrix3d::Identity(), Vector3d(1.0, 2.0, 3.0), 0.0, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    EXPECT_EQ(T.translation_mm(), Vector3d(1.0, 2.0, 3.0));
}

TEST(RigidTransform, FromHomogeneousMatchesFromRotationTranslation) {
    for (const Pose& pose : poses()) {
        const RigidTransform A = make(pose);
        RigidTransform B;
        const Status st = RigidTransform::from_homogeneous(
            A.homogeneous(), kConstructionTolerance, B);
        ASSERT_TRUE(st.is_ok()) << st.message();
        EXPECT_EQ(B.rotation(), A.rotation());
        EXPECT_EQ(B.translation_mm(), A.translation_mm());
    }
}

// ---- Validation: rejection (out must stay unchanged) ---------------------

class RigidTransformRejection : public ::testing::Test {
protected:
    RigidTransformRejection() {
        const Pose pose = poses()[2];
        sentinel_ = make(pose);
        out_ = sentinel_;
    }

    void expect_out_unchanged() const {
        EXPECT_EQ(out_.rotation(), sentinel_.rotation());
        EXPECT_EQ(out_.translation_mm(), sentinel_.translation_mm());
    }

    void expect_rt_rejected(const Matrix3d& R, const Vector3d& t,
                            double tol) {
        const Status st =
            RigidTransform::from_rotation_translation(R, t, tol, out_);
        EXPECT_FALSE(st.is_ok());
        EXPECT_FALSE(st.message().empty());
        expect_out_unchanged();
    }

    void expect_h_rejected(const Matrix4d& T, double tol) {
        const Status st = RigidTransform::from_homogeneous(T, tol, out_);
        EXPECT_FALSE(st.is_ok());
        EXPECT_FALSE(st.message().empty());
        expect_out_unchanged();
    }

    RigidTransform sentinel_;
    RigidTransform out_;
};

TEST_F(RigidTransformRejection, InvalidRotationTolerance) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    expect_rt_rejected(Matrix3d::Identity(), Vector3d::Zero(), nan);
    expect_rt_rejected(Matrix3d::Identity(), Vector3d::Zero(), inf);
    expect_rt_rejected(Matrix3d::Identity(), Vector3d::Zero(), -1e-12);
}

TEST_F(RigidTransformRejection, NonFiniteRotation) {
    Matrix3d R = Matrix3d::Identity();
    R(1, 2) = std::numeric_limits<double>::quiet_NaN();
    expect_rt_rejected(R, Vector3d::Zero(), kConstructionTolerance);
    R = Matrix3d::Identity();
    R(0, 0) = std::numeric_limits<double>::infinity();
    expect_rt_rejected(R, Vector3d::Zero(), kConstructionTolerance);
}

TEST_F(RigidTransformRejection, NonFiniteTranslation) {
    Vector3d t(1.0, 2.0, 3.0);
    t(2) = std::numeric_limits<double>::infinity();
    expect_rt_rejected(Matrix3d::Identity(), t, kConstructionTolerance);
    t(2) = std::numeric_limits<double>::quiet_NaN();
    expect_rt_rejected(Matrix3d::Identity(), t, kConstructionTolerance);
}

TEST_F(RigidTransformRejection, Reflection) {
    // Orthonormal but det = -1.
    Matrix3d R = Matrix3d::Identity();
    R(2, 2) = -1.0;
    expect_rt_rejected(R, Vector3d::Zero(), kConstructionTolerance);
}

TEST_F(RigidTransformRejection, UniformScale) {
    expect_rt_rejected(1.1 * Matrix3d::Identity(), Vector3d::Zero(),
                       kConstructionTolerance);
}

TEST_F(RigidTransformRejection, Shear) {
    Matrix3d R = Matrix3d::Identity();
    R(0, 1) = 0.01;  // det = 1 but not orthonormal.
    expect_rt_rejected(R, Vector3d::Zero(), kConstructionTolerance);
}

TEST_F(RigidTransformRejection, SmallPerturbationExceedingTolerance) {
    // Rotation perturbed by 1e-6 against a 1e-9 tolerance.
    Matrix3d R = rot_axis_angle(Vector3d(1.0, 2.0, 3.0), 0.7);
    R(0, 0) += 1e-6;
    expect_rt_rejected(R, Vector3d::Zero(), kConstructionTolerance);
}

TEST_F(RigidTransformRejection, HomogeneousBottomRowMustBeExact) {
    Matrix4d H = make(poses()[2]).homogeneous();
    H(3, 0) = 1e-300;  // Tiny but non-zero.
    expect_h_rejected(H, kConstructionTolerance);

    H = make(poses()[2]).homogeneous();
    H(3, 3) = 2.0;
    expect_h_rejected(H, kConstructionTolerance);

    H = make(poses()[2]).homogeneous();
    H(3, 3) = std::nextafter(1.0, 2.0);
    expect_h_rejected(H, kConstructionTolerance);
}

TEST_F(RigidTransformRejection, HomogeneousNonFinite) {
    Matrix4d H = make(poses()[2]).homogeneous();
    H(0, 3) = std::numeric_limits<double>::quiet_NaN();
    expect_h_rejected(H, kConstructionTolerance);

    H = make(poses()[2]).homogeneous();
    H(3, 1) = std::numeric_limits<double>::infinity();
    expect_h_rejected(H, kConstructionTolerance);
}

TEST_F(RigidTransformRejection, HomogeneousInvalidRotationBlock) {
    Matrix4d H = Matrix4d::Identity();
    H(2, 2) = -1.0;
    expect_h_rejected(H, kConstructionTolerance);
}

// ---- apply ---------------------------------------------------------------

TEST(RigidTransform, ApplyKnownValuesExact) {
    // 90 degree rotation about +Z maps (1,0,0) -> (0,1,0); plus t.
    const RigidTransform T = make({rot_z_90_exact(), Vector3d(10.0, -20.0, 30.0)});
    EXPECT_EQ(T.apply(Vector3d(1.0, 0.0, 0.0)), Vector3d(10.0, -19.0, 30.0));
    EXPECT_EQ(T.apply(Vector3d(0.0, 1.0, 0.0)), Vector3d(9.0, -20.0, 30.0));
    EXPECT_EQ(T.apply(Vector3d(0.0, 0.0, 1.0)), Vector3d(10.0, -20.0, 31.0));
    EXPECT_EQ(T.apply(Vector3d::Zero()), Vector3d(10.0, -20.0, 30.0));
}

TEST(RigidTransform, ApplyMatchesHomogeneousProduct) {
    double worst = 0.0;
    double worst_bound = 0.0;
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        for (const Vector3d& p : points_mm()) {
            const Vector3d q = T.apply(p);
            const double s = max_abs_mm({pose.t_mm, p, q});
            Eigen::Vector4d ph;
            ph << p, 1.0;
            const Eigen::Vector4d qh = T.homogeneous() * ph;
            const double residual = (q - qh.head<3>()).cwiseAbs().maxCoeff();
            EXPECT_LE(residual, translation_bound_mm(s));
            EXPECT_EQ(qh(3), 1.0);
            worst = std::max(worst, residual);
            worst_bound = std::max(worst_bound, translation_bound_mm(s));
        }
    }
    report("apply vs homogeneous (mm)", worst, worst_bound);
}

TEST(RigidTransform, ApplyPreservesDistances) {
    const std::vector<Vector3d> pts = points_mm();
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        for (size_t i = 0; i < pts.size(); ++i) {
            for (size_t j = i + 1; j < pts.size(); ++j) {
                const Vector3d qi = T.apply(pts[i]);
                const Vector3d qj = T.apply(pts[j]);
                const double s =
                    max_abs_mm({pose.t_mm, pts[i], pts[j], qi, qj});
                const double d0 = (pts[i] - pts[j]).norm();
                const double d1 = (qi - qj).norm();
                // Distance is formed from differences of coordinates with
                // magnitude up to s; allow the same c*eps*s bound.
                EXPECT_NEAR(d1, d0, translation_bound_mm(s));
            }
        }
    }
}

// ---- inverse -------------------------------------------------------------

TEST(RigidTransform, InverseTimesForwardIsIdentity) {
    double worst_rot = 0.0;
    double worst_trans = 0.0;
    double worst_trans_bound = 0.0;
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        const RigidTransform I = T.compose(T.inverse());
        const RigidTransform I2 = T.inverse().compose(T);

        const double s = max_abs_mm({pose.t_mm});
        for (const RigidTransform* X : {&I, &I2}) {
            const double rot =
                (X->rotation() - Matrix3d::Identity()).cwiseAbs().maxCoeff();
            const double trans = X->translation_mm().cwiseAbs().maxCoeff();
            EXPECT_LE(rot, kRotationBound);
            EXPECT_LE(trans, translation_bound_mm(s));
            worst_rot = std::max(worst_rot, rot);
            worst_trans = std::max(worst_trans, trans);
            worst_trans_bound =
                std::max(worst_trans_bound, translation_bound_mm(s));
        }
    }
    report("T*Tinv rotation block", worst_rot, kRotationBound);
    report("T*Tinv translation block (mm)", worst_trans, worst_trans_bound);
}

TEST(RigidTransform, InverseRoundTripsPoints) {
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        const RigidTransform Tinv = T.inverse();
        for (const Vector3d& p : points_mm()) {
            const Vector3d q = T.apply(p);
            const Vector3d back = Tinv.apply(q);
            const double s = max_abs_mm({pose.t_mm, p, q});
            EXPECT_LE((back - p).cwiseAbs().maxCoeff(),
                      translation_bound_mm(s));
        }
    }
}

TEST(RigidTransform, InverseOfInverseIsOriginal) {
    for (const Pose& pose : poses()) {
        const RigidTransform T = make(pose);
        const RigidTransform TT = T.inverse().inverse();
        const double s = max_abs_mm({pose.t_mm});
        EXPECT_LE(rotation_block_residual(T, TT), kRotationBound);
        EXPECT_LE((T.translation_mm() - TT.translation_mm())
                      .cwiseAbs()
                      .maxCoeff(),
                  translation_bound_mm(s));
    }
}

// ---- compose -------------------------------------------------------------

TEST(RigidTransform, ComposeAppliesRhsFirst) {
    // T_a_to_b then T_b_to_c: T_b_to_c.compose(T_a_to_b) == T_a_to_c.
    const std::vector<Pose> ps = poses();
    double worst = 0.0;
    double worst_bound = 0.0;
    for (size_t i = 0; i < ps.size(); ++i) {
        for (size_t j = 0; j < ps.size(); ++j) {
            const RigidTransform T_b_to_c = make(ps[i]);
            const RigidTransform T_a_to_b = make(ps[j]);
            const RigidTransform T_a_to_c = T_b_to_c.compose(T_a_to_b);
            for (const Vector3d& p : points_mm()) {
                const Vector3d p_b = T_a_to_b.apply(p);
                const Vector3d p_c = T_b_to_c.apply(p_b);
                const Vector3d direct = T_a_to_c.apply(p);
                const double s = max_abs_mm(
                    {ps[i].t_mm, ps[j].t_mm, p, p_b, p_c, direct});
                const double residual = (direct - p_c).cwiseAbs().maxCoeff();
                EXPECT_LE(residual, translation_bound_mm(s));
                worst = std::max(worst, residual);
                worst_bound = std::max(worst_bound, translation_bound_mm(s));
            }
        }
    }
    report("compose vs sequential apply (mm)", worst, worst_bound);
}

TEST(RigidTransform, ComposeIsNotCommutativeAndOrderIsRhsFirst) {
    // Rotation about Z by 90 degrees, translation along X: order matters.
    const RigidTransform rot = make({rot_z_90_exact(), Vector3d::Zero()});
    const RigidTransform shift =
        make({Matrix3d::Identity(), Vector3d(5.0, 0.0, 0.0)});
    const Vector3d origin = Vector3d::Zero();
    // rhs first: shift then rotate -> (5,0,0) -> (0,5,0).
    EXPECT_EQ(rot.compose(shift).apply(origin), Vector3d(0.0, 5.0, 0.0));
    // rotate then shift -> (0,0,0) -> (5,0,0).
    EXPECT_EQ(shift.compose(rot).apply(origin), Vector3d(5.0, 0.0, 0.0));
}

TEST(RigidTransform, ComposeIsAssociative) {
    const std::vector<Pose> ps = poses();
    for (size_t i = 0; i + 2 < ps.size(); ++i) {
        const RigidTransform A = make(ps[i]);
        const RigidTransform B = make(ps[i + 1]);
        const RigidTransform C = make(ps[i + 2]);
        const RigidTransform L = A.compose(B).compose(C);
        const RigidTransform R = A.compose(B.compose(C));
        // s is the largest coordinate magnitude (mm) among the three
        // translation vectors and the left-associated result translation,
        // as computed by max_abs_mm().
        const double s = max_abs_mm({ps[i].t_mm, ps[i + 1].t_mm,
                                     ps[i + 2].t_mm, L.translation_mm()});
        EXPECT_LE(rotation_block_residual(L, R), kRotationBound);
        EXPECT_LE((L.translation_mm() - R.translation_mm())
                      .cwiseAbs()
                      .maxCoeff(),
                  translation_bound_mm(s));
    }
}

TEST(RigidTransform, ComposedRotationRemainsRigid) {
    const std::vector<Pose> ps = poses();
    RigidTransform chain;
    for (const Pose& pose : ps) {
        chain = make(pose).compose(chain);
    }
    const double ortho =
        (chain.rotation().transpose() * chain.rotation() -
         Matrix3d::Identity())
            .cwiseAbs()
            .maxCoeff();
    const double det = std::abs(chain.rotation().determinant() - 1.0);
    report("composed chain max|RtR-I|", ortho, kRotationBound);
    report("composed chain |det R - 1|", det, kRotationBound);
    EXPECT_LE(ortho, kRotationBound);
    EXPECT_LE(det, kRotationBound);
}

TEST(RigidTransform, InverseOfComposeIsComposeOfInversesReversed) {
    const std::vector<Pose> ps = poses();
    const RigidTransform A = make(ps[2]);
    const RigidTransform B = make(ps[4]);
    const RigidTransform L = A.compose(B).inverse();
    const RigidTransform R = B.inverse().compose(A.inverse());
    const double s = max_abs_mm({ps[2].t_mm, ps[4].t_mm, L.translation_mm()});
    EXPECT_LE(rotation_block_residual(L, R), kRotationBound);
    EXPECT_LE((L.translation_mm() - R.translation_mm()).cwiseAbs().maxCoeff(),
              translation_bound_mm(s));
}

}  // namespace
