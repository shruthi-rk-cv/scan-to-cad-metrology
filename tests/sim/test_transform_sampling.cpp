// Category: unit.
//
// Tests of sample_rigid_transform() (SPEC §10.2, §14, §15.1): rotation
// Haar-uniform on SO(3) conditioned on the rotation angle by rejection,
// translation uniform in an axis-aligned box. All seeds are fixed literals
// (the transform stream is a SeededRng, std::mt19937_64); std::random_device
// is not used and no result depends on unordered-container order.
//
// Numerical bounds (SPEC §15.1) use c = 100 and eps = DBL_EPSILON:
//   - rotation block, |RtR - I|_max, |det R - 1|, T*Tinv rotation block:
//     c*eps = 2.2e-14 (dimensionless);
//   - T*Tinv translation block: c*eps*s with s = 20 mm, the translation
//     half-width of the fixtures, which also bounds every entry of T
//     (rotation entries are <= 1): 4.4e-13 mm;
//   - rotation angle against theta_max: c*eps*pi = 7.0e-14 rad, which covers
//     the rounding of recovering the angle from the matrix.
// Expected observed residuals of these checks are a few eps (about 1e-15 or
// below), a safety factor of about 20 or more; the test prints "[residual]"
// lines and records them as XML properties so the factor can be confirmed on
// the project toolchain.
//
// Distribution checks are statistical, not floating-point bounds. They use a
// fixed seed sequence, so the outcome is deterministic, and a threshold at a
// confidence level at which a correct sampler fails with probability below
// 1e-6 (documented per check). N = 2000 transforms with seeds 1000..2999 and
// theta_max = 1.5 rad (acceptance probability 0.16 per candidate, mean about
// 6 candidates per transform). The first-run observed values are printed as
// "[residual]" lines; they are not available when this file is written
// because the production code is built later.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Geometry>

#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "sim/transform_sampling.hpp"

namespace {

using scan_to_cad::RigidTransform;
using scan_to_cad::SampledTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::TransformSamplingConfig;
using scan_to_cad::sample_rigid_transform;

constexpr double kC = 100.0;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kPi = 3.14159265358979323846;
constexpr double kOrthoBound = kC * kEps;          // dimensionless
constexpr double kAngleBound = kC * kEps * kPi;    // rad
constexpr double kTMaxMm = 20.0;                   // also s of T*Tinv bound
constexpr double kThetaMaxRad = 1.5;
constexpr std::size_t kAttempts = 100000;
constexpr std::size_t kDistributionN = 2000;
constexpr std::uint64_t kDistributionFirstSeed = 1000;

TransformSamplingConfig make_config(std::uint64_t seed, double theta_max_rad,
                                    double t_max_mm) {
    TransformSamplingConfig c;
    c.seed = seed;
    c.theta_max_rad = theta_max_rad;
    c.t_max_mm = t_max_mm;
    c.max_rotation_attempts = kAttempts;
    c.rotation_tolerance = kOrthoBound;
    return c;
}

// Non-identity transform used to detect modification of `out` on failure.
SampledTransform make_sentinel() {
    SampledTransform s;
    Eigen::Matrix3d R = Eigen::AngleAxisd(0.3, Eigen::Vector3d::UnitZ())
                            .toRotationMatrix();
    const auto st = RigidTransform::from_rotation_translation(
        R, Eigen::Vector3d(1.0, 2.0, 3.0), 1e-12, s.T_scan_to_cad_true);
    if (!st.is_ok()) {
        throw std::logic_error("sentinel construction failed");
    }
    s.rotation_attempts = 77;
    return s;
}

bool same_transform(const RigidTransform& a, const RigidTransform& b) {
    return a.homogeneous() == b.homogeneous();
}

// SPEC §15.1 invariants of a rigid transform whose translation entries are
// bounded by s_mm.
void expect_rigid_invariants(const RigidTransform& T, double s_mm) {
    const Eigen::Matrix3d& R = T.rotation();
    EXPECT_TRUE(R.allFinite());
    EXPECT_TRUE(T.translation_mm().allFinite());
    EXPECT_LE((R.transpose() * R - Eigen::Matrix3d::Identity())
                  .cwiseAbs()
                  .maxCoeff(),
              kOrthoBound);
    EXPECT_LE(std::abs(R.determinant() - 1.0), kOrthoBound);
    const Eigen::Matrix4d d =
        T.homogeneous() * T.inverse().homogeneous() - Eigen::Matrix4d::Identity();
    EXPECT_LE((d.topLeftCorner<3, 3>().cwiseAbs().maxCoeff()), kOrthoBound);
    EXPECT_LE((d.topRightCorner<3, 1>().cwiseAbs().maxCoeff()), kC * kEps * s_mm);
    EXPECT_EQ(d.row(3).cwiseAbs().maxCoeff(), 0.0);
}

TEST(TransformSamplingTest, SampledTransformsAreProperAndWithinBounds) {
    double worst_angle_excess = -1e300;
    for (std::uint64_t seed = 1; seed <= 300; ++seed) {
        SampledTransform out;
        const auto st = sample_rigid_transform(
            make_config(seed, kThetaMaxRad, kTMaxMm), out);
        ASSERT_TRUE(st.is_ok()) << st.message();
        expect_rigid_invariants(out.T_scan_to_cad_true, kTMaxMm);
        EXPECT_GE(out.rotation_attempts, 1u);
        const double angle =
            Eigen::AngleAxisd(out.T_scan_to_cad_true.rotation()).angle();
        worst_angle_excess = std::max(worst_angle_excess, angle - kThetaMaxRad);
        EXPECT_LE(angle, kThetaMaxRad + kAngleBound) << "seed " << seed;
        const Eigen::Vector3d t = out.T_scan_to_cad_true.translation_mm();
        for (int a = 0; a < 3; ++a) {
            EXPECT_LE(std::abs(t[a]), kTMaxMm) << "seed " << seed;
        }
    }
    std::cout << "[residual] max(angle - theta_max) = " << worst_angle_excess
              << " rad, bound " << kAngleBound << "\n";
    RecordProperty("max_angle_excess_rad", std::to_string(worst_angle_excess));
}

TEST(TransformSamplingTest, FullRangeAcceptsEveryCandidate) {
    // theta = 2 atan2(|vec|, |w|) <= pi always, so no candidate is rejected.
    for (std::uint64_t seed : {1u, 2u, 3u, 4u, 5u}) {
        SampledTransform out;
        ASSERT_TRUE(sample_rigid_transform(make_config(seed, kPi, kTMaxMm), out)
                        .is_ok());
        EXPECT_EQ(out.rotation_attempts, 1u);
        expect_rigid_invariants(out.T_scan_to_cad_true, kTMaxMm);
    }
}

TEST(TransformSamplingTest, IdenticalConfigurationGivesIdenticalResult) {
    const TransformSamplingConfig c = make_config(424242, kThetaMaxRad, kTMaxMm);
    SampledTransform a;
    SampledTransform b;
    ASSERT_TRUE(sample_rigid_transform(c, a).is_ok());
    ASSERT_TRUE(sample_rigid_transform(c, b).is_ok());
    EXPECT_TRUE(same_transform(a.T_scan_to_cad_true, b.T_scan_to_cad_true));
    EXPECT_EQ(a.rotation_attempts, b.rotation_attempts);

    // A different seed gives a different transform.
    SampledTransform other;
    ASSERT_TRUE(sample_rigid_transform(
                    make_config(424243, kThetaMaxRad, kTMaxMm), other)
                    .is_ok());
    EXPECT_FALSE(
        same_transform(a.T_scan_to_cad_true, other.T_scan_to_cad_true));
}

TEST(TransformSamplingTest, ZeroRotationRangeGivesIdentityRotation) {
    const std::uint64_t seed = 31337;
    SampledTransform out;
    ASSERT_TRUE(
        sample_rigid_transform(make_config(seed, 0.0, kTMaxMm), out).is_ok());
    EXPECT_EQ(out.rotation_attempts, 0u);
    EXPECT_TRUE(out.T_scan_to_cad_true.rotation() ==
                Eigen::Matrix3d::Identity());

    // No rotation draw is consumed, so the translation is the first three
    // uniform(-t_max, t_max) draws of SeededRng(seed), in x, y, z order.
    SeededRng rng(seed);
    Eigen::Vector3d expected;
    for (int a = 0; a < 3; ++a) {
        ASSERT_TRUE(rng.uniform(-kTMaxMm, kTMaxMm, expected[a]).is_ok());
    }
    EXPECT_TRUE(out.T_scan_to_cad_true.translation_mm() == expected);
}

TEST(TransformSamplingTest, ZeroTranslationRangeGivesZeroTranslation) {
    SampledTransform out;
    ASSERT_TRUE(
        sample_rigid_transform(make_config(99, kThetaMaxRad, 0.0), out).is_ok());
    EXPECT_TRUE(out.T_scan_to_cad_true.translation_mm() ==
                Eigen::Vector3d::Zero());
    EXPECT_GE(out.rotation_attempts, 1u);
    EXPECT_FALSE(out.T_scan_to_cad_true.rotation() ==
                 Eigen::Matrix3d::Identity());
    expect_rigid_invariants(out.T_scan_to_cad_true, 1.0);
}

TEST(TransformSamplingTest, ZeroMotionLimitsGiveIdentity) {
    SampledTransform out;
    ASSERT_TRUE(sample_rigid_transform(make_config(7, 0.0, 0.0), out).is_ok());
    EXPECT_EQ(out.rotation_attempts, 0u);
    EXPECT_TRUE(out.T_scan_to_cad_true.homogeneous() ==
                Eigen::Matrix4d::Identity());
}

TEST(TransformSamplingTest, InvalidConfigurationIsRejectedAndOutputUnchanged) {
    struct Case {
        const char* name;
        TransformSamplingConfig config;
    };
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const TransformSamplingConfig base = make_config(5, kThetaMaxRad, kTMaxMm);
    std::vector<Case> cases;
    auto add = [&](const char* name, auto&& mutate) {
        Case c{name, base};
        mutate(c.config);
        cases.push_back(c);
    };
    add("theta_max negative", [](auto& c) { c.theta_max_rad = -0.1; });
    add("theta_max above pi", [](auto& c) { c.theta_max_rad = kPi + 1e-3; });
    add("theta_max NaN", [&](auto& c) { c.theta_max_rad = nan; });
    add("theta_max inf", [&](auto& c) { c.theta_max_rad = inf; });
    add("t_max negative", [](auto& c) { c.t_max_mm = -1.0; });
    add("t_max NaN", [&](auto& c) { c.t_max_mm = nan; });
    add("t_max inf", [&](auto& c) { c.t_max_mm = inf; });
    add("zero attempts", [](auto& c) { c.max_rotation_attempts = 0; });
    add("rotation tolerance negative",
        [](auto& c) { c.rotation_tolerance = -1e-12; });
    add("rotation tolerance NaN", [&](auto& c) { c.rotation_tolerance = nan; });
    // Acceptance probability for theta_max = 1e-3 rad is about 5e-11 per
    // candidate, so five candidates exhaust the budget (probability of
    // success about 2.7e-10).
    add("attempts exhausted", [](auto& c) {
        c.theta_max_rad = 1e-3;
        c.max_rotation_attempts = 5;
    });

    for (const Case& c : cases) {
        SampledTransform out = make_sentinel();
        const SampledTransform before = make_sentinel();
        const auto st = sample_rigid_transform(c.config, out);
        EXPECT_FALSE(st.is_ok()) << c.name;
        EXPECT_FALSE(st.message().empty()) << c.name;
        EXPECT_TRUE(same_transform(out.T_scan_to_cad_true,
                                   before.T_scan_to_cad_true))
            << c.name;
        EXPECT_EQ(out.rotation_attempts, before.rotation_attempts) << c.name;
    }
}

// Fixture generating the distribution sample once for the statistical tests.
class TransformDistributionTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        transforms_.clear();
        for (std::size_t i = 0; i < kDistributionN; ++i) {
            SampledTransform out;
            const auto st = sample_rigid_transform(
                make_config(kDistributionFirstSeed + i, kThetaMaxRad, kTMaxMm),
                out);
            ASSERT_TRUE(st.is_ok()) << st.message();
            transforms_.push_back(out);
        }
    }
    static std::vector<SampledTransform> transforms_;
};
std::vector<SampledTransform> TransformDistributionTest::transforms_;

// Conditioned angle CDF of the Haar measure (density proportional to
// 1 - cos(theta) on [0, theta_max]):
//   F(theta) = (theta - sin theta) / (theta_max - sin theta_max).
// Threshold: Kolmogorov-Smirnov statistic D <= 3 / sqrt(N) = 0.067. For a
// correct sampler P(sqrt(N) D > 3) is about 7e-8. A sampler uniform in the
// angle has F_uniform = theta / theta_max, which differs from F by about
// 0.36 at theta = 0.75 rad and would fail by a wide margin.
TEST_F(TransformDistributionTest, AngleFollowsConditionedHaarDistribution) {
    ASSERT_EQ(transforms_.size(), kDistributionN);
    std::vector<double> angles;
    for (const SampledTransform& s : transforms_) {
        angles.push_back(
            Eigen::AngleAxisd(s.T_scan_to_cad_true.rotation()).angle());
    }
    std::sort(angles.begin(), angles.end());
    const double denom = kThetaMaxRad - std::sin(kThetaMaxRad);
    const double n = static_cast<double>(angles.size());
    double d = 0.0;
    for (std::size_t i = 0; i < angles.size(); ++i) {
        const double f = (angles[i] - std::sin(angles[i])) / denom;
        d = std::max(d, std::max(std::abs(static_cast<double>(i + 1) / n - f),
                                 std::abs(static_cast<double>(i) / n - f)));
    }
    const double threshold = 3.0 / std::sqrt(n);
    std::cout << "[residual] KS statistic = " << d << ", threshold "
              << threshold << "\n";
    RecordProperty("ks_statistic", std::to_string(d));
    EXPECT_LE(d, threshold);
}

// Axis uniform on the unit sphere: components have mean 0 and E[x^2] = 1/3
// (Var(x) = 1/3, Var(x^2) = 4/45). Thresholds are 5 standard errors of the
// sample mean: |mean| <= 5 sqrt(1/(3N)) = 0.065, |mean(x^2) - 1/3| <=
// 5 sqrt(4/45)/sqrt(N) = 0.033. Each fails for a correct sampler with
// probability about 6e-7.
TEST_F(TransformDistributionTest, AxisIsUniformOnTheSphere) {
    const double n = static_cast<double>(transforms_.size());
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    Eigen::Vector3d mean_sq = Eigen::Vector3d::Zero();
    for (const SampledTransform& s : transforms_) {
        const Eigen::AngleAxisd aa(s.T_scan_to_cad_true.rotation());
        ASSERT_GT(aa.angle(), 1e-3);  // axis is ill-defined for tiny angles
        mean += aa.axis();
        mean_sq += aa.axis().cwiseProduct(aa.axis());
    }
    mean /= n;
    mean_sq /= n;
    const double mean_tol = 5.0 * std::sqrt(1.0 / (3.0 * n));
    const double sq_tol = 5.0 * std::sqrt(4.0 / 45.0) / std::sqrt(n);
    std::cout << "[residual] axis mean = " << mean.transpose()
              << " (tol " << mean_tol << "), mean x^2 - 1/3 = "
              << (mean_sq.array() - 1.0 / 3.0).transpose() << " (tol "
              << sq_tol << ")\n";
    for (int a = 0; a < 3; ++a) {
        EXPECT_LE(std::abs(mean[a]), mean_tol) << "axis component " << a;
        EXPECT_LE(std::abs(mean_sq[a] - 1.0 / 3.0), sq_tol)
            << "axis component " << a;
    }
}

// Translation components uniform in [-t_max, t_max]: with u = t / t_max,
// mean(u) = 0 (Var 1/3) and mean(u^2) = 1/3 (Var 4/45). Same 5 standard
// error thresholds as for the axis.
TEST_F(TransformDistributionTest, TranslationIsUniformInTheBox) {
    const double n = static_cast<double>(transforms_.size());
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    Eigen::Vector3d mean_sq = Eigen::Vector3d::Zero();
    for (const SampledTransform& s : transforms_) {
        const Eigen::Vector3d u = s.T_scan_to_cad_true.translation_mm() / kTMaxMm;
        for (int a = 0; a < 3; ++a) {
            ASSERT_LE(std::abs(u[a]), 1.0);
        }
        mean += u;
        mean_sq += u.cwiseProduct(u);
    }
    mean /= n;
    mean_sq /= n;
    const double mean_tol = 5.0 * std::sqrt(1.0 / (3.0 * n));
    const double sq_tol = 5.0 * std::sqrt(4.0 / 45.0) / std::sqrt(n);
    std::cout << "[residual] translation mean = " << mean.transpose()
              << " (tol " << mean_tol << "), mean u^2 - 1/3 = "
              << (mean_sq.array() - 1.0 / 3.0).transpose() << " (tol "
              << sq_tol << ")\n";
    for (int a = 0; a < 3; ++a) {
        EXPECT_LE(std::abs(mean[a]), mean_tol) << "translation component " << a;
        EXPECT_LE(std::abs(mean_sq[a] - 1.0 / 3.0), sq_tol)
            << "translation component " << a;
    }
}

}  // namespace
