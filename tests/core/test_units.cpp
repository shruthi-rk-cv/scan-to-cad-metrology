// Unit tests for length-unit conversion to millimetres (SPEC §2, §4.1, §4.2,
// §6.1, §13, §15.1, §17). Fixtures are fixed literals; no RNG.
//
// Exactness: factors 1.0, 10.0, 1000.0 are exactly representable and are
// compared exactly, as are products of exactly representable operands that
// stay exactly representable. Factors 0.001 and 25.4 are rounded to the
// nearest double, so converted values are compared against a tolerance.

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <Eigen/Core>
#include <gtest/gtest.h>

#include "core/units.hpp"

using scan_to_cad::convert_points_to_mm;
using scan_to_cad::convert_to_mm;
using scan_to_cad::length_unit_to_mm_factor;
using scan_to_cad::LengthUnit;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kSentinel = 123456.789;

// Multiplier c of SPEC §15.1 (initial value 100); a numerical-test constant,
// unrelated to any manufacturing tolerance.
constexpr double kC = 100.0;

const LengthUnit kInvalidUnit = static_cast<LengthUnit>(99);

}  // namespace

TEST(Units, FactorValues) {
    double f = kSentinel;
    ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Millimetre, f).is_ok());
    EXPECT_EQ(f, 1.0);
    ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Centimetre, f).is_ok());
    EXPECT_EQ(f, 10.0);
    ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Metre, f).is_ok());
    EXPECT_EQ(f, 1000.0);
    ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Micrometre, f).is_ok());
    EXPECT_EQ(f, 0.001);
    ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Inch, f).is_ok());
    EXPECT_EQ(f, 25.4);
}

TEST(Units, FactorInvalidUnitPreservesOutput) {
    double f = kSentinel;
    const auto s = length_unit_to_mm_factor(kInvalidUnit, f);
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(f, kSentinel);
}

TEST(Units, MillimetreIdentityIsBitExact) {
    const double values[] = {0.0, -0.0, 1.0, -1.0, 0.1, -123.456789012345,
                             1.0e300, 4.9e-324};
    for (const double v : values) {
        double out = kSentinel;
        ASSERT_TRUE(convert_to_mm(v, LengthUnit::Millimetre, out).is_ok());
        EXPECT_EQ(out, v);
        EXPECT_EQ(std::signbit(out), std::signbit(v));
    }
}

TEST(Units, ExactScalarConversions) {
    double out = 0.0;
    ASSERT_TRUE(convert_to_mm(2.5, LengthUnit::Centimetre, out).is_ok());
    EXPECT_EQ(out, 25.0);
    ASSERT_TRUE(convert_to_mm(-2.5, LengthUnit::Metre, out).is_ok());
    EXPECT_EQ(out, -2500.0);
    ASSERT_TRUE(convert_to_mm(0.0, LengthUnit::Inch, out).is_ok());
    EXPECT_EQ(out, 0.0);
    ASSERT_TRUE(convert_to_mm(0.0, LengthUnit::Micrometre, out).is_ok());
    EXPECT_EQ(out, 0.0);
}

// Fixture: 1 in, -2 in, 1000 um, -250 um.
// Expected doubles: 25.4, -50.8, 1.0, -0.25.
// Bound: 100 * epsilon * abs(expected), per SPEC section 15.1.
// Observed residuals: 0 for all four fixtures, measured using
// double precision with GCC on x86-64 WSL2.
// The observed residual is zero, so a finite safety-factor ratio
// cannot be calculated for these fixtures.
// Analytic estimate: approximately 1.5 epsilon relative error;
// c = 100 provides a conservative numerical margin.
TEST(Units, InchAndMicrometreWithinNumericalBound) {
    struct Case {
        double value;
        LengthUnit unit;
        double expected_mm;
    };
    const Case cases[] = {
        {1.0, LengthUnit::Inch, 25.4},
        {-2.0, LengthUnit::Inch, -50.8},
        {1000.0, LengthUnit::Micrometre, 1.0},
        {-250.0, LengthUnit::Micrometre, -0.25},
    };
    for (const Case& c : cases) {
        double out = kSentinel;
        ASSERT_TRUE(convert_to_mm(c.value, c.unit, out).is_ok());
        EXPECT_NEAR(out, c.expected_mm, kC * kEps * std::fabs(c.expected_mm));
    }
}

TEST(Units, ScalarNonFinitePassThrough) {
    double out = 0.0;
    ASSERT_TRUE(convert_to_mm(kNaN, LengthUnit::Inch, out).is_ok());
    EXPECT_TRUE(std::isnan(out));
    ASSERT_TRUE(convert_to_mm(kInf, LengthUnit::Metre, out).is_ok());
    EXPECT_EQ(out, kInf);
    ASSERT_TRUE(convert_to_mm(-kInf, LengthUnit::Micrometre, out).is_ok());
    EXPECT_EQ(out, -kInf);
}

TEST(Units, ScalarInvalidUnitPreservesOutput) {
    double out = kSentinel;
    EXPECT_FALSE(convert_to_mm(1.0, kInvalidUnit, out).is_ok());
    EXPECT_EQ(out, kSentinel);
}

TEST(Units, ScalarOverflowRejectedAndOutputPreserved) {
    double out = kSentinel;
    EXPECT_FALSE(convert_to_mm(DBL_MAX, LengthUnit::Metre, out).is_ok());
    EXPECT_EQ(out, kSentinel);
    EXPECT_FALSE(convert_to_mm(-DBL_MAX, LengthUnit::Centimetre, out).is_ok());
    EXPECT_EQ(out, kSentinel);
    EXPECT_FALSE(convert_to_mm(DBL_MAX, LengthUnit::Inch, out).is_ok());
    EXPECT_EQ(out, kSentinel);
}

TEST(Units, ScalarJustBelowOverflowAccepted) {
    double out = 0.0;
    ASSERT_TRUE(convert_to_mm(DBL_MAX / 2000.0, LengthUnit::Metre, out).is_ok());
    EXPECT_TRUE(std::isfinite(out));
}

TEST(Units, PointsConvertedPreservingCountAndOrder) {
    std::vector<Eigen::Vector3d> pts = {
        Eigen::Vector3d(1.0, 2.0, 3.0),
        Eigen::Vector3d(-4.0, 0.0, 0.5),
        Eigen::Vector3d(0.0, 0.0, 0.0),
    };
    ASSERT_TRUE(convert_points_to_mm(pts, LengthUnit::Centimetre).is_ok());
    ASSERT_EQ(pts.size(), 3u);
    EXPECT_EQ(pts[0], Eigen::Vector3d(10.0, 20.0, 30.0));
    EXPECT_EQ(pts[1], Eigen::Vector3d(-40.0, 0.0, 5.0));
    EXPECT_EQ(pts[2], Eigen::Vector3d(0.0, 0.0, 0.0));
}

TEST(Units, PointsMillimetreIdentityIsBitExact) {
    const std::vector<Eigen::Vector3d> original = {
        Eigen::Vector3d(0.1, -0.2, 0.3), Eigen::Vector3d(1.0e10, 0.0, -7.5)};
    std::vector<Eigen::Vector3d> pts = original;
    ASSERT_TRUE(convert_points_to_mm(pts, LengthUnit::Millimetre).is_ok());
    ASSERT_EQ(pts.size(), original.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        EXPECT_EQ(pts[i], original[i]);
    }
}

TEST(Units, PointsInchWithinNumericalBound) {
    // Fixture: (1, -2, 0.5) in. Bound c*eps*|expected| per coordinate, as for
    // scalars.
    std::vector<Eigen::Vector3d> pts = {Eigen::Vector3d(1.0, -2.0, 0.5)};
    ASSERT_TRUE(convert_points_to_mm(pts, LengthUnit::Inch).is_ok());
    const Eigen::Vector3d expected(25.4, -50.8, 12.7);
    for (int k = 0; k < 3; ++k) {
        EXPECT_NEAR(pts[0][k], expected[k],
                    kC * kEps * std::fabs(expected[k]));
    }
}

// Round trip inch -> mm -> inch. Two roundings of a value of magnitude |v|,
// analytic relative bound about 2 eps; tested bound c*eps*|v| with c = 100.
TEST(Units, InchRoundTripWithinNumericalBound) {
    const double values[] = {1.0, -3.75, 0.001, 123.456, -1000.0};
    for (const double v : values) {
        double mm = 0.0;
        ASSERT_TRUE(convert_to_mm(v, LengthUnit::Inch, mm).is_ok());
        double factor = 0.0;
        ASSERT_TRUE(length_unit_to_mm_factor(LengthUnit::Inch, factor).is_ok());
        EXPECT_NEAR(mm / factor, v, kC * kEps * std::fabs(v));
    }
}

TEST(Units, PointNonFinitePassThroughUnchangedInPlace) {
    std::vector<Eigen::Vector3d> pts = {
        Eigen::Vector3d(1.0, kNaN, 3.0),
        Eigen::Vector3d(kInf, -kInf, 2.0),
        Eigen::Vector3d(4.0, 5.0, 6.0),
    };
    ASSERT_TRUE(convert_points_to_mm(pts, LengthUnit::Metre).is_ok());
    ASSERT_EQ(pts.size(), 3u);
    EXPECT_EQ(pts[0][0], 1000.0);
    EXPECT_TRUE(std::isnan(pts[0][1]));
    EXPECT_EQ(pts[0][2], 3000.0);
    EXPECT_EQ(pts[1][0], kInf);
    EXPECT_EQ(pts[1][1], -kInf);
    EXPECT_EQ(pts[1][2], 2000.0);
    EXPECT_EQ(pts[2], Eigen::Vector3d(4000.0, 5000.0, 6000.0));
}

TEST(Units, PointsInvalidUnitRejectedAndUnchanged) {
    const std::vector<Eigen::Vector3d> original = {
        Eigen::Vector3d(1.0, 2.0, 3.0)};
    std::vector<Eigen::Vector3d> pts = original;
    EXPECT_FALSE(convert_points_to_mm(pts, kInvalidUnit).is_ok());
    ASSERT_EQ(pts.size(), 1u);
    EXPECT_EQ(pts[0], original[0]);
}

TEST(Units, PointsOverflowIsAtomic) {
    // The overflowing point is last, so earlier points would already have
    // been converted if conversion were not atomic.
    const std::vector<Eigen::Vector3d> original = {
        Eigen::Vector3d(1.0, 2.0, 3.0),
        Eigen::Vector3d(4.0, 5.0, 6.0),
        Eigen::Vector3d(0.0, DBL_MAX, 0.0),
    };
    std::vector<Eigen::Vector3d> pts = original;
    EXPECT_FALSE(convert_points_to_mm(pts, LengthUnit::Metre).is_ok());
    ASSERT_EQ(pts.size(), original.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        EXPECT_EQ(pts[i], original[i]);
    }
}

TEST(Units, PointsOverflowWithNonFinitePresentStillRejected) {
    std::vector<Eigen::Vector3d> pts = {
        Eigen::Vector3d(kNaN, 1.0, 1.0),
        Eigen::Vector3d(-DBL_MAX, 0.0, 0.0),
    };
    EXPECT_FALSE(convert_points_to_mm(pts, LengthUnit::Centimetre).is_ok());
    EXPECT_TRUE(std::isnan(pts[0][0]));
    EXPECT_EQ(pts[0][1], 1.0);
    EXPECT_EQ(pts[1][0], -DBL_MAX);
}

TEST(Units, EmptyVectorIsValidNoOp) {
    std::vector<Eigen::Vector3d> pts;
    EXPECT_TRUE(convert_points_to_mm(pts, LengthUnit::Inch).is_ok());
    EXPECT_TRUE(pts.empty());
}

TEST(Units, EmptyVectorWithInvalidUnitRejected) {
    std::vector<Eigen::Vector3d> pts;
    EXPECT_FALSE(convert_points_to_mm(pts, kInvalidUnit).is_ok());
    EXPECT_TRUE(pts.empty());
}
