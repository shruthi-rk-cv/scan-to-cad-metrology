// Unit tests for scan_to_cad::PointCloud (SPEC §2, §4.2, §11, §17).
// Fixtures are fixed literals; no RNG. Comparisons are exact because points
// are stored without modification.

#include <cstddef>
#include <cmath>
#include <limits>
#include <vector>

#include <Eigen/Core>
#include <gtest/gtest.h>

#include "core/point_cloud.hpp"

using scan_to_cad::PointCloud;
using scan_to_cad::StatusCode;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
}  // namespace

TEST(PointCloud, DefaultIsEmpty) {
    const PointCloud c;
    EXPECT_EQ(c.size(), 0u);
}

TEST(PointCloud, ValidConstruction) {
    PointCloud c;
    const auto s = PointCloud::from_points(
        {Eigen::Vector3d(1.0, 2.0, 3.0), Eigen::Vector3d(-4.5, 0.0, 6.25)},
        c);
    ASSERT_TRUE(s.is_ok());
    EXPECT_EQ(c.size(), 2u);
}

TEST(PointCloud, EmptyInputRejected) {
    PointCloud c;
    const auto s = PointCloud::from_points({}, c);
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(s.code(), StatusCode::Error);
    EXPECT_FALSE(s.message().empty());
    EXPECT_EQ(c.size(), 0u);
}

TEST(PointCloud, OutputUnchangedOnFailure) {
    PointCloud c;
    ASSERT_TRUE(PointCloud::from_points(
                    {Eigen::Vector3d(1.0, 2.0, 3.0),
                     Eigen::Vector3d(4.0, 5.0, 6.0)},
                    c)
                    .is_ok());
    const auto s = PointCloud::from_points({}, c);
    EXPECT_FALSE(s.is_ok());
    ASSERT_EQ(c.size(), 2u);
    EXPECT_EQ(c.point_mm(0), Eigen::Vector3d(1.0, 2.0, 3.0));
    EXPECT_EQ(c.point_mm(1), Eigen::Vector3d(4.0, 5.0, 6.0));
}

TEST(PointCloud, PreservesOrderAndValuesIncludingNonFinite) {
    const std::vector<Eigen::Vector3d> in = {
        Eigen::Vector3d(3.0, 2.0, 1.0),
        Eigen::Vector3d(kNaN, 0.0, 0.0),
        Eigen::Vector3d(0.0, kInf, 0.0),
        Eigen::Vector3d(0.0, 0.0, -kInf),
        Eigen::Vector3d(-1.0, -2.0, -3.0),
        Eigen::Vector3d(3.0, 2.0, 1.0),  // duplicate is retained
    };
    PointCloud c;
    ASSERT_TRUE(PointCloud::from_points(in, c).is_ok());
    ASSERT_EQ(c.size(), in.size());
    for (std::size_t i = 0; i < in.size(); ++i) {
        for (int k = 0; k < 3; ++k) {
            const double a = in[i][k];
            const double b = c.point_mm(i)[k];
            if (std::isnan(a)) {
                EXPECT_TRUE(std::isnan(b)) << "i=" << i << " k=" << k;
            } else {
                EXPECT_EQ(a, b) << "i=" << i << " k=" << k;
            }
        }
    }
}

TEST(PointCloud, FiniteClassification) {
    const std::vector<Eigen::Vector3d> in = {
        Eigen::Vector3d(1.0, 2.0, 3.0),   // 0 finite
        Eigen::Vector3d(kNaN, 0.0, 0.0),  // 1 NaN
        Eigen::Vector3d(0.0, kNaN, 0.0),  // 2 NaN
        Eigen::Vector3d(0.0, 0.0, kNaN),  // 3 NaN
        Eigen::Vector3d(kInf, 0.0, 0.0),  // 4 +Inf
        Eigen::Vector3d(0.0, -kInf, 0.0), // 5 -Inf
        Eigen::Vector3d(0.0, 0.0, kInf),  // 6 +Inf
        Eigen::Vector3d(0.0, 0.0, 0.0),   // 7 finite (zero)
        Eigen::Vector3d(kNaN, kInf, -kInf),  // 8 mixed
    };
    const std::vector<bool> expected = {true,  false, false, false, false,
                                        false, false, true,  false};
    PointCloud c;
    ASSERT_TRUE(PointCloud::from_points(in, c).is_ok());
    ASSERT_EQ(c.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(c.is_finite(i), expected[i]) << "i=" << i;
    }
}
