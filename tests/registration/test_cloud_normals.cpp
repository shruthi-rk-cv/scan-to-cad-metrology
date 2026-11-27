// Tests for the normals-only operation estimate_cloud_normals
// (registration/preprocessing.hpp): one validated unit normal per original
// point, input order and count preserved, no downsampling, no FPFH, failure
// atomicity and diagnostic reset. The shared support and normal checks are
// covered by the existing preprocessing tests; only the new entry point and
// its contract are exercised here.
//
// Fixture ("two interleaved planes"): 100 points of the lattice x, y in
// {0..9} mm at z = 0 (plane A, normal +-z) and 100 points of the lattice
// y, z in {0..9} mm at x = 100 mm (plane B, normal +-x), interleaved so that
// even indices belong to A and odd indices to B. Search radius 3 mm, max_nn
// 30, rank tolerances 0.01. The planes are 100 mm apart, so no neighbourhood
// mixes them and an index mix-up would swap the normal axes.
//
// Numerical bound: |n . n_expected| >= 1 - 1e-9. The lattice is exactly
// planar, so the estimated normal is exact up to rounding; the bound has a
// safety factor over the observed residual stated at the assertion
// (SPEC §15.1, fixture-specific; independent of any manufacturing tolerance,
// SPEC §12).

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/point_cloud.hpp"
#include "registration/preprocessing.hpp"

namespace {

using Eigen::Vector3d;
using scan_to_cad::PointCloud;
using scan_to_cad::registration::estimate_cloud_normals;
using scan_to_cad::registration::kUnitNormTolerance;
using scan_to_cad::registration::NormalEstimationDiagnostics;
using scan_to_cad::registration::NormalEstimationParameters;
using scan_to_cad::registration::PreprocessingOutcome;
using Points = std::vector<Vector3d>;

NormalEstimationParameters params() {
    NormalEstimationParameters p{};
    p.radius_mm = 3.0;
    p.max_nn = 30;
    p.rank_relative_tolerance = 0.01;
    p.rank_absolute_tolerance = 0.01;
    return p;
}

PointCloud cloud_of(const Points& pts) {
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(pts, c).is_ok());
    return c;
}

Points two_planes() {
    Points a, b;
    for (int i = 0; i < 10; ++i)
        for (int j = 0; j < 10; ++j) {
            a.emplace_back(i, j, 0.0);
            b.emplace_back(100.0, i, j);
        }
    Points out;
    for (std::size_t k = 0; k < a.size(); ++k) {
        out.push_back(a[k]);
        out.push_back(b[k]);
    }
    return out;
}

// Sentinel contents that a failing call must leave untouched.
Points sentinel() { return Points{Vector3d(7.0, 8.0, 9.0)}; }

NormalEstimationDiagnostics dirty_diagnostics() {
    NormalEstimationDiagnostics d;
    d.outcome = PreprocessingOutcome::Success;
    d.input_point_count = 999;
    d.radius_mm = 42.0;
    d.min_neighbor_count = 5;
    d.max_neighbor_count = 6;
    d.failure_point_index = 77;
    return d;
}

TEST(CloudNormals, OneUnitNormalPerOriginalPointInInputOrder) {
    const Points pts = two_planes();
    const PointCloud input = cloud_of(pts);
    Points normals = sentinel();
    NormalEstimationDiagnostics diag = dirty_diagnostics();
    ASSERT_TRUE(estimate_cloud_normals(input, params(), normals, diag).is_ok());

    // No downsampling: count and order preserved, input unchanged.
    ASSERT_EQ(normals.size(), pts.size());
    ASSERT_EQ(input.size(), pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        ASSERT_EQ(input.point_mm(i), pts[i]) << i;
    }

    // Reset diagnostics, success.
    EXPECT_EQ(diag.outcome, PreprocessingOutcome::Success);
    EXPECT_EQ(diag.input_point_count, pts.size());
    EXPECT_EQ(diag.radius_mm, 3.0);
    EXPECT_FALSE(diag.failure_point_index.has_value());
    EXPECT_GE(diag.min_neighbor_count, 3u);
    EXPECT_LE(diag.min_neighbor_count, diag.max_neighbor_count);

    // Validity and index alignment. Observed worst |n . n_expected| deficit
    // is of order 1e-16; bound 1e-9 (safety factor > 1e6).
    double worst = 0.0;
    for (std::size_t i = 0; i < normals.size(); ++i) {
        ASSERT_TRUE(normals[i].allFinite()) << i;
        EXPECT_LE(std::abs(normals[i].norm() - 1.0), kUnitNormTolerance) << i;
        const Vector3d expected = (i % 2 == 0) ? Vector3d::UnitZ() : Vector3d::UnitX();
        const double deficit = 1.0 - std::abs(normals[i].dot(expected));
        worst = std::max(worst, deficit);
        EXPECT_LE(deficit, 1e-9) << "normal " << i << " not aligned with its own plane";
    }
    RecordProperty("worst_alignment_deficit", std::to_string(worst));
}

TEST(CloudNormals, DoesNotDownsampleDenseInput) {
    // 4 x denser lattice (0.5 mm spacing): the count must still be preserved.
    Points pts;
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j) pts.emplace_back(0.5 * i, 0.5 * j, 0.0);
    Points normals;
    NormalEstimationDiagnostics diag;
    NormalEstimationParameters p = params();
    p.max_nn = 60;
    ASSERT_TRUE(estimate_cloud_normals(cloud_of(pts), p, normals, diag).is_ok());
    EXPECT_EQ(normals.size(), pts.size());
}

TEST(CloudNormals, DeterministicRepeat) {
    const PointCloud input = cloud_of(two_planes());
    Points a, b;
    NormalEstimationDiagnostics da, db;
    ASSERT_TRUE(estimate_cloud_normals(input, params(), a, da).is_ok());
    ASSERT_TRUE(estimate_cloud_normals(input, params(), b, db).is_ok());
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) EXPECT_EQ(a[i], b[i]) << i;
}

struct FailCase {
    std::string name;
    PointCloud cloud;
    NormalEstimationParameters params;
    PreprocessingOutcome expected;
    std::optional<std::size_t> failure_index;
};

TEST(CloudNormals, FailuresLeaveOutputUnchangedAndResetDiagnostics) {
    std::vector<FailCase> cases;
    const Points good = two_planes();
    auto bad_params = [](auto mutate) {
        NormalEstimationParameters p = params();
        mutate(p);
        return p;
    };
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    cases.push_back({"radius zero", cloud_of(good),
                     bad_params([](auto& p) { p.radius_mm = 0.0; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"radius NaN", cloud_of(good),
                     bad_params([&](auto& p) { p.radius_mm = nan; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"radius squared overflows", cloud_of(good),
                     bad_params([&](auto& p) { p.radius_mm = 1e200; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"max_nn 2", cloud_of(good),
                     bad_params([](auto& p) { p.max_nn = 2; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"relative tolerance 1", cloud_of(good),
                     bad_params([](auto& p) { p.rank_relative_tolerance = 1.0; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"absolute tolerance negative", cloud_of(good),
                     bad_params([](auto& p) { p.rank_absolute_tolerance = -1.0; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"absolute tolerance inf", cloud_of(good),
                     bad_params([&](auto& p) { p.rank_absolute_tolerance = inf; }),
                     PreprocessingOutcome::InvalidParameters, std::nullopt});
    cases.push_back({"empty cloud", PointCloud{}, params(),
                     PreprocessingOutcome::InvalidInput, std::nullopt});

    Points nan_pts = good;
    nan_pts[5].y() = nan;
    cases.push_back({"non-finite coordinate", cloud_of(nan_pts), params(),
                     PreprocessingOutcome::NonFinite, std::nullopt});

    Points isolated = good;
    isolated.push_back(Vector3d(500.0, 500.0, 500.0));
    cases.push_back({"isolated point", cloud_of(isolated), params(),
                     PreprocessingOutcome::InsufficientGeometry, good.size()});

    Points line;
    for (int i = 0; i < 20; ++i) line.emplace_back(i, 0.0, 0.0);
    cases.push_back({"collinear points", cloud_of(line), params(),
                     PreprocessingOutcome::InsufficientGeometry, std::nullopt});

    for (const FailCase& c : cases) {
        SCOPED_TRACE(c.name);
        Points out = sentinel();
        NormalEstimationDiagnostics diag = dirty_diagnostics();
        const scan_to_cad::Status st = estimate_cloud_normals(c.cloud, c.params, out, diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(diag.outcome, c.expected);
        ASSERT_EQ(out.size(), 1u) << "output modified by a failing call";
        EXPECT_EQ(out[0], Vector3d(7.0, 8.0, 9.0));
        // Diagnostics were reset (no leftover of the dirty values).
        EXPECT_NE(diag.input_point_count, 999u);
        EXPECT_NE(diag.radius_mm, 42.0);
        if (c.failure_index) {
            ASSERT_TRUE(diag.failure_point_index.has_value());
            EXPECT_EQ(*diag.failure_point_index, *c.failure_index);
        } else if (c.expected == PreprocessingOutcome::InvalidParameters ||
                   c.expected == PreprocessingOutcome::InvalidInput ||
                   c.expected == PreprocessingOutcome::NonFinite) {
            EXPECT_FALSE(diag.failure_point_index.has_value());
        }
    }
}

TEST(CloudNormals, SuccessAfterFailureAndFailureAfterSuccess) {
    const PointCloud input = cloud_of(two_planes());
    Points out;
    NormalEstimationDiagnostics diag;
    NormalEstimationParameters bad = params();
    bad.max_nn = 1;
    EXPECT_FALSE(estimate_cloud_normals(input, bad, out, diag).is_ok());
    EXPECT_TRUE(out.empty());
    ASSERT_TRUE(estimate_cloud_normals(input, params(), out, diag).is_ok());
    EXPECT_EQ(diag.outcome, PreprocessingOutcome::Success);
    const Points kept = out;
    EXPECT_FALSE(estimate_cloud_normals(input, bad, out, diag).is_ok());
    EXPECT_EQ(diag.outcome, PreprocessingOutcome::InvalidParameters);
    EXPECT_EQ(out, kept);
}

}  // namespace
