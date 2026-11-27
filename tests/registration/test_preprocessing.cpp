// Unit and validation tests for scan_to_cad::registration::
// prepare_registration_cloud and the feature adapter functions it relies on
// (SPEC §8.1 steps 1-3, §13, §14, §15.1, §22 item 13).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s       = maximum coordinate magnitude (mm) over the fixture, computed from
//             the fixture, not assumed.
//
// Bounds used below, all stated before measurement and never tuned to observed
// values. Observed residuals are printed as "[residual]" lines for review; no
// assertion uses an observed value as a tolerance.
//
//   Point means (voxel means, centroid): c * eps * s * n, n the number of
//     summed terms (worst-case linear rounding growth of a sum), in mm.
//   Unit normals: | ||n|| - 1 | <= kUnitNormTolerance + 4 * eps. The first term
//     is the implementation's own criterion (16 eps); the 4 eps slack covers
//     the rounding of the norm recomputed here.
//   Index-alignment and translation fixtures (smooth sphere, see below):
//     normal difference (max abs component) <= 1e-8, descriptor difference
//     (max abs element) <= 1e-8. Expected size of the difference is rounding
//     of sums over <= ~1e2 neighbour terms of magnitude <= 1e2 (descriptor
//     values are histogram bins, bounded by the order of 1e2), i.e. about
//     1e4 * eps = 2e-12, amplified for normals by 1 / (eigenvalue gap), which
//     is of order 10 on this fixture. 1e-8 therefore leaves a safety factor of
//     about 5e3 over the estimate. A histogram bin flip would produce a
//     difference of order 1 and is not covered by the bound; on these
//     fixtures a flip needs a pair feature within ~1e-14 of a bin edge among
//     ~1e5 features, which is not expected. [residual] lines print the
//     observed maxima.
//   Planar lattice orientation: |n . (p - c)| / |p - c| <= 1e-9 for points
//     whose normal is the exact plane normal. The lattice covariance has an
//     exactly zero z row and column, so the observed value is expected to be
//     0 to rounding; 1e-9 leaves a safety factor of more than 1e6.
//
// Controlled fixtures
// -------------------
//   Sphere: 4000 points, radius 20 mm, drawn with SeededRng (std::mt19937_64,
//     fixed seed) as z = 2u - 1, phi = 2 pi u'. It is smooth (no edges), so
//     neighbourhood eigenvalue gaps are well conditioned, and no two output
//     points are equidistant by construction. It has no boundary: all points
//     are interior. Local parameter constants: v = 4 mm, normal radius 3 v,
//     normal max_nn 100, FPFH radius 5 v, FPFH max_nn 1000 (larger than the
//     number of downsampled points, so FPFH is never truncated). These are
//     fixture constants, not defaults.
//   Planar lattice: (i h, j h, 0), i, j in [-K, K], h = 2 mm. With the voxel
//     size v = 1 mm < h, no voxel holds two points, so downsampling is the
//     identity (voxel mean of one point). Its centroid is the origin exactly
//     and every normal is orthogonal to p - c, so every point is orientation
//     ambiguous.
//   Identity downsampling in general: two points in one voxel differ by less
//     than v along every axis, hence are less than sqrt(3) v apart. A voxel
//     size v <= d_min / sqrt(3) (d_min the minimum pairwise distance) is
//     therefore the identity partition regardless of voxel-boundary rounding.
//
// Invariance. Only what the fixtures document is asserted: permutation of the
// input and a translation on the sphere fixture. For rotations only invariants
// (finiteness, unit norm, orientation sign, counts) are asserted, never
// equality, because the voxel grid is anchored at the bounding-box minimum.
//
// L-prism experiment (SPEC §22 item 13: empirical metrics are observations).
// The rigid motion T_cad_to_scan (and its inverse T_scan_to_cad) is used only
// inside this test to identify approximate geometric partners between the two independently preprocessed clouds. The
// preprocessing calls never receive T (SPEC §10.4). The descriptor-distance
// comparison is printed and is not an acceptance criterion.
//
// Determinism. Only SeededRng and fixed seeds are used; no std::random_device.
// SeededRng raw draws and uniform_01 are exactly specified; sphere
// coordinates use std::sin, std::cos and std::sqrt, which are repeatable for a
// given build (SPEC §14). No sim headers are used.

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
#include <Eigen/Geometry>

#include "adapters/point_cloud_features.hpp"
#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "registration/preprocessing.hpp"

#ifndef SCAN_TO_CAD_FIXTURE_DIR
#error "SCAN_TO_CAD_FIXTURE_DIR must be defined by the build"
#endif

namespace {

using Eigen::Vector3d;
using scan_to_cad::FeatureBackendOutcome;
using scan_to_cad::kFpfhDimension;
using scan_to_cad::LengthUnit;
using scan_to_cad::NormalNeighborhood;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;
using scan_to_cad::registration::kUnitNormTolerance;
using scan_to_cad::registration::PreprocessingDiagnostics;
using scan_to_cad::registration::PreprocessingOutcome;
using scan_to_cad::registration::PreprocessingParameters;
using scan_to_cad::registration::RegistrationCloud;
using scan_to_cad::registration::prepare_registration_cloud;

using Points = std::vector<Vector3d>;
using FpfhMatrix = Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic>;

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 multiplier
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.14159265358979323846;

constexpr double kFeatureTol = 1e-8;  // normals and descriptors, see header

// ---------------------------------------------------------------- fixtures

PointCloud make_cloud(const Points& pts) {
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(pts, c).is_ok());
    return c;
}

Points cloud_points(const PointCloud& c) {
    Points p;
    for (std::size_t i = 0; i < c.size(); ++i) {
        p.push_back(c.point_mm(i));
    }
    return p;
}

Points make_sphere(std::size_t n, double radius_mm, std::uint64_t seed) {
    SeededRng rng(seed);
    Points p;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double z = 2.0 * rng.uniform_01() - 1.0;
        const double phi = 2.0 * kPi * rng.uniform_01();
        const double rxy = std::sqrt(std::max(0.0, 1.0 - z * z));
        p.emplace_back(radius_mm * rxy * std::cos(phi),
                       radius_mm * rxy * std::sin(phi), radius_mm * z);
    }
    return p;
}

Points make_plane_lattice(int k, double h_mm) {
    Points p;
    for (int i = -k; i <= k; ++i) {
        for (int j = -k; j <= k; ++j) {
            p.emplace_back(i * h_mm, j * h_mm, 0.0);
        }
    }
    return p;
}

Points make_line(std::size_t n, const Vector3d& step_mm) {
    Points p;
    for (std::size_t i = 0; i < n; ++i) {
        p.push_back(static_cast<double>(i) * step_mm);
    }
    return p;
}

PreprocessingParameters sphere_params() {
    PreprocessingParameters p;
    p.voxel_size_mm = 4.0;
    p.normal_radius_factor = 3.0;
    p.normal_max_nn = 100;
    p.fpfh_radius_factor = 5.0;
    p.fpfh_max_nn = 1000;
    p.normal_radius_override_mm = std::nullopt;
    p.fpfh_radius_override_mm = std::nullopt;
    p.min_downsampled_points = 10;
    p.rank_relative_tolerance = 0.01;
    p.rank_absolute_tolerance = 0.01;
    p.orientation_ambiguity_abs_cos = 0.05;
    return p;
}

PreprocessingParameters lattice_params() {
    PreprocessingParameters p = sphere_params();
    p.voxel_size_mm = 1.0;
    p.normal_radius_factor = 3.0;  // 3 mm: 9 interior neighbours at h = 2 mm
    p.normal_max_nn = 30;
    p.fpfh_radius_factor = 6.0;
    p.fpfh_max_nn = 200;
    p.min_downsampled_points = 9;
    p.orientation_ambiguity_abs_cos = 0.1;
    return p;
}

struct PrepResult {
    Status status;
    RegistrationCloud out;
    PreprocessingDiagnostics diag;
};

PrepResult prepare(const Points& pts, const PreprocessingParameters& params) {
    PrepResult r;
    const PointCloud cloud = pts.empty() ? PointCloud() : make_cloud(pts);
    r.status = prepare_registration_cloud(cloud, params, r.out, r.diag);
    return r;
}

RegistrationCloud make_sentinel() {
    RegistrationCloud s;
    EXPECT_TRUE(
        PointCloud::from_points({Vector3d(1, 2, 3), Vector3d(4, 5, 6)},
                                s.points_mm)
            .is_ok());
    s.normals = {Vector3d(0, 0, 1), Vector3d(0, 1, 0)};
    s.fpfh = FpfhMatrix::Constant(kFpfhDimension, 2, 7.0);
    return s;
}

bool is_sentinel(const RegistrationCloud& s) {
    if (s.points_mm.size() != 2 || s.normals.size() != 2 ||
        s.fpfh.cols() != 2 || s.fpfh.rows() != kFpfhDimension) {
        return false;
    }
    return s.points_mm.point_mm(0) == Vector3d(1, 2, 3) &&
           s.points_mm.point_mm(1) == Vector3d(4, 5, 6) &&
           s.normals[0] == Vector3d(0, 0, 1) &&
           s.normals[1] == Vector3d(0, 1, 0) && (s.fpfh.array() == 7.0).all();
}

// Diagnostics filled with values no call produces, to prove a full reset.
PreprocessingDiagnostics make_dirty_diagnostics() {
    PreprocessingDiagnostics d;
    d.outcome = PreprocessingOutcome::Success;
    d.input_point_count = 999;
    d.downsampled_point_count = 998;
    d.voxel_size_mm = 997.0;
    d.normal_radius_mm = 996.0;
    d.fpfh_radius_mm = 995.0;
    d.fpfh_radius_smaller_than_normal_radius = true;
    d.min_neighbor_count = 994;
    d.max_neighbor_count = 993;
    d.failure_point_index = 992;
    d.orientation_centroid_mm = Vector3d(9, 9, 9);
    d.orientation_ambiguous_indices = {1, 2, 3};
    d.min_abs_orientation_cos = 0.5;
    return d;
}

// Fields that no failure before orientation (SPEC §8.1) may leave populated.
void expect_orientation_fields_reset(const PreprocessingDiagnostics& d) {
    EXPECT_TRUE(d.orientation_ambiguous_indices.empty());
    EXPECT_FALSE(d.min_abs_orientation_cos.has_value());
    EXPECT_TRUE(d.orientation_centroid_mm.isZero(0.0));
}

// Failure helper: dirty diagnostics, sentinel output, expect typed outcome and
// unchanged output.
PrepResult expect_failure(const PointCloud& cloud,
                   const PreprocessingParameters& params,
                   PreprocessingOutcome expected, const std::string& label) {
    PrepResult r;
    r.out = make_sentinel();
    r.diag = make_dirty_diagnostics();
    r.status = prepare_registration_cloud(cloud, params, r.out, r.diag);
    EXPECT_FALSE(r.status.is_ok()) << label;
    EXPECT_EQ(r.diag.outcome, expected) << label;
    EXPECT_TRUE(is_sentinel(r.out)) << label << ": out changed on failure";
    return r;
}

bool lex_less(const Vector3d& a, const Vector3d& b) {
    for (int k = 0; k < 3; ++k) {
        if (a[k] < b[k]) return true;
        if (a[k] > b[k]) return false;
    }
    return false;
}

double max_abs_coordinate(const Points& p) {
    double s = 0.0;
    for (const Vector3d& v : p) s = std::max(s, v.cwiseAbs().maxCoeff());
    return s;
}

Vector3d mean_of(const Points& p) {
    Vector3d m = Vector3d::Zero();
    for (const Vector3d& v : p) m += v;
    return m / static_cast<double>(p.size());
}

// Structural checks every successful result must satisfy (SPEC §8.1, §13).
void expect_valid_representation(const PrepResult& r, const std::string& label) {
    ASSERT_TRUE(r.status.is_ok()) << label << ": " << r.status.message();
    ASSERT_EQ(r.diag.outcome, PreprocessingOutcome::Success) << label;
    const std::size_t n = r.out.points_mm.size();
    ASSERT_GT(n, 0u) << label;
    EXPECT_EQ(r.diag.downsampled_point_count, n) << label;
    EXPECT_EQ(r.out.normals.size(), n) << label;
    ASSERT_EQ(static_cast<std::size_t>(r.out.fpfh.cols()), n) << label;
    ASSERT_EQ(r.out.fpfh.rows(), kFpfhDimension) << label;
    EXPECT_FALSE(r.diag.failure_point_index.has_value()) << label;
    EXPECT_LE(r.diag.min_neighbor_count, r.diag.max_neighbor_count) << label;
    EXPECT_GE(r.diag.min_neighbor_count, 3u) << label;

    for (std::size_t i = 0; i < n; ++i) {
        ASSERT_TRUE(r.out.points_mm.point_mm(i).allFinite()) << label << i;
        if (i > 0) {
            // Lexicographic non-decreasing order (SPEC §14).
            EXPECT_FALSE(lex_less(r.out.points_mm.point_mm(i),
                                  r.out.points_mm.point_mm(i - 1)))
                << label << ": unsorted at " << i;
        }
        ASSERT_TRUE(r.out.normals[i].allFinite()) << label << i;
        EXPECT_LE(std::abs(r.out.normals[i].norm() - 1.0),
                  kUnitNormTolerance + 4.0 * kEps)
            << label << ": normal " << i;
    }
    EXPECT_TRUE(r.out.fpfh.allFinite()) << label;
    EXPECT_GE(r.out.fpfh.minCoeff(), 0.0) << label;
    for (Eigen::Index j = 0; j < r.out.fpfh.cols(); ++j) {
        EXPECT_GT(r.out.fpfh.col(j).maxCoeff(), 0.0)
            << label << ": zero descriptor column " << j;
    }

    // Orientation bookkeeping is consistent with the output.
    const Points pts = cloud_points(r.out.points_mm);
    const double s = max_abs_coordinate(pts);
    const Vector3d c = mean_of(pts);
    EXPECT_LE((r.diag.orientation_centroid_mm - c).cwiseAbs().maxCoeff(),
              kC * kEps * std::max(s, 1.0) * static_cast<double>(n))
        << label;
    EXPECT_TRUE(std::is_sorted(r.diag.orientation_ambiguous_indices.begin(),
                               r.diag.orientation_ambiguous_indices.end()))
        << label;
    for (std::size_t idx : r.diag.orientation_ambiguous_indices) {
        EXPECT_LT(idx, n) << label;
    }
}

double median_of(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const std::size_t m = v.size();
    return (m % 2 == 1) ? v[m / 2] : 0.5 * (v[m / 2 - 1] + v[m / 2]);
}

double max_abs_diff(const FpfhMatrix& a, const FpfhMatrix& b) {
    return (a - b).cwiseAbs().maxCoeff();
}

// ------------------------------------------------------------ valid runs

TEST(PreprocessingValid, SphereCountsOrderNormalsAndDescriptors) {
    const Points input = make_sphere(4000, 20.0, 101);
    const Points input_copy = input;
    const PointCloud cloud = make_cloud(input);
    const PreprocessingParameters params = sphere_params();

    PrepResult r;
    r.status = prepare_registration_cloud(cloud, params, r.out, r.diag);
    expect_valid_representation(r, "sphere");

    EXPECT_EQ(r.diag.input_point_count, input.size());
    EXPECT_LT(r.out.points_mm.size(), input.size());
    EXPECT_LE(r.out.points_mm.size(), r.diag.input_point_count);
    EXPECT_GE(r.out.points_mm.size(), params.min_downsampled_points);
    // Input cloud is read-only and unchanged.
    ASSERT_EQ(cloud.size(), input.size());
    for (std::size_t i = 0; i < input.size(); ++i) {
        ASSERT_TRUE(cloud.point_mm(i) == input_copy[i]) << i;
    }

    // Effective radii from factors.
    EXPECT_DOUBLE_EQ(r.diag.voxel_size_mm, 4.0);
    EXPECT_DOUBLE_EQ(r.diag.normal_radius_mm, 12.0);
    EXPECT_DOUBLE_EQ(r.diag.fpfh_radius_mm, 20.0);
    EXPECT_FALSE(r.diag.fpfh_radius_smaller_than_normal_radius);

    // Orientation on a convex fixture: non-ambiguous normals point away from
    // the centroid. The sphere centroid is within a fraction of a millimetre of
    // the centre, so |cos| is expected near 1 and no point is ambiguous.
    const Points pts = cloud_points(r.out.points_mm);
    double min_cos = 1.0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const Vector3d d = pts[i] - r.diag.orientation_centroid_mm;
        const double cosv = r.out.normals[i].dot(d) / d.norm();
        min_cos = std::min(min_cos, cosv);
        const bool ambiguous = std::binary_search(
            r.diag.orientation_ambiguous_indices.begin(),
            r.diag.orientation_ambiguous_indices.end(), i);
        if (!ambiguous) {
            EXPECT_GT(cosv, 0.0) << "point " << i;
        }
    }
    EXPECT_TRUE(r.diag.orientation_ambiguous_indices.empty());
    ASSERT_TRUE(r.diag.min_abs_orientation_cos.has_value());
    EXPECT_GT(*r.diag.min_abs_orientation_cos,
              params.orientation_ambiguity_abs_cos);

    std::cout << "[residual] sphere: input=" << input.size()
              << " downsampled=" << pts.size()
              << " neighbours[min,max]=" << r.diag.min_neighbor_count << ","
              << r.diag.max_neighbor_count << " min signed cos(n, p-c)="
              << min_cos << "\n";
}

TEST(PreprocessingValid, RadiusOverridesReplaceFactorsAndSmallerFpfhIsDiagnosed) {
    const Points input = make_sphere(4000, 20.0, 101);
    PreprocessingParameters params = sphere_params();
    params.normal_radius_override_mm = 12.5;
    params.fpfh_radius_override_mm = 8.0;
    // Factors are deliberately different from the overrides to show that the
    // override wins; they are still validated.
    params.normal_radius_factor = 1.0;
    params.fpfh_radius_factor = 1.0;
    PrepResult r = prepare(input, params);
    expect_valid_representation(r, "override");
    EXPECT_DOUBLE_EQ(r.diag.normal_radius_mm, 12.5);
    EXPECT_DOUBLE_EQ(r.diag.fpfh_radius_mm, 8.0);
    EXPECT_TRUE(r.diag.fpfh_radius_smaller_than_normal_radius);

    // Factor-resolved smaller FPFH radius is diagnosed, not rejected.
    PreprocessingParameters q = sphere_params();
    q.fpfh_radius_factor = 2.0;  // 8 mm < 12 mm
    PrepResult s = prepare(input, q);
    expect_valid_representation(s, "fpfh smaller");
    EXPECT_DOUBLE_EQ(s.diag.fpfh_radius_mm, 8.0);
    EXPECT_TRUE(s.diag.fpfh_radius_smaller_than_normal_radius);
}

TEST(PreprocessingValid, RepeatedIdenticalCallsAreIdentical) {
    const Points input = make_sphere(4000, 20.0, 101);
    const PreprocessingParameters params = sphere_params();
    PrepResult a = prepare(input, params);
    PrepResult b = prepare(input, params);
    expect_valid_representation(a, "a");
    expect_valid_representation(b, "b");
    ASSERT_EQ(a.out.points_mm.size(), b.out.points_mm.size());
    double dp = 0.0;
    double dn = 0.0;
    for (std::size_t i = 0; i < a.out.points_mm.size(); ++i) {
        dp = std::max(dp, (a.out.points_mm.point_mm(i) -
                           b.out.points_mm.point_mm(i))
                              .cwiseAbs()
                              .maxCoeff());
        dn = std::max(dn, (a.out.normals[i] - b.out.normals[i])
                              .cwiseAbs()
                              .maxCoeff());
    }
    const double df = max_abs_diff(a.out.fpfh, b.out.fpfh);
    std::cout << "[residual] repeatability: max |dp|=" << dp << " mm, max |dn|="
              << dn << ", max |dfpfh|=" << df << "\n";
    // Tolerance 0: the backend computes per point from the same data in the
    // same order. If an environment uses non-deterministic parallel
    // reductions, record the observed difference above and justify a bound.
    EXPECT_EQ(dp, 0.0);
    EXPECT_EQ(dn, 0.0);
    EXPECT_EQ(df, 0.0);
    EXPECT_EQ(a.diag.orientation_ambiguous_indices,
              b.diag.orientation_ambiguous_indices);
    EXPECT_EQ(a.diag.min_neighbor_count, b.diag.min_neighbor_count);
    EXPECT_EQ(a.diag.max_neighbor_count, b.diag.max_neighbor_count);
}

// -------------------------------------------------- alignment and invariance

TEST(PreprocessingInvariance, InputPermutationOnIdentityDownsampling) {
    // First call defines the downsampled set D. Second call: D shuffled by a
    // seeded permutation, with the radii fixed to the first call's resolved
    // radii (overrides) and a voxel size v2 <= d_min / (2 sqrt(3)), which is
    // the identity partition (see header). Output order is lexicographic, so
    // index i of both results must refer to the same point.
    const Points input = make_sphere(4000, 20.0, 101);
    const PreprocessingParameters params = sphere_params();
    PrepResult first = prepare(input, params);
    expect_valid_representation(first, "first");
    ASSERT_LT(first.diag.max_neighbor_count, params.normal_max_nn)
        << "normal search truncated by max_nn: fixture not controlled";

    const Points d = cloud_points(first.out.points_mm);
    double d_min = kInf;
    for (std::size_t i = 0; i < d.size(); ++i) {
        for (std::size_t j = i + 1; j < d.size(); ++j) {
            d_min = std::min(d_min, (d[i] - d[j]).norm());
        }
    }
    ASSERT_GT(d_min, 0.0);

    Points shuffled = d;
    SeededRng rng(4242);
    for (std::size_t i = shuffled.size() - 1; i > 0; --i) {
        std::swap(shuffled[i], shuffled[rng.next_u64() % (i + 1)]);
    }
    std::size_t moved = 0;
    for (std::size_t i = 0; i < d.size(); ++i) moved += (shuffled[i] != d[i]);
    ASSERT_GT(moved, d.size() / 2) << "permutation must be non-trivial";

    PreprocessingParameters p2 = params;
    p2.voxel_size_mm = d_min / (2.0 * std::sqrt(3.0));
    p2.normal_radius_override_mm = first.diag.normal_radius_mm;
    p2.fpfh_radius_override_mm = first.diag.fpfh_radius_mm;
    PrepResult second = prepare(shuffled, p2);
    expect_valid_representation(second, "second");
    ASSERT_EQ(second.out.points_mm.size(), d.size());
    EXPECT_EQ(second.diag.input_point_count, d.size());
    EXPECT_EQ(second.diag.downsampled_point_count, d.size());

    const double s = max_abs_coordinate(d);
    double dpts = 0.0;
    double dn = 0.0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        dpts = std::max(dpts, (second.out.points_mm.point_mm(i) - d[i])
                                  .cwiseAbs()
                                  .maxCoeff());
        dn = std::max(dn, (second.out.normals[i] - first.out.normals[i])
                              .cwiseAbs()
                              .maxCoeff());
    }
    const double df = max_abs_diff(second.out.fpfh, first.out.fpfh);
    std::cout << "[residual] permutation: d_min=" << d_min
              << " mm, max |dp|=" << dpts << " mm, max |dn|=" << dn
              << ", max |dfpfh|=" << df << "\n";
    // Single-point voxel means are the points themselves: bound c*eps*s.
    EXPECT_LE(dpts, kC * kEps * s);
    EXPECT_LE(dn, kFeatureTol);
    EXPECT_LE(df, kFeatureTol);
    EXPECT_EQ(second.diag.min_neighbor_count, first.diag.min_neighbor_count);
    EXPECT_EQ(second.diag.max_neighbor_count, first.diag.max_neighbor_count);
    EXPECT_EQ(second.diag.orientation_ambiguous_indices,
              first.diag.orientation_ambiguous_indices);

    // Index alignment: normal i must belong to point i. On the sphere the
    // oriented normal is close to the outward radial direction. A misaligned
    // normal has an expected cosine of 0 with the radial direction, so the
    // conservative bound 0.5 (60 degrees) detects any systematic mismatch
    // while a correctly aligned estimate is expected to be near 1.
    double min_radial = 1.0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        const double c =
            second.out.normals[i].dot(second.out.points_mm.point_mm(i).normalized());
        min_radial = std::min(min_radial, c);
        EXPECT_GE(c, 0.5) << "point " << i;
    }
    std::cout << "[residual] alignment: min cos(n_i, radial_i)=" << min_radial
              << "\n";
}

TEST(PreprocessingInvariance, TranslationOnSphere) {
    const Points input = make_sphere(4000, 20.0, 101);
    const Vector3d t(13.25, -7.5, 4.0);
    Points moved;
    for (const Vector3d& p : input) moved.push_back(p + t);

    const PreprocessingParameters params = sphere_params();
    PrepResult a = prepare(input, params);
    PrepResult b = prepare(moved, params);
    expect_valid_representation(a, "original");
    expect_valid_representation(b, "translated");
    // Equal counts are expected because a point lying within rounding of a
    // voxel edge is not expected among 4000 random points; a mismatch would
    // indicate exactly that rare event or an anchoring defect.
    ASSERT_EQ(a.out.points_mm.size(), b.out.points_mm.size());

    const double s = max_abs_coordinate(moved);
    double dpts = 0.0;
    double dn = 0.0;
    for (std::size_t i = 0; i < a.out.points_mm.size(); ++i) {
        dpts = std::max(dpts, (b.out.points_mm.point_mm(i) -
                               (a.out.points_mm.point_mm(i) + t))
                                  .cwiseAbs()
                                  .maxCoeff());
        dn = std::max(dn, (b.out.normals[i] - a.out.normals[i])
                              .cwiseAbs()
                              .maxCoeff());
    }
    const double df = max_abs_diff(a.out.fpfh, b.out.fpfh);
    std::cout << "[residual] translation: max |dp|=" << dpts
              << " mm, max |dn|=" << dn << ", max |dfpfh|=" << df << "\n";
    // Voxel means of up to ~50 terms (sphere density): c*eps*s per term count
    // bounded by the c = 100 multiplier of SPEC §15.1.
    EXPECT_LE(dpts, kC * kEps * s);
    EXPECT_LE(dn, kFeatureTol);
    EXPECT_LE(df, kFeatureTol);
    EXPECT_NEAR((b.diag.orientation_centroid_mm -
                 a.diag.orientation_centroid_mm - t)
                    .cwiseAbs()
                    .maxCoeff(),
                0.0,
                kC * kEps * s * static_cast<double>(a.out.points_mm.size()));
    EXPECT_EQ(a.diag.orientation_ambiguous_indices,
              b.diag.orientation_ambiguous_indices);
}

TEST(PreprocessingInvariance, RotationPreservesOnlyInvariants) {
    // No equality is claimed: the voxel grid is anchored at the bounding-box
    // minimum and does not follow a rotation.
    const Points input = make_sphere(4000, 20.0, 101);
    const Eigen::Matrix3d R =
        Eigen::AngleAxisd(0.7, Vector3d(1.0, 2.0, 3.0).normalized())
            .toRotationMatrix();
    Points rotated;
    for (const Vector3d& p : input) rotated.push_back(R * p);
    PrepResult r = prepare(rotated, sphere_params());
    expect_valid_representation(r, "rotated");
    const Points pts = cloud_points(r.out.points_mm);
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const Vector3d d = pts[i] - r.diag.orientation_centroid_mm;
        const bool ambiguous = std::binary_search(
            r.diag.orientation_ambiguous_indices.begin(),
            r.diag.orientation_ambiguous_indices.end(), i);
        if (!ambiguous) {
            EXPECT_GT(r.out.normals[i].dot(d), 0.0) << i;
        }
    }
}

// ------------------------------------------------------------- orientation

TEST(PreprocessingOrientation, CentroidAndZeroDotPointsAreAmbiguousButSucceed) {
    const Points input = make_plane_lattice(4, 2.0);  // 9 x 9 = 81 points
    const PreprocessingParameters params = lattice_params();
    PreprocessingDiagnostics diag = make_dirty_diagnostics();
    RegistrationCloud out = make_sentinel();
    const PointCloud cloud = make_cloud(input);
    const Status st = prepare_registration_cloud(cloud, params, out, diag);
    PrepResult r;
    r.status = st;
    r.out = out;
    r.diag = diag;
    expect_valid_representation(r, "lattice");

    // Identity downsampling: count preserved, same points.
    ASSERT_EQ(out.points_mm.size(), input.size());
    // Neighbour counts follow from exact lattice distances: 3 mm radius gives
    // 9 interior neighbours (distance 2 and 2.83 included, 4 excluded) and 4
    // at a corner. Margins to the radius are 0.17 mm and 1 mm.
    EXPECT_EQ(diag.min_neighbor_count, 4u);
    EXPECT_EQ(diag.max_neighbor_count, 9u);

    // Centroid is the origin to rounding; every point is orthogonal to its
    // normal, so every index is listed.
    const double s = 8.0;
    EXPECT_LE(diag.orientation_centroid_mm.cwiseAbs().maxCoeff(),
              kC * kEps * s * static_cast<double>(input.size()));
    ASSERT_EQ(diag.orientation_ambiguous_indices.size(), input.size());
    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_EQ(diag.orientation_ambiguous_indices[i], i);
    }
    ASSERT_TRUE(diag.min_abs_orientation_cos.has_value());
    EXPECT_LE(*diag.min_abs_orientation_cos, 1e-9);

    // The point at the centroid keeps a valid normal (plane normal up to sign).
    std::size_t centre = input.size();
    for (std::size_t i = 0; i < out.points_mm.size(); ++i) {
        if (out.points_mm.point_mm(i).norm() == 0.0) centre = i;
    }
    ASSERT_LT(centre, input.size());
    EXPECT_TRUE(out.normals[centre].allFinite());
    EXPECT_GE(std::abs(out.normals[centre].z()), 1.0 - 1e-9);
    for (std::size_t i = 0; i < input.size(); ++i) {
        EXPECT_GE(std::abs(out.normals[i].z()), 1.0 - 1e-9) << i;
    }
    std::cout << "[residual] lattice: min |cos|=" << *diag.min_abs_orientation_cos
              << " ambiguous=" << diag.orientation_ambiguous_indices.size()
              << "/" << input.size() << " min|nz|="
              << [&] {
                     double m = 1.0;
                     for (const Vector3d& n : out.normals)
                         m = std::min(m, std::abs(n.z()));
                     return m;
                 }()
              << "\n";
}

TEST(PreprocessingOrientation, AmbiguityListMatchesThresholdOnSphere) {
    // A large threshold flags a subset of the sphere points. The list must
    // match the documented rule |n . d| <= thr * |d| away from the boundary;
    // 1e-9 is a rounding margin so the check does not depend on points lying
    // exactly on the threshold.
    PreprocessingParameters params = sphere_params();
    params.orientation_ambiguity_abs_cos = 0.95;
    PrepResult r = prepare(make_sphere(4000, 20.0, 101), params);
    expect_valid_representation(r, "sphere 0.95");
    const Points pts = cloud_points(r.out.points_mm);
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const Vector3d d = pts[i] - r.diag.orientation_centroid_mm;
        const double cosv = std::abs(r.out.normals[i].dot(d)) / d.norm();
        const bool listed = std::binary_search(
            r.diag.orientation_ambiguous_indices.begin(),
            r.diag.orientation_ambiguous_indices.end(), i);
        if (listed) {
            EXPECT_LE(cosv, 0.95 + 1e-9) << i;
        } else {
            EXPECT_GE(cosv, 0.95 - 1e-9) << i;
            EXPECT_GT(r.out.normals[i].dot(d), 0.0) << i;
        }
    }
    std::cout << "[residual] sphere thr=0.95: ambiguous="
              << r.diag.orientation_ambiguous_indices.size() << "/"
              << pts.size() << "\n";
}

// --------------------------------------------------------- invalid parameters

TEST(PreprocessingInvalid, EachParameterFieldIsRejected) {
    const Points input = make_plane_lattice(4, 2.0);
    const PointCloud cloud = make_cloud(input);
    const PreprocessingParameters base = lattice_params();
    const std::size_t int_max_plus_one =
        static_cast<std::size_t>(std::numeric_limits<int>::max()) + 1;

    struct Case {
        std::string name;
        std::function<void(PreprocessingParameters&)> mutate;
    };
    std::vector<Case> cases;
    auto add = [&](std::string n, std::function<void(PreprocessingParameters&)> f) {
        cases.push_back({std::move(n), std::move(f)});
    };
    for (double bad : {0.0, -1.0, kNaN, kInf, -kInf}) {
        const std::string b = std::to_string(bad);
        add("voxel " + b, [bad](auto& p) { p.voxel_size_mm = bad; });
        add("normal factor " + b, [bad](auto& p) { p.normal_radius_factor = bad; });
        add("fpfh factor " + b, [bad](auto& p) { p.fpfh_radius_factor = bad; });
        add("normal override " + b, [bad](auto& p) {
            p.normal_radius_override_mm = bad;
        });
        add("fpfh override " + b, [bad](auto& p) {
            p.fpfh_radius_override_mm = bad;
        });
        // A set override does not exempt the factor from validation.
        add("normal factor under override " + b, [bad](auto& p) {
            p.normal_radius_override_mm = 3.0;
            p.normal_radius_factor = bad;
        });
        add("fpfh factor under override " + b, [bad](auto& p) {
            p.fpfh_radius_override_mm = 6.0;
            p.fpfh_radius_factor = bad;
        });
    }
    for (std::size_t bad : {std::size_t{0}, std::size_t{1}, std::size_t{2},
                            int_max_plus_one,
                            std::numeric_limits<std::size_t>::max()}) {
        const std::string b = std::to_string(bad);
        add("normal_max_nn " + b, [bad](auto& p) { p.normal_max_nn = bad; });
        add("fpfh_max_nn " + b, [bad](auto& p) { p.fpfh_max_nn = bad; });
    }
    for (std::size_t bad : {std::size_t{0}, std::size_t{1}, std::size_t{2}}) {
        add("min_downsampled_points " + std::to_string(bad),
            [bad](auto& p) { p.min_downsampled_points = bad; });
    }
    for (double bad : {-0.1, 1.0, 1.5, kNaN, kInf, -kInf}) {
        const std::string b = std::to_string(bad);
        add("rank_relative " + b, [bad](auto& p) { p.rank_relative_tolerance = bad; });
        add("ambiguity cos " + b,
            [bad](auto& p) { p.orientation_ambiguity_abs_cos = bad; });
    }
    for (double bad : {-1.0, -1e-300, kNaN, kInf, -kInf}) {
        add("rank_absolute " + std::to_string(bad),
            [bad](auto& p) { p.rank_absolute_tolerance = bad; });
    }
    // Squares that are not finite or not positive (the adapter searches with
    // squared distances), and a factor * v product that overflows.
    add("normal override 1e200 (square inf)",
        [](auto& p) { p.normal_radius_override_mm = 1e200; });
    add("fpfh override 1e200 (square inf)",
        [](auto& p) { p.fpfh_radius_override_mm = 1e200; });
    add("normal override 1e-200 (square 0)",
        [](auto& p) { p.normal_radius_override_mm = 1e-200; });
    add("fpfh override 1e-200 (square 0)",
        [](auto& p) { p.fpfh_radius_override_mm = 1e-200; });
    add("normal factor * v overflow", [](auto& p) {
        p.voxel_size_mm = 1e200;
        p.normal_radius_factor = 1e200;
    });
    add("fpfh factor * v overflow", [](auto& p) {
        p.voxel_size_mm = 1e200;
        p.fpfh_radius_factor = 1e200;
    });

    ASSERT_GT(cases.size(), 60u);
    for (const Case& c : cases) {
        PreprocessingParameters p = base;
        c.mutate(p);
        PrepResult r = expect_failure(cloud, p, PreprocessingOutcome::InvalidParameters,
                               c.name);
        EXPECT_EQ(r.diag.downsampled_point_count, 0u) << c.name;
        EXPECT_FALSE(r.diag.failure_point_index.has_value()) << c.name;
        expect_orientation_fields_reset(r.diag);
    }
}

TEST(PreprocessingInvalid, LargeMinimumDownsampledCountIsAValidParameter) {
    // min_downsampled_points has no upper bound as a parameter; an
    // unreachable value is an insufficient-geometry outcome, not invalid.
    PreprocessingParameters p = lattice_params();
    p.min_downsampled_points = std::numeric_limits<std::size_t>::max();
    expect_failure(make_cloud(make_plane_lattice(4, 2.0)), p,
                   PreprocessingOutcome::InsufficientGeometry, "huge minimum");
}

// ---------------------------------------------------------- invalid input

TEST(PreprocessingInvalidInput, EmptyAndDefaultCloudAreRejected) {
    // A default PointCloud is the only empty cloud (from_points rejects empty
    // input).
    PointCloud def;
    ASSERT_EQ(def.size(), 0u);
    PrepResult r = expect_failure(def, lattice_params(),
                           PreprocessingOutcome::InvalidInput, "default cloud");
    EXPECT_EQ(r.diag.downsampled_point_count, 0u);
    EXPECT_FALSE(r.diag.failure_point_index.has_value());
    expect_orientation_fields_reset(r.diag);
}

TEST(PreprocessingInvalidInput, NonFiniteInputReportsFirstOffendingIndex) {
    Points input = make_sphere(4000, 20.0, 101);
    input[1234] = Vector3d(kNaN, 0.0, 0.0);
    input[3000] = Vector3d(0.0, kInf, 0.0);
    PrepResult r = expect_failure(make_cloud(input), sphere_params(),
                           PreprocessingOutcome::NonFinite, "NaN and Inf");
    // The first offending input index is reported in the message (adapter
    // contract); the later Inf at 3000 must not be the one reported.
    EXPECT_NE(r.status.message().find("1234"), std::string::npos)
        << r.status.message();
    EXPECT_EQ(r.status.message().find("3000"), std::string::npos)
        << r.status.message();
    expect_orientation_fields_reset(r.diag);

    Points inf_only = make_sphere(4000, 20.0, 101);
    inf_only[77] = Vector3d(1.0, -kInf, 2.0);
    PrepResult q = expect_failure(make_cloud(inf_only), sphere_params(),
                           PreprocessingOutcome::NonFinite, "Inf");
    EXPECT_NE(q.status.message().find("77"), std::string::npos)
        << q.status.message();
}

TEST(PreprocessingInsufficientGeometry, TooCoarseVoxelLeavesTooFewPoints) {
    PreprocessingParameters p = sphere_params();
    p.voxel_size_mm = 100.0;  // exceeds the 40 mm extent: one voxel
    PrepResult r = expect_failure(make_cloud(make_sphere(4000, 20.0, 101)), p,
                           PreprocessingOutcome::InsufficientGeometry,
                           "coarse voxel");
    EXPECT_EQ(r.diag.downsampled_point_count, 1u);
    EXPECT_EQ(r.diag.input_point_count, 4000u);
    EXPECT_DOUBLE_EQ(r.diag.voxel_size_mm, 100.0);
    expect_orientation_fields_reset(r.diag);
}

TEST(PreprocessingInsufficientGeometry, IsolatedPointFailsWithItsIndex) {
    Points input = make_sphere(4000, 20.0, 101);
    input.push_back(Vector3d(500.0, 500.0, 500.0));  // far from the sphere
    PrepResult r = expect_failure(make_cloud(input), sphere_params(),
                           PreprocessingOutcome::InsufficientGeometry,
                           "isolated point");
    // The isolated point has the largest x and therefore the last index in
    // the lexicographically sorted downsampled set.
    ASSERT_GT(r.diag.downsampled_point_count, 1u);
    ASSERT_TRUE(r.diag.failure_point_index.has_value());
    EXPECT_EQ(*r.diag.failure_point_index, r.diag.downsampled_point_count - 1);
    EXPECT_EQ(r.diag.min_neighbor_count, 1u);  // the point itself
    expect_orientation_fields_reset(r.diag);
}

TEST(PreprocessingInsufficientGeometry, CollinearNeighbourhoodsFail) {
    PreprocessingParameters p = lattice_params();
    p.voxel_size_mm = 0.5;
    p.normal_radius_factor = 10.0;  // 5 mm: neighbours at 2 and 4 mm
    // Axis-aligned line, exactly collinear: 3 (end) to 5 (interior)
    // neighbours including the point; distances 2, 4 and 6 versus radius 5.
    {
        PrepResult r = expect_failure(
            make_cloud(make_line(40, Vector3d(2.0, 0.0, 0.0))), p,
            PreprocessingOutcome::InsufficientGeometry, "axis line");
        ASSERT_TRUE(r.diag.failure_point_index.has_value());
        EXPECT_EQ(*r.diag.failure_point_index, 0u);
        EXPECT_EQ(r.diag.min_neighbor_count, 3u);
        EXPECT_EQ(r.diag.max_neighbor_count, 5u);
        expect_orientation_fields_reset(r.diag);
    }
    // Oblique line, collinear to rounding (step of length 2 along (2,3,6)/7):
    // the smaller eigenvalues are ~eps level and fall under the relative
    // criterion.
    {
        const Vector3d step = 2.0 * Vector3d(2.0, 3.0, 6.0) / 7.0;
        PrepResult r = expect_failure(make_cloud(make_line(40, step)), p,
                               PreprocessingOutcome::InsufficientGeometry,
                               "oblique line");
        ASSERT_TRUE(r.diag.failure_point_index.has_value());
        EXPECT_EQ(*r.diag.failure_point_index, 0u);
        EXPECT_GE(r.diag.min_neighbor_count, 3u);
    }
}

TEST(PreprocessingInsufficientGeometry, CoincidentNeighbourhoodIsScaleAware) {
    // 5 x 5 lattice, h = 1 mm; covariance sigma_3 = sqrt(2) = 1.414 mm. With
    // v = 0.4 mm and factor 400 the normal radius is 160 mm and the absolute
    // criterion sigma_3 <= 0.01 * 160 = 1.6 mm holds (margin 13%): the
    // neighbourhood is coincident relative to its search radius. Reducing the
    // absolute tolerance to 0.001 (limit 0.16 mm) passes the rank stage.
    PreprocessingParameters p = lattice_params();
    p.voxel_size_mm = 0.4;
    p.normal_radius_factor = 400.0;
    p.normal_max_nn = 30;
    p.fpfh_radius_factor = 5.0;  // 2 mm
    p.min_downsampled_points = 9;
    p.rank_absolute_tolerance = 0.01;
    const PointCloud cloud = make_cloud(make_plane_lattice(2, 1.0));
    PrepResult r = expect_failure(cloud, p, PreprocessingOutcome::InsufficientGeometry,
                           "coincident");
    ASSERT_TRUE(r.diag.failure_point_index.has_value());
    EXPECT_EQ(*r.diag.failure_point_index, 0u);
    EXPECT_EQ(r.diag.min_neighbor_count, 25u);

    p.rank_absolute_tolerance = 0.001;
    PrepResult ok = prepare(make_plane_lattice(2, 1.0), p);
    // Later stages are not the subject here; only the rank stage must pass.
    EXPECT_NE(ok.diag.outcome, PreprocessingOutcome::InsufficientGeometry)
        << ok.status.message();
}

// -------------------------------------------------- reset between calls

TEST(PreprocessingDiagnostics, FullyResetAfterSuccessfulCall) {
    PreprocessingDiagnostics diag;
    RegistrationCloud out;
    const PointCloud lattice = make_cloud(make_plane_lattice(4, 2.0));
    ASSERT_TRUE(
        prepare_registration_cloud(lattice, lattice_params(), out, diag).is_ok());
    ASSERT_EQ(diag.outcome, PreprocessingOutcome::Success);
    ASSERT_FALSE(diag.orientation_ambiguous_indices.empty());
    ASSERT_TRUE(diag.min_abs_orientation_cos.has_value());
    const RegistrationCloud kept = out;

    // Failure before any stage (invalid parameter) on the same objects.
    PreprocessingParameters bad = lattice_params();
    bad.voxel_size_mm = 0.0;
    EXPECT_FALSE(prepare_registration_cloud(lattice, bad, out, diag).is_ok());
    EXPECT_EQ(diag.outcome, PreprocessingOutcome::InvalidParameters);
    EXPECT_EQ(diag.downsampled_point_count, 0u);
    EXPECT_EQ(diag.min_neighbor_count, 0u);
    EXPECT_EQ(diag.max_neighbor_count, 0u);
    EXPECT_FALSE(diag.failure_point_index.has_value());
    EXPECT_DOUBLE_EQ(diag.normal_radius_mm, 0.0);
    EXPECT_DOUBLE_EQ(diag.fpfh_radius_mm, 0.0);
    EXPECT_FALSE(diag.fpfh_radius_smaller_than_normal_radius);
    expect_orientation_fields_reset(diag);
    // `out` keeps the previous successful content.
    ASSERT_EQ(out.points_mm.size(), kept.points_mm.size());
    EXPECT_TRUE(out.fpfh == kept.fpfh);
    EXPECT_TRUE(out.normals == kept.normals);

    // Succeed again, then fail late (isolated point): orientation fields from
    // the success must not survive.
    ASSERT_TRUE(
        prepare_registration_cloud(lattice, lattice_params(), out, diag).is_ok());
    Points with_outlier = make_plane_lattice(4, 2.0);
    with_outlier.push_back(Vector3d(500.0, 500.0, 500.0));
    const PointCloud far = make_cloud(with_outlier);
    EXPECT_FALSE(
        prepare_registration_cloud(far, lattice_params(), out, diag).is_ok());
    EXPECT_EQ(diag.outcome, PreprocessingOutcome::InsufficientGeometry);
    EXPECT_TRUE(diag.failure_point_index.has_value());
    expect_orientation_fields_reset(diag);
    EXPECT_EQ(out.points_mm.size(), kept.points_mm.size());
}

// ------------------------------------------------------------ adapter level

TEST(FeatureAdapterVoxel, RejectsInvalidInputAndLeavesOutputUnchanged) {
    const Points sentinel = {Vector3d(9, 9, 9)};
    const Points good = {Vector3d(0, 0, 0), Vector3d(1, 1, 1)};

    for (double v : {0.0, -1.0, kNaN, kInf}) {
        Points out = sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        EXPECT_FALSE(scan_to_cad::voxel_downsample(good, v, out, oc).is_ok())
            << v;
        EXPECT_EQ(oc, FeatureBackendOutcome::InvalidInput) << v;
        EXPECT_EQ(out, sentinel) << v;
    }
    {
        Points out = sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        EXPECT_FALSE(scan_to_cad::voxel_downsample({}, 1.0, out, oc).is_ok());
        EXPECT_EQ(oc, FeatureBackendOutcome::InvalidInput);
        EXPECT_EQ(out, sentinel);
    }
    for (double bad : {kNaN, kInf, -kInf}) {
        Points in = make_plane_lattice(2, 1.0);
        in[17] = Vector3d(0.0, bad, 0.0);
        Points out = sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        const Status st = scan_to_cad::voxel_downsample(in, 1.0, out, oc);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(oc, FeatureBackendOutcome::NonFinite);
        EXPECT_NE(st.message().find("17"), std::string::npos) << st.message();
        EXPECT_EQ(out, sentinel);
    }
    // Voxel index range: extent / voxel size beyond any backend index.
    {
        Points out = sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        const Points far = {Vector3d(0, 0, 0), Vector3d(1e18, 0, 0)};
        EXPECT_FALSE(scan_to_cad::voxel_downsample(far, 1.0, out, oc).is_ok());
        EXPECT_EQ(oc, FeatureBackendOutcome::VoxelIndexRange);
        EXPECT_EQ(out, sentinel);
    }
    // Finite coordinates whose extent overflows to infinity.
    {
        Points out = sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        const Points wide = {Vector3d(-1e308, 0, 0), Vector3d(1e308, 0, 0)};
        EXPECT_FALSE(scan_to_cad::voxel_downsample(wide, 1.0, out, oc).is_ok());
        EXPECT_EQ(oc, FeatureBackendOutcome::VoxelIndexRange);
        EXPECT_EQ(out, sentinel);
    }
}

TEST(FeatureAdapterVoxel, OutputPointsAreVoxelMeans) {
    // Voxel edge 1 mm, anchored at the bounding-box minimum (0.1, 0.1, 0.1):
    // the first two points share voxel (0,0,0); (10,10,10) is alone. The order
    // of the output is unspecified, so points are matched by distance.
    const Points in = {Vector3d(0.1, 0.1, 0.1), Vector3d(0.3, 0.3, 0.3),
                       Vector3d(10.0, 10.0, 10.0)};
    Points out;
    FeatureBackendOutcome oc = FeatureBackendOutcome::BackendFailure;
    ASSERT_TRUE(scan_to_cad::voxel_downsample(in, 1.0, out, oc).is_ok());
    EXPECT_EQ(oc, FeatureBackendOutcome::Success);
    ASSERT_EQ(out.size(), 2u);
    const double tol = kC * kEps * 10.0;  // s = 10 mm
    bool mean_found = false;
    bool single_found = false;
    for (const Vector3d& p : out) {
        if ((p - Vector3d(0.2, 0.2, 0.2)).cwiseAbs().maxCoeff() <= tol)
            mean_found = true;
        if ((p - Vector3d(10.0, 10.0, 10.0)).cwiseAbs().maxCoeff() <= tol)
            single_found = true;
    }
    EXPECT_TRUE(mean_found);
    EXPECT_TRUE(single_found);
}

TEST(FeatureAdapterNormals, ReportsSupportAndExposesBackendFallbackNormal) {
    // 5 x 5 lattice, h = 1 mm, plus an isolated point. Search radius 1.5 mm:
    // an interior lattice point has 9 neighbours (distances 1 and 1.414 < 1.5;
    // 2 > 1.5), with covariance eigenvalues (0, 2/3, 2/3) mm^2.
    Points pts;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j) pts.emplace_back(i, j, 0.0);
    pts.emplace_back(100.0, 100.0, 100.0);
    const std::size_t centre = 12;  // (2, 2, 0)
    const std::size_t isolated = 25;

    std::vector<Vector3d> normals;
    std::vector<NormalNeighborhood> support;
    FeatureBackendOutcome oc = FeatureBackendOutcome::BackendFailure;
    const Points copy = pts;
    ASSERT_TRUE(scan_to_cad::estimate_normals_with_support(pts, 1.5, 10, normals,
                                                           support, oc)
                    .is_ok());
    EXPECT_EQ(oc, FeatureBackendOutcome::Success);
    EXPECT_EQ(pts, copy);  // input unchanged
    ASSERT_EQ(normals.size(), pts.size());
    ASSERT_EQ(support.size(), pts.size());

    // Eigenvalues: ascending, non-negative, finite, for every point. The
    // covariance entries have magnitude up to s^2 with s <= 4 mm for the
    // lattice neighbourhoods, so rounding is bounded by c * eps * s^2.
    const double eig_tol = kC * kEps * 16.0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const Vector3d& l = support[i].covariance_eigenvalues_mm2;
        EXPECT_TRUE(l.allFinite()) << i;
        EXPECT_GE(l[0], 0.0) << i;
        EXPECT_LE(l[0], l[1]) << i;
        EXPECT_LE(l[1], l[2]) << i;
        EXPECT_TRUE(normals[i].allFinite()) << i;
    }
    EXPECT_EQ(support[centre].neighbor_count, 9u);
    const Vector3d& lc = support[centre].covariance_eigenvalues_mm2;
    EXPECT_NEAR(lc[0], 0.0, eig_tol);
    EXPECT_NEAR(lc[1], 2.0 / 3.0, eig_tol);
    EXPECT_NEAR(lc[2], 2.0 / 3.0, eig_tol);
    EXPECT_GE(std::abs(normals[centre].z()), 1.0 - 1e-9);

    // Isolated point: only itself. The backend substitutes a placeholder
    // normal whose value depends on the computation mode ((0,0,1) in the fast
    // mode; (1,0,0) observed with fast_normal_computation=false, the mode
    // used here). The adapter exposes it unchanged so the caller can reject
    // the point through neighbor_count; only that it is a finite unit vector
    // is asserted, not its value.
    EXPECT_EQ(support[isolated].neighbor_count, 1u);
    EXPECT_LT(support[isolated].neighbor_count, 3u);
    EXPECT_TRUE(support[isolated].covariance_eigenvalues_mm2.isZero(0.0));
    EXPECT_TRUE(normals[isolated].allFinite());
    EXPECT_NEAR(normals[isolated].norm(), 1.0, 16.0 * kEps);
}

TEST(FeatureAdapterNormals, CollinearNeighbourhoodHasTwoZeroEigenvalues) {
    // Exactly collinear: integer coordinates on the x axis. Interior point 3
    // has neighbours at -2..+2 (radius 2.5): variance 2 mm^2.
    {
        Points pts;
        for (int i = 0; i < 7; ++i) pts.emplace_back(i, 0.0, 0.0);
        std::vector<Vector3d> n;
        std::vector<NormalNeighborhood> sup;
        FeatureBackendOutcome oc = FeatureBackendOutcome::BackendFailure;
        ASSERT_TRUE(scan_to_cad::estimate_normals_with_support(pts, 2.5, 10, n,
                                                               sup, oc)
                        .is_ok());
        ASSERT_EQ(sup.size(), pts.size());
        EXPECT_EQ(sup[3].neighbor_count, 5u);
        const Vector3d& l = sup[3].covariance_eigenvalues_mm2;
        const double tol = kC * kEps * 36.0;  // s = 6 mm
        EXPECT_NEAR(l[0], 0.0, tol);
        EXPECT_NEAR(l[1], 0.0, tol);
        EXPECT_NEAR(l[2], 2.0, tol);
        EXPECT_LE(l[0], l[1]);
        EXPECT_LE(l[1], l[2]);
    }
    // Oblique line: collinear to rounding only.
    {
        Points pts = make_line(7, Vector3d(1.0, 2.0, 2.0));  // step length 3
        std::vector<Vector3d> n;
        std::vector<NormalNeighborhood> sup;
        FeatureBackendOutcome oc = FeatureBackendOutcome::BackendFailure;
        ASSERT_TRUE(scan_to_cad::estimate_normals_with_support(pts, 7.0, 10, n,
                                                               sup, oc)
                        .is_ok());
        const Vector3d& l = sup[3].covariance_eigenvalues_mm2;
        const double s = max_abs_coordinate(pts);
        EXPECT_EQ(sup[3].neighbor_count, 5u);  // offsets -2..2 at 3 mm spacing
        EXPECT_LE(l[0], kC * kEps * s * s);
        EXPECT_LE(l[1], kC * kEps * s * s);
        EXPECT_GT(l[2], 1.0);
        EXPECT_LE(l[0], l[1]);
        EXPECT_LE(l[1], l[2]);
    }
}

TEST(FeatureAdapterNormals, RejectsInvalidArgumentsAndLeavesOutputsUnchanged) {
    const Points good = make_plane_lattice(2, 1.0);
    const std::vector<Vector3d> n_sentinel = {Vector3d(5, 5, 5)};
    const std::vector<NormalNeighborhood> s_sentinel(3);

    auto check = [&](const Points& pts, double radius, int max_nn,
                     FeatureBackendOutcome expected, const char* label) {
        std::vector<Vector3d> n = n_sentinel;
        std::vector<NormalNeighborhood> s = s_sentinel;
        FeatureBackendOutcome oc = FeatureBackendOutcome::Success;
        EXPECT_FALSE(scan_to_cad::estimate_normals_with_support(pts, radius,
                                                                max_nn, n, s, oc)
                         .is_ok())
            << label;
        EXPECT_EQ(oc, expected) << label;
        EXPECT_EQ(n, n_sentinel) << label;
        EXPECT_EQ(s.size(), s_sentinel.size()) << label;
    };
    check(good, 1.5, 2, FeatureBackendOutcome::InvalidInput, "max_nn 2");
    check(good, 1.5, 0, FeatureBackendOutcome::InvalidInput, "max_nn 0");
    check(good, 1.5, -1, FeatureBackendOutcome::InvalidInput, "max_nn -1");
    for (double r : {0.0, -1.0, kNaN, kInf, 1e200, 1e-200}) {
        check(good, r, 10, FeatureBackendOutcome::InvalidInput,
              std::to_string(r).c_str());
    }
    check({}, 1.5, 10, FeatureBackendOutcome::InvalidInput, "empty");
    Points nan_pts = good;
    nan_pts[3].y() = kNaN;
    check(nan_pts, 1.5, 10, FeatureBackendOutcome::NonFinite, "NaN point");
}

TEST(FeatureAdapterFpfh, ShapeAndArgumentValidation) {
    const Points pts = make_plane_lattice(2, 1.0);  // 25 points
    const std::vector<Vector3d> normals(pts.size(), Vector3d(0.0, 0.0, 1.0));
    FpfhMatrix d;
    FeatureBackendOutcome oc = FeatureBackendOutcome::BackendFailure;
    ASSERT_TRUE(scan_to_cad::compute_fpfh(pts, normals, 2.5, 30, d, oc).is_ok());
    EXPECT_EQ(oc, FeatureBackendOutcome::Success);
    EXPECT_EQ(d.rows(), kFpfhDimension);
    EXPECT_EQ(static_cast<std::size_t>(d.cols()), pts.size());
    EXPECT_TRUE(d.allFinite());

    // Failures leave the output unchanged.
    auto check = [&](const Points& p, const std::vector<Vector3d>& n,
                     double radius, int max_nn, FeatureBackendOutcome expected,
                     const char* label) {
        FpfhMatrix out = FpfhMatrix::Constant(kFpfhDimension, 2, 7.0);
        FeatureBackendOutcome o = FeatureBackendOutcome::Success;
        EXPECT_FALSE(
            scan_to_cad::compute_fpfh(p, n, radius, max_nn, out, o).is_ok())
            << label;
        EXPECT_EQ(o, expected) << label;
        EXPECT_EQ(out.cols(), 2) << label;
        EXPECT_TRUE((out.array() == 7.0).all()) << label;
    };
    std::vector<Vector3d> short_normals = normals;
    short_normals.pop_back();
    check(pts, short_normals, 2.5, 30, FeatureBackendOutcome::InvalidInput,
          "size mismatch");
    std::vector<Vector3d> nan_normals = normals;
    nan_normals[4] = Vector3d(kNaN, 0.0, 1.0);
    check(pts, nan_normals, 2.5, 30, FeatureBackendOutcome::NonFinite,
          "NaN normal");
    check(pts, normals, 2.5, 2, FeatureBackendOutcome::InvalidInput, "max_nn 2");
    check(pts, normals, 0.0, 30, FeatureBackendOutcome::InvalidInput,
          "radius 0");
    check(pts, normals, 1e200, 30, FeatureBackendOutcome::InvalidInput,
          "radius 1e200");
    check({}, {}, 2.5, 30, FeatureBackendOutcome::InvalidInput, "empty");
}

// ------------------------------------------------------ L-prism experiment

// Observation harness (SPEC §22 item 13). Parameters are local constants of
// this experiment, not defaults, and were not tuned against the result.
//   CAD draws: 6000 points each (about 2.2 points/mm^2 on the 2728 mm^2
//   surface), seeds 11 and 23. Preprocessing: v = 3 mm, normal radius 2.5 v,
//   normal max_nn 50, FPFH radius 5 v, FPFH max_nn 300, minimum 20 downsampled
//   points, rank tolerances 0.01 / 0.01, ambiguity |cos| 0.05.
//   Known motion (test-only): rotation 0.35 rad about (1,2,3)/sqrt(14),
//   translation (30, -20, 12) mm.
//   Geometric partner of scan point p: nearest CAD downsampled point to T p,
//   kept if its distance is at most 0.5 v = 1.5 mm. This bound is half of the
//   voxel size; the downsampled-point spacing is about 2.6 mm, so roughly
//   half of the points are expected to find a partner.
//   Random pairs: for each kept geometric pair, a CAD downsampled index drawn
//   by SeededRng(777) (different from the geometric partner).
TEST(PreprocessingLPrismExperiment, GeometricVersusRandomDescriptorDistance) {
    using scan_to_cad::SurfaceSamples;
    using scan_to_cad::TriangleMesh;

    TriangleMesh mesh;
    ASSERT_TRUE(scan_to_cad::load_stl(std::string(SCAN_TO_CAD_FIXTURE_DIR) +
                                          "/l_prism_40x25x10.stl",
                                      LengthUnit::Millimetre, mesh)
                    .is_ok());
    SurfaceSamples cad_draw;
    SurfaceSamples scan_draw;
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 11, cad_draw).is_ok());
    ASSERT_TRUE(scan_to_cad::sample_surface(mesh, 6000, 23, scan_draw).is_ok());

    const Eigen::Matrix3d R =
        Eigen::AngleAxisd(0.35, Vector3d(1.0, 2.0, 3.0).normalized())
            .toRotationMatrix();
    const Vector3d t(30.0, -20.0, 12.0);
    // The scan is constructed by moving CAD-frame samples with this transform,
    // so it maps CAD coordinates into the scan frame: T_cad_to_scan.
    RigidTransform T_cad_to_scan;
    ASSERT_TRUE(RigidTransform::from_rotation_translation(R, t, 1e-12, T_cad_to_scan)
                    .is_ok());

    Points scan_pts;
    for (std::size_t i = 0; i < scan_draw.points.size(); ++i) {
        scan_pts.push_back(T_cad_to_scan.apply(scan_draw.points.point_mm(i)));
    }
    const Points cad_pts = cloud_points(cad_draw.points);

    PreprocessingParameters params;
    params.voxel_size_mm = 3.0;
    params.normal_radius_factor = 2.5;
    params.normal_max_nn = 50;
    params.fpfh_radius_factor = 5.0;
    params.fpfh_max_nn = 300;
    params.normal_radius_override_mm = std::nullopt;
    params.fpfh_radius_override_mm = std::nullopt;
    params.min_downsampled_points = 20;
    params.rank_relative_tolerance = 0.01;
    params.rank_absolute_tolerance = 0.01;
    params.orientation_ambiguity_abs_cos = 0.05;

    // The two clouds are processed independently; T is not passed.
    PrepResult cad = prepare(cad_pts, params);
    PrepResult scan = prepare(scan_pts, params);
    expect_valid_representation(cad, "cad");
    expect_valid_representation(scan, "scan");
    ASSERT_TRUE(cad.status.is_ok());
    ASSERT_TRUE(scan.status.is_ok());

    const std::size_t nc = cad.out.points_mm.size();
    const std::size_t ns = scan.out.points_mm.size();
    ASSERT_GT(nc, 0u);
    ASSERT_GT(ns, 0u);

    // Test-only use of T: identify geometric partners (never by index).
    const double bound_mm = 0.5 * params.voxel_size_mm;
    // Scan downsampled points live in the scan frame. The CAD-frame position
    // of a scan point is T_scan_to_cad p, with T_scan_to_cad the inverse of
    // T_cad_to_scan used to construct the scan (SPEC §2).
    const RigidTransform T_scan_to_cad = T_cad_to_scan.inverse();
    struct Pair {
        std::size_t scan;
        std::size_t cad;
        double dist_mm;
    };
    std::vector<Pair> geo;
    for (std::size_t i = 0; i < ns; ++i) {
        const Vector3d q = T_scan_to_cad.apply(scan.out.points_mm.point_mm(i));
        double best = kInf;
        std::size_t best_j = 0;
        for (std::size_t j = 0; j < nc; ++j) {
            const double d = (cad.out.points_mm.point_mm(j) - q).norm();
            if (d < best) {
                best = d;
                best_j = j;
            }
        }
        if (best <= bound_mm) geo.push_back({i, best_j, best});
    }
    ASSERT_GT(geo.size(), 0u) << "no geometric partner within the bound";

    std::vector<double> geo_d;
    std::vector<double> pair_dist;
    for (const Pair& p : geo) {
        geo_d.push_back(
            (scan.out.fpfh.col(static_cast<Eigen::Index>(p.scan)) -
             cad.out.fpfh.col(static_cast<Eigen::Index>(p.cad)))
                .norm());
        pair_dist.push_back(p.dist_mm);
    }
    SeededRng rng(777);
    std::vector<double> rnd_d;
    for (const Pair& p : geo) {
        std::size_t j = rng.next_u64() % nc;
        while (nc > 1 && j == p.cad) j = rng.next_u64() % nc;
        rnd_d.push_back(
            (scan.out.fpfh.col(static_cast<Eigen::Index>(p.scan)) -
             cad.out.fpfh.col(static_cast<Eigen::Index>(j)))
                .norm());
    }

    const double med_geo = median_of(geo_d);
    const double med_rnd = median_of(rnd_d);
    std::cout << "[residual] L-prism experiment (observation, not acceptance)\n"
              << "  params: v=" << scan.diag.voxel_size_mm
              << " mm, normal_radius=" << scan.diag.normal_radius_mm
              << " mm (max_nn " << params.normal_max_nn
              << "), fpfh_radius=" << scan.diag.fpfh_radius_mm << " mm (max_nn "
              << params.fpfh_max_nn << "), ambiguity |cos|="
              << params.orientation_ambiguity_abs_cos << "\n"
              << "  samples: cad=" << cad_draw.points.size()
              << " scan=" << scan_draw.points.size() << "\n"
              << "  downsampled: cad=" << nc << " scan=" << ns << "\n"
              << "  orientation ambiguous: cad="
              << cad.diag.orientation_ambiguous_indices.size()
              << " scan=" << scan.diag.orientation_ambiguous_indices.size()
              << "\n"
              << "  neighbours [min,max]: cad=" << cad.diag.min_neighbor_count
              << "," << cad.diag.max_neighbor_count
              << " scan=" << scan.diag.min_neighbor_count << ","
              << scan.diag.max_neighbor_count << "\n"
              << "  geometric pairs (bound " << bound_mm
              << " mm): " << geo.size() << "/" << ns
              << ", median pair distance=" << median_of(pair_dist) << " mm\n"
              << "  median descriptor L2: geometric=" << med_geo
              << " random=" << med_rnd << " (" << rnd_d.size() << " pairs)\n";
    if (!(med_geo < med_rnd)) {
        std::cout << "  OBSERVATION: geometric median is not lower than the "
                     "random median for these parameters; reported as "
                     "measured, parameters not adjusted.\n";
    }

    // Invariants only; discrimination is not asserted (SPEC §22 item 13).
    EXPECT_TRUE(std::isfinite(med_geo));
    EXPECT_TRUE(std::isfinite(med_rnd));
    EXPECT_GE(med_geo, 0.0);
    EXPECT_GE(med_rnd, 0.0);
    EXPECT_EQ(rnd_d.size(), geo_d.size());
    EXPECT_GT(geo_d.size(), 0u);
}

// ---------------------------------------------------------------------------
// Unsupported-point exclusion (SPEC §8.1, preprocessing.hpp). Fixture: the 9 x 9
// planar lattice (h = 2 mm, voxel 1 mm, normal radius 3 mm) with isolated
// points in distinct voxels. Downsampling is the identity partition because
// every pairwise distance is >= 2 mm >= sqrt(3) * 1 mm, so counts are exact
// at the voxel-cloud level. The 3-point chain used for cascading support loss
// (Q-A-B, spacing 2.5 mm, bent so that no neighbourhood is collinear) sits
// 100 mm from the lattice.
// ---------------------------------------------------------------------------

Points lattice_with(const Points& extra) {
    Points pts = make_plane_lattice(4, 2.0);  // 81 points
    pts.insert(pts.end(), extra.begin(), extra.end());
    return pts;
}

const Points kIsolated = {Vector3d(500, 500, 500), Vector3d(-500, 500, 500),
                          Vector3d(500, -500, 500)};
const Points kChain = {Vector3d(100.0, 0.0, 0.0), Vector3d(102.5, 0.0, 0.0),
                       Vector3d(104.0, 2.0, 0.0)};

PreprocessingParameters exclusion_params(double cap) {
    PreprocessingParameters p = lattice_params();
    p.max_unsupported_exclusion_fraction = cap;
    return p;
}

TEST(PreprocessingExclusion, StrictPolicyIsUnchangedByDefault) {
    const PreprocessingParameters p = lattice_params();
    EXPECT_FALSE(p.max_unsupported_exclusion_fraction.has_value());
    PrepResult r = expect_failure(make_cloud(lattice_with(kIsolated)), p,
                                  PreprocessingOutcome::InsufficientGeometry,
                                  "strict policy with isolated points");
    EXPECT_EQ(r.diag.downsampled_point_count, 84u);
    EXPECT_EQ(r.diag.excluded_unsupported_count, 0u);
    EXPECT_EQ(r.diag.exclusion_passes, 0u);
}

TEST(PreprocessingExclusion, IsolatedPointsAreExcludedAndRetainedCloudIsStrictlySupported) {
    PrepResult r = prepare(lattice_with(kIsolated), exclusion_params(0.10));
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    const PreprocessingDiagnostics& d = r.diag;
    EXPECT_EQ(d.input_point_count, 84u);
    EXPECT_EQ(d.downsampled_point_count, 84u);  // before exclusion
    EXPECT_EQ(d.excluded_unsupported_count, 3u);
    EXPECT_EQ(d.retained_point_count, 81u);
    EXPECT_EQ(d.downsampled_point_count,
              d.excluded_unsupported_count + d.retained_point_count);
    EXPECT_DOUBLE_EQ(d.unsupported_exclusion_fraction, 3.0 / 84.0);
    EXPECT_EQ(d.exclusion_passes, 1u);
    // The unchanged strict check ran on the retained cloud.
    EXPECT_GE(d.min_neighbor_count, 3u);
    ASSERT_EQ(r.out.points_mm.size(), 81u);
    ASSERT_EQ(r.out.normals.size(), 81u);
    ASSERT_EQ(r.out.fpfh.cols(), 81);
    for (std::size_t i = 0; i < r.out.points_mm.size(); ++i) {
        EXPECT_LT(r.out.points_mm.point_mm(i).norm(), 20.0);  // lattice points only
        EXPECT_LE(std::abs(r.out.normals[i].norm() - 1.0), kUnitNormTolerance + 4 * kEps);
    }
    // The lattice, once excluded points are gone, is the same cloud as a run
    // without them (identity partition, same retained points and order).
    PrepResult clean = prepare(make_plane_lattice(4, 2.0), lattice_params());
    ASSERT_TRUE(clean.status.is_ok());
    ASSERT_EQ(clean.out.points_mm.size(), r.out.points_mm.size());
    for (std::size_t i = 0; i < clean.out.points_mm.size(); ++i) {
        EXPECT_EQ(clean.out.points_mm.point_mm(i), r.out.points_mm.point_mm(i));
    }
    // Deterministic: repeating the call gives identical diagnostics and cloud.
    PrepResult again = prepare(lattice_with(kIsolated), exclusion_params(0.10));
    ASSERT_TRUE(again.status.is_ok());
    EXPECT_EQ(again.diag.excluded_unsupported_count, d.excluded_unsupported_count);
    EXPECT_EQ(again.diag.exclusion_passes, d.exclusion_passes);
    for (std::size_t i = 0; i < again.out.points_mm.size(); ++i) {
        EXPECT_EQ(again.out.points_mm.point_mm(i), r.out.points_mm.point_mm(i));
    }
}

TEST(PreprocessingExclusion, CleanCloudIsUnchangedWhenExclusionIsEnabled) {
    PrepResult strict = prepare(make_plane_lattice(4, 2.0), lattice_params());
    PrepResult excl = prepare(make_plane_lattice(4, 2.0), exclusion_params(0.10));
    ASSERT_TRUE(strict.status.is_ok());
    ASSERT_TRUE(excl.status.is_ok());
    EXPECT_EQ(excl.diag.excluded_unsupported_count, 0u);
    EXPECT_EQ(excl.diag.exclusion_passes, 0u);
    EXPECT_EQ(excl.diag.retained_point_count, 81u);
    ASSERT_EQ(strict.out.points_mm.size(), excl.out.points_mm.size());
    for (std::size_t i = 0; i < strict.out.points_mm.size(); ++i) {
        EXPECT_EQ(strict.out.points_mm.point_mm(i), excl.out.points_mm.point_mm(i));
        EXPECT_EQ(strict.out.normals[i], excl.out.normals[i]);
    }
    EXPECT_TRUE(strict.out.fpfh == excl.out.fpfh);
}

TEST(PreprocessingExclusion, SupportLossCascadesAcrossSimultaneousPasses) {
    // Pass 1 evaluates all points on the same cloud: Q and B (2 neighbours
    // each including themselves) are removed together while A (3 neighbours)
    // survives. Pass 2 then finds A with one neighbour and removes it.
    PrepResult r = prepare(lattice_with(kChain), exclusion_params(0.10));
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    EXPECT_EQ(r.diag.downsampled_point_count, 84u);
    EXPECT_EQ(r.diag.excluded_unsupported_count, 3u);
    EXPECT_EQ(r.diag.exclusion_passes, 2u);
    EXPECT_EQ(r.diag.retained_point_count, 81u);
    for (std::size_t i = 0; i < r.out.points_mm.size(); ++i) {
        EXPECT_LT(r.out.points_mm.point_mm(i).x(), 20.0);
    }
}

TEST(PreprocessingExclusion, CapBoundaryAndMinimumGeometryAreEnforced) {
    const Points input = lattice_with(kIsolated);
    const double exact = 3.0 / 84.0;
    // Equality with the cap is permitted.
    EXPECT_TRUE(prepare(input, exclusion_params(exact)).status.is_ok());
    // One ulp below the exact fraction is exceeded.
    const double below = std::nextafter(exact, 0.0);
    PrepResult over = expect_failure(make_cloud(input), exclusion_params(below),
                                     PreprocessingOutcome::InsufficientGeometry,
                                     "cap exceeded");
    EXPECT_EQ(over.diag.excluded_unsupported_count, 3u);
    EXPECT_EQ(over.diag.downsampled_point_count, 84u);
    // A zero cap is valid: it permits no exclusion.
    EXPECT_TRUE(prepare(make_plane_lattice(4, 2.0), exclusion_params(0.0)).status.is_ok());
    expect_failure(make_cloud(input), exclusion_params(0.0),
                   PreprocessingOutcome::InsufficientGeometry, "zero cap");
    // Minimum geometry after exclusion: 81 retained < 82 required.
    PreprocessingParameters p = exclusion_params(0.5);
    p.min_downsampled_points = 82;
    expect_failure(make_cloud(input), p, PreprocessingOutcome::InsufficientGeometry,
                   "too few points retained");
}

TEST(PreprocessingExclusion, InvalidCapIsRejected) {
    const PointCloud cloud = make_cloud(make_plane_lattice(4, 2.0));
    for (double cap : {-0.1, 1.0, 1.5, kNaN, kInf, -kInf}) {
        expect_failure(cloud, exclusion_params(cap), PreprocessingOutcome::InvalidParameters,
                       "cap " + std::to_string(cap));
    }
}

TEST(PreprocessingExclusion, InputCloudIsNeverModified) {
    const Points input = lattice_with(kIsolated);
    const PointCloud cloud = make_cloud(input);
    RegistrationCloud out;
    PreprocessingDiagnostics diag;
    ASSERT_TRUE(prepare_registration_cloud(cloud, exclusion_params(0.10), out, diag).is_ok());
    ASSERT_EQ(cloud.size(), input.size());
    for (std::size_t i = 0; i < input.size(); ++i) EXPECT_EQ(cloud.point_mm(i), input[i]);
}

}  // namespace
