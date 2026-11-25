// Parametric defect injection in the CAD frame (SPEC §10.1 step 2, §10.3,
// §14, §15.1) through inject_defects(), plus the mesh requirements of a
// defect-enabled simulate_ideal_scan(). Surface sampling and the transform
// are covered by their own tests. Fixtures are built by hand (no RNG, no file
// I/O); every sample position is a literal, so each test is deterministic
// (SPEC §14). The ground truth under test is simulator-owned and is not used
// by any inspection code (SPEC §10.4).
//
// Fixture. Cube of edge 16 mm from the cube_vertices()/cube_triangles()
// topology: two coplanar triangles per face, top face z = 16 mm is triangles
// 2 {V0=(0,0), V1=(16,0), V2=(16,16)} (y < x) and 3 {(0,0), (16,16), (0,16)}
// (y > x). Sample coordinates are multiples of 1/8 mm, so every barycentric
// coordinate and every tested distance (3-4-5 offsets) is
// exact in binary floating point. The top defect centre is (10, 6, 16) mm
// with barycentric (u, v, w) = (0.25, 0.375, 0.375), exactly representable.
//
// Bounds (SPEC §15.1): c = 100, eps = DBL_EPSILON.
//   - lengths: c*eps*s with s = 20 mm (largest coordinate 16.5 mm) =
//     4.4e-13 mm; s = 60 mm for the rotated fixture (largest coordinate
//     below 55 mm) = 1.3e-12 mm.
//   - dimensionless profile value phi: c*eps = 2.2e-14, applied to the
//     displacement as c*eps*|amplitude| (mm).
// Fixture-specific quantity:
//   quantity                                 bound        observed   factor
//   Gaussian |delta - ref|, A = 0.25 mm      5.5e-15 mm   5.6e-17    100
//   (dimensionless phi: 2.2e-14 bound, 2.2e-16 observed = 1 eps)
//   radial symmetry spread, equal r          5.5e-15 mm   0          exact
//   rotated cube, |delta - axis-aligned|     1.3e-12 mm   8.3e-17    1.6e4
//   rotated cube, |shift - delta*R*e_z|      1.3e-12 mm   3.4e-15    390
// Observed values are from the project toolchain on the fixtures below; the
// reference is an independent expm1l evaluation. Before the implementation
// existed, an independent double evaluation of the contract formula against
// the same reference over sigma in {0.5 ... 1e100}, R in {5, 7, 20} and 4001
// radii each gave a maximum phi error of 4.4e-16 (2 eps, factor 50).
// Monotone decay is checked with a slack of c*eps*|A| per step. The
// axis-aligned displacement is compared with delta*n at c*eps*s = 4.4e-13 mm;
// the cube normals are exactly axis-aligned, so an exact match is expected.
// The patch-selection parameters (angle 1e-6 rad, distance 1e-6 mm) are
// fixture configuration: far above the rounding residual of the rotated
// fixture (about 1e-14 mm) and far below the deliberate 0.01 mm bend of the
// bent fixture. They are geometric selection parameters, not numerical
// bounds and not manufacturing tolerances (SPEC §12).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "cad/mesh_geometry.hpp"
#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"
#include "../cad/test_fixtures.hpp"

namespace {

using namespace cad_test;
using scan_to_cad::Barycentric;
using scan_to_cad::DefectedSurface;
using scan_to_cad::DefectProfile;
using scan_to_cad::DefectSpec;
using scan_to_cad::PointCloud;
using scan_to_cad::SimulationConfig;
using scan_to_cad::SimulationGroundTruth;
using scan_to_cad::Status;
using scan_to_cad::SurfaceSamples;
using scan_to_cad::inject_defects;
using scan_to_cad::simulate_ideal_scan;

constexpr double kEdge = 16.0;       // mm
constexpr double kS = 20.0;          // mm, axis-aligned fixture
constexpr double kSRotated = 60.0;   // mm, rotated fixture
constexpr double kLenBound = kC * kEps * kS;
constexpr double kLenBoundRotated = kC * kEps * kSRotated;
constexpr double kDimBound = kC * kEps;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kHalfPi = 1.5707963267948966;

// Patch-selection parameters; see the header comment.
constexpr double kPatchAngleRad = 1.0e-6;
constexpr double kPatchDistanceMm = 1.0e-6;

#define ASSERT_STATUS_OK(expr)                              \
    do {                                                    \
        const Status status_ = (expr);                      \
        ASSERT_TRUE(status_.is_ok()) << status_.message();  \
    } while (false)

void report(const char* name, double observed, double bound) {
    std::cout << "[residual] " << name << " = " << observed << " (bound "
              << bound << ")\n";
    ::testing::Test::RecordProperty(name, std::to_string(observed));
}

// ---------------------------------------------------------------- fixtures

TriangleMesh cube16() {
    return make_mesh(cube_vertices(Vector3d::Zero(), kEdge), cube_triangles());
}

// A sample position and the triangle it lies on.
using Item = std::pair<std::size_t, Vector3d>;

// Barycentric coordinates (u: V1, v: V2, w: V0) of p in triangle `face`.
Barycentric barycentric_of(const TriangleMesh& m, std::size_t face,
                           const Vector3d& p) {
    const TriangleMesh::Triangle& t = m.triangle(face);
    const Vector3d v0 = m.vertex_mm(static_cast<std::size_t>(t[0]));
    const Vector3d e1 = m.vertex_mm(static_cast<std::size_t>(t[1])) - v0;
    const Vector3d e2 = m.vertex_mm(static_cast<std::size_t>(t[2])) - v0;
    const Vector3d d = p - v0;
    const double d11 = e1.dot(e1);
    const double d12 = e1.dot(e2);
    const double d22 = e2.dot(e2);
    const double den = d11 * d22 - d12 * d12;
    Barycentric b;
    b.u = (d22 * d.dot(e1) - d12 * d.dot(e2)) / den;
    b.v = (d11 * d.dot(e2) - d12 * d.dot(e1)) / den;
    b.w = 1.0 - b.u - b.v;
    return b;
}

SurfaceSamples make_samples(const TriangleMesh& m,
                            const std::vector<Item>& items) {
    std::vector<Vector3d> points;
    SurfaceSamples s;
    for (const Item& it : items) {
        points.push_back(it.second);
        s.face_index.push_back(it.first);
        s.barycentric.push_back(barycentric_of(m, it.first, it.second));
    }
    const Status st = PointCloud::from_points(std::move(points), s.points);
    if (!st.is_ok()) {
        throw std::runtime_error(st.message());
    }
    return s;
}

// Sample on the top face (z = 16 mm); the triangle follows from y < x.
Item top(double x, double y) {
    if (x == y) {
        throw std::logic_error("sample on the top-face diagonal");
    }
    return {y < x ? std::size_t{2} : std::size_t{3}, Vector3d(x, y, kEdge)};
}

const Barycentric kTopCentreBary = {0.25, 0.375, 0.375};  // (10, 6, 16), face 2
const Vector3d kTopCentre(10.0, 6.0, kEdge);
const Barycentric kTop2CentreBary = {0.625, 0.125, 0.25};  // (10, 12, 16), face 3
const Barycentric kFrontCentreBary = {0.625, 0.25, 0.125};  // (10, 0, 14), face 5
const Vector3d kFrontCentre(10.0, 0.0, 14.0);

DefectSpec make_defect(const std::string& id, std::size_t face,
                       const Barycentric& centre, DefectProfile profile,
                       double amplitude_mm, double radius_mm,
                       double sigma_mm) {
    DefectSpec d;
    d.id = id;
    d.centre_face = face;
    d.centre_barycentric = centre;
    d.profile = profile;
    d.amplitude_mm = amplitude_mm;
    d.support_radius_mm = radius_mm;
    d.sigma_mm = sigma_mm;
    d.coplanarity_angle_tolerance_rad = kPatchAngleRad;
    d.coplanarity_distance_tolerance_mm = kPatchDistanceMm;
    return d;
}

DefectSpec top_gaussian(double amplitude_mm, double radius_mm,
                        double sigma_mm, const std::string& id = "top") {
    return make_defect(id, 2, kTopCentreBary, DefectProfile::GAUSSIAN,
                       amplitude_mm, radius_mm, sigma_mm);
}

DefectSpec top_pocket(double amplitude_mm, double radius_mm) {
    return make_defect("pocket", 2, kTopCentreBary, DefectProfile::FLAT_POCKET,
                       amplitude_mm, radius_mm, 0.0);
}

// Independent evaluation in long double of the shifted, renormalised
// Gaussian profile of SPEC §10.1 step 2 as fixed by the interface contract.
long double phi_reference(long double r, long double sigma, long double R) {
    const long double a = 0.5L * (r / sigma) * (r / sigma);
    const long double b = 0.5L * (R / sigma) * (R / sigma);
    return (expm1l(-a) - expm1l(-b)) / (-expm1l(-b));
}

long double distance_ld(const Vector3d& p, const Vector3d& c) {
    long double s = 0.0L;
    for (int i = 0; i < 3; ++i) {
        const long double d = static_cast<long double>(p[i]) -
                              static_cast<long double>(c[i]);
        s += d * d;
    }
    return sqrtl(s);
}

double reference_gaussian_delta(const Vector3d& p, double A, double R,
                                double sigma) {
    const long double r = distance_ld(p, kTopCentre);
    if (r > static_cast<long double>(R)) {
        return 0.0;
    }
    return static_cast<double>(static_cast<long double>(A) *
                               phi_reference(r, sigma, R));
}

// ------------------------------------------------- ground-truth consistency

DefectedSurface sentinel_surface() {
    DefectedSurface s;
    s.defected_cad_mm = {Vector3d(1, 2, 3), Vector3d(4, 5, 6),
                         Vector3d(7, 8, 9)};
    s.displacement_mm = {9.0, 9.0, 9.0};
    s.defect_id = {"sentinel", "sentinel", "sentinel"};
    return s;
}

bool same_surface(const DefectedSurface& a, const DefectedSurface& b) {
    return a.defected_cad_mm == b.defected_cad_mm &&
           a.displacement_mm == b.displacement_mm && a.defect_id == b.defect_id;
}

bool same_samples(const SurfaceSamples& a, const SurfaceSamples& b) {
    if (a.points.size() != b.points.size() || a.face_index != b.face_index ||
        a.barycentric.size() != b.barycentric.size()) {
        return false;
    }
    for (std::size_t k = 0; k < a.points.size(); ++k) {
        if (a.points.point_mm(k) != b.points.point_mm(k) ||
            a.barycentric[k].u != b.barycentric[k].u ||
            a.barycentric[k].v != b.barycentric[k].v ||
            a.barycentric[k].w != b.barycentric[k].w) {
            return false;
        }
    }
    return true;
}

// SPEC §10.3 record consistency: arrays aligned with the nominal samples;
// the id is non-empty exactly when the displacement is non-zero (and zero is
// +0.0); the displacement equals the signed component of
// (defected - nominal) along the outward normal of the originating face and
// the displacement vector has no component off that normal.
// `normals[f]` is the outward unit normal of triangle f.
void expect_ground_truth_consistent(const SurfaceSamples& nominal,
                                    const DefectedSurface& d,
                                    const std::vector<Vector3d>& normals,
                                    const std::vector<std::string>& known_ids,
                                    double length_bound_mm) {
    const std::size_t n = nominal.points.size();
    ASSERT_EQ(d.defected_cad_mm.size(), n);
    ASSERT_EQ(d.displacement_mm.size(), n);
    ASSERT_EQ(d.defect_id.size(), n);
    for (std::size_t k = 0; k < n; ++k) {
        SCOPED_TRACE("sample " + std::to_string(k));
        const double delta = d.displacement_mm[k];
        ASSERT_TRUE(std::isfinite(delta));
        ASSERT_TRUE(d.defected_cad_mm[k].allFinite());
        EXPECT_EQ(!d.defect_id[k].empty(), delta != 0.0);
        if (delta == 0.0) {
            EXPECT_FALSE(std::signbit(delta)) << "zero must be +0.0";
            EXPECT_EQ(d.defected_cad_mm[k], nominal.points.point_mm(k));
        } else {
            EXPECT_NE(std::find(known_ids.begin(), known_ids.end(),
                                d.defect_id[k]),
                      known_ids.end())
                << d.defect_id[k];
        }
        const Vector3d& n_hat = normals[nominal.face_index[k]];
        const Vector3d shift = d.defected_cad_mm[k] - nominal.points.point_mm(k);
        EXPECT_LE(std::abs(shift.dot(n_hat) - delta), length_bound_mm);
        EXPECT_LE((shift - shift.dot(n_hat) * n_hat).cwiseAbs().maxCoeff(),
                  length_bound_mm);
    }
}

// ------------------------------------------------------------------- tests

class DefectInjectionTest : public ::testing::Test {};

// 1. delta == amplitude exactly at the centre; Gaussian delta is exactly +0.0
// at r == R and beyond.
TEST_F(DefectInjectionTest, CentreIsExactAmplitudeAndSupportBoundaryIsExactZero) {
    const TriangleMesh mesh = cube16();
    const std::vector<Item> items = {
        top(10.0, 6.0),                                   // r = 0
        top(15.0, 6.0), top(5.0, 6.0), top(10.0, 11.0),   // r = R = 5, exactly
        top(10.0, 1.0), top(13.0, 10.0), top(7.0, 2.0),   // r = R = 5, exactly
        top(4.0, 6.0), top(10.0, 12.0), top(15.5, 6.0)};  // r = 6, 6, 5.5 > R
    const SurfaceSamples samples = make_samples(mesh, items);
    for (const double amplitude : {0.25, -0.25}) {
        SCOPED_TRACE("amplitude " + std::to_string(amplitude));
        DefectedSurface out;
        ASSERT_STATUS_OK(inject_defects(mesh, samples,
                                        {top_gaussian(amplitude, 5.0, 2.0)}, out));
        ASSERT_EQ(out.displacement_mm.size(), items.size());
        EXPECT_EQ(out.displacement_mm[0], amplitude);
        EXPECT_EQ(out.defect_id[0], "top");
        for (std::size_t k = 1; k < items.size(); ++k) {
            SCOPED_TRACE("sample " + std::to_string(k));
            EXPECT_EQ(out.displacement_mm[k], 0.0);
            EXPECT_FALSE(std::signbit(out.displacement_mm[k]));
            EXPECT_TRUE(out.defect_id[k].empty());
        }
    }
}

// 2. Profile shape against an independent long double evaluation, monotone
// decay, radial symmetry, and extreme finite parameters.
TEST_F(DefectInjectionTest, GaussianMatchesReferenceIsMonotoneAndRadiallySymmetric) {
    const TriangleMesh mesh = cube16();
    const double A = 0.25;
    const double R = 5.0;

    // Radial sweep along +y from the centre, r = 0.375 k, crossing from
    // triangle 2 into triangle 3; r never equals R (5 / 0.375 is not an
    // integer).
    std::vector<Item> sweep;
    for (int k = 0; k <= 20; ++k) {
        sweep.push_back(top(10.0, 6.0 + 0.375 * k));
    }
    const SurfaceSamples sweep_samples = make_samples(mesh, sweep);

    // sigma: narrow, moderate, nearly flat (parabolic limit), then the
    // extremes: tiny sigma with large R / R/sigma, huge sigma with small R/sigma.
    double worst = 0.0;
    for (const double sigma : {0.75, 2.0, 40.0, 1.0e-100, 1.0e100}) {
        SCOPED_TRACE("sigma " + std::to_string(sigma));
        DefectedSurface out;
        ASSERT_STATUS_OK(inject_defects(mesh, sweep_samples,
                                        {top_gaussian(A, R, sigma)}, out));
        ASSERT_EQ(out.displacement_mm.size(), sweep.size());
        EXPECT_EQ(out.displacement_mm[0], A);
        for (std::size_t k = 0; k < sweep.size(); ++k) {
            const double delta = out.displacement_mm[k];
            ASSERT_TRUE(std::isfinite(delta)) << "sample " << k;
            // phi in [0, 1] up to rounding of the product with A.
            EXPECT_GE(delta, 0.0);
            EXPECT_LE(delta, A);
            const double expected =
                reference_gaussian_delta(sweep[k].second, A, R, sigma);
            worst = std::max(worst, std::abs(delta - expected));
            EXPECT_LE(std::abs(delta - expected), kDimBound * A)
                << "sample " << k;
            if (k > 0) {
                EXPECT_LE(std::abs(delta),
                          std::abs(out.displacement_mm[k - 1]) + kDimBound * A)
                    << "not monotone at sample " << k;
            }
            EXPECT_EQ(out.defect_id[k].empty(), delta == 0.0);
        }
    }
    report("gaussian_max_residual_vs_long_double_mm", worst, kDimBound * A);

    // Radial symmetry: twelve samples at exactly r = 5 in different
    // directions (3-4-5 offsets), in both triangles; R = 7, sigma = 3.
    const std::vector<std::pair<double, double>> offsets = {
        {5, 0}, {-5, 0}, {0, 5}, {0, -5}, {3, 4}, {3, -4},
        {-3, 4}, {-3, -4}, {4, 3}, {4, -3}, {-4, 3}, {-4, -3}};
    std::vector<Item> ring;
    for (const auto& o : offsets) {
        ring.push_back(top(10.0 + o.first, 6.0 + o.second));
    }
    const SurfaceSamples ring_samples = make_samples(mesh, ring);
    DefectedSurface out;
    ASSERT_STATUS_OK(inject_defects(mesh, ring_samples,
                                    {top_gaussian(A, 7.0, 3.0)}, out));
    double spread = 0.0;
    for (std::size_t k = 0; k < ring.size(); ++k) {
        ASSERT_NE(out.displacement_mm[k], 0.0) << "sample " << k;
        spread = std::max(spread,
                          std::abs(out.displacement_mm[k] - out.displacement_mm[0]));
    }
    report("gaussian_radial_spread_mm", spread, kDimBound * A);
    EXPECT_LE(spread, kDimBound * A);
}

// 2b. Numerical stability of the Gaussian profile. (i) Representable tails
// are kept: with sigma = 1 and R = 10 (b = 50), a = 20, 40 and 45 give
// phi of order 1e-9, 4e-18 and 3e-20, all of which a difference of two
// expm1 values would round to zero. Reference: (exp(-a) - exp(-b)) /
// (1 - exp(-b)) in long double, where no cancellation occurs. The bound on
// the relative error is c * eps * (1 + a): a carries a relative rounding
// error of order eps, which scales exp(-a) by a * eps. (ii) For sigma = 1e160
// (b subnormal) and 1e200 (b underflows to zero) the profile is the finite
// limit 1 - (r/R)^2, with delta == A exactly at the centre.
TEST_F(DefectInjectionTest, GaussianKeepsTailsAndUsesTheLimitWhenBUnderflows) {
    const TriangleMesh mesh = cube16();
    const double A = 0.25;

    // (i) Tails. Samples on the top face at r = sqrt(2a) from the centre
    // (10, 6) along -x; the reference uses the actual double distances.
    const double R_tail = 10.0;
    const double sigma_tail = 1.0;
    std::vector<Item> tail_items;
    for (const double a : {20.0, 40.0, 45.0}) {
        tail_items.push_back(top(10.0 - std::sqrt(2.0 * a), 6.0));
    }
    const SurfaceSamples tail_samples = make_samples(mesh, tail_items);
    DefectedSurface out;
    ASSERT_STATUS_OK(inject_defects(
        mesh, tail_samples, {top_gaussian(A, R_tail, sigma_tail)}, out));
    double worst_relative = 0.0;
    double worst_bound = 0.0;
    for (std::size_t k = 0; k < tail_items.size(); ++k) {
        SCOPED_TRACE("tail sample " + std::to_string(k));
        const long double r = distance_ld(tail_items[k].second, kTopCentre);
        const long double a = 0.5L * r * r;
        const long double b = 0.5L * 10.0L * 10.0L;
        const long double phi = (expl(-a) - expl(-b)) / (1.0L - expl(-b));
        const double expected = static_cast<double>(A * phi);
        ASSERT_GT(out.displacement_mm[k], 0.0) << "tail was lost";
        const double relative =
            std::abs(out.displacement_mm[k] - expected) / expected;
        const double bound = kDimBound * (1.0 + static_cast<double>(a));
        EXPECT_LE(relative, bound);
        worst_relative = std::max(worst_relative, relative);
        worst_bound = std::max(worst_bound, bound);
        EXPECT_FALSE(out.defect_id[k].empty());
    }
    report("gaussian_tail_relative_residual", worst_relative, worst_bound);

    // (ii) Limit when b is subnormal or zero.
    const double R_limit = 5.0;
    const std::vector<Item> limit_items = {top(10.0, 6.0), top(12.5, 6.0),
                                           top(12.0, 8.0), top(10.0, 9.0)};
    const SurfaceSamples limit_samples = make_samples(mesh, limit_items);
    for (const double sigma : {1.0e160, 1.0e200}) {
        SCOPED_TRACE("sigma " + std::to_string(sigma));
        DefectedSurface limit_out;
        ASSERT_STATUS_OK(inject_defects(
            mesh, limit_samples, {top_gaussian(A, R_limit, sigma)}, limit_out));
        EXPECT_EQ(limit_out.displacement_mm[0], A);
        for (std::size_t k = 0; k < limit_items.size(); ++k) {
            const double r = static_cast<double>(
                distance_ld(limit_items[k].second, kTopCentre));
            const double expected = A * (1.0 - (r / R_limit) * (r / R_limit));
            ASSERT_TRUE(std::isfinite(limit_out.displacement_mm[k]));
            EXPECT_LE(std::abs(limit_out.displacement_mm[k] - expected),
                      kDimBound * A)
                << "sample " << k;
        }
    }
}

// 3. Direction: outward for a bump, inward for a dent, exactly along the
// outward normal of the originating face, with defected = nominal + delta*n.
TEST_F(DefectInjectionTest, DisplacementIsAlongOutwardNormalOfOriginatingFace) {
    const TriangleMesh mesh = cube16();
    const std::vector<Vector3d> normals = cube_outward_normals();

    // Top face (normal +z).
    const std::vector<Item> top_items = {top(10.0, 6.0), top(11.5, 8.0),
                                         top(7.0, 8.0), top(10.0, 3.0)};
    const SurfaceSamples top_samples = make_samples(mesh, top_items);
    // Front face (normal -y), centre (10, 0, 14) on triangle 5.
    const std::vector<Item> front_items = {
        {5, Vector3d(10.0, 0.0, 14.0)}, {5, Vector3d(10.0, 0.0, 12.0)},
        {5, Vector3d(12.0, 0.0, 14.0)}};
    const SurfaceSamples front_samples = make_samples(mesh, front_items);

    for (const double amplitude : {0.25, -0.25}) {
        SCOPED_TRACE("amplitude " + std::to_string(amplitude));
        DefectedSurface out;
        ASSERT_STATUS_OK(inject_defects(mesh, top_samples,
                                        {top_gaussian(amplitude, 5.0, 2.0)}, out));
        for (std::size_t k = 0; k < top_items.size(); ++k) {
            ASSERT_NE(out.displacement_mm[k], 0.0);
            const Vector3d expected =
                top_samples.points.point_mm(k) + out.displacement_mm[k] * normals[2];
            EXPECT_LE((out.defected_cad_mm[k] - expected).cwiseAbs().maxCoeff(),
                      kLenBound);
            const double dz = out.defected_cad_mm[k].z() - kEdge;
            EXPECT_EQ(dz > 0.0, amplitude > 0.0);   // bump up, dent down
            EXPECT_EQ(dz < 0.0, amplitude < 0.0);
        }
        expect_ground_truth_consistent(top_samples, out, normals, {"top"}, kLenBound);

        DefectedSurface out_front;
        ASSERT_STATUS_OK(inject_defects(
            mesh, front_samples,
            {make_defect("front", 5, kFrontCentreBary, DefectProfile::GAUSSIAN,
                         amplitude, 4.0, 2.0)},
            out_front));
        for (std::size_t k = 0; k < front_items.size(); ++k) {
            ASSERT_NE(out_front.displacement_mm[k], 0.0);
            // Outward is -y: a bump decreases y.
            const double dy = out_front.defected_cad_mm[k].y() - 0.0;
            EXPECT_EQ(dy < 0.0, amplitude > 0.0);
            EXPECT_EQ(dy > 0.0, amplitude < 0.0);
        }
        expect_ground_truth_consistent(front_samples, out_front, normals,
                                       {"front"}, kLenBound);
    }
}

// 4. Flat pocket: exactly -A for r <= R (boundary inclusive), +0.0 outside;
// a non-negative amplitude is rejected.
TEST_F(DefectInjectionTest, FlatPocketIsConstantInsideSupportAndAmplitudeMustBeNegative) {
    const TriangleMesh mesh = cube16();
    const std::vector<Item> items = {
        top(10.0, 6.0), top(12.5, 6.0), top(10.0, 11.0) /* r = R */,
        top(15.0, 6.0) /* r = R */,     top(7.0, 10.0) /* r = R */,
        top(10.0, 12.0) /* r = 6 */,    top(4.0, 6.0) /* r = 6 */};
    const SurfaceSamples samples = make_samples(mesh, items);
    DefectedSurface out;
    ASSERT_STATUS_OK(inject_defects(mesh, samples, {top_pocket(-0.5, 5.0)}, out));
    for (std::size_t k = 0; k < 5; ++k) {
        EXPECT_EQ(out.displacement_mm[k], -0.5) << "sample " << k;
        EXPECT_EQ(out.defect_id[k], "pocket");
        EXPECT_LT(out.defected_cad_mm[k].z(), kEdge);
    }
    for (std::size_t k = 5; k < items.size(); ++k) {
        EXPECT_EQ(out.displacement_mm[k], 0.0) << "sample " << k;
        EXPECT_FALSE(std::signbit(out.displacement_mm[k]));
        EXPECT_TRUE(out.defect_id[k].empty());
    }

    for (const double bad : {0.5, 0.0}) {
        DefectedSurface sentinel = sentinel_surface();
        EXPECT_FALSE(inject_defects(mesh, samples, {top_pocket(bad, 5.0)}, sentinel)
                         .is_ok())
            << "amplitude " << bad;
        EXPECT_TRUE(same_surface(sentinel, sentinel_surface()));
    }

    // sigma is ignored for FLAT_POCKET: top_pocket() passes sigma = 0, which
    // would be invalid for a GAUSSIAN defect, and the call above succeeded.
}

// 5. Patch selection: edge-connected triangles coplanar with the original
// centre face only.
TEST_F(DefectInjectionTest, PatchSpansCoplanarTrianglesOnlyAndStaysOnItsFace) {
    const TriangleMesh mesh = cube16();
    // Both triangles of the top face, then samples on every other face, all
    // inside the sphere R = 20 mm (larger than the 16 mm cube thickness).
    const std::vector<Item> items = {
        top(1.0, 15.0), top(14.0, 2.0), top(10.0, 6.0), top(3.0, 12.0),
        top(8.0, 5.0),  top(15.0, 10.0),
        {4, Vector3d(10.0, 0.0, 5.0)},    // front (y = 0)
        {7, Vector3d(10.0, 16.0, 5.0)},   // back (y = 16)
        {8, Vector3d(0.0, 6.0, 12.0)},    // left (x = 0)
        {11, Vector3d(16.0, 6.0, 12.0)},  // right (x = 16)
        {1, Vector3d(10.0, 6.0, 0.0)},    // bottom, directly below the centre
        {0, Vector3d(3.0, 9.0, 0.0)}};    // bottom
    constexpr std::size_t kTopCount = 6;
    const SurfaceSamples samples = make_samples(mesh, items);
    const double A = 0.25;
    const double R = 20.0;
    const double sigma = 8.0;

    DefectedSurface out;
    ASSERT_STATUS_OK(inject_defects(mesh, samples, {top_gaussian(A, R, sigma)}, out));
    for (std::size_t k = 0; k < items.size(); ++k) {
        SCOPED_TRACE("sample " + std::to_string(k));
        // Every sample lies inside R, so only the patch restriction decides.
        ASSERT_LE(static_cast<double>(distance_ld(items[k].second, kTopCentre)), R);
        if (k < kTopCount) {
            EXPECT_NEAR(out.displacement_mm[k],
                        reference_gaussian_delta(items[k].second, A, R, sigma),
                        kDimBound * A);
            EXPECT_NE(out.displacement_mm[k], 0.0);
            EXPECT_EQ(out.defect_id[k], "top");
        } else {
            EXPECT_EQ(out.displacement_mm[k], 0.0);
            EXPECT_FALSE(std::signbit(out.displacement_mm[k]));
            EXPECT_TRUE(out.defect_id[k].empty());
            EXPECT_EQ(out.defected_cad_mm[k], items[k].second);
        }
    }

    // Bent fixture: vertex 7 raised by 0.01 mm tilts top triangle 3 by about
    // 8.8e-4 rad and puts one vertex 0.01 mm off the centre-face plane. The
    // triangle is edge-adjacent to the centre face but no longer coplanar
    // within the tight parameters; with loose parameters it is.
    std::vector<Vector3d> bent_vertices = cube_vertices(Vector3d::Zero(), kEdge);
    bent_vertices[7].z() += 0.01;
    const TriangleMesh bent = make_mesh(bent_vertices, cube_triangles());
    const auto bent_top = [](double x, double y) -> Item {  // on triangle 3
        return {3, Vector3d(x, y, kEdge + 0.01 * (y - x) / kEdge)};
    };
    const SurfaceSamples bent_samples = make_samples(
        bent, {top(10.0, 6.0), top(14.0, 2.0), bent_top(3.0, 12.0),
               bent_top(2.0, 9.0)});
    DefectedSurface tight;
    ASSERT_STATUS_OK(inject_defects(bent, bent_samples,
                                    {top_gaussian(A, 12.0, 5.0)}, tight));
    EXPECT_NE(tight.displacement_mm[0], 0.0);
    EXPECT_NE(tight.displacement_mm[1], 0.0);
    EXPECT_EQ(tight.displacement_mm[2], 0.0);
    EXPECT_EQ(tight.displacement_mm[3], 0.0);
    EXPECT_TRUE(tight.defect_id[2].empty());

    DefectSpec loose = top_gaussian(A, 12.0, 5.0);
    loose.coplanarity_angle_tolerance_rad = 1.0e-2;
    loose.coplanarity_distance_tolerance_mm = 2.0e-2;
    DefectedSurface wide;
    ASSERT_STATUS_OK(inject_defects(bent, bent_samples, {loose}, wide));
    std::optional<Vector3d> n3;
    ASSERT_STATUS_OK(scan_to_cad::triangle_unit_normal(bent, 3, n3));
    ASSERT_TRUE(n3.has_value());
    for (std::size_t k = 2; k < 4; ++k) {
        EXPECT_NE(wide.displacement_mm[k], 0.0) << "sample " << k;
        // The displacement follows the originating (tilted) face normal.
        const Vector3d shift =
            wide.defected_cad_mm[k] - bent_samples.points.point_mm(k);
        EXPECT_LE(std::abs(shift.dot(*n3) - wide.displacement_mm[k]), kLenBound);
        EXPECT_LE((shift - shift.dot(*n3) * *n3).cwiseAbs().maxCoeff(), kLenBound);
    }

    // Coplanar but not edge-connected: a second cube whose top face lies in
    // the same plane z = 1 mm, 2 mm away in x, is inside R and untouched.
    const TriangleMesh pair = two_cubes(Vector3d(2.0, 0.0, 0.0));
    const SurfaceSamples pair_samples = make_samples(
        pair, {{2, Vector3d(0.5, 0.25, 1.0)}, {14, Vector3d(2.75, 0.25, 1.0)}});
    DefectedSurface disjoint;
    ASSERT_STATUS_OK(inject_defects(
        pair, pair_samples,
        {make_defect("first", 2, {0.25, 0.375, 0.375}, DefectProfile::GAUSSIAN,
                     0.05, 5.0, 2.0)},
        disjoint));
    EXPECT_NE(disjoint.displacement_mm[0], 0.0);
    EXPECT_EQ(disjoint.displacement_mm[1], 0.0);
    EXPECT_TRUE(disjoint.defect_id[1].empty());

    // Rotated and translated cube: the patch still spans both top triangles,
    // the displacement follows R*(0,0,1), and delta equals the axis-aligned
    // value because r is invariant under a rigid motion.
    const Matrix3d Rm = motion_rotation();
    const Vector3d tm = motion_translation_mm();
    const TriangleMesh rotated = transformed(mesh, Rm, tm);
    std::vector<Item> rotated_items;
    for (const Item& it : items) {
        rotated_items.push_back({it.first, Vector3d(Rm * it.second + tm)});
    }
    const SurfaceSamples rotated_samples = make_samples(rotated, rotated_items);
    DefectedSurface rot_out;
    ASSERT_STATUS_OK(inject_defects(rotated, rotated_samples,
                                    {top_gaussian(A, R, sigma)}, rot_out));
    const Vector3d n_rot = Rm * Vector3d(0, 0, 1);
    double worst_delta = 0.0;
    double worst_direction = 0.0;
    for (std::size_t k = 0; k < items.size(); ++k) {
        worst_delta = std::max(
            worst_delta, std::abs(rot_out.displacement_mm[k] - out.displacement_mm[k]));
        const Vector3d shift =
            rot_out.defected_cad_mm[k] - rotated_samples.points.point_mm(k);
        worst_direction = std::max(
            worst_direction,
            (shift - rot_out.displacement_mm[k] * n_rot).cwiseAbs().maxCoeff());
    }
    report("rotated_delta_difference_mm", worst_delta, kLenBoundRotated);
    report("rotated_direction_residual_mm", worst_direction, kLenBoundRotated);
    EXPECT_LE(worst_delta, kLenBoundRotated);
    EXPECT_LE(worst_direction, kLenBoundRotated);
    for (std::size_t k = 0; k < items.size(); ++k) {
        EXPECT_EQ(rot_out.defect_id[k].empty(), k >= kTopCount) << "sample " << k;
    }
}

// 6. Ground-truth record consistency with two defects of both profiles.
TEST_F(DefectInjectionTest, GroundTruthRecordsAreConsistentAndNominalIsUntouched) {
    const TriangleMesh mesh = cube16();
    const std::vector<Item> items = {
        top(10.0, 6.0), top(11.5, 8.0), top(7.0, 10.0), top(4.0, 6.0),
        {5, Vector3d(10.0, 0.0, 14.0)}, {5, Vector3d(11.0, 0.0, 15.0)},
        {4, Vector3d(10.0, 0.0, 5.0)}, {1, Vector3d(10.0, 6.0, 0.0)},
        {11, Vector3d(16.0, 6.0, 12.0)}};
    const SurfaceSamples samples = make_samples(mesh, items);
    const SurfaceSamples before = samples;
    const std::vector<DefectSpec> defects = {
        top_gaussian(0.25, 5.0, 2.0, "bump"),
        make_defect("pocket", 5, kFrontCentreBary, DefectProfile::FLAT_POCKET,
                    -0.3, 3.0, 0.0)};

    DefectedSurface out;
    ASSERT_STATUS_OK(inject_defects(mesh, samples, defects, out));
    EXPECT_TRUE(same_samples(samples, before));
    expect_ground_truth_consistent(samples, out, cube_outward_normals(),
                                   {"bump", "pocket"}, kLenBound);
    EXPECT_EQ(out.defect_id[0], "bump");
    EXPECT_EQ(out.defect_id[4], "pocket");
    EXPECT_EQ(out.displacement_mm[4], -0.3);
    EXPECT_TRUE(out.defect_id[6].empty());
    EXPECT_TRUE(out.defect_id[7].empty());
    EXPECT_TRUE(out.defect_id[8].empty());
}

// 7. Overlap rule: shared triangle and |c_i - c_j| <= R_i + R_j is rejected;
// supports on different faces may overlap.
TEST_F(DefectInjectionTest, OverlapRuleRejectsSharedPatchOverlapOnly) {
    const TriangleMesh mesh = cube16();
    const std::vector<Item> items = {top(10.0, 6.0), top(10.0, 12.0),
                                     top(10.0, 9.0), top(10.0, 2.0),
                                     {5, Vector3d(10.0, 0.0, 15.0)},
                                     {5, Vector3d(10.0, 0.0, 14.0)}};
    const SurfaceSamples samples = make_samples(mesh, items);
    const auto at_second_centre = [](double R, double A) {
        return make_defect("second", 3, kTop2CentreBary, DefectProfile::GAUSSIAN,
                           A, R, 1.5);
    };

    // Centres 6 mm apart on the same coplanar patch.
    struct Case { double r1, r2; bool rejected; };
    for (const Case c : {Case{3.0, 3.0, true},       // boundary: d == R1 + R2
                         Case{4.0, 2.5, true},       // d < R1 + R2
                         Case{2.9, 2.9, false}}) {   // d > R1 + R2
        SCOPED_TRACE("R1 " + std::to_string(c.r1) + " R2 " + std::to_string(c.r2));
        DefectedSurface out = sentinel_surface();
        const Status st = inject_defects(
            mesh, samples, {top_gaussian(0.25, c.r1, 1.0), at_second_centre(c.r2, -0.25)},
            out);
        if (c.rejected) {
            EXPECT_FALSE(st.is_ok());
            EXPECT_TRUE(same_surface(out, sentinel_surface()));
        } else {
            ASSERT_TRUE(st.is_ok()) << st.message();
            EXPECT_EQ(out.displacement_mm[0], 0.25);
            EXPECT_EQ(out.defect_id[0], "top");
            EXPECT_EQ(out.displacement_mm[1], -0.25);
            EXPECT_EQ(out.defect_id[1], "second");
            EXPECT_EQ(out.defect_id[2], "");  // r = 3 from both, outside both
        }
    }

    // Different faces: spheres overlap (centre distance about 6.3 mm, radii
    // 7 and 5) but the patches share no triangle. Each defect acts only on
    // its own face and matches the single-defect run bit for bit.
    const DefectSpec on_top = top_gaussian(0.25, 7.0, 3.0, "top");
    const DefectSpec on_front = make_defect(
        "front", 5, kFrontCentreBary, DefectProfile::GAUSSIAN, -0.2, 5.0, 2.0);
    ASSERT_LT((kTopCentre - kFrontCentre).norm(), on_top.support_radius_mm +
                                                      on_front.support_radius_mm);
    DefectedSurface both;
    DefectedSurface only_top;
    DefectedSurface only_front;
    ASSERT_STATUS_OK(inject_defects(mesh, samples, {on_top, on_front}, both));
    ASSERT_STATUS_OK(inject_defects(mesh, samples, {on_top}, only_top));
    ASSERT_STATUS_OK(inject_defects(mesh, samples, {on_front}, only_front));
    for (std::size_t k = 0; k < 4; ++k) {  // top-face samples
        EXPECT_EQ(both.displacement_mm[k], only_top.displacement_mm[k]) << k;
        EXPECT_EQ(both.defect_id[k], only_top.defect_id[k]) << k;
    }
    for (std::size_t k = 4; k < 6; ++k) {  // front-face samples
        EXPECT_EQ(both.displacement_mm[k], only_front.displacement_mm[k]) << k;
        EXPECT_EQ(both.defect_id[k], only_front.defect_id[k]) << k;
    }
    EXPECT_EQ(both.defect_id[3], "top");    // r = 4 from the top centre
    EXPECT_EQ(both.defect_id[5], "front");  // r = 0 from the front centre
    EXPECT_NE(both.displacement_mm[4], 0.0);
    // The front sample at (10, 0, 15) is within R = 7 of the top centre but
    // belongs to another face and receives nothing from the top defect.
    ASSERT_LT(static_cast<double>(distance_ld(items[4].second, kTopCentre)), 7.0);
    EXPECT_EQ(both.defect_id[4], "front");
    expect_ground_truth_consistent(samples, both, cube_outward_normals(),
                                   {"top", "front"}, kLenBound);
}

// 8a. Invalid parameters are rejected and `out` is left unchanged.
TEST_F(DefectInjectionTest, InvalidParametersAreRejectedWithoutChangingOutput) {
    const TriangleMesh mesh = cube16();
    const SurfaceSamples samples =
        make_samples(mesh, {top(10.0, 6.0), top(12.0, 6.0), top(5.0, 9.0)});
    const DefectSpec base = top_gaussian(0.25, 5.0, 2.0);

    // The unmodified base specification is valid, so each failure below is
    // attributable to the single modified field.
    {
        DefectedSurface out;
        ASSERT_STATUS_OK(inject_defects(mesh, samples, {base}, out));
    }

    struct Case { std::string name; std::vector<DefectSpec> defects; };
    const auto with = [&](auto&& mutate) {
        DefectSpec d = base;
        mutate(d);
        return std::vector<DefectSpec>{d};
    };
    std::vector<Case> cases;
    cases.push_back({"empty id", with([](DefectSpec& d) { d.id.clear(); })});
    {
        DefectSpec other = make_defect("top", 5, kFrontCentreBary,
                                       DefectProfile::GAUSSIAN, 0.2, 2.0, 1.0);
        cases.push_back({"duplicate id", {base, other}});
    }
    cases.push_back({"centre_face == triangle_count",
                     with([&](DefectSpec& d) { d.centre_face = mesh.triangle_count(); })});
    cases.push_back({"centre_face max",
                     with([](DefectSpec& d) { d.centre_face = static_cast<std::size_t>(-1); })});
    cases.push_back({"barycentric negative",
                     with([](DefectSpec& d) { d.centre_barycentric = {-0.125, 0.625, 0.5}; })});
    cases.push_back({"barycentric sum != 1",
                     with([](DefectSpec& d) { d.centre_barycentric = {0.25, 0.25, 0.25}; })});
    cases.push_back({"barycentric NaN",
                     with([](DefectSpec& d) { d.centre_barycentric = {kNaN, 0.5, 0.5}; })});
    cases.push_back({"profile out of enum range",
                     with([](DefectSpec& d) { d.profile = static_cast<DefectProfile>(7); })});
    for (const double bad : {0.0, -1.0, kNaN, kInf}) {
        const std::string tag = std::to_string(bad);
        cases.push_back({"support radius " + tag,
                         with([&](DefectSpec& d) { d.support_radius_mm = bad; })});
        cases.push_back({"sigma " + tag,
                         with([&](DefectSpec& d) { d.sigma_mm = bad; })});
    }
    for (const double bad : {0.0, kNaN, kInf}) {
        cases.push_back({"gaussian amplitude " + std::to_string(bad),
                         with([&](DefectSpec& d) { d.amplitude_mm = bad; })});
    }
    for (const double bad : {-1.0e-3, kNaN, kInf, kHalfPi, 2.0}) {
        cases.push_back({"angle tolerance " + std::to_string(bad),
                         with([&](DefectSpec& d) { d.coplanarity_angle_tolerance_rad = bad; })});
    }
    for (const double bad : {-1.0e-3, kNaN, kInf}) {
        cases.push_back({"distance tolerance " + std::to_string(bad),
                         with([&](DefectSpec& d) { d.coplanarity_distance_tolerance_mm = bad; })});
    }

    for (std::size_t i = 0; i < cases.size(); ++i) {
        SCOPED_TRACE("case " + std::to_string(i) + ": " + cases[i].name);
        DefectedSurface out = sentinel_surface();
        EXPECT_FALSE(inject_defects(mesh, samples, cases[i].defects, out).is_ok());
        EXPECT_TRUE(same_surface(out, sentinel_surface()));
    }

    // Inconsistent sample sizes.
    {
        SurfaceSamples short_faces = samples;
        short_faces.face_index.pop_back();
        SurfaceSamples short_bary = samples;
        short_bary.barycentric.pop_back();
        for (const SurfaceSamples* bad : {&short_faces, &short_bary}) {
            DefectedSurface out = sentinel_surface();
            EXPECT_FALSE(inject_defects(mesh, *bad, {base}, out).is_ok());
            EXPECT_TRUE(same_surface(out, sentinel_surface()));
        }
    }
}

// 8b. Mesh requirement of a defect-enabled simulation (outward closed mesh),
// and no such requirement when defects are disabled.
TEST_F(DefectInjectionTest, SimulationWithDefectsRequiresClosedOutwardMesh) {
    SimulationConfig cfg;
    cfg.sample_count = 400;
    cfg.seed = 7;
    cfg.defects = {top_gaussian(0.25, 5.0, 2.0)};
    SimulationConfig disabled = cfg;
    disabled.defects.clear();

    // Valid closed outward mesh: accepted, and some sample is displaced.
    {
        PointCloud scan;
        SimulationGroundTruth truth;
        ASSERT_STATUS_OK(simulate_ideal_scan(cube16(), cfg, scan, truth));
        const bool any = std::any_of(
            truth.defected.displacement_mm.begin(),
            truth.defected.displacement_mm.end(), [](double d) { return d != 0.0; });
        EXPECT_TRUE(any);
    }

    const TriangleMesh open = without_triangle(cube16(), 11);
    const TriangleMesh reversed = reversed_winding(cube16());
    for (const TriangleMesh* mesh : {&open, &reversed}) {
        // Defects disabled: the mesh is not required to be closed or outward.
        {
            PointCloud scan;
            SimulationGroundTruth truth;
            ASSERT_STATUS_OK(simulate_ideal_scan(*mesh, disabled, scan, truth));
            EXPECT_EQ(scan.size(), disabled.sample_count);
        }
        // Defects enabled: rejected with both outputs unchanged.
        PointCloud scan;
        SimulationGroundTruth truth;
        ASSERT_STATUS_OK(simulate_ideal_scan(cube16(), disabled, scan, truth));
        const PointCloud scan_before = scan;
        const SimulationGroundTruth truth_before = truth;
        EXPECT_FALSE(simulate_ideal_scan(*mesh, cfg, scan, truth).is_ok());
        ASSERT_EQ(scan.size(), scan_before.size());
        for (std::size_t k = 0; k < scan.size(); ++k) {
            EXPECT_EQ(scan.point_mm(k), scan_before.point_mm(k));
        }
        EXPECT_TRUE(same_samples(truth.nominal_cad, truth_before.nominal_cad));
        EXPECT_TRUE(same_surface(truth.defected, truth_before.defected));
        EXPECT_TRUE(truth.defects.empty());
    }
}

}  // namespace
