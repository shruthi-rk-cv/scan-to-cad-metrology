// Mathematical verification of triangle-mesh geometry conventions
// (SPEC §2, §7, §13, §14, §15.1).
//
// Scope. This file verifies conventions only: vertices, triangle index
// triples, cross products, triangle area, face normals, winding, signed
// volume, directed-edge consistency, degeneracy detection and rigid-motion
// invariance. It defines no production API. Every helper below is local to
// this translation unit. Mesh loading, mesh validation counters, surface
// sampling and signed-distance eligibility belong to later production
// modules and are not exercised here (SPEC §6.3, §7).
//
// Conventions (SPEC §2).
//   * Right-handed Cartesian frame, column vectors, millimetres.
//   * A triangle (i0, i1, i2) indexes into the vertex array. With
//     e1 = v1 - v0 and e2 = v2 - v0, the cross product c = e1 x e2 has
//     units mm^2, the area is A = 0.5 * |c| (mm^2), and the face normal is
//     n = c / |c| (dimensionless), defined only when |c| exceeds a stated
//     threshold. Vertices ordered counter-clockwise as seen from the side
//     n points toward give an outward normal.
//   * Signed volume V = (1/6) * sum_i v0.(v1 x v2) = (1/6) * sum_i
//     det(v0, v1, v2) (mm^3), the expression of SPEC §7 step 3, taken about
//     the coordinate origin.
//   * Rigid motion p' = R p + t with R in SO(3) (SPEC §2).
//   * A directed edge (a, b) is an ordered vertex pair taken from a
//     triangle in index order. The mesh is edge-consistent when every
//     directed edge occurs exactly once and its reverse also occurs
//     (SPEC §7 step 2). This closed-mesh check is local to the test.
//
// A positive signed volume is NOT treated as evidence of a valid mesh. Tests
// below build fixtures with positive volume that fail the edge check
// (single flipped face, missing face). Edge consistency, a closed boundary
// and a positive volume are separate facts; none implies the others.
//
// Numerical bounds (SPEC §15.1). eps is the double-precision machine epsilon
// (std::numeric_limits<double>::epsilon(), 2.22e-16), c = 100 is the default
// multiplier of SPEC §15.1, and s is the maximum coordinate magnitude of the
// fixture in mm. Bounds are dimensionally matched:
//   dimensionless quantity  <= c * eps * (s / l_min)   (s / l_min = 1 for
//                              the exactly represented fixtures)
//   length (mm)             <= c * eps * s
//   area   (mm^2)           <= c * eps * s^2
//   volume (mm^3)           <= c * eps * s^3
// These are numerical-correctness bounds only. They share no constants with
// any manufacturing tolerance (SPEC §12). The multiplier c is unchanged
// from the SPEC default.
//
// Fixtures, scales and error budget.
//   Fixture                           s [mm]  Expected rounding
//   --------------------------------  ------  -----------------------------
//   cross-product vectors (integers)     6    exact integer arithmetic; only
//                                             sqrt and division round, each
//                                             <= 1 ulp
//   unit right triangle                  1    exact except sqrt (<= 1 ulp)
//   3-4-5 triangle                       4    exact except sqrt (<= 1 ulp)
//   corner tetrahedron                   1    exact except sqrt (<= 1 ulp)
//   unit cube, reversed, flipped, open   1    exact (integer coordinates)
//   rigid-motion fixtures               40    see below
//
//   Rigid-motion fixtures: unit cube and corner tetrahedron moved by
//   R = Rz * Rx, with Rz from (cos, sin) = (3/5, 4/5) and Rx from
//   (cos, sin) = (5/13, 12/13), and t = (10, -20, 30) mm. Rotated
//   coordinates are at most sqrt(3) in magnitude, so the largest moved
//   coordinate is about 31.8 mm; s = 40 mm is used as a rounded-up scale.
//   Pre-run analytical first-order estimates, with edge length l_min = 1 mm.
//   These are hand estimates made before any run. They are neither measured
//   residuals nor rigorous error bounds. "Ratio" in this block is
//   bound / estimate. The measured residuals follow below.
//   Machine epsilon eps = 2.22e-16 (spacing of doubles at 1) sets the
//   bounds; unit roundoff u = eps / 2 = 1.11e-16 (maximum relative error of
//   one correctly rounded operation) is used for the rounding estimates.
//     area     : edge error ~ 5e-15 mm  -> area error ~ 1e-14 mm^2
//                bound c*eps*s^2 = 3.6e-11 mm^2 (ratio ~3e3)
//     normal   : relative error ~ edge error / l_min ~ 1e-14
//                bound c*eps*(s/l_min) = 8.9e-13 (ratio ~90)
//     volume   : 12 triangles x 6 products = 72 terms of the triple
//                product. Moved coordinates satisfy |x| <= 11.73,
//                |y| <= 21.73, |z| <= 31.73 mm, so each term is at most
//                11.73 * 21.73 * 31.73 ~ 8.1e3 mm^3. Assuming a relative
//                error of 3u per term (two products and one addition),
//                all adding with the same sign:
//                72 * 8.1e3 * 3u / 6 ~ 3.2e-11 mm^3. This omits the error
//                of the final accumulation and of the rounded vertex
//                coordinates; neither was evaluated.
//                bound c*eps*s^3 = 1.4e-9 mm^3 with s = 40 mm, so
//                s^3 = 6.4e4 mm^3 (ratio ~44). Most of the ratio comes from
//                s^3 exceeding the actual term size of 8.1e3 mm^3.
//   Measured residuals (SPEC §15.1). These are measurements, not estimates.
//   They were obtained with a temporary harness kept outside the repository.
//   The harness included this source file, so the fixtures, helpers and
//   bound functions are the ones used here, and it was compiled with the
//   flags of the core_tests target: /usr/bin/c++ (Ubuntu 15.2.0-16ubuntu1),
//   -std=gnu++17, no optimization flag, x86-64, Eigen 3.4.0, GoogleTest
//   1.17.0. The values are specific to this toolchain; other compilers,
//   optimization levels or FMA contraction may give different residuals.
//   Each residual is the largest absolute residual over all triangles of
//   the fixture. Ratio = tolerance / residual.
//
//   Exact fixtures (cross-product vectors, unit right triangle, 3-4-5
//   triangle, near-collinear triangle, tetrahedron, cube, reversed cube,
//   flipped cube, open cube, reflection): every checked residual is exactly
//   0, so the ratio is not applicable. Their tolerances range from
//   2.220e-14 (s = 1 mm) to 4.796e-12 (mm^3, s = 6 mm).
//
//   Rigid-motion fixtures (s = 40 mm; l_min = 1 mm for the normal check):
//     check             unit  cube       tetra      tolerance  ratio
//                                                               cube   tetra
//     tri area vs ref  mm^2  1.332e-15  2.220e-15  3.553e-11   2.67e4 1.6e4
//     total area       mm^2  4.441e-15  3.997e-15  3.553e-11   8.0e3  8.89e3
//     normal vs R n    1     1.887e-15  1.277e-15  8.882e-13   471    696
//     cross covariance mm^2  1.110e-16  2.220e-16  8.882e-14   800    400
//     signed volume    mm^3  1.847e-13  1.137e-13  1.421e-09   7.69e3 1.25e4
//     normal sum       mm^2  5.551e-17  5.551e-17  3.553e-11   6.4e5  6.4e5
//   The cross-product covariance check is evaluated on the unmoved edges
//   (lengths up to sqrt(2) mm) with the area tolerance for s = 2 mm,
//   8.882e-14 mm^2.
//
//   Fixture rotation: max |R^T R - I| = 2.220e-16 (tolerance 2.220e-14,
//   ratio 100); |det R - 1| = 0 exactly (ratio not applicable).
//
//   Smallest overall measured ratio: 100, for rotation orthonormality.
//   Smallest ratio among the moved-mesh geometry checks: 400, for the
//   tetrahedron cross-product covariance.
//
//   Every measured residual is below the corresponding pre-run estimate
//   (area, normal and volume estimates above). The tolerances are unchanged.
//
// Determinism (SPEC §14). All fixtures are literals. No RNG, no file I/O,
// no unordered containers (std::map has a defined iteration order).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <gtest/gtest.h>

namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using Tri = std::array<int, 3>;

// ---------------------------------------------------------------------------
// Numerical bounds (SPEC §15.1)
// ---------------------------------------------------------------------------

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;

// ratio is a dimensionless conditioning factor (s / l_min), 1 by default.
constexpr double dimensionless_bound(double ratio = 1.0) {
    return kC * kEpsilon * ratio;
}
constexpr double length_bound_mm(double s_mm) { return kC * kEpsilon * s_mm; }
constexpr double area_bound_mm2(double s_mm) {
    return kC * kEpsilon * s_mm * s_mm;
}
constexpr double volume_bound_mm3(double s_mm) {
    return kC * kEpsilon * s_mm * s_mm * s_mm;
}

double max_abs_diff(const Vector3d& a, const Vector3d& b) {
    return (a - b).cwiseAbs().maxCoeff();
}

// ---------------------------------------------------------------------------
// Local mathematical helpers (test-only; not a production API)
// ---------------------------------------------------------------------------

struct Mesh {
    std::vector<Vector3d> vertices_mm;
    std::vector<Tri> triangles;
};

// c = (v1 - v0) x (v2 - v0), in mm^2.
Vector3d edge_cross_mm2(const Vector3d& v0, const Vector3d& v1,
                        const Vector3d& v2) {
    return (v1 - v0).cross(v2 - v0);
}

Vector3d edge_cross_mm2(const Mesh& m, const Tri& t) {
    return edge_cross_mm2(m.vertices_mm[t[0]], m.vertices_mm[t[1]],
                          m.vertices_mm[t[2]]);
}

double area_mm2(const Vector3d& cross_mm2) { return 0.5 * cross_mm2.norm(); }

// Returns the unit normal, or nullopt when it is undefined. The test of the
// cross-product norm happens BEFORE any division, so a zero-area or
// non-finite triangle never reaches the normalization. The comparison is
// written so that a NaN norm is also rejected.
std::optional<Vector3d> unit_normal(const Vector3d& cross_mm2,
                                    double min_cross_norm_mm2) {
    const double len = cross_mm2.norm();
    if (!std::isfinite(len) || !(len > min_cross_norm_mm2)) {
        return std::nullopt;
    }
    return cross_mm2 / len;
}

// V = (1/6) * sum det(v0, v1, v2), with det(v0, v1, v2) = v0 . (v1 x v2).
double signed_volume_mm3(const Mesh& m) {
    double sum = 0.0;
    for (const Tri& t : m.triangles) {
        sum += m.vertices_mm[t[0]].dot(
            m.vertices_mm[t[1]].cross(m.vertices_mm[t[2]]));
    }
    return sum / 6.0;
}

double total_area_mm2(const Mesh& m) {
    double sum = 0.0;
    for (const Tri& t : m.triangles) {
        sum += area_mm2(edge_cross_mm2(m, t));
    }
    return sum;
}

// sum_i 0.5 * (e1 x e2)_i, the area-weighted normal sum, in mm^2.
Vector3d area_weighted_normal_sum_mm2(const Mesh& m) {
    Vector3d sum = Vector3d::Zero();
    for (const Tri& t : m.triangles) {
        sum += 0.5 * edge_cross_mm2(m, t);
    }
    return sum;
}

struct EdgeReport {
    std::size_t directed_edges = 0;        // distinct directed edges
    std::size_t duplicated_directed = 0;   // directed edges used more than once
    std::size_t unmatched_directed = 0;    // directed edges with no reverse
    bool consistent() const {
        return duplicated_directed == 0 && unmatched_directed == 0;
    }
};

EdgeReport check_directed_edges(const Mesh& m) {
    std::map<std::pair<int, int>, int> count;
    for (const Tri& t : m.triangles) {
        for (int k = 0; k < 3; ++k) {
            ++count[{t[k], t[(k + 1) % 3]}];
        }
    }
    EdgeReport r;
    r.directed_edges = count.size();
    for (const auto& entry : count) {
        if (entry.second > 1) {
            ++r.duplicated_directed;
        }
        if (count.find({entry.first.second, entry.first.first}) ==
            count.end()) {
            ++r.unmatched_directed;
        }
    }
    return r;
}

Mesh transformed(const Mesh& m, const Matrix3d& R, const Vector3d& t_mm) {
    Mesh out = m;
    for (Vector3d& v : out.vertices_mm) {
        v = R * v + t_mm;  // p' = R p + t (SPEC §2)
    }
    return out;
}

Mesh reversed_winding(const Mesh& m) {
    Mesh out = m;
    for (Tri& t : out.triangles) {
        std::swap(t[1], t[2]);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Fixtures
// ---------------------------------------------------------------------------

// Unit cube [0,1]^3, 8 vertices, 12 triangles, outward counter-clockwise.
// Triangle order: bottom(z=0), top(z=1), front(y=0), back(y=1), left(x=0),
// right(x=1); two triangles per face.
Mesh unit_cube() {
    Mesh m;
    m.vertices_mm = {
        Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(1, 1, 0),
        Vector3d(0, 1, 0), Vector3d(0, 0, 1), Vector3d(1, 0, 1),
        Vector3d(1, 1, 1), Vector3d(0, 1, 1)};
    m.triangles = {
        {0, 3, 2}, {0, 2, 1},  // bottom, outward -z
        {4, 5, 6}, {4, 6, 7},  // top,    outward +z
        {0, 1, 5}, {0, 5, 4},  // front,  outward -y
        {3, 7, 6}, {3, 6, 2},  // back,   outward +y
        {0, 4, 7}, {0, 7, 3},  // left,   outward -x
        {1, 2, 6}, {1, 6, 5}   // right,  outward +x
    };
    return m;
}

// Analytic outward normal of each triangle of unit_cube(), same order.
std::vector<Vector3d> unit_cube_outward_normals() {
    return {Vector3d(0, 0, -1), Vector3d(0, 0, -1), Vector3d(0, 0, 1),
            Vector3d(0, 0, 1),  Vector3d(0, -1, 0), Vector3d(0, -1, 0),
            Vector3d(0, 1, 0),  Vector3d(0, 1, 0),  Vector3d(-1, 0, 0),
            Vector3d(-1, 0, 0), Vector3d(1, 0, 0),  Vector3d(1, 0, 0)};
}

// Index of triangle {1, 2, 6} (right face, outward +x) in unit_cube().
constexpr std::size_t kCubeRightFaceTriangle = 10;
// Index of triangle {4, 5, 6} (top face, outward +z) in unit_cube().
constexpr std::size_t kCubeTopFaceTriangle = 2;

// Corner tetrahedron: O = 0, X = 1, Y = 2, Z = 3 at the unit axis points.
Mesh corner_tetrahedron() {
    Mesh m;
    m.vertices_mm = {Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0),
                     Vector3d(0, 0, 1)};
    m.triangles = {
        {1, 2, 3},  // X, Y, Z: slanted face, outward (1,1,1)/sqrt(3)
        {0, 2, 1},  // O, Y, X: outward -z
        {0, 1, 3},  // O, X, Z: outward -y
        {0, 3, 2}   // O, Z, Y: outward -x
    };
    return m;
}

std::vector<Vector3d> corner_tetrahedron_outward_normals() {
    const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
    return {Vector3d(inv_sqrt3, inv_sqrt3, inv_sqrt3), Vector3d(0, 0, -1),
            Vector3d(0, -1, 0), Vector3d(-1, 0, 0)};
}

// Fixed rotation with exact rational (cos, sin) pairs, R = Rz * Rx.
Matrix3d motion_rotation() {
    Matrix3d rz;
    rz << 0.6, -0.8, 0.0,  //
        0.8, 0.6, 0.0,     //
        0.0, 0.0, 1.0;
    Matrix3d rx;
    rx << 1.0, 0.0, 0.0,                 //
        0.0, 5.0 / 13.0, -12.0 / 13.0,   //
        0.0, 12.0 / 13.0, 5.0 / 13.0;
    return rz * rx;
}

Vector3d motion_translation_mm() { return Vector3d(10.0, -20.0, 30.0); }

constexpr double kMotionScaleMm = 40.0;  // s for the rigid-motion fixtures
constexpr double kMotionMinEdgeMm = 1.0; // l_min for the normal conditioning

}  // namespace

// ===========================================================================
// Cross product
// ===========================================================================

TEST(CrossProduct, RightHandRuleOnBasisVectors) {
    const Vector3d x(1, 0, 0), y(0, 1, 0), z(0, 0, 1);
    EXPECT_EQ(x.cross(y), z);
    EXPECT_EQ(y.cross(z), x);
    EXPECT_EQ(z.cross(x), y);
    EXPECT_EQ(y.cross(x), -z);
    EXPECT_EQ(x.cross(x), Vector3d::Zero());
}

TEST(CrossProduct, KnownValueAndAnticommutativity) {
    // Fixture: integer vectors, s = 6 mm. Expected value derived by hand:
    // a x b = (2*6-3*(-5), 3*4-1*6, 1*(-5)-2*4) = (27, 6, -13).
    const Vector3d a(1, 2, 3), b(4, -5, 6);
    const Vector3d expected(27, 6, -13);
    EXPECT_LE(max_abs_diff(a.cross(b), expected), area_bound_mm2(6.0));
    EXPECT_LE(max_abs_diff(b.cross(a), -expected), area_bound_mm2(6.0));
    EXPECT_LE((a.cross(b) + b.cross(a)).cwiseAbs().maxCoeff(),
              area_bound_mm2(6.0));
}

TEST(CrossProduct, OrthogonalityAndLagrangeIdentity) {
    const Vector3d a(1, 2, 3), b(4, -5, 6);
    const Vector3d c = a.cross(b);
    // Orthogonality to both operands (units mm^3).
    EXPECT_LE(std::abs(c.dot(a)), volume_bound_mm3(6.0));
    EXPECT_LE(std::abs(c.dot(b)), volume_bound_mm3(6.0));
    // Lagrange identity: |a x b|^2 = |a|^2 |b|^2 - (a.b)^2.
    // Analytic: 14 * 77 - 12^2 = 934, so |a x b| = sqrt(934) (mm^2).
    const double lagrange =
        std::sqrt(a.squaredNorm() * b.squaredNorm() - a.dot(b) * a.dot(b));
    EXPECT_NEAR(lagrange, std::sqrt(934.0), area_bound_mm2(6.0));
    EXPECT_NEAR(c.norm(), std::sqrt(934.0), area_bound_mm2(6.0));
}

TEST(CrossProduct, MagnitudeEqualsNormProductTimesSine) {
    // a = (2,0,0), b = (3,3,0): angle 45 degrees, |a| = 2, |b| = 3*sqrt(2).
    // |a||b| sin(theta) = 2 * 3*sqrt(2) * (sqrt(2)/2) = 6. Fixture s = 3 mm.
    const Vector3d a(2, 0, 0), b(3, 3, 0);
    const double sin_theta = std::sqrt(2.0) / 2.0;
    EXPECT_NEAR(a.cross(b).norm(), a.norm() * b.norm() * sin_theta,
                area_bound_mm2(3.0));
    EXPECT_LE(max_abs_diff(a.cross(b), Vector3d(0, 0, 6)),
              area_bound_mm2(3.0));
}

TEST(CrossProduct, ScalarTripleProductEqualsDeterminantAndIsCyclic) {
    // Fixture: integer vectors, s = 6 mm. b x c = (4, 8, 4), a.(b x c) = 32.
    const Vector3d a(1, 2, 3), b(4, -5, 6), c(0, 1, -2);
    Matrix3d M;
    M.col(0) = a;
    M.col(1) = b;
    M.col(2) = c;
    const double bound = volume_bound_mm3(6.0);
    EXPECT_NEAR(a.dot(b.cross(c)), 32.0, bound);
    EXPECT_NEAR(M.determinant(), 32.0, bound);
    EXPECT_NEAR(b.dot(c.cross(a)), 32.0, bound);  // cyclic permutation
    EXPECT_NEAR(c.dot(a.cross(b)), 32.0, bound);
    EXPECT_NEAR(a.dot(c.cross(b)), -32.0, bound);  // odd permutation
}

// ===========================================================================
// Triangle area and unit normal
// ===========================================================================

TEST(TriangleArea, UnitRightTriangleAndVertexPermutations) {
    const Vector3d v[3] = {Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                           Vector3d(0, 1, 0)};
    // Each permutation of the vertex order: area unchanged; the normal keeps
    // its direction for even permutations and reverses for odd ones.
    struct Case {
        std::array<int, 3> order;
        double sign;
    };
    const Case cases[] = {{{0, 1, 2}, +1.0}, {{1, 2, 0}, +1.0},
                          {{2, 0, 1}, +1.0}, {{0, 2, 1}, -1.0},
                          {{2, 1, 0}, -1.0}, {{1, 0, 2}, -1.0}};
    for (const Case& c : cases) {
        const Vector3d cross =
            edge_cross_mm2(v[c.order[0]], v[c.order[1]], v[c.order[2]]);
        EXPECT_NEAR(area_mm2(cross), 0.5, area_bound_mm2(1.0));
        const auto n = unit_normal(cross, area_bound_mm2(1.0));
        ASSERT_TRUE(n.has_value());
        EXPECT_LE(max_abs_diff(*n, Vector3d(0, 0, c.sign)),
                  dimensionless_bound());
    }
}

TEST(TriangleArea, ThreeFourFiveTriangleMatchesHeronAndBaseHeight) {
    // Fixture: (0,0,0), (3,0,0), (0,4,0); legs 3 and 4, hypotenuse 5,
    // s = 4 mm. Analytic area = 0.5 * 3 * 4 = 6 mm^2.
    const Vector3d v0(0, 0, 0), v1(3, 0, 0), v2(0, 4, 0);
    const Vector3d cross = edge_cross_mm2(v0, v1, v2);
    const double bound = area_bound_mm2(4.0);
    EXPECT_NEAR(area_mm2(cross), 6.0, bound);

    // Independent cross-check by Heron's formula from the side lengths.
    const double a = (v1 - v0).norm(), b = (v2 - v0).norm(),
                 c = (v2 - v1).norm();
    EXPECT_NEAR(c, 5.0, length_bound_mm(4.0));
    const double p = 0.5 * (a + b + c);
    const double heron = std::sqrt(p * (p - a) * (p - b) * (p - c));
    EXPECT_NEAR(heron, 6.0, bound);
    EXPECT_NEAR(area_mm2(cross), heron, bound);
}

TEST(TriangleNormal, UnitRightTriangleWindingFlipsWithVertexSwap) {
    const Vector3d v0(0, 0, 0), v1(1, 0, 0), v2(0, 1, 0);
    const double tol = dimensionless_bound();
    const auto ccw = unit_normal(edge_cross_mm2(v0, v1, v2), area_bound_mm2(1));
    const auto cw = unit_normal(edge_cross_mm2(v0, v2, v1), area_bound_mm2(1));
    ASSERT_TRUE(ccw.has_value());
    ASSERT_TRUE(cw.has_value());
    // Counter-clockwise seen from +z gives +z (right-hand rule).
    EXPECT_LE(max_abs_diff(*ccw, Vector3d(0, 0, 1)), tol);
    EXPECT_LE(max_abs_diff(*cw, Vector3d(0, 0, -1)), tol);
    EXPECT_NEAR(ccw->dot(*cw), -1.0, tol);
}

TEST(TriangleNormal, NormalsAreUnitLengthAndOrthogonalToEdges) {
    for (const Mesh& m : {unit_cube(), corner_tetrahedron()}) {
        for (const Tri& t : m.triangles) {
            const auto n = unit_normal(edge_cross_mm2(m, t), area_bound_mm2(1));
            ASSERT_TRUE(n.has_value());
            EXPECT_NEAR(n->norm(), 1.0, dimensionless_bound());
            const Vector3d e1 = m.vertices_mm[t[1]] - m.vertices_mm[t[0]];
            const Vector3d e2 = m.vertices_mm[t[2]] - m.vertices_mm[t[0]];
            EXPECT_LE(std::abs(n->dot(e1)), length_bound_mm(1.0));
            EXPECT_LE(std::abs(n->dot(e2)), length_bound_mm(1.0));
        }
    }
}

// ===========================================================================
// Degeneracy: the undefined normal is detected before normalization
// ===========================================================================

TEST(Degeneracy, CollinearTriangleHasZeroAreaAndNoNormal) {
    // Collinear vertices on the diagonal; fixture s = 2 mm. The cross
    // product is exactly zero for these integer coordinates.
    const Vector3d v0(0, 0, 0), v1(1, 1, 1), v2(2, 2, 2);
    const Vector3d cross = edge_cross_mm2(v0, v1, v2);
    EXPECT_EQ(cross, Vector3d::Zero());
    EXPECT_LE(area_mm2(cross), area_bound_mm2(2.0));

    const auto n = unit_normal(cross, area_bound_mm2(2.0));
    EXPECT_FALSE(n.has_value());
}

TEST(Degeneracy, CoincidentVerticesHaveNoNormal) {
    const Vector3d p(1, 0, 0), q(0, 0, 0);
    EXPECT_FALSE(unit_normal(edge_cross_mm2(q, p, p), area_bound_mm2(1.0))
                     .has_value());
    EXPECT_FALSE(unit_normal(edge_cross_mm2(p, p, p), area_bound_mm2(1.0))
                     .has_value());
}

TEST(Degeneracy, NaiveNormalizationOfZeroCrossProductWouldYieldNaN) {
    // Documents why the check precedes the division: 0 / 0 is NaN, which
    // would propagate into any result (SPEC §13, §17).
    const Vector3d cross = edge_cross_mm2(Vector3d(0, 0, 0), Vector3d(1, 1, 1),
                                          Vector3d(2, 2, 2));
    const double len = cross.norm();
    const Vector3d naive = cross / len;
    EXPECT_TRUE(std::isnan(naive.x()));
    EXPECT_FALSE(unit_normal(cross, area_bound_mm2(2.0)).has_value());
}

TEST(Degeneracy, NearCollinearButValidTriangleKeepsItsNormal) {
    // (0,0,0), (1,0,0), (2,1e-6,0): cross = (0,0,1e-6), well above the
    // threshold c*eps*s^2 = 8.9e-14 for s = 2 mm, so the normal is defined
    // and equals +z. The threshold does not reject small valid triangles.
    const Vector3d v0(0, 0, 0), v1(1, 0, 0), v2(2, 1e-6, 0);
    const Vector3d cross = edge_cross_mm2(v0, v1, v2);
    const auto n = unit_normal(cross, area_bound_mm2(2.0));
    ASSERT_TRUE(n.has_value());
    EXPECT_LE(max_abs_diff(*n, Vector3d(0, 0, 1)), dimensionless_bound());
    EXPECT_NEAR(area_mm2(cross), 0.5e-6, area_bound_mm2(2.0));
}

TEST(Degeneracy, NonFiniteVertexYieldsNoNormal) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    EXPECT_FALSE(unit_normal(edge_cross_mm2(Vector3d(0, 0, 0),
                                            Vector3d(1, 0, 0),
                                            Vector3d(nan, 1, 0)),
                             area_bound_mm2(1.0))
                     .has_value());
    EXPECT_FALSE(unit_normal(edge_cross_mm2(Vector3d(0, 0, 0),
                                            Vector3d(1, 0, 0),
                                            Vector3d(inf, 1, 0)),
                             area_bound_mm2(1.0))
                     .has_value());
}

// ===========================================================================
// Corner tetrahedron
// ===========================================================================

TEST(Tetrahedron, AnalyticAreaVolumeNormalsAndConsistency) {
    const Mesh m = corner_tetrahedron();
    const auto expected = corner_tetrahedron_outward_normals();
    ASSERT_EQ(m.triangles.size(), expected.size());

    // Areas: three right triangles of 0.5 mm^2 and the slanted face of
    // sqrt(3)/2 mm^2.
    EXPECT_NEAR(area_mm2(edge_cross_mm2(m, m.triangles[0])),
                std::sqrt(3.0) / 2.0, area_bound_mm2(1.0));
    for (std::size_t i = 1; i < m.triangles.size(); ++i) {
        EXPECT_NEAR(area_mm2(edge_cross_mm2(m, m.triangles[i])), 0.5,
                    area_bound_mm2(1.0));
    }
    EXPECT_NEAR(total_area_mm2(m), 1.5 + std::sqrt(3.0) / 2.0,
                area_bound_mm2(1.0));

    // Outward normals, and volume V = det(X, Y, Z) / 6 = 1/6 mm^3.
    for (std::size_t i = 0; i < m.triangles.size(); ++i) {
        const auto n =
            unit_normal(edge_cross_mm2(m, m.triangles[i]), area_bound_mm2(1.0));
        ASSERT_TRUE(n.has_value());
        EXPECT_LE(max_abs_diff(*n, expected[i]), dimensionless_bound());
    }
    EXPECT_NEAR(signed_volume_mm3(m), 1.0 / 6.0, volume_bound_mm3(1.0));

    // Closed surface: sum of area-weighted normals vanishes.
    EXPECT_LE(area_weighted_normal_sum_mm2(m).cwiseAbs().maxCoeff(),
              area_bound_mm2(1.0));

    const EdgeReport edges = check_directed_edges(m);
    EXPECT_EQ(edges.directed_edges, 12u);
    EXPECT_TRUE(edges.consistent());
}

// ===========================================================================
// Unit cube: outward, reversed, single flipped face, open surface
// ===========================================================================

TEST(Cube, OutwardOrientedAnalyticValues) {
    const Mesh m = unit_cube();
    const auto expected = unit_cube_outward_normals();
    ASSERT_EQ(m.triangles.size(), expected.size());

    const Vector3d centre(0.5, 0.5, 0.5);  // interior point of a convex fixture
    for (std::size_t i = 0; i < m.triangles.size(); ++i) {
        const Tri& t = m.triangles[i];
        const Vector3d cross = edge_cross_mm2(m, t);
        EXPECT_NEAR(area_mm2(cross), 0.5, area_bound_mm2(1.0));
        const auto n = unit_normal(cross, area_bound_mm2(1.0));
        ASSERT_TRUE(n.has_value());
        EXPECT_LE(max_abs_diff(*n, expected[i]), dimensionless_bound());

        // Convex-fixture winding check: the normal points away from the
        // interior point. Valid for this convex fixture only; it is not a
        // general outward-orientation test.
        const Vector3d centroid = (m.vertices_mm[t[0]] + m.vertices_mm[t[1]] +
                                   m.vertices_mm[t[2]]) / 3.0;
        EXPECT_GT(n->dot(centroid - centre), 0.0);
    }

    EXPECT_NEAR(total_area_mm2(m), 6.0, area_bound_mm2(1.0));
    EXPECT_NEAR(signed_volume_mm3(m), 1.0, volume_bound_mm3(1.0));
    EXPECT_LE(area_weighted_normal_sum_mm2(m).cwiseAbs().maxCoeff(),
              area_bound_mm2(1.0));

    // 18 undirected edges, each traversed once in each direction.
    const EdgeReport edges = check_directed_edges(m);
    EXPECT_EQ(edges.directed_edges, 36u);
    EXPECT_EQ(edges.duplicated_directed, 0u);
    EXPECT_EQ(edges.unmatched_directed, 0u);
    EXPECT_TRUE(edges.consistent());
}

TEST(Cube, ReversedWindingNegatesNormalsAndVolumeButStaysEdgeConsistent) {
    const Mesh m = reversed_winding(unit_cube());
    const auto outward = unit_cube_outward_normals();

    for (std::size_t i = 0; i < m.triangles.size(); ++i) {
        const auto n =
            unit_normal(edge_cross_mm2(m, m.triangles[i]), area_bound_mm2(1.0));
        ASSERT_TRUE(n.has_value());
        EXPECT_LE(max_abs_diff(*n, -outward[i]), dimensionless_bound());
    }
    EXPECT_NEAR(total_area_mm2(m), 6.0, area_bound_mm2(1.0));
    EXPECT_NEAR(signed_volume_mm3(m), -1.0, volume_bound_mm3(1.0));
    EXPECT_LE(area_weighted_normal_sum_mm2(m).cwiseAbs().maxCoeff(),
              area_bound_mm2(1.0));

    // Consistently inward: edge consistency alone does not establish
    // outward orientation; the volume sign is a separate fact (SPEC §7).
    EXPECT_TRUE(check_directed_edges(m).consistent());
}

TEST(Cube, SingleFlippedFaceKeepsPositiveVolumeButFailsEdgeConsistency) {
    Mesh m = unit_cube();
    std::swap(m.triangles[kCubeRightFaceTriangle][1],
              m.triangles[kCubeRightFaceTriangle][2]);  // {1,2,6} -> {1,6,2}

    // The flipped triangle contributes det(v1, v2, v6) / 6 = 1/6 with the
    // wrong sign, so V = 1 - 2/6 = 2/3 mm^3: still positive.
    EXPECT_NEAR(signed_volume_mm3(m), 2.0 / 3.0, volume_bound_mm3(1.0));
    EXPECT_GT(signed_volume_mm3(m), 0.0);

    // Area is orientation-independent.
    EXPECT_NEAR(total_area_mm2(m), 6.0, area_bound_mm2(1.0));

    // The flipped triangle (+x, area 0.5) now contributes -0.5 instead of
    // +0.5 to the area-weighted sum: the sum is (-1, 0, 0) mm^2, not zero.
    EXPECT_LE(max_abs_diff(area_weighted_normal_sum_mm2(m), Vector3d(-1, 0, 0)),
              area_bound_mm2(1.0));

    // The edge check detects the inconsistency: the three edges of the
    // flipped triangle each duplicate a directed edge of a neighbour
    // (1->6, 6->2, 2->1) and leave the reverse of each unmatched.
    const EdgeReport edges = check_directed_edges(m);
    EXPECT_FALSE(edges.consistent());
    EXPECT_EQ(edges.duplicated_directed, 3u);
    EXPECT_EQ(edges.unmatched_directed, 3u);
}

TEST(Cube, OpenSurfaceHasPositiveVolumeButUnmatchedEdges) {
    // Remove the top-face triangle {4,5,6}. Its contribution to the volume
    // is det(v4, v5, v6) / 6 = 1/6, so V = 1 - 1/6 = 5/6 mm^3: positive for
    // a surface that is not closed. Positive volume is not a closure test.
    Mesh m = unit_cube();
    m.triangles.erase(m.triangles.begin() +
                      static_cast<std::ptrdiff_t>(kCubeTopFaceTriangle));
    ASSERT_EQ(m.triangles.size(), 11u);

    EXPECT_NEAR(signed_volume_mm3(m), 5.0 / 6.0, volume_bound_mm3(1.0));
    EXPECT_GT(signed_volume_mm3(m), 0.0);

    // The three edges bounding the hole (5->4, 6->5, 4->6) lose their
    // partners; nothing is duplicated.
    const EdgeReport edges = check_directed_edges(m);
    EXPECT_FALSE(edges.consistent());
    EXPECT_EQ(edges.duplicated_directed, 0u);
    EXPECT_EQ(edges.unmatched_directed, 3u);
}

// ===========================================================================
// Rigid-motion invariance (SPEC §2: p' = R p + t, det R = +1)
// ===========================================================================

namespace {

// Verifies that moving `ref` by (R, t) preserves areas, volume, edge
// consistency and the cross-product covariance, and maps normals by R.
void expect_rigid_motion_invariants(const Mesh& ref,
                                    const std::vector<Vector3d>& ref_normals,
                                    double ref_total_area_mm2,
                                    double ref_volume_mm3) {
    const Matrix3d R = motion_rotation();
    const Vector3d t = motion_translation_mm();
    const Mesh moved = transformed(ref, R, t);
    ASSERT_EQ(ref.triangles.size(), ref_normals.size());

    const double normal_bound =
        dimensionless_bound(kMotionScaleMm / kMotionMinEdgeMm);
    const double area_bound = area_bound_mm2(kMotionScaleMm);
    const double volume_bound = volume_bound_mm3(kMotionScaleMm);

    for (std::size_t i = 0; i < ref.triangles.size(); ++i) {
        const Tri& tri = ref.triangles[i];
        const Vector3d ref_cross = edge_cross_mm2(ref, tri);
        const Vector3d moved_cross = edge_cross_mm2(moved, tri);

        // Per-triangle area is unchanged.
        EXPECT_NEAR(area_mm2(moved_cross), area_mm2(ref_cross), area_bound);

        // Normal maps by R alone; translation does not enter.
        const auto n = unit_normal(moved_cross, area_bound);
        ASSERT_TRUE(n.has_value());
        EXPECT_LE(max_abs_diff(*n, R * ref_normals[i]), normal_bound);

        // Cross-product covariance for det R = +1: (R e1) x (R e2) =
        // R (e1 x e2). Evaluated on the unmoved edges, so no translation.
        const Vector3d e1 = ref.vertices_mm[tri[1]] - ref.vertices_mm[tri[0]];
        const Vector3d e2 = ref.vertices_mm[tri[2]] - ref.vertices_mm[tri[0]];
        EXPECT_LE(max_abs_diff((R * e1).cross(R * e2), R * ref_cross),
                  area_bound_mm2(2.0));
    }

    EXPECT_NEAR(total_area_mm2(moved), ref_total_area_mm2, area_bound);
    EXPECT_NEAR(signed_volume_mm3(moved), ref_volume_mm3, volume_bound);
    EXPECT_LE(area_weighted_normal_sum_mm2(moved).cwiseAbs().maxCoeff(),
              area_bound);

    const EdgeReport before = check_directed_edges(ref);
    const EdgeReport after = check_directed_edges(moved);
    EXPECT_EQ(after.directed_edges, before.directed_edges);
    EXPECT_EQ(after.duplicated_directed, before.duplicated_directed);
    EXPECT_EQ(after.unmatched_directed, before.unmatched_directed);
}

}  // namespace

TEST(RigidMotion, FixtureRotationIsProper) {
    // Precondition for the tests below: R is orthonormal with det R = +1,
    // within the bounds of SPEC §15.1.
    const Matrix3d R = motion_rotation();
    const Matrix3d residual = R.transpose() * R - Matrix3d::Identity();
    EXPECT_LE(residual.cwiseAbs().maxCoeff(), dimensionless_bound());
    EXPECT_LE(std::abs(R.determinant() - 1.0), dimensionless_bound());
}

TEST(RigidMotion, CubeInvariants) {
    expect_rigid_motion_invariants(unit_cube(), unit_cube_outward_normals(),
                                   6.0, 1.0);
}

TEST(RigidMotion, TetrahedronInvariants) {
    expect_rigid_motion_invariants(corner_tetrahedron(),
                                   corner_tetrahedron_outward_normals(),
                                   1.5 + std::sqrt(3.0) / 2.0, 1.0 / 6.0);
}

TEST(RigidMotion, ReflectionIsNotARigidMotionAndInvertsOrientation) {
    // M = diag(1, 1, -1) has det M = -1. Areas are preserved, but the
    // computed signed volume changes sign and every computed normal points
    // inward: this is why SPEC §2 requires det R = +1. Integer fixture
    // coordinates, s = 1 mm.
    const Matrix3d M = Eigen::DiagonalMatrix<double, 3>(1.0, 1.0, -1.0);
    ASSERT_NEAR(M.determinant(), -1.0, dimensionless_bound());

    const Mesh m = transformed(unit_cube(), M, Vector3d::Zero());
    const auto outward = unit_cube_outward_normals();

    EXPECT_NEAR(total_area_mm2(m), 6.0, area_bound_mm2(1.0));
    EXPECT_NEAR(signed_volume_mm3(m), -1.0, volume_bound_mm3(1.0));
    for (std::size_t i = 0; i < m.triangles.size(); ++i) {
        const auto n =
            unit_normal(edge_cross_mm2(m, m.triangles[i]), area_bound_mm2(1.0));
        ASSERT_TRUE(n.has_value());
        // The reflected true outward normal is M * n; the computed normal
        // is its negative.
        EXPECT_LE(max_abs_diff(*n, -(M * outward[i])), dimensionless_bound());
    }
    // Index order is unchanged, so the mesh is still edge-consistent.
    EXPECT_TRUE(check_directed_edges(m).consistent());
}
