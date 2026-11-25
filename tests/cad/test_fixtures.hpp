#ifndef SCAN_TO_CAD_TESTS_CAD_TEST_FIXTURES_HPP
#define SCAN_TO_CAD_TESTS_CAD_TEST_FIXTURES_HPP

// Literal fixtures shared by the cad tests (SPEC §14: no RNG, no file I/O).

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include "cad/triangle_mesh.hpp"

namespace cad_test {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using scan_to_cad::TriangleMesh;
using Tri = TriangleMesh::Triangle;

// SPEC §15.1: c = 100 (default multiplier), eps = machine epsilon, s = the
// maximum coordinate magnitude of the fixture in mm.
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;
constexpr double length_bound_mm(double s) { return kC * kEps * s; }
constexpr double area_bound_mm2(double s) { return kC * kEps * s * s; }
constexpr double volume_bound_mm3(double s) { return kC * kEps * s * s * s; }
constexpr double dimensionless_bound() { return kC * kEps; }

inline TriangleMesh make_mesh(std::vector<Vector3d> v, std::vector<Tri> t) {
    TriangleMesh m;
    const auto s = TriangleMesh::from_arrays(std::move(v), std::move(t), m);
    if (!s.is_ok()) {
        throw std::runtime_error(s.message());
    }
    return m;
}

inline std::vector<Vector3d> cube_vertices(const Vector3d& offset = Vector3d::Zero(),
                                           double edge = 1.0) {
    return {offset + edge * Vector3d(0, 0, 0), offset + edge * Vector3d(1, 0, 0),
            offset + edge * Vector3d(1, 1, 0), offset + edge * Vector3d(0, 1, 0),
            offset + edge * Vector3d(0, 0, 1), offset + edge * Vector3d(1, 0, 1),
            offset + edge * Vector3d(1, 1, 1), offset + edge * Vector3d(0, 1, 1)};
}

// Outward counter-clockwise triangles of a cube on vertices 0..7; order:
// bottom, top, front(y=0), back(y=1), left(x=0), right(x=1).
inline std::vector<Tri> cube_triangles(int base = 0) {
    std::vector<Tri> t = {{0, 3, 2}, {0, 2, 1}, {4, 5, 6}, {4, 6, 7},
                          {0, 1, 5}, {0, 5, 4}, {3, 7, 6}, {3, 6, 2},
                          {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5}};
    for (Tri& tri : t) {
        for (int& i : tri) {
            i += base;
        }
    }
    return t;
}

// Analytic outward normal of each cube triangle, same order.
inline std::vector<Vector3d> cube_outward_normals() {
    return {Vector3d(0, 0, -1), Vector3d(0, 0, -1), Vector3d(0, 0, 1),
            Vector3d(0, 0, 1),  Vector3d(0, -1, 0), Vector3d(0, -1, 0),
            Vector3d(0, 1, 0),  Vector3d(0, 1, 0),  Vector3d(-1, 0, 0),
            Vector3d(-1, 0, 0), Vector3d(1, 0, 0),  Vector3d(1, 0, 0)};
}

inline TriangleMesh unit_cube() {
    return make_mesh(cube_vertices(), cube_triangles());
}

// Two cubes in one mesh (second shifted by `offset`), vertices not shared.
inline TriangleMesh two_cubes(const Vector3d& offset) {
    std::vector<Vector3d> v = cube_vertices();
    const std::vector<Vector3d> w = cube_vertices(offset);
    v.insert(v.end(), w.begin(), w.end());
    std::vector<Tri> t = cube_triangles();
    const std::vector<Tri> u = cube_triangles(8);
    t.insert(t.end(), u.begin(), u.end());
    return make_mesh(std::move(v), std::move(t));
}

// Corner tetrahedron O, X, Y, Z at the unit axis points; outward.
inline TriangleMesh corner_tetrahedron() {
    return make_mesh({Vector3d(0, 0, 0), Vector3d(1, 0, 0), Vector3d(0, 1, 0),
                      Vector3d(0, 0, 1)},
                     {{1, 2, 3}, {0, 2, 1}, {0, 1, 3}, {0, 3, 2}});
}

inline std::vector<Vector3d> corner_tetrahedron_outward_normals() {
    const double r = 1.0 / std::sqrt(3.0);
    return {Vector3d(r, r, r), Vector3d(0, 0, -1), Vector3d(0, -1, 0),
            Vector3d(-1, 0, 0)};
}

inline TriangleMesh with_flipped_triangle(const TriangleMesh& m, std::size_t i) {
    std::vector<Tri> t = m.triangles();
    std::swap(t[i][1], t[i][2]);
    return make_mesh(m.vertices_mm(), std::move(t));
}

inline TriangleMesh reversed_winding(const TriangleMesh& m) {
    std::vector<Tri> t = m.triangles();
    for (Tri& tri : t) {
        std::swap(tri[1], tri[2]);
    }
    return make_mesh(m.vertices_mm(), std::move(t));
}

inline TriangleMesh without_triangle(const TriangleMesh& m, std::size_t i) {
    std::vector<Tri> t = m.triangles();
    t.erase(t.begin() + static_cast<std::ptrdiff_t>(i));
    return make_mesh(m.vertices_mm(), std::move(t));
}

// p' = R p + t (SPEC §2).
inline TriangleMesh transformed(const TriangleMesh& m, const Matrix3d& R,
                                const Vector3d& t_mm) {
    std::vector<Vector3d> v = m.vertices_mm();
    for (Vector3d& p : v) {
        p = R * p + t_mm;
    }
    return make_mesh(std::move(v), m.triangles());
}

// R = Rz * Rx from exact rational (cos, sin) pairs (3/5, 4/5) and
// (5/13, 12/13); det R = +1.
inline Matrix3d motion_rotation() {
    Matrix3d rz;
    rz << 0.6, -0.8, 0.0, 0.8, 0.6, 0.0, 0.0, 0.0, 1.0;
    Matrix3d rx;
    rx << 1.0, 0.0, 0.0, 0.0, 5.0 / 13.0, -12.0 / 13.0, 0.0, 12.0 / 13.0,
        5.0 / 13.0;
    return rz * rx;
}

inline Vector3d motion_translation_mm() { return Vector3d(10.0, -20.0, 30.0); }

}  // namespace cad_test

#endif  // SCAN_TO_CAD_TESTS_CAD_TEST_FIXTURES_HPP
