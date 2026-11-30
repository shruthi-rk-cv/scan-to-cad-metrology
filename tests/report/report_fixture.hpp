#ifndef SCAN_TO_CAD_TESTS_REPORT_REPORT_FIXTURE_HPP
#define SCAN_TO_CAD_TESTS_REPORT_REPORT_FIXTURE_HPP

// Measured fixtures for the report tests: the production measurement chain
// run on an 8 mm cube with integer or dyadic query points, so that distances
// are exact in double up to one square root (SPEC §14: no RNG).

#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "report/deviation_export.hpp"
#include "../cad/test_fixtures.hpp"

namespace report_test {

using cad_test::Vector3d;
using namespace scan_to_cad;

struct Measured {
    TriangleMesh mesh;
    PointCloud scan;
    RigidTransform T;
    UnsignedDeviationResult u;
    SignedDeviationResult g;
    DeviationModeDecision decision;

    DeviationExportInput input() const {
        return DeviationExportInput{scan, T, mesh, u, g, decision, PointSource::Synthetic};
    }
};

inline TriangleMesh cube8() {
    return cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 8.0),
                               cad_test::cube_triangles());
}

// `scan_points` are in the scan frame; they are aligned with `T`.
inline Measured measure(const TriangleMesh& mesh, std::vector<Vector3d> scan_points,
                        const RigidTransform& T = RigidTransform()) {
    Measured m;
    m.mesh = mesh;
    m.T = T;
    EXPECT_TRUE(PointCloud::from_points(std::move(scan_points), m.scan).is_ok());
    MeshValidationReport report;
    EXPECT_TRUE(validate_mesh(m.mesh, report).is_ok());
    MeshDistanceIndex index;
    MeshDistanceOutcome mo;
    EXPECT_TRUE(MeshDistanceIndex::build(m.mesh, 1, index, mo).is_ok());
    MeshPseudonormals pn;
    (void)MeshPseudonormals::build(m.mesh, report, pn);  // unbuilt when ineligible
    EXPECT_TRUE(select_deviation_mode(report, m.mesh, index, pn, m.decision).is_ok());
    DeviationOutcome uo;
    EXPECT_TRUE(compute_unsigned_deviation(m.scan, m.T, m.mesh, index, m.u, uo).is_ok());
    SignedOutcome so;
    EXPECT_TRUE(compute_signed_deviation(m.u, m.mesh, pn, m.decision, m.g, so).is_ok());
    return m;
}

// Eight scan points of the 8 mm cube (T = identity):
//  0 (4,2,10)        outside, +2 (off the face diagonal: closest feature is FACE)
//  1 (4,4,-3)        outside, +3
//  2 (4,4,6)         inside,  -2
//  3 NaN             non-finite
//  4 (1e39,0,0)      finite, not representable in Float32: query failed
//  5 (4,4,8)         exactly on the surface: OnSurface, 0
//  6 (4,4,8+2^-20)   inside the Float32 ambiguity band: Ambiguous
//  7 (-0.5,4,4)      outside, +0.5
inline std::vector<Vector3d> mixed_points() {
    return {Vector3d(4, 2, 10), Vector3d(4, 4, -3), Vector3d(4, 4, 6),
            Vector3d(std::nan(""), 0, 0), Vector3d(1e39, 0, 0), Vector3d(4, 4, 8),
            Vector3d(4, 4, 8.0 + std::ldexp(1.0, -20)), Vector3d(-0.5, 4, 4)};
}

}  // namespace report_test

#endif  // SCAN_TO_CAD_TESTS_REPORT_REPORT_FIXTURE_HPP
