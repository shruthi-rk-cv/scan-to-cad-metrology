#ifndef SCAN_TO_CAD_TESTS_INSPECTION_INSPECTION_FIXTURE_HPP
#define SCAN_TO_CAD_TESTS_INSPECTION_INSPECTION_FIXTURE_HPP

// Fixtures for the inspection tests (SPEC §9.3-§9.5, §11): the production
// measurement and classification chain on the 8 mm cube of report_fixture.hpp
// with dyadic query points, so that distances are exact in double (the
// distance of a point above a face interior is the exact coordinate
// difference). No RNG is used here. Manufacturing limits, cluster radii and
// support radii are defined by the individual tests only (SPEC §12).

#include <optional>
#include <utility>
#include <vector>

#include "inspection/inspection_verdict.hpp"
#include "../report/report_fixture.hpp"

namespace inspection_test {

using cad_test::Vector3d;
using namespace scan_to_cad;
using report_test::Measured;

inline ToleranceBand band(double t_minus, double t_plus) {
    ToleranceBand b;
    EXPECT_TRUE(ToleranceBand::create(t_minus, t_plus, b).is_ok());
    return b;
}

inline InspectionRegion box(const Vector3d& lo, const Vector3d& hi) {
    InspectionRegion r;
    EXPECT_TRUE(InspectionRegion::create(lo, hi, r).is_ok());
    return r;
}

// Cube with the two bottom triangles removed: open, so the mode is
// UnsignedFallback (SPEC §7).
inline TriangleMesh open_cube8() {
    std::vector<TriangleMesh::Triangle> t = cad_test::cube_triangles();
    t.erase(t.begin(), t.begin() + 2);
    return cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 8.0), t);
}

// Non-copyable: InspectionInputs refer to the members.
struct Pipeline {
    Measured m;
    ToleranceBand band_;
    ToleranceClassificationResult cls;

    Pipeline(const TriangleMesh& mesh, std::vector<Vector3d> scan, const ToleranceBand& b,
        const RigidTransform& T = RigidTransform())
        : m(report_test::measure(mesh, std::move(scan), T)), band_(b) {
        EXPECT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band_, cls).is_ok());
    }
    Pipeline(const Pipeline&) = delete;
    Pipeline& operator=(const Pipeline&) = delete;

    InspectionInputs inputs(const DefectGroupingParameters& grouping,
                            const CoverageParameters& coverage,
                            std::optional<InspectionRegion> region = std::nullopt) const {
        return InspectionInputs{m.mesh, m.u, m.g, m.decision, band_, cls,
                                region, grouping, coverage};
    }
    InspectionPopulation population(
        std::optional<InspectionRegion> region = std::nullopt) const {
        InspectionPopulation p;
        EXPECT_TRUE(classify_inspection_population(m.u, cls, region, p).is_ok());
        return p;
    }
};

inline DefectGroupingParameters grouping(double radius_mm, std::size_t min_points) {
    return DefectGroupingParameters{radius_mm, min_points};
}

inline CoverageParameters coverage_params(std::size_t samples, std::uint64_t seed,
                                          double radius_mm, std::size_t min_points,
                                          double min_fraction) {
    return CoverageParameters{samples, seed, radius_mm, min_points, min_fraction};
}

// Everything supported whenever any valid measurement exists (radius larger
// than the cube diagonal, about 13.86 mm).
inline CoverageParameters generous_coverage() {
    return coverage_params(100, 11, 20.0, 1, 0.5);
}

// 9 x 9 grid on the plane z, x and y = 0..8 (1 mm spacing).
inline std::vector<Vector3d> top_grid(double z) {
    std::vector<Vector3d> p;
    for (int x = 0; x <= 8; ++x)
        for (int y = 0; y <= 8; ++y) p.emplace_back(x, y, z);
    return p;
}

}  // namespace inspection_test

#endif  // SCAN_TO_CAD_TESTS_INSPECTION_INSPECTION_FIXTURE_HPP
