// Tests for inspection/surface_coverage.hpp (SPEC §9.4, §11.1, §14).
//
// The reference samples come from the deterministic sample_surface() with a
// fixed seed. Expected supported counts are computed in the test by brute
// force from the same samples and the closest correspondences (plain double
// loops, the formula dx*dx + dy*dy + dz*dz <= r*r), so the comparison is an
// exact integer equality (observed residual 0; no safety factor applies).
// Manufacturing limits, support radii and cluster radii are fixture values
// defined here only (SPEC §12). No std::random_device.

#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "cad/surface_sampling.hpp"
#include "inspection_fixture.hpp"

namespace {

using namespace inspection_test;
using report_test::cube8;

constexpr std::size_t kSamples = 200;
constexpr std::uint64_t kSeed = 7;

struct Expected {
    std::size_t in_roi = 0;
    std::size_t supported = 0;
};

// Independent reference: brute-force support of the same samples.
Expected expected(const Pipeline& run, const std::optional<InspectionRegion>& roi, double radius,
                  std::size_t min_support) {
    SurfaceSamples s;
    EXPECT_TRUE(sample_surface(run.m.mesh, kSamples, kSeed, s).is_ok());
    const InspectionPopulation pop = run.population(roi);
    Expected e;
    for (std::size_t i = 0; i < s.points.size(); ++i) {
        const Vector3d q = s.points.point_mm(i);
        if (roi && !roi->contains(q)) continue;
        ++e.in_roi;
        std::size_t count = 0;
        for (std::size_t k = 0; k < run.m.u.points.size(); ++k) {
            if (pop.dispositions[k] != PointDisposition::Evaluated || !run.m.u.points[k].is_valid())
                continue;
            const Vector3d c = run.m.u.points[k].measurement->closest_cad_mm;
            const double dx = c.x() - q.x(), dy = c.y() - q.y(), dz = c.z() - q.z();
            if (dx * dx + dy * dy + dz * dz <= radius * radius) ++count;
        }
        if (count >= min_support) ++e.supported;
    }
    return e;
}

CoverageResult estimate(const Pipeline& run, const CoverageParameters& p,
                        const std::optional<InspectionRegion>& roi = std::nullopt) {
    CoverageResult c;
    const InspectionPopulation pop = run.population(roi);
    const Status st = estimate_surface_coverage(run.m.mesh, run.m.u, pop, roi, p, c);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return c;
}

TEST(SurfaceCoverageTest, CompleteObservationWhenEverySampleHasSupport) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const CoverageResult c = estimate(run, coverage_params(kSamples, kSeed, 20.0, 1, 1.0));
    EXPECT_EQ(c.samples_in_roi, kSamples);
    EXPECT_EQ(c.supported_samples, kSamples);
    EXPECT_EQ(c.coverage_fraction, 1.0);
    EXPECT_EQ(c.status, CoverageStatus::Sufficient);
    EXPECT_TRUE(c.unobserved.empty());
    EXPECT_EQ(c.support_points, 81u);
}

TEST(SurfaceCoverageTest, PartialObservationMatchesBruteForceAndListsUnobservedSamples) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const CoverageParameters p = coverage_params(kSamples, kSeed, 1.0, 1, 0.1);
    const CoverageResult c = estimate(run, p);
    const Expected e = expected(run, std::nullopt, 1.0, 1);
    EXPECT_EQ(c.samples_in_roi, e.in_roi);
    EXPECT_EQ(c.supported_samples, e.supported);
    EXPECT_GT(c.supported_samples, 0u);
    EXPECT_LT(c.supported_samples, c.samples_in_roi);
    EXPECT_EQ(c.unobserved.size(), c.samples_in_roi - c.supported_samples);
    for (const UnobservedSample& u : c.unobserved) {
        EXPECT_LT(u.support_count, p.min_support_points);
        EXPECT_LT(u.face, run.m.mesh.triangle_count());
    }
    // Deterministic: a second call returns the same result.
    const CoverageResult again = estimate(run, p);
    EXPECT_EQ(again.supported_samples, c.supported_samples);
    ASSERT_EQ(again.unobserved.size(), c.unobserved.size());
    for (std::size_t i = 0; i < c.unobserved.size(); ++i) {
        EXPECT_EQ(again.unobserved[i].sample_index, c.unobserved[i].sample_index);
    }
}

TEST(SurfaceCoverageTest, SupportCountAndFractionThresholdsAreInclusive) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    // Minimum support points: use the brute-force count for N = 2 as reference.
    const Expected e2 = expected(run, std::nullopt, 1.0, 2);
    EXPECT_EQ(estimate(run, coverage_params(kSamples, kSeed, 1.0, 2, 0.1)).supported_samples,
              e2.supported);
    const Expected e1 = expected(run, std::nullopt, 1.0, 1);
    ASSERT_LT(e2.supported, e1.supported);  // the boundary N = 1 vs 2 matters on this fixture
    // Fraction boundary: min == coverage is sufficient, the next double up is not.
    const double f = static_cast<double>(e1.supported) / static_cast<double>(e1.in_roi);
    EXPECT_EQ(estimate(run, coverage_params(kSamples, kSeed, 1.0, 1, f)).status,
              CoverageStatus::Sufficient);
    EXPECT_EQ(estimate(run, coverage_params(kSamples, kSeed, 1.0, 1, std::nextafter(f, 2.0))).status,
              CoverageStatus::BelowMinimum);
}

TEST(SurfaceCoverageTest, SupportRadiusBoundaryIsInclusive) {
    // One support point at (4,4,8); samples at distance exactly r are counted
    // (checked through the brute-force reference with the same inclusive rule).
    Pipeline run(cube8(), {Vector3d(4, 4, 8)}, band(1.0, 1.0));
    for (const double r : {1.0, 2.0, 4.0, std::nextafter(4.0, 0.0), std::nextafter(4.0, 5.0)}) {
        const CoverageResult c = estimate(run, coverage_params(kSamples, kSeed, r, 1, 0.01),
                                          std::nullopt);
        EXPECT_EQ(c.supported_samples, expected(run, std::nullopt, r, 1).supported) << r;
    }
}

TEST(SurfaceCoverageTest, DefectiveButObservedSurfaceIsObserved) {
    Pipeline good(cube8(), top_grid(8.0), band(1.0, 1.0));
    Pipeline bad(cube8(), top_grid(11.0), band(1.0, 1.0));  // every point +3 mm: all out of tolerance
    ASSERT_EQ(bad.cls.ledger.out_of_tolerance, 81u);
    const CoverageParameters p = coverage_params(kSamples, kSeed, 1.0, 1, 0.1);
    const CoverageResult cg = estimate(good, p);
    const CoverageResult cb = estimate(bad, p);
    EXPECT_EQ(cb.supported_samples, cg.supported_samples);  // tolerance is irrelevant
    EXPECT_EQ(cb.support_points, 81u);
}

TEST(SurfaceCoverageTest, MissingObservationsAreUnobservedNotDefects) {
    // Remove a 3 x 3 patch from the top grid: its samples are unobserved, and
    // no defect region or out-of-tolerance point arises from the gap.
    std::vector<Vector3d> pts;
    for (const Vector3d& p : top_grid(8.0)) {
        if (p.x() >= 3 && p.x() <= 5 && p.y() >= 3 && p.y() <= 5) continue;
        pts.push_back(p);
    }
    Pipeline run(cube8(), pts, band(1.0, 1.0));
    const CoverageResult c = estimate(run, coverage_params(kSamples, kSeed, 1.0, 1, 0.1));
    EXPECT_EQ(c.supported_samples, expected(run, std::nullopt, 1.0, 1).supported);
    EXPECT_FALSE(c.unobserved.empty());
    EXPECT_EQ(run.cls.ledger.out_of_tolerance, 0u);
    EXPECT_EQ(run.population().ledger.out_of_tolerance, 0u);
}

TEST(SurfaceCoverageTest, RoiRestrictsReferenceSamples) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionRegion roi = box(Vector3d(0, 0, 7), Vector3d(8, 8, 9));  // top face band
    const CoverageParameters p = coverage_params(kSamples, kSeed, 1.0, 1, 0.1);
    const CoverageResult c = estimate(run, p, roi);
    const Expected e = expected(run, roi, 1.0, 1);
    EXPECT_EQ(c.samples_in_roi, e.in_roi);
    EXPECT_EQ(c.supported_samples, e.supported);
    EXPECT_LT(c.samples_in_roi, kSamples);
    EXPECT_GT(c.samples_in_roi, 0u);
}

TEST(SurfaceCoverageTest, EmptyRequiredSurfaceIsUndefinedAndInsufficient) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionRegion far = box(Vector3d(100, 100, 100), Vector3d(101, 101, 101));
    const CoverageResult c = estimate(run, generous_coverage(), far);
    EXPECT_EQ(c.samples_in_roi, 0u);
    EXPECT_FALSE(c.coverage_fraction.has_value());
    EXPECT_EQ(c.status, CoverageStatus::EmptyRequiredSurface);
    EXPECT_FALSE(c.sufficient());
}

TEST(SurfaceCoverageTest, NoValidMeasurementsOrEmptyPopulationIsInsufficient) {
    const double nan = std::nan("");
    Pipeline all_invalid(cube8(), {Vector3d(1e39, 0, 0), Vector3d(nan, 0, 0)}, band(1.0, 1.0));
    const CoverageResult c = estimate(all_invalid, generous_coverage());
    EXPECT_EQ(c.status, CoverageStatus::NoValidMeasurements);
    EXPECT_EQ(c.support_points, 0u);
    EXPECT_EQ(c.coverage_fraction, 0.0);
    EXPECT_EQ(c.unobserved.size(), c.samples_in_roi);
    EXPECT_FALSE(c.sufficient());
    // Valid measurements that all fall outside the ROI: empty evaluated population.
    Pipeline run(cube8(), {Vector3d(4, 4, 8)}, band(1.0, 1.0));
    const InspectionRegion roi = box(Vector3d(0, 0, 0), Vector3d(1, 1, 1));  // excludes (4,4,8)
    const CoverageResult e = estimate(run, generous_coverage(), roi);
    EXPECT_EQ(run.population(roi).ledger.evaluated, 0u);
    EXPECT_FALSE(e.sufficient());
    EXPECT_EQ(e.support_points, 0u);
}

TEST(SurfaceCoverageTest, RejectsInvalidParametersAndWrongMesh) {
    Pipeline run(cube8(), top_grid(8.0), band(1.0, 1.0));
    const InspectionPopulation pop = run.population();
    CoverageResult keep;
    keep.supported_samples = 99;
    const double inf = std::numeric_limits<double>::infinity();
    const CoverageParameters bad[] = {
        coverage_params(0, kSeed, 1.0, 1, 0.5),   coverage_params(10, kSeed, 0.0, 1, 0.5),
        coverage_params(10, kSeed, -1.0, 1, 0.5), coverage_params(10, kSeed, inf, 1, 0.5),
        coverage_params(10, kSeed, 1.0, 0, 0.5),  coverage_params(10, kSeed, 1.0, 1, 0.0),
        coverage_params(10, kSeed, 1.0, 1, 1.5),  coverage_params(10, kSeed, 1.0, 1, std::nan(""))};
    for (const auto& p : bad) {
        CoverageResult c = keep;
        EXPECT_FALSE(estimate_surface_coverage(run.m.mesh, run.m.u, pop, std::nullopt, p, c).is_ok());
        EXPECT_EQ(c.supported_samples, 99u);
    }
    // Different geometry with the same triangle count.
    const TriangleMesh other = cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 9.0),
                                                   cad_test::cube_triangles());
    CoverageResult c = keep;
    EXPECT_FALSE(estimate_surface_coverage(other, run.m.u, pop, std::nullopt, generous_coverage(), c).is_ok());
    EXPECT_EQ(c.supported_samples, 99u);
}

}  // namespace
