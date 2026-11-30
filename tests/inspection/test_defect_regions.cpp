// Tests for inspection/defect_regions.hpp (SPEC §9.3, §11.1).
//
// Fixtures: the 8 mm cube with query points above the top face (z = 8) or
// inside the cube below it. Distances to the face interior are exact
// coordinate differences and the closest CAD correspondence of (x, y, z) is
// (x, y, 8), so adjacency, radius boundaries and descriptors are exact
// (observed residual 0; no safety factor applies). The band is symmetric with
// t = 1 unless stated. No RNG.

#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "inspection_fixture.hpp"

namespace {

using namespace inspection_test;
using report_test::cube8;

constexpr double kInf = std::numeric_limits<double>::infinity();

DefectRegionAnalysis group(const Pipeline& run, const DefectGroupingParameters& g,
                           std::optional<InspectionRegion> roi = std::nullopt) {
    DefectRegionAnalysis a;
    const InspectionPopulation p = run.population(roi);
    EXPECT_TRUE(group_defect_regions(run.m.u, run.m.g, run.cls, p, g, a).is_ok());
    return a;
}

TEST(DefectRegionsTest, NoOutOfToleranceGivesNoRegions) {
    Pipeline run(cube8(), {Vector3d(4, 4, 8), Vector3d(4, 4, 8.5)}, band(1.0, 1.0));
    const DefectRegionAnalysis a = group(run, grouping(1.0, 1));
    EXPECT_TRUE(a.regions.empty());
    EXPECT_EQ(a.candidate_points, 0u);
    EXPECT_EQ(a.unsupported_points(), 0u);
}

TEST(DefectRegionsTest, IsolatedExceedanceIsRetainedAndKeepsItsClassification) {
    Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(1, 1, 8)}, band(1.0, 1.0));
    const DefectRegionAnalysis a = group(run, grouping(1.0, 2));
    EXPECT_TRUE(a.regions.empty());
    EXPECT_EQ(a.candidate_points, 1u);
    EXPECT_EQ(a.isolated_point_indices, (std::vector<std::size_t>{0}));
    EXPECT_TRUE(a.undersupported_point_indices.empty());
    // The classification is untouched: still out of tolerance.
    EXPECT_EQ(run.cls.points[0].state, ToleranceState::OutOfTolerance);
    EXPECT_EQ(run.cls.ledger.out_of_tolerance, 1u);
}

TEST(DefectRegionsTest, OneConnectedRegionDescriptors) {
    // Chain with 0.5 mm spacing, +2 deviations: one region at r = 0.5.
    Pipeline run(cube8(), {Vector3d(3.5, 4, 10), Vector3d(4, 4, 11), Vector3d(4.5, 4, 10)},
            band(1.0, 1.0));
    const DefectRegionAnalysis a = group(run, grouping(0.5, 3));
    ASSERT_EQ(a.regions.size(), 1u);
    const DefectRegion& r = a.regions[0];
    EXPECT_EQ(r.region_id, 0u);
    EXPECT_EQ(r.point_indices, (std::vector<std::size_t>{0, 1, 2}));
    EXPECT_EQ(r.point_count, 3u);
    EXPECT_EQ(r.centroid_cad_mm, Vector3d(4, 4, 8));
    EXPECT_EQ(r.bbox_min_cad_mm, Vector3d(3.5, 4, 8));
    EXPECT_EQ(r.bbox_max_cad_mm, Vector3d(4.5, 4, 8));
    EXPECT_EQ(r.peak_abs_deviation_mm, 3.0);
    EXPECT_EQ(r.peak_point_index, 1u);
    EXPECT_EQ(r.mean_abs_deviation_mm, (2.0 + 3.0 + 2.0) / 3.0);
    EXPECT_EQ(r.n_sign_determined, 3u);
    EXPECT_EQ(r.n_positive, 3u);
    EXPECT_EQ(r.max_signed_mm, 3.0);
    EXPECT_EQ(r.min_signed_mm, 2.0);
    EXPECT_EQ(r.direction, RegionDirection::Positive);
    EXPECT_EQ(a.points_in_regions, 3u);
    EXPECT_EQ(a.candidate_points, a.points_in_regions + a.unsupported_points());
}

TEST(DefectRegionsTest, SeparatedRegionsGetIdentifiersByMinimumMemberIndex) {
    // Scan order interleaves the two groups; group B owns the smaller index.
    Pipeline run(cube8(), {Vector3d(6, 6, 10), Vector3d(1, 1, 10), Vector3d(6, 7, 10),
                      Vector3d(1, 2, 10), Vector3d(4, 1, 10)},
            band(1.0, 1.0));
    const DefectRegionAnalysis a = group(run, grouping(1.0, 2));
    ASSERT_EQ(a.regions.size(), 2u);
    EXPECT_EQ(a.regions[0].region_id, 0u);
    EXPECT_EQ(a.regions[0].point_indices, (std::vector<std::size_t>{0, 2}));
    EXPECT_EQ(a.regions[1].region_id, 1u);
    EXPECT_EQ(a.regions[1].point_indices, (std::vector<std::size_t>{1, 3}));
    EXPECT_EQ(a.isolated_point_indices, (std::vector<std::size_t>{4}));
    EXPECT_EQ(a.candidate_components, 3u);
}

TEST(DefectRegionsTest, ExactRadiusBoundaryIsInclusive) {
    const double x_in = std::nextafter(4.5, 4.0);   // distance just below 0.5
    const double x_out = std::nextafter(4.5, 5.0);  // distance just above 0.5
    struct Case { double x; std::size_t components; };
    const Case cases[] = {{4.5, 1}, {x_in, 1}, {x_out, 2}};
    for (const Case& c : cases) {
        Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(c.x, 4, 10)}, band(1.0, 1.0));
        const DefectRegionAnalysis a = group(run, grouping(0.5, 1));
        EXPECT_EQ(a.candidate_components, c.components) << c.x;
    }
}

TEST(DefectRegionsTest, ExactMinimumSupportBoundaryIsInclusive) {
    Pipeline run(cube8(), {Vector3d(3.5, 4, 10), Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)},
            band(1.0, 1.0));
    EXPECT_EQ(group(run, grouping(0.5, 3)).regions.size(), 1u);
    const DefectRegionAnalysis a = group(run, grouping(0.5, 4));
    EXPECT_TRUE(a.regions.empty());
    EXPECT_EQ(a.undersupported_point_indices, (std::vector<std::size_t>{0, 1, 2}));
    EXPECT_TRUE(a.isolated_point_indices.empty());
    // With min_region_points = 1 every exceedance is a region.
    EXPECT_EQ(group(run, grouping(0.1, 1)).regions.size(), 3u);
}

TEST(DefectRegionsTest, MembershipDoesNotDependOnNeighbourEnumerationOrder) {
    // The same scan indices and CAD geometry reached through a rigid scan-to-CAD
    // transform (a 90 degree rotation about z) give different backend search
    // coordinates and so a different enumeration order; the regions agree.
    const std::vector<Vector3d> cad = {Vector3d(6, 6, 10), Vector3d(1, 1, 10), Vector3d(6, 7, 10),
                                       Vector3d(1, 2, 10), Vector3d(2, 1, 10), Vector3d(7, 6, 10)};
    Eigen::Matrix3d R;
    R << 0, -1, 0, 1, 0, 0, 0, 0, 1;
    RigidTransform T;
    ASSERT_TRUE(RigidTransform::from_rotation_translation(R, Vector3d::Zero(), 1e-12, T).is_ok());
    std::vector<Vector3d> scan;
    for (const Vector3d& p : cad) scan.push_back(R.transpose() * p);
    Pipeline direct(cube8(), cad, band(1.0, 1.0));
    Pipeline rotated(cube8(), scan, band(1.0, 1.0), T);
    const DefectRegionAnalysis a = group(direct, grouping(1.0, 2));
    const DefectRegionAnalysis b = group(rotated, grouping(1.0, 2));
    ASSERT_EQ(a.regions.size(), b.regions.size());
    ASSERT_EQ(a.regions.size(), 2u);
    for (std::size_t i = 0; i < a.regions.size(); ++i) {
        EXPECT_EQ(a.regions[i].region_id, b.regions[i].region_id);
        EXPECT_EQ(a.regions[i].point_indices, b.regions[i].point_indices);
    }
    EXPECT_EQ(a.regions[0].point_indices, (std::vector<std::size_t>{0, 2, 5}));
}

TEST(DefectRegionsTest, SignedDescriptorsWithMixedDeterminedAndAmbiguousSigns) {
    // t = 0: any nonzero magnitude is out of tolerance, including the point
    // inside the Float32 ambiguity band (sign Ambiguous, classified by magnitude).
    Pipeline run(cube8(), {Vector3d(4, 4, 10),                       // +2 determined
                      Vector3d(4.5, 4, 6),                      // -2 determined
                      Vector3d(5, 4, 8.0 + std::ldexp(1.0, -20))},  // ambiguous
            band(0.0, 0.0));
    ASSERT_EQ(run.m.decision.mode, DeviationMode::Signed);
    const DefectRegionAnalysis a = group(run, grouping(0.5, 3));
    ASSERT_EQ(a.regions.size(), 1u);
    const DefectRegion& r = a.regions[0];
    EXPECT_EQ(r.n_sign_determined, 2u);
    EXPECT_EQ(r.n_sign_ambiguous, 1u);
    EXPECT_EQ(r.n_sign_not_attempted, 0u);
    EXPECT_EQ(r.n_positive, 1u);
    EXPECT_EQ(r.n_negative, 1u);
    EXPECT_EQ(r.max_signed_mm, 2.0);
    EXPECT_EQ(r.min_signed_mm, -2.0);
    EXPECT_EQ(r.direction, RegionDirection::Mixed);
}

TEST(DefectRegionsTest, DirectionUsesDeterminedMembersOnlyAndKeepsUnknownCounts) {
    Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 8.0 + std::ldexp(1.0, -20))},
            band(0.0, 0.0));
    const DefectRegionAnalysis a = group(run, grouping(0.5, 2));
    ASSERT_EQ(a.regions.size(), 1u);
    EXPECT_EQ(a.regions[0].direction, RegionDirection::Positive);  // determined member only
    EXPECT_EQ(a.regions[0].n_sign_ambiguous, 1u);                  // not implied positive
    // An all-ambiguous region has no direction and no signed extrema.
    Pipeline amb(cube8(), {Vector3d(4, 4, 8.0 + std::ldexp(1.0, -20)),
                      Vector3d(4.5, 4, 8.0 + std::ldexp(1.0, -20))},
            band(0.0, 0.0));
    const DefectRegionAnalysis b = group(amb, grouping(0.5, 2));
    ASSERT_EQ(b.regions.size(), 1u);
    EXPECT_EQ(b.regions[0].direction, RegionDirection::Undetermined);
    EXPECT_FALSE(b.regions[0].max_signed_mm.has_value());
    EXPECT_FALSE(b.regions[0].min_signed_mm.has_value());
}

TEST(DefectRegionsTest, UnsignedFallbackRegionHasUndeterminedDirection) {
    Pipeline run(open_cube8(), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}, band(1.0, 1.0));
    ASSERT_EQ(run.m.decision.mode, DeviationMode::UnsignedFallback);
    const DefectRegionAnalysis a = group(run, grouping(0.5, 2));
    ASSERT_EQ(a.regions.size(), 1u);
    EXPECT_EQ(a.regions[0].direction, RegionDirection::Undetermined);
    EXPECT_EQ(a.regions[0].n_sign_not_attempted, 2u);
    EXPECT_EQ(a.regions[0].n_sign_determined, 0u);
    EXPECT_EQ(a.regions[0].peak_abs_deviation_mm, 2.0);
}

TEST(DefectRegionsTest, EqualPeakResolvesToSmallestScanIndex) {
    Pipeline run(cube8(), {Vector3d(4, 4, 9.5), Vector3d(4.5, 4, 10), Vector3d(4, 4.5, 10),
                      Vector3d(4.5, 4.5, 10)},
            band(0.25, 0.25));
    const DefectRegionAnalysis a = group(run, grouping(0.5, 4));
    ASSERT_EQ(a.regions.size(), 1u);
    EXPECT_EQ(a.regions[0].peak_abs_deviation_mm, 2.0);
    EXPECT_EQ(a.regions[0].peak_point_index, 1u);
}

TEST(DefectRegionsTest, OnlyEvaluatedCandidatesAreGroupedAndRoiPointsAreAccounted) {
    // Candidate 0 projects outside the ROI (x > 4); candidates 1 and 2 inside.
    const InspectionRegion roi = box(Vector3d(0, 0, 0), Vector3d(4, 8, 8));
    Pipeline run(cube8(), {Vector3d(6, 4, 10), Vector3d(3, 4, 10), Vector3d(3.5, 4, 10)},
            band(1.0, 1.0));
    const DefectRegionAnalysis a = group(run, grouping(1.0, 2), roi);
    ASSERT_EQ(a.regions.size(), 1u);
    EXPECT_EQ(a.regions[0].point_indices, (std::vector<std::size_t>{1, 2}));
    EXPECT_EQ(a.candidate_points, 2u);
}

TEST(DefectRegionsTest, RejectsInvalidParametersAndInconsistentInputs) {
    Pipeline run(cube8(), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}, band(1.0, 1.0));
    const InspectionPopulation p = run.population();
    DefectRegionAnalysis keep;
    keep.candidate_points = 77;
    const DefectGroupingParameters bad[] = {grouping(0.0, 1), grouping(-1.0, 1), grouping(kInf, 1),
                                            grouping(std::nan(""), 1), grouping(1.0, 0)};
    for (const auto& g : bad) {
        DefectRegionAnalysis a = keep;
        EXPECT_FALSE(group_defect_regions(run.m.u, run.m.g, run.cls, p, g, a).is_ok());
        EXPECT_EQ(a.candidate_points, 77u);
    }
    // A population from different measurements (different candidate count).
    Pipeline other(cube8(), {Vector3d(4, 4, 8), Vector3d(4.5, 4, 8)}, band(1.0, 1.0));
    DefectRegionAnalysis a = keep;
    EXPECT_FALSE(group_defect_regions(run.m.u, run.m.g, run.cls, other.population(),
                                      grouping(1.0, 1), a).is_ok());
    // A different mesh with the same triangle count.
    Pipeline shifted(cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 9.0),
                                    cad_test::cube_triangles()),
                {Vector3d(4, 4, 11), Vector3d(4.5, 4, 11)}, band(1.0, 1.0));
    EXPECT_FALSE(group_defect_regions(run.m.u, run.m.g, shifted.cls, p, grouping(1.0, 1), a).is_ok());
    EXPECT_EQ(a.candidate_points, 77u);
}

}  // namespace
