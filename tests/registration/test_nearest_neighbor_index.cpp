// Unit tests for scan_to_cad::NearestNeighborIndex (SPEC §6.10, §8.2, §15.1).
//
// Numerical bounds (SPEC §15.1)
// -----------------------------
//   epsilon = std::numeric_limits<double>::epsilon() (2.2e-16).
//   c       = 100 (SPEC §15.1 initial value; not changed here).
//   s       = maximum coordinate magnitude (mm) over the fixture (all targets
//             and all queries), computed from the fixture, not assumed.
//
//   squared distance : a squared distance is a sum of three squared
//                      coordinate differences, each difference is bounded by
//                      2 s, so d2 <= 12 s^2 and the rounding of the backend
//                      and of the independent reference are each a few eps
//                      times that. Bound used:
//                          B_d2 = c * eps * 12 s^2                     [mm^2]
//   target index     : compared with the brute-force minimiser only when the
//                      brute-force gap between the best and the second best
//                      squared distance exceeds 2 * B_d2, so that rounding in
//                      either computation cannot reorder the two candidates.
//   target point     : the returned coordinates must equal the indexed point
//                      at target_index exactly (a copy, no arithmetic).
//
// Exact fixtures
// --------------
// The integer-lattice and tie fixtures use coordinates that are multiples of
// 0.25 mm with small magnitude, so every difference, square and sum is exactly
// representable; those assertions are exact equalities, not bounded ones.
//
// Safety factor. Bounds are stated before measurement and are not tuned to
// observed values. c = 100 is the SPEC §15.1 multiplier; the factor 12 is the
// conservative constant derived above. The observed maximum |d2 difference|
// against the brute-force reference is printed as a "[residual]" line for
// review (observed value: see test output); no assertion uses it as a
// tolerance.
//
// Determinism. The random fixture uses scan_to_cad::SeededRng (std::mt19937_64,
// fixed seed). No std::random_device. No sim headers are used.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Core>

#include "adapters/nearest_neighbor_index.hpp"
#include "core/point_cloud.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"

namespace {

using Eigen::Vector3d;
using scan_to_cad::NearestNeighbor;
using scan_to_cad::NearestNeighborIndex;
using scan_to_cad::NearestNeighborOutcome;
using scan_to_cad::PointCloud;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;

using Points = std::vector<Vector3d>;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

constexpr std::uint64_t kSeed = 20240611u;  // fixed fixture seed

void report(const std::string& name, double residual, double bound) {
    std::cout << "[residual] " << name << " = " << residual << " (bound "
              << bound << ")\n";
}

PointCloud make_cloud(const Points& pts) {
    PointCloud cloud;
    const Status st = PointCloud::from_points(pts, cloud);
    EXPECT_TRUE(st.is_ok());
    return cloud;
}

// Builds an index over `pts`; fails the calling test on error.
void build_index(const Points& pts, NearestNeighborIndex& index) {
    const PointCloud cloud = make_cloud(pts);
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    const Status st = NearestNeighborIndex::build(cloud, index, outcome);
    ASSERT_TRUE(st.is_ok());
    ASSERT_EQ(outcome, NearestNeighborOutcome::Success);
    ASSERT_TRUE(index.is_built());
    ASSERT_EQ(index.size(), pts.size());
}

// 3x3x3 lattice with integer coordinates 0..2; index = 9x + 3y + z.
Points lattice_3x3x3() {
    Points pts;
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 3; ++z)
                pts.emplace_back(x, y, z);
    return pts;
}

NearestNeighbor sentinel() {
    NearestNeighbor nn;
    nn.target_index = 777;
    nn.target_point_mm = Vector3d(1.5, -2.5, 3.5);
    nn.squared_distance_mm2 = 42.0;
    return nn;
}

bool is_sentinel(const NearestNeighbor& nn) {
    const NearestNeighbor s = sentinel();
    return nn.target_index == s.target_index &&
           nn.target_point_mm == s.target_point_mm &&
           nn.squared_distance_mm2 == s.squared_distance_mm2;
}

// ---- Tests ---------------------------------------------------------------

TEST(NearestNeighborIndexTest, LatticeExactDistancesIndicesAndPoints) {
    const Points target = lattice_3x3x3();
    NearestNeighborIndex index;
    build_index(target, index);

    struct Case {
        Vector3d query;
        std::size_t expected_index;
        double expected_d2;
    };
    // d2 values are sums of exact multiples of 1/16; all exactly representable.
    const std::vector<Case> cases = {
        {Vector3d(2.0, 1.0, 0.0), 21, 0.0},          // on a lattice point
        {Vector3d(0.25, 1.75, 1.25), 7, 0.1875},     // (0,2,1): 3 * 0.0625
        {Vector3d(-3.0, 0.0, 0.0), 0, 9.0},          // outside, nearest (0,0,0)
        {Vector3d(5.0, 5.0, 5.0), 26, 27.0},         // outside, nearest (2,2,2)
    };
    for (const Case& c : cases) {
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        const Status st = index.nearest(c.query, nn, outcome);
        ASSERT_TRUE(st.is_ok());
        EXPECT_EQ(outcome, NearestNeighborOutcome::Success);
        EXPECT_EQ(nn.target_index, c.expected_index);
        EXPECT_EQ(nn.squared_distance_mm2, c.expected_d2);
        EXPECT_TRUE(nn.target_point_mm == target[c.expected_index]);
    }
}

TEST(NearestNeighborIndexTest, MatchesBruteForceOnSeededRandomFixture) {
    constexpr std::size_t kTargets = 2000;
    constexpr std::size_t kQueries = 500;
    SeededRng rng(kSeed);

    auto draw = [&rng]() {
        double v[3] = {0.0, 0.0, 0.0};
        for (double& c : v) {
            EXPECT_TRUE(rng.uniform(-100.0, 100.0, c).is_ok());
        }
        return Vector3d(v[0], v[1], v[2]);
    };
    Points target;
    target.reserve(kTargets);
    for (std::size_t i = 0; i < kTargets; ++i) target.push_back(draw());
    Points queries;
    queries.reserve(kQueries);
    for (std::size_t i = 0; i < kQueries; ++i) queries.push_back(draw());

    double s = 0.0;
    for (const Vector3d& p : target) s = std::max(s, p.cwiseAbs().maxCoeff());
    for (const Vector3d& p : queries) s = std::max(s, p.cwiseAbs().maxCoeff());
    const double bound = kC * kEpsilon * 12.0 * s * s;

    NearestNeighborIndex index;
    build_index(target, index);

    double max_diff = 0.0;
    std::size_t index_checked = 0;
    std::vector<NearestNeighbor> first_pass;
    first_pass.reserve(kQueries);
    for (const Vector3d& q : queries) {
        double best = kInf;
        double second = kInf;
        std::size_t best_idx = 0;
        for (std::size_t i = 0; i < target.size(); ++i) {
            const double d2 = (q - target[i]).squaredNorm();
            if (d2 < best) {
                second = best;
                best = d2;
                best_idx = i;
            } else if (d2 < second) {
                second = d2;
            }
        }
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        ASSERT_TRUE(index.nearest(q, nn, outcome).is_ok());
        ASSERT_EQ(outcome, NearestNeighborOutcome::Success);
        ASSERT_LT(nn.target_index, target.size());
        ASSERT_TRUE(std::isfinite(nn.squared_distance_mm2));
        EXPECT_GE(nn.squared_distance_mm2, 0.0);

        const double diff = std::abs(nn.squared_distance_mm2 - best);
        max_diff = std::max(max_diff, diff);
        EXPECT_LE(diff, bound);
        if (second - best > 2.0 * bound) {
            EXPECT_EQ(nn.target_index, best_idx);
            ++index_checked;
        }
        // Returned coordinates are a copy of the indexed point (exact).
        EXPECT_TRUE(nn.target_point_mm == target[nn.target_index]);
        // The reported distance belongs to the reported point.
        EXPECT_LE(std::abs(nn.squared_distance_mm2 -
                           (q - nn.target_point_mm).squaredNorm()),
                  bound);
        first_pass.push_back(nn);
    }
    report("nn_vs_bruteforce_max_d2_diff_mm2", max_diff, bound);
    EXPECT_GT(index_checked, kQueries * 9 / 10);

    // Repeated queries on the same index give identical results.
    for (std::size_t i = 0; i < queries.size(); ++i) {
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        ASSERT_TRUE(index.nearest(queries[i], nn, outcome).is_ok());
        EXPECT_EQ(nn.target_index, first_pass[i].target_index);
        EXPECT_EQ(nn.squared_distance_mm2, first_pass[i].squared_distance_mm2);
        EXPECT_TRUE(nn.target_point_mm == first_pass[i].target_point_mm);
    }
}

TEST(NearestNeighborIndexTest, TieReturnsMinimumDistanceAndMemberOfTiedSet) {
    // Query at the origin is exactly 1 mm from both (1,0,0) and (-1,0,0).
    const Points target = {Vector3d(10, 10, 10), Vector3d(1, 0, 0),
                           Vector3d(-1, 0, 0), Vector3d(0, 20, 0)};
    NearestNeighborIndex index;
    build_index(target, index);

    NearestNeighbor first = sentinel();
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    ASSERT_TRUE(index.nearest(Vector3d::Zero(), first, outcome).is_ok());
    EXPECT_EQ(outcome, NearestNeighborOutcome::Success);
    EXPECT_EQ(first.squared_distance_mm2, 1.0);
    EXPECT_TRUE(first.target_index == 1 || first.target_index == 2);
    EXPECT_TRUE(first.target_point_mm == target[first.target_index]);

    // Deterministic for a given build and query (index value itself is not
    // specified; only repeatability is asserted).
    NearestNeighbor second = sentinel();
    ASSERT_TRUE(index.nearest(Vector3d::Zero(), second, outcome).is_ok());
    EXPECT_EQ(second.target_index, first.target_index);
    EXPECT_EQ(second.squared_distance_mm2, first.squared_distance_mm2);
}

TEST(NearestNeighborIndexTest, IndexOwnsDataAfterSourceCloudIsGone) {
    const Points target = lattice_3x3x3();
    NearestNeighborIndex index;
    {
        PointCloud scoped = make_cloud(target);
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        ASSERT_TRUE(NearestNeighborIndex::build(scoped, index, outcome).is_ok());
        ASSERT_EQ(outcome, NearestNeighborOutcome::Success);
        // Replace the cloud contents, then let it leave scope.
        scoped = make_cloud({Vector3d(900, 900, 900), Vector3d(-900, 0, 0)});
    }
    ASSERT_TRUE(index.is_built());
    EXPECT_EQ(index.size(), target.size());

    NearestNeighbor nn = sentinel();
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    ASSERT_TRUE(index.nearest(Vector3d(0.25, 1.75, 1.25), nn, outcome).is_ok());
    EXPECT_EQ(nn.target_index, 7u);
    EXPECT_EQ(nn.squared_distance_mm2, 0.1875);
    EXPECT_TRUE(nn.target_point_mm == Vector3d(0, 2, 1));
}

TEST(NearestNeighborIndexTest, BuildFailuresLeaveOutUnchangedWithTypedOutcome) {
    // `out` already holds a valid index over the lattice; failed builds must
    // not disturb it.
    const Points target = lattice_3x3x3();
    NearestNeighborIndex out;
    build_index(target, out);

    struct Case {
        PointCloud cloud;
        NearestNeighborOutcome expected;
    };
    std::vector<Case> cases;
    cases.push_back({PointCloud(), NearestNeighborOutcome::InvalidInput});
    cases.push_back({make_cloud({Vector3d(0, 0, 0), Vector3d(1, kNaN, 0)}),
                     NearestNeighborOutcome::NonFinite});
    cases.push_back({make_cloud({Vector3d(0, 0, kInf), Vector3d(1, 1, 1)}),
                     NearestNeighborOutcome::NonFinite});

    for (const Case& c : cases) {
        NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
        const Status st = NearestNeighborIndex::build(c.cloud, out, outcome);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(outcome, c.expected);
        ASSERT_TRUE(out.is_built());
        EXPECT_EQ(out.size(), target.size());
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome q_outcome = NearestNeighborOutcome::BackendFailure;
        ASSERT_TRUE(out.nearest(Vector3d(2.0, 1.0, 0.0), nn, q_outcome).is_ok());
        EXPECT_EQ(nn.target_index, 21u);
        EXPECT_EQ(nn.squared_distance_mm2, 0.0);
    }
}

TEST(NearestNeighborIndexTest, NearestFailuresLeaveOutUnchangedWithTypedOutcome) {
    {
        // Unbuilt index.
        NearestNeighborIndex unbuilt;
        EXPECT_FALSE(unbuilt.is_built());
        EXPECT_EQ(unbuilt.size(), 0u);
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
        EXPECT_FALSE(unbuilt.nearest(Vector3d::Zero(), nn, outcome).is_ok());
        EXPECT_EQ(outcome, NearestNeighborOutcome::InvalidInput);
        EXPECT_TRUE(is_sentinel(nn));
    }
    {
        NearestNeighborIndex index;
        build_index(lattice_3x3x3(), index);
        const std::vector<Vector3d> bad_queries = {
            Vector3d(kNaN, 0, 0), Vector3d(0, kInf, 0), Vector3d(0, 0, -kInf)};
        for (const Vector3d& q : bad_queries) {
            NearestNeighbor nn = sentinel();
            NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
            EXPECT_FALSE(index.nearest(q, nn, outcome).is_ok());
            EXPECT_EQ(outcome, NearestNeighborOutcome::NonFinite);
            EXPECT_TRUE(is_sentinel(nn));
        }
    }
    {
        // Finite coordinates, but (2e200)^2 = 4e400 overflows double.
        NearestNeighborIndex index;
        build_index({Vector3d(1e200, 0, 0)}, index);
        NearestNeighbor nn = sentinel();
        NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
        EXPECT_FALSE(index.nearest(Vector3d(-1e200, 0, 0), nn, outcome).is_ok());
        EXPECT_EQ(outcome, NearestNeighborOutcome::NonFinite);
        EXPECT_TRUE(is_sentinel(nn));
    }
}

TEST(NearestNeighborIndexTest, MoveConstructionAndAssignment) {
    const Points target = lattice_3x3x3();
    NearestNeighborIndex a;
    build_index(target, a);

    NearestNeighborIndex b(std::move(a));
    EXPECT_FALSE(a.is_built());  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(a.size(), 0u);
    ASSERT_TRUE(b.is_built());
    EXPECT_EQ(b.size(), target.size());

    NearestNeighborIndex c;
    c = std::move(b);
    EXPECT_FALSE(b.is_built());  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(b.size(), 0u);
    ASSERT_TRUE(c.is_built());
    EXPECT_EQ(c.size(), target.size());

    NearestNeighbor nn = sentinel();
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    ASSERT_TRUE(c.nearest(Vector3d(5, 5, 5), nn, outcome).is_ok());
    EXPECT_EQ(outcome, NearestNeighborOutcome::Success);
    EXPECT_EQ(nn.target_index, 26u);
    EXPECT_EQ(nn.squared_distance_mm2, 27.0);

    // The moved-from index reports failure rather than undefined behaviour.
    NearestNeighbor nn2 = sentinel();
    NearestNeighborOutcome outcome2 = NearestNeighborOutcome::Success;
    EXPECT_FALSE(b.nearest(Vector3d::Zero(), nn2, outcome2).is_ok());
    EXPECT_EQ(outcome2, NearestNeighborOutcome::InvalidInput);
    EXPECT_TRUE(is_sentinel(nn2));
}

// ---- Radius queries (SPEC §6.10) ------------------------------------------
//
// The contract is inclusive membership by the double formula
// dx*dx + dy*dy + dz*dz <= r*r. Exact fixtures use dyadic coordinates; the
// randomized comparison uses the identical formula as the brute-force
// reference and so requires exact set equality (no tolerance). The radii of
// that comparison are sqrt(d2) of an actual pair, so r*r lands within one
// rounding of d2 and exercises the candidate margin at the boundary.

using Indices = std::vector<std::size_t>;

Indices radius(const NearestNeighborIndex& index, const Vector3d& q, double r) {
    Indices out;
    NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
    EXPECT_TRUE(index.radius_neighbors(q, r, out, outcome).is_ok());
    EXPECT_EQ(outcome, NearestNeighborOutcome::Success);
    return out;
}

Indices brute_radius(const Points& pts, const Vector3d& q, double r) {
    Indices out;
    const double r2 = r * r;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const double dx = pts[i].x() - q.x();
        const double dy = pts[i].y() - q.y();
        const double dz = pts[i].z() - q.z();
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 <= r2) out.push_back(i);
    }
    return out;
}

TEST(NearestNeighborRadiusTest, InclusiveBoundaryAndNextafterNeighbours) {
    const double r = 1.0;
    const Points pts = {Vector3d(0, 0, 0), Vector3d(1, 0, 0),
                        std::nextafter(1.0, 2.0) * Vector3d(0, 1, 0),
                        std::nextafter(1.0, 0.0) * Vector3d(0, 0, 1),
                        Vector3d(3, 4, 0)};
    NearestNeighborIndex index;
    build_index(pts, index);
    // Exactly on the radius: in. nextafter above: out. nextafter below: in.
    EXPECT_EQ(radius(index, Vector3d::Zero(), r), (Indices{0, 1, 3}));
    // 3-4-5 triple: d2 == r*r exactly for r = 5.
    EXPECT_EQ(radius(index, Vector3d::Zero(), 5.0), (Indices{0, 1, 2, 3, 4}));
    EXPECT_EQ(radius(index, Vector3d::Zero(), std::nextafter(5.0, 0.0)),
              (Indices{0, 1, 2, 3}));
}

TEST(NearestNeighborRadiusTest, DuplicatesAreAllReturnedInAscendingOrder) {
    const Points pts = {Vector3d(2, 2, 2), Vector3d(9, 9, 9), Vector3d(2, 2, 2),
                        Vector3d(2, 2, 2)};
    NearestNeighborIndex index;
    build_index(pts, index);
    EXPECT_EQ(radius(index, Vector3d(2, 2, 2), 0.5), (Indices{0, 2, 3}));
    EXPECT_EQ(radius(index, Vector3d(2, 2, 2), 100.0), (Indices{0, 1, 2, 3}));
    EXPECT_TRUE(radius(index, Vector3d(50, 50, 50), 1.0).empty());
}

TEST(NearestNeighborRadiusTest, MatchesBruteForceAtPairDistanceRadii) {
    SeededRng rng(kSeed);
    Points pts;
    for (int i = 0; i < 300; ++i) {
        pts.emplace_back(20.0 * rng.uniform_01(), 20.0 * rng.uniform_01(),
                         20.0 * rng.uniform_01());
    }
    // Duplicates and an exactly representable sub-lattice add boundary ties.
    pts.push_back(pts[0]);
    for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 4; ++y) pts.emplace_back(x * 0.5, y * 0.25, 0.0);
    NearestNeighborIndex index;
    build_index(pts, index);
    std::size_t boundary_cases = 0;
    for (std::size_t q = 0; q < pts.size(); q += 3) {
        for (std::size_t t = 1; t < pts.size(); t += 37) {
            const Vector3d dv = pts[t] - pts[q];
            const double dx = dv.x(), dy = dv.y(), dz = dv.z();
            const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (d <= 0.0) continue;
            for (const double r : {d, std::nextafter(d, 0.0), std::nextafter(d, kInf)}) {
                ASSERT_EQ(radius(index, pts[q], r), brute_radius(pts, pts[q], r))
                    << "query " << q << " target " << t;
                ++boundary_cases;
            }
        }
    }
    EXPECT_GT(boundary_cases, 1000u);
}

TEST(NearestNeighborRadiusTest, ScaleRobustAtSmallAndLargeCoordinates) {
    for (const double scale : {1e-6, 1.0, 1e6}) {
        const Points pts = {scale * Vector3d(0, 0, 0), scale * Vector3d(1, 0, 0),
                            scale * Vector3d(0, 2, 0), scale * Vector3d(1, 1, 1)};
        NearestNeighborIndex index;
        build_index(pts, index);
        for (const double f : {0.5, 1.0, 1.5, 2.0}) {
            EXPECT_EQ(radius(index, pts[0], f * scale), brute_radius(pts, pts[0], f * scale));
        }
    }
}

TEST(NearestNeighborRadiusTest, RejectsInvalidInputsAndLeavesOutputUnchanged) {
    NearestNeighborIndex index;
    build_index(lattice_3x3x3(), index);
    const Indices before = {7, 8};
    const double tiny = std::sqrt(std::numeric_limits<double>::min()) / 2.0;
    const double huge = std::sqrt(std::numeric_limits<double>::max());
    struct Case {
        Vector3d q;
        double r;
        NearestNeighborOutcome expected;
    };
    const Case cases[] = {
        {Vector3d::Zero(), 0.0, NearestNeighborOutcome::InvalidInput},
        {Vector3d::Zero(), -1.0, NearestNeighborOutcome::InvalidInput},
        {Vector3d::Zero(), kNaN, NearestNeighborOutcome::InvalidInput},
        {Vector3d::Zero(), kInf, NearestNeighborOutcome::InvalidInput},
        {Vector3d::Zero(), tiny, NearestNeighborOutcome::InvalidInput},   // r*r underflows
        {Vector3d::Zero(), huge, NearestNeighborOutcome::InvalidInput},   // enlarged r*r overflows
        {Vector3d(kNaN, 0, 0), 1.0, NearestNeighborOutcome::NonFinite},
        {Vector3d(0, kInf, 0), 1.0, NearestNeighborOutcome::NonFinite},
    };
    for (const Case& c : cases) {
        Indices out = before;
        NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
        EXPECT_FALSE(index.radius_neighbors(c.q, c.r, out, outcome).is_ok());
        EXPECT_EQ(outcome, c.expected);
        EXPECT_EQ(out, before);
    }
    // An unbuilt index is rejected.
    NearestNeighborIndex unbuilt;
    Indices out = before;
    NearestNeighborOutcome outcome = NearestNeighborOutcome::Success;
    EXPECT_FALSE(unbuilt.radius_neighbors(Vector3d::Zero(), 1.0, out, outcome).is_ok());
    EXPECT_EQ(outcome, NearestNeighborOutcome::InvalidInput);
    EXPECT_EQ(out, before);
}

TEST(NearestNeighborRadiusTest, FarQueryWithOverflowingDistanceReturnsNothing) {
    NearestNeighborIndex index;
    build_index(lattice_3x3x3(), index);
    // Squared distances overflow to Inf: never within a supported radius.
    EXPECT_TRUE(radius(index, Vector3d(1e300, 0, 0), 10.0).empty());
}

}  // namespace
