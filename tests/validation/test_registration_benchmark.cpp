// Tests of the registration benchmark framework (validation/benchmark_*.hpp;
// SPEC §8.5, §10.4, §14, §15.1, §16, §17). They verify the framework: case
// generation, equivalence of inputs, controlled initialisation, ground-truth
// separation, metrics, symmetry handling, classification, failure
// preservation, CSV export and same-build reproducibility. They do not assert
// that any registration succeeds, and they repeat no component test.
//
// Numerical tolerances here are numerical-domain bounds (double-precision
// round-off of short computation chains), independent of every accuracy label
// and manufacturing tolerance (SPEC §12). Each states its basis.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Geometry>

#include "cad/mesh_geometry.hpp"
#include "registration/auto_registration.hpp"
#include "registration/icp_eigen.hpp"
#include "validation/benchmark_cases.hpp"
#include "validation/benchmark_metrics.hpp"
#include "validation/benchmark_record.hpp"
#include "validation/benchmark_runner.hpp"
#include "validation/validation_helpers.hpp"

namespace {

namespace fs = std::filesystem;
using Eigen::Vector3d;
using namespace scan_to_cad;
using namespace scan_to_cad::validation;
using registration::LocalRefinementMethod;

// Round-off bound for short chains of rigid-transform arithmetic on
// coordinates of magnitude about 1e2 mm: 1e-9 mm (about 1e3 times the
// observed double-precision residual of such chains, ~1e-13 mm).
constexpr double kTolMm = 1e-9;

const FixtureSet& fixtures() {
    static const FixtureSet f = [] {
        FixtureSet s;
        const Status st = load_fixtures(SCAN_TO_CAD_FIXTURE_DIR, s);
        EXPECT_TRUE(st.is_ok()) << st.message();
        return s;
    }();
    return f;
}

const CaseSpec& smoke_case(const BenchmarkPlan& plan, const std::string& id) {
    for (const CaseSpec& c : plan.cases) {
        if (c.case_id == id) return c;
    }
    ADD_FAILURE() << "no case " << id;
    return plan.cases.front();
}

CaseSpec make_spec(BenchmarkProtocol protocol, BenchmarkFixture fixture, std::size_t n,
                   double sigma, double outliers, ViewKind view, std::uint32_t replicate = 0) {
    CaseSpec s;
    s.case_id = "test";
    s.protocol = protocol;
    s.split = BenchmarkSplit::Smoke;
    s.fixture = fixture;
    s.condition_id = "test";
    s.replicate = replicate;
    s.nominal_count = n;
    s.noise_sigma_mm = sigma;
    s.outlier_fraction = outliers;
    s.view = view;
    if (protocol == BenchmarkProtocol::LocalOptimizer) {
        s.init_level = "medium";
        s.init_rotation_rad = 10.0 * 3.14159265358979323846 / 180.0;
        s.init_centroid_translation_mm = 6.0;
    }
    s.seeds = derive_case_seeds(s.split, replicate);
    return s;
}

GeneratedCase generate(const CaseSpec& s) {
    GeneratedCase g;
    const Status st = generate_case(fixtures().get(s.fixture), s, g);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return g;
}

RigidTransform make_transform(const Eigen::Matrix3d& R, const Vector3d& t) {
    RigidTransform T;
    const Status st = RigidTransform::from_rotation_translation(R, t, 1e-12, T);
    EXPECT_TRUE(st.is_ok()) << st.message();
    return T;
}

// Rotation by `angle` about the axis through `centre`.
RigidTransform rotation_about_point(const Vector3d& axis, double angle, const Vector3d& centre) {
    const Eigen::Matrix3d R = Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
    return make_transform(R, centre - R * centre);
}

// ---- plan ---------------------------------------------------------------

TEST(BenchmarkPlan, PlansHaveTheApprovedCountsAndUniqueIdentifiers) {
    struct Expect {
        BenchmarkSet set;
        std::size_t cases_a, runs_a, cases_b, runs_b;
    };
    const Expect expected[] = {
        {BenchmarkSet::Smoke, 1, 4, 2, 2},
        {BenchmarkSet::Nominal, 0, 0, 10, 10},
        {BenchmarkSet::Comparative, 8, 32, 4, 12},
        {BenchmarkSet::Boundary, 0, 0, 84, 84}};
    std::size_t total = 0;
    for (const Expect& e : expected) {
        const BenchmarkPlan plan = make_benchmark_plan(e.set);
        const PlanCounts n = count_plan(plan);
        EXPECT_EQ(n.cases_a, e.cases_a) << benchmark_set_name(e.set);
        EXPECT_EQ(n.runs_a, e.runs_a) << benchmark_set_name(e.set);
        EXPECT_EQ(n.cases_b, e.cases_b) << benchmark_set_name(e.set);
        EXPECT_EQ(n.runs_b, e.runs_b) << benchmark_set_name(e.set);
        EXPECT_TRUE(check_plan(plan).is_ok()) << benchmark_set_name(e.set);
        std::set<std::string> ids;
        for (const CaseSpec& c : plan.cases) EXPECT_TRUE(ids.insert(c.case_id).second) << c.case_id;
        for (const RunSpec& r : plan.runs) {
            const bool a = plan.cases[r.case_index].protocol == BenchmarkProtocol::LocalOptimizer;
            EXPECT_EQ(r.coarse_config, a ? '-' : 'A');  // the frozen coarse configuration
        }
        if (e.set != BenchmarkSet::Smoke) total += n.runs_a + n.runs_b;
    }
    EXPECT_EQ(total, 138u);  // nominal 10 + comparative 44 + boundary 84
}

TEST(BenchmarkPlan, DevelopmentPlansUseOnlyTheUnselectedReplicatesAndIntendedPoses) {
    for (BenchmarkSet set : {BenchmarkSet::Nominal, BenchmarkSet::Comparative, BenchmarkSet::Boundary}) {
        for (const CaseSpec& c : make_benchmark_plan(set).cases) {
            EXPECT_EQ(c.split, BenchmarkSplit::Development) << c.case_id;
            // Replicates 0-4 are the cases the configuration was selected on.
            EXPECT_GE(c.replicate, 5u) << c.case_id;
            EXPECT_LE(c.replicate, 9u) << c.case_id;
            EXPECT_EQ(c.pose_theta_max_rad, kIntendedPoseThetaMaxRad);
            EXPECT_EQ(c.pose_t_max_mm, 25.0);
        }
    }
    EXPECT_NEAR(kIntendedPoseThetaMaxRad, 90.0 * 3.14159265358979323846 / 180.0, 1e-15);
    const BenchmarkPlan boundary = make_benchmark_plan(BenchmarkSet::Boundary);
    std::map<std::string, std::size_t> per_condition;
    for (const CaseSpec& c : boundary.cases) {
        ++per_condition[c.condition_id];
        EXPECT_LE(c.outlier_fraction, 0.15);  // no 30% condition
    }
    EXPECT_EQ(per_condition.size(), 14u);
    for (const auto& kv : per_condition) EXPECT_EQ(kv.second, 6u) << kv.first;  // 2 fixtures x 3
    // The noise levels include 0.005 mm and the combinations are defined cells.
    EXPECT_EQ(per_condition.count("noise_0p005"), 1u);
    for (const char* id : {"comb_intended", "comb_boundary", "comb_severe", "cov_support_face",
                           "cov_single_view", "n_1500", "n_24000", "outl_0p15"}) {
        EXPECT_EQ(per_condition.count(id), 1u) << id;
    }
}

TEST(BenchmarkPlan, ComparativeCasesAreMatchedAcrossMethodsAndTheNominalCheckpoint) {
    const BenchmarkPlan nominal = make_benchmark_plan(BenchmarkSet::Nominal);
    const BenchmarkPlan comp = make_benchmark_plan(BenchmarkSet::Comparative);
    std::set<std::string> nominal_ids;
    for (const CaseSpec& c : nominal.cases) nominal_ids.insert(c.case_id);
    std::map<std::size_t, std::set<LocalRefinementMethod>> methods;
    for (const RunSpec& r : comp.runs) methods[r.case_index].insert(r.method);
    for (std::size_t i = 0; i < comp.cases.size(); ++i) {
        const CaseSpec& c = comp.cases[i];
        if (c.protocol == BenchmarkProtocol::AutomaticPipeline) {
            // The same cases (identifiers and seeds) as the nominal checkpoint,
            // which holds the frozen method's run; the other three are added.
            EXPECT_TRUE(nominal_ids.count(c.case_id)) << c.case_id;
            EXPECT_EQ(methods[i].size(), 3u);
            EXPECT_EQ(methods[i].count(LocalRefinementMethod::EigenTrimmedPointToPoint), 0u);
        } else {
            EXPECT_EQ(methods[i].size(), 4u) << c.case_id;  // one initial pose, four methods
            EXPECT_EQ(c.init_rotation_rad, 10.0 * 3.14159265358979323846 / 180.0);
            EXPECT_EQ(c.init_centroid_translation_mm, 6.0);
        }
    }
}

namespace {
std::set<std::uint64_t> seed_values(const CaseSeeds& s) {
    return {s.cad, s.scan, s.noise, s.outlier, s.pose, s.init, s.ransac};
}
}  // namespace

TEST(BenchmarkPlan, EvaluationSeedsAvoidTheSelectionCasesAndOtherBlocks) {
    // Matched reuse of a replicate across conditions, methods and fixtures is
    // intended (common random numbers); only distinct replicates and blocks
    // must not share a value.
    std::map<std::uint32_t, std::set<std::uint64_t>> by_replicate;
    for (BenchmarkSet set : {BenchmarkSet::Nominal, BenchmarkSet::Comparative, BenchmarkSet::Boundary}) {
        for (const CaseSpec& c : make_benchmark_plan(set).cases) {
            const std::set<std::uint64_t> v = seed_values(c.seeds);
            EXPECT_EQ(v.size(), 7u) << c.case_id;  // the seven streams of a case differ
            EXPECT_EQ(c.seeds.cad, derive_case_seeds(c.split, c.replicate).cad) << c.case_id;
            by_replicate[c.replicate].insert(v.begin(), v.end());
        }
    }
    for (auto a = by_replicate.begin(); a != by_replicate.end(); ++a) {
        for (auto b = std::next(a); b != by_replicate.end(); ++b) {
            for (std::uint64_t x : a->second) EXPECT_EQ(b->second.count(x), 0u) << x;
        }
    }
    // Disjoint from the smoke plan, from the selection replicates 0-4 of the
    // development block and from the earlier evaluation blocks (20000, and the
    // reserved 30000), ten replicates of seven streams each.
    std::set<std::uint64_t> other;
    for (const CaseSpec& c : make_benchmark_plan(BenchmarkSet::Smoke).cases) {
        const std::set<std::uint64_t> v = seed_values(c.seeds);
        other.insert(v.begin(), v.end());
    }
    for (std::uint64_t rep = 0; rep < 5; ++rep) {
        for (std::uint64_t stream = 1; stream <= 7; ++stream) other.insert(10000ull + 1000ull * rep + stream);
    }
    for (const std::uint64_t base : {20000ull, 30000ull}) {
        for (std::uint64_t rep = 0; rep < 10; ++rep) {
            for (std::uint64_t stream = 1; stream <= 7; ++stream) {
                other.insert(base + 1000ull * rep + stream);
            }
        }
    }
    for (const auto& kv : by_replicate) {
        for (std::uint64_t x : kv.second) EXPECT_EQ(other.count(x), 0u) << x;
    }
}

TEST(BenchmarkPlan, SeedsFollowTheDeclaredScheme) {
    const CaseSeeds s = derive_case_seeds(BenchmarkSplit::Development, 7);
    EXPECT_EQ(s.cad, 10000u + 7000u + 1u);
    EXPECT_EQ(s.scan, 10000u + 7000u + 2u);
    EXPECT_EQ(s.noise, 10000u + 7000u + 3u);
    EXPECT_EQ(s.outlier, 10000u + 7000u + 4u);
    EXPECT_EQ(s.pose, 10000u + 7000u + 5u);
    EXPECT_EQ(s.init, 10000u + 7000u + 6u);
    EXPECT_EQ(s.ransac, 10000u + 7000u + 7u);
    EXPECT_EQ(derive_case_seeds(BenchmarkSplit::Smoke, 0).cad, 90001u);
}

TEST(BenchmarkPlan, CheckPlanRejectsDuplicatesAndInconsistentRuns) {
    BenchmarkPlan p = make_benchmark_plan(BenchmarkSet::Smoke);
    ASSERT_TRUE(check_plan(p).is_ok());
    BenchmarkPlan dup = p;
    dup.runs.push_back(dup.runs.front());
    EXPECT_FALSE(check_plan(dup).is_ok());
    BenchmarkPlan same_id = p;
    same_id.cases[1].case_id = same_id.cases[0].case_id;
    EXPECT_FALSE(check_plan(same_id).is_ok());
    BenchmarkPlan coarse_a = p;
    coarse_a.runs[0].coarse_config = 'A';  // Protocol A run with a coarse config
    EXPECT_FALSE(check_plan(coarse_a).is_ok());
    BenchmarkPlan coarse_b = p;
    coarse_b.runs.back().coarse_config = 'B';  // only the frozen configuration A
    EXPECT_FALSE(check_plan(coarse_b).is_ok());
    BenchmarkPlan bad_pose = p;
    bad_pose.cases[0].pose_theta_max_rad = 0.0;
    EXPECT_FALSE(check_plan(bad_pose).is_ok());
}

// ---- case generation ----------------------------------------------------

TEST(BenchmarkCases, GenerationIsDeterministicAndSeedSensitive) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::LocalOptimizer, BenchmarkFixture::LPrism,
                                    1500, 0.2, 0.05, ViewKind::CadOblique);
    const GeneratedCase a = generate(spec), b = generate(spec);
    EXPECT_EQ(a.scan_hash, b.scan_hash);
    EXPECT_EQ(a.cad_hash, b.cad_hash);
    EXPECT_EQ(a.init_hash, b.init_hash);
    EXPECT_EQ(a.truth.T_scan_to_cad_true.homogeneous(), b.truth.T_scan_to_cad_true.homogeneous());
    EXPECT_EQ(a.truth.eval_whole_part.size(), b.truth.eval_whole_part.size());
    EXPECT_EQ(hash_transform(*a.local_init), hash_transform(*b.local_init));

    CaseSpec other = spec;
    other.replicate = 1;
    other.seeds = derive_case_seeds(other.split, 1);
    const GeneratedCase c = generate(other);
    EXPECT_NE(a.scan_hash, c.scan_hash);
    EXPECT_NE(a.cad_hash, c.cad_hash);
    EXPECT_NE(a.init_hash, c.init_hash);
    EXPECT_NE(a.truth.T_scan_to_cad_true.homogeneous(), c.truth.T_scan_to_cad_true.homogeneous());
}

TEST(BenchmarkCases, CountsAreDistinguishedAndConsistent) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::Box,
                                    3000, 0.1, 0.15, ViewKind::CadOblique);
    const GeneratedCase g = generate(spec);
    const ScannerRealization& r = g.truth.realization;
    EXPECT_EQ(r.sample_count, 3000u);
    EXPECT_LT(r.visible_count, r.sample_count);  // partial visibility
    EXPECT_EQ(r.visible_count + r.removed_by_visibility, r.sample_count);
    EXPECT_GT(r.outlier_count, 0u);
    EXPECT_EQ(g.inputs.scan_mm.size(), r.visible_count + r.outlier_count);
    EXPECT_EQ(g.truth.eval_visible.size(), r.visible_count);
    EXPECT_EQ(g.truth.eval_whole_part.size(), r.sample_count);
    EXPECT_EQ(g.inputs.cad_mm.size(), 3000u);
    EXPECT_NEAR(r.requested_outlier_fraction, 0.15, 0.0);
    EXPECT_NEAR(r.realized_outlier_fraction, 0.15, 1e-3);  // rounding of n_out only
    EXPECT_TRUE(r.nominal_facing_area_fraction.has_value());
    // Realized noise: per-axis standard deviation near sigma; the vector RMS is
    // about sqrt(3) sigma and must not be mistaken for sigma.
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(g.truth.noise_std_axis_mm[k], 0.1, 0.01);
    EXPECT_NEAR(g.truth.noise_vector_rms_mm, 0.1 * std::sqrt(3.0), 0.02);
}

TEST(BenchmarkCases, ViewDirectionIsRecordedInBothFramesAndRelatedByTheTruePose) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::LPrism,
                                    1500, 0.0, 0.0, ViewKind::CadOblique, 2);
    const GeneratedCase g = generate(spec);
    const HarnessTruth& t = g.truth;
    EXPECT_NEAR(t.view_direction_cad.norm(), 1.0, 1e-15);
    EXPECT_NEAR(t.view_direction_scan.norm(), 1.0, 1e-14);
    const Vector3d expected = t.T_scan_to_cad_true.rotation().transpose() * t.view_direction_cad;
    EXPECT_LT((t.view_direction_scan - expected).norm(), 1e-14);
    EXPECT_LT(t.realization.visible_fraction_by_count, 1.0);
    ASSERT_TRUE(t.realization.nominal_facing_area_fraction.has_value());
    // Disabled visibility: no direction, no facing-area fraction, full count.
    const GeneratedCase d = generate(make_spec(BenchmarkProtocol::AutomaticPipeline,
                                               BenchmarkFixture::LPrism, 1500, 0.0, 0.0,
                                               ViewKind::Disabled));
    EXPECT_FALSE(d.truth.realization.nominal_facing_area_fraction.has_value());
    EXPECT_EQ(d.truth.realization.visible_count, 1500u);
}

TEST(BenchmarkCases, SupportFaceRemovalKeepsTheDensityDropsTheMinimumZFaceAndRecordsCoverage) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::Box,
                                    6000, 0.0, 0.01, ViewKind::SupportFaceRemoved, 3);
    const GeneratedCase g = generate(spec);
    const HarnessTruth& t = g.truth;
    // Box 40 x 25 x 10 mm: the minimum-z face is 40 x 25 of a total area of
    // 2 (1000 + 400 + 250) = 3300 mm^2.
    EXPECT_NEAR(t.coverage_area_fraction, 2300.0 / 3300.0, 1e-12);
    // Same sampling density: the scan holds the retained area fraction of the
    // samples, no sample is removed by the visibility model, and outliers are
    // a fraction of the retained inliers.
    const std::size_t expected = static_cast<std::size_t>(std::llround(2300.0 / 3300.0 * 6000.0));
    EXPECT_EQ(t.realization.sample_count, expected);
    EXPECT_EQ(t.realization.visible_count, expected);
    EXPECT_EQ(t.realization.removed_by_visibility, 0u);
    EXPECT_NEAR(t.realization.realized_outlier_fraction, 0.01, 1e-3);
    EXPECT_EQ(g.inputs.cad_mm.size(), 6000u);  // the CAD target is the full surface
    // The whole-part evaluation set covers the complete surface (including the
    // support face); the visible set does not contain it.
    EXPECT_EQ(t.eval_whole_part.size(), 6000u);
    MeshBounds b;
    ASSERT_TRUE(mesh_bounds(fixtures().box.mesh, b).is_ok());
    std::size_t whole_on_support = 0, visible_on_support = 0;
    for (const Vector3d& p : t.eval_whole_part) {
        if (t.T_scan_to_cad_true.apply(p).z() < b.min_mm.z() + 1e-6) ++whole_on_support;
    }
    for (const Vector3d& p : t.eval_visible) {
        if (t.T_scan_to_cad_true.apply(p).z() < b.min_mm.z() + 1e-6) ++visible_on_support;
    }
    EXPECT_GT(whole_on_support, 1000u);  // about 30 percent of 6000 samples
    EXPECT_EQ(visible_on_support, 0u);
    // Full coverage records a fraction of one; the oblique view its facing-area
    // fraction.
    EXPECT_EQ(generate(make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::Box, 1500,
                                 0.0, 0.0, ViewKind::Disabled)).truth.coverage_area_fraction, 1.0);
    const GeneratedCase o = generate(make_spec(BenchmarkProtocol::AutomaticPipeline,
                                               BenchmarkFixture::Box, 1500, 0.0, 0.0,
                                               ViewKind::CadOblique));
    EXPECT_NEAR(o.truth.coverage_area_fraction, 0.5, 1e-12);  // three of six faces by area
}

TEST(BenchmarkCases, SampledPosesStayWithinTheDeclaredRange) {
    for (std::uint32_t rep = 0; rep < 20; ++rep) {
        const CaseSpec spec = make_spec(BenchmarkProtocol::AutomaticPipeline,
                                        BenchmarkFixture::LPrism, 300, 0.0, 0.0,
                                        ViewKind::Disabled, rep);
        ASSERT_EQ(spec.pose_theta_max_rad, kIntendedPoseThetaMaxRad);
        const GeneratedCase g = generate(spec);
        const Eigen::AngleAxisd aa(g.truth.T_scan_to_cad_true.rotation());
        EXPECT_LE(aa.angle(), kIntendedPoseThetaMaxRad + 1e-12) << rep;
        for (int k = 0; k < 3; ++k) {
            EXPECT_LE(std::abs(g.truth.T_scan_to_cad_true.translation_mm()[k]),
                      kIntendedPoseTranslationMaxMm) << rep;
        }
    }
}

TEST(BenchmarkCases, EvaluationSetsExcludeOutliersAndNoiseAndWholePartContainsVisible) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::LPrism,
                                    1500, 0.3, 0.30, ViewKind::CadOblique);
    const GeneratedCase g = generate(spec);
    const HarnessTruth& t = g.truth;
    const TriangleMesh& mesh = fixtures().lprism.mesh;
    ASSERT_GT(t.realization.outlier_count, 100u);

    // Noise-free: every evaluation point, mapped by the true pose, lies on the
    // CAD surface (round-off only), for both sets.
    double worst = 0.0;
    for (const auto* set : {&t.eval_visible, &t.eval_whole_part}) {
        for (const Vector3d& p : *set) {
            const Vector3d q = t.T_scan_to_cad_true.apply(p);
            double d = 1e300;
            for (const auto& tri : mesh.triangles()) {
                d = std::min(d, point_triangle_distance_mm(
                                    q, mesh.vertex_mm(static_cast<std::size_t>(tri[0])),
                                    mesh.vertex_mm(static_cast<std::size_t>(tri[1])),
                                    mesh.vertex_mm(static_cast<std::size_t>(tri[2]))));
            }
            worst = std::max(worst, d);
        }
    }
    EXPECT_LT(worst, kTolMm);

    // Retained inliers precede the outliers in the scan, in sample order, so
    // scan point k and evaluation point k are the same sample: their difference
    // is the realized noise vector, whose RMS the case reports.
    const std::size_t n_in = t.realization.visible_count;
    double sumsq = 0.0;
    for (std::size_t k = 0; k < n_in; ++k) {
        sumsq += (g.inputs.scan_mm.point_mm(k) - t.eval_visible[k]).squaredNorm();
    }
    EXPECT_NEAR(std::sqrt(sumsq / static_cast<double>(n_in)), t.noise_vector_rms_mm, kTolMm);
    // The outliers, mapped by the true pose, are mostly off the surface.
    std::size_t off = 0;
    for (std::size_t k = n_in; k < g.inputs.scan_mm.size(); ++k) {
        const Vector3d q = t.T_scan_to_cad_true.apply(g.inputs.scan_mm.point_mm(k));
        double d = 1e300;
        for (const auto& tri : mesh.triangles()) {
            d = std::min(d, point_triangle_distance_mm(
                                q, mesh.vertex_mm(static_cast<std::size_t>(tri[0])),
                                mesh.vertex_mm(static_cast<std::size_t>(tri[1])),
                                mesh.vertex_mm(static_cast<std::size_t>(tri[2]))));
        }
        if (d > 0.5) ++off;
    }
    EXPECT_GT(off, t.realization.outlier_count / 2);

    // The visible set is a proper subset of the whole-part set.
    EXPECT_LT(t.eval_visible.size(), t.eval_whole_part.size());
    for (std::size_t k = 0; k < t.eval_visible.size(); k += 7) {
        bool found = false;
        for (const Vector3d& w : t.eval_whole_part) {
            if ((w - t.eval_visible[k]).norm() < kTolMm) {
                found = true;
                break;
            }
        }
        EXPECT_TRUE(found) << k;
    }
}

TEST(BenchmarkCases, ControlledInitialisationComposesAboutTheTargetCentroid) {
    const CaseSpec spec = make_spec(BenchmarkProtocol::LocalOptimizer, BenchmarkFixture::LPrism,
                                    1500, 0.0, 0.0, ViewKind::Disabled);
    const GeneratedCase g = generate(spec);
    ASSERT_TRUE(g.local_init.has_value());
    ASSERT_TRUE(g.truth.init.has_value());
    const InitDescription& d = *g.truth.init;
    const HarnessTruth& t = g.truth;

    // Independent reconstruction of D: R_d about the axis, fixed point c, then
    // the centroid translation t * direction.
    const Eigen::Matrix3d Rd =
        Eigen::AngleAxisd(spec.init_rotation_rad, d.rotation_axis).toRotationMatrix();
    const Vector3d c = d.target_centroid_mm;
    Vector3d centroid = Vector3d::Zero();
    for (std::size_t i = 0; i < g.inputs.cad_mm.size(); ++i) centroid += g.inputs.cad_mm.point_mm(i);
    centroid /= static_cast<double>(g.inputs.cad_mm.size());
    EXPECT_LT((c - centroid).norm(), kTolMm);
    for (std::size_t i = 0; i < g.inputs.scan_mm.size(); i += 97) {
        const Vector3d p_scan = g.inputs.scan_mm.point_mm(i);
        const Vector3d p_true = t.T_scan_to_cad_true.apply(p_scan);
        const Vector3d expected =
            Rd * (p_true - c) + c + spec.init_centroid_translation_mm * d.translation_direction;
        EXPECT_LT((g.local_init->apply(p_scan) - expected).norm(), kTolMm) << i;
    }
    // Requested versus measured quantities.
    EXPECT_NEAR(d.measured_rotation_error_rad, spec.init_rotation_rad, 1e-12);
    EXPECT_NEAR(d.measured_centroid_displacement_mm, spec.init_centroid_translation_mm, kTolMm);
    EXPECT_NEAR(d.rotation_axis.norm(), 1.0, 1e-15);
    EXPECT_NEAR(d.translation_direction.norm(), 1.0, 1e-15);
    // The translation component of the homogeneous perturbation depends on the
    // origin and differs from the requested centroid translation.
    const Vector3d tD = c - Rd * c + spec.init_centroid_translation_mm * d.translation_direction;
    EXPECT_NEAR(d.homogeneous_translation_norm_mm, tD.norm(), kTolMm);
    EXPECT_GT(std::abs(d.homogeneous_translation_norm_mm - spec.init_centroid_translation_mm), 1e-3);
    // Initial pose displacement over the whole part is reported and non-zero.
    EXPECT_GT(d.disp_whole.disp_rms_mm, 0.0);

    // Protocol B has no initialisation of any kind.
    const GeneratedCase b = generate(make_spec(BenchmarkProtocol::AutomaticPipeline,
                                               BenchmarkFixture::LPrism, 1500, 0.0, 0.0,
                                               ViewKind::Disabled));
    EXPECT_FALSE(b.local_init.has_value());
    EXPECT_FALSE(b.truth.init.has_value());
    EXPECT_TRUE(b.init_hash.empty());
}

// ---- metrics ------------------------------------------------------------

TEST(BenchmarkMetrics, AnalyticPoseErrors) {
    const std::vector<Vector3d> pts = {Vector3d(1, 0, 0), Vector3d(0, 2, 0), Vector3d(0, 0, 3)};
    const RigidTransform I;
    const PoseError zero = evaluate_pose(I, I, pts);
    EXPECT_EQ(zero.rotation_error_rad, 0.0);
    EXPECT_EQ(zero.translation_error_mm_origin_dependent, 0.0);
    EXPECT_EQ(zero.disp_rms_mm, 0.0);
    EXPECT_EQ(zero.disp_max_mm, 0.0);

    // Pure translation (3, 4, 0): every displacement is 5 mm.
    const PoseError tr = evaluate_pose(make_transform(Eigen::Matrix3d::Identity(), Vector3d(3, 4, 0)),
                                       I, pts);
    EXPECT_NEAR(tr.translation_error_mm_origin_dependent, 5.0, 1e-14);
    EXPECT_NEAR(tr.rotation_error_rad, 0.0, 1e-15);
    EXPECT_NEAR(tr.disp_rms_mm, 5.0, 1e-14);
    EXPECT_NEAR(tr.disp_max_mm, 5.0, 1e-14);

    // Rotation 0.1 rad about z through the origin: |R p - p| = 2 sin(0.05) r_xy.
    const double a = 2.0 * std::sin(0.05);
    const PoseError rot = evaluate_pose(rotation_about_point(Vector3d::UnitZ(), 0.1, Vector3d::Zero()),
                                        I, pts);
    EXPECT_NEAR(rot.rotation_error_rad, 0.1, 1e-14);
    EXPECT_NEAR(rot.translation_error_mm_origin_dependent, 0.0, 1e-15);
    EXPECT_NEAR(rot.disp_max_mm, 2.0 * a, 1e-14);                       // point (0, 2, 0)
    EXPECT_NEAR(rot.disp_rms_mm, std::sqrt((a * a + 4.0 * a * a) / 3.0), 1e-14);

    // Origin dependence: the same rotation about the point c = (10, 0, 0) has
    // translation error 2 sin(0.05) * 10, yet leaves c itself in place.
    const Vector3d c(10, 0, 0);
    const PoseError about_c =
        evaluate_pose(rotation_about_point(Vector3d::UnitZ(), 0.1, c), I, {c});
    EXPECT_NEAR(about_c.translation_error_mm_origin_dependent, a * 10.0, 1e-13);
    EXPECT_NEAR(about_c.disp_max_mm, 0.0, 1e-13);
    EXPECT_NEAR(about_c.rotation_error_rad, 0.1, 1e-14);
}

TEST(BenchmarkMetrics, FixedReferenceAndSamplingRelativeLabelsDiffer) {
    const FixtureGeometry& fx = fixtures().lprism;
    const double h_ref = std::sqrt(fx.surface_area_mm2 / 6000.0);
    const std::vector<Vector3d> pts = {Vector3d(0, 0, 0), Vector3d(10, 0, 0)};
    const RigidTransform T_true;
    // Translation error of 0.75 h_ref: accurate against h_ref, not against the
    // finer sampling-relative scale of 24000 samples (h_case = h_ref / 2), and
    // accurate against the coarser scale of 1500 samples (h_case = 2 h_ref).
    const RigidTransform est = make_transform(Eigen::Matrix3d::Identity(), Vector3d(0.75 * h_ref, 0, 0));
    AccuracyScales dense{h_ref, std::sqrt(fx.surface_area_mm2 / 24000.0), fx.bbox_diagonal_mm};
    AccuracyScales sparse{h_ref, std::sqrt(fx.surface_area_mm2 / 1500.0), fx.bbox_diagonal_mm};
    const std::vector<RigidTransform> sym = {RigidTransform()};
    const PoseAssessment d = assess_pose(est, T_true, sym, pts, pts, dense);
    EXPECT_EQ(d.label_fixed_ref, PoseLabel::TruePose);
    EXPECT_EQ(d.label_sampling_relative, PoseLabel::Inaccurate);
    const PoseAssessment s = assess_pose(est, T_true, sym, pts, pts, sparse);
    EXPECT_EQ(s.label_fixed_ref, PoseLabel::TruePose);
    EXPECT_EQ(s.label_sampling_relative, PoseLabel::TruePose);
    // The rotation criterion h / L is enforced separately.
    const RigidTransform rot_only =
        rotation_about_point(Vector3d::UnitZ(), 2.0 * h_ref / fx.bbox_diagonal_mm, Vector3d::Zero());
    const PoseAssessment r = assess_pose(rot_only, T_true, sym, {Vector3d::Zero()}, {Vector3d::Zero()},
                                         dense);
    EXPECT_EQ(r.raw_whole.disp_max_mm, 0.0);  // displacement alone would pass
    EXPECT_EQ(r.label_fixed_ref, PoseLabel::Inaccurate);
}

TEST(BenchmarkMetrics, ResultClassesAreMutuallyExclusive) {
    EXPECT_EQ(classify_result(false, PoseLabel::TruePose), ResultClass::Rejected);
    EXPECT_EQ(classify_result(false, PoseLabel::Inaccurate), ResultClass::Rejected);
    EXPECT_EQ(classify_result(true, PoseLabel::TruePose), ResultClass::AcceptedAccurate);
    EXPECT_EQ(classify_result(true, PoseLabel::SymmetryEquivalent),
              ResultClass::AcceptedSymmetryEquivalent);
    EXPECT_EQ(classify_result(true, PoseLabel::Inaccurate), ResultClass::AcceptedInaccurate);
}

// ---- symmetry -----------------------------------------------------------

TEST(BenchmarkSymmetry, FixtureSymmetriesAreVerifiedAgainstTheSurface) {
    const SymmetrySet& box = fixtures().box.symmetry;
    ASSERT_EQ(box.poses.size(), 4u);  // identity + three 180-degree rotations
    for (std::size_t k = 0; k < 3; ++k) {
        EXPECT_TRUE(box.candidate_verified[k]);
        EXPECT_LT(box.candidate_max_surface_deviation_mm[k], kTolMm);
    }
    const SymmetrySet& lp = fixtures().lprism.symmetry;
    ASSERT_EQ(lp.poses.size(), 1u);  // identity only
    for (std::size_t k = 0; k < 3; ++k) {
        EXPECT_FALSE(lp.candidate_verified[k]);
        EXPECT_GT(lp.candidate_max_surface_deviation_mm[k], 1.0);  // far from the surface
    }
    // Every verified symmetry is a proper rotation, an involution.
    for (const RigidTransform& S : box.poses) {
        EXPECT_NEAR(S.rotation().determinant(), 1.0, 1e-14);
        EXPECT_LT((S.compose(S).homogeneous() - Eigen::Matrix4d::Identity()).cwiseAbs().maxCoeff(),
                  1e-13);
    }
}

TEST(BenchmarkSymmetry, VerificationUsesTheSurfaceNotTheTriangulation) {
    // The box with the diagonal of every face split the other way: the vertex
    // set and the surface are unchanged, the connectivity differs.
    const TriangleMesh& ref = fixtures().box.mesh;
    std::vector<TriangleMesh::Triangle> tris = ref.triangles();
    for (std::size_t i = 0; i + 1 < tris.size(); i += 2) {
        // Triangles (a b c), (d e f) of one face share a diagonal; re-split by
        // rotating the vertex roles when the pair forms a quadrilateral.
        std::set<int> quad(tris[i].begin(), tris[i].end());
        quad.insert(tris[i + 1].begin(), tris[i + 1].end());
        if (quad.size() != 4) continue;
        std::vector<int> shared;
        for (int v : tris[i]) {
            if (std::find(tris[i + 1].begin(), tris[i + 1].end(), v) != tris[i + 1].end()) shared.push_back(v);
        }
        if (shared.size() != 2) continue;
        int only0 = -1, only1 = -1;
        for (int v : tris[i]) if (v != shared[0] && v != shared[1]) only0 = v;
        for (int v : tris[i + 1]) if (v != shared[0] && v != shared[1]) only1 = v;
        tris[i] = {only0, only1, shared[0]};
        tris[i + 1] = {only1, only0, shared[1]};
    }
    TriangleMesh flipped;
    ASSERT_TRUE(TriangleMesh::from_arrays(ref.vertices_mm(), tris, flipped).is_ok());
    SymmetrySet s;
    ASSERT_TRUE(verify_symmetry_candidates(flipped, kSymmetrySurfaceSamples, kSymmetryToleranceMm, s).is_ok());
    EXPECT_EQ(s.poses.size(), 4u);
}

TEST(BenchmarkSymmetry, EquivalentAndIncorrectPosesAreDistinguishedOnTheBox) {
    const FixtureGeometry& fx = fixtures().box;
    const GeneratedCase g = generate(make_spec(BenchmarkProtocol::AutomaticPipeline,
                                               BenchmarkFixture::Box, 1500, 0.0, 0.0,
                                               ViewKind::Disabled));
    const HarnessTruth& t = g.truth;
    const RigidTransform& T = t.T_scan_to_cad_true;
    const auto assess = [&](const RigidTransform& est) {
        return assess_pose(est, T, fx.symmetry.poses, t.eval_whole_part, t.eval_visible, t.scales);
    };
    // The true pose.
    PoseAssessment a = assess(T);
    EXPECT_EQ(a.label_fixed_ref, PoseLabel::TruePose);
    EXPECT_EQ(a.best_symmetry_index, 0u);
    EXPECT_EQ(classify_result(true, a.label_fixed_ref), ResultClass::AcceptedAccurate);
    // A symmetry-equivalent pose: large raw error, tiny adjusted error.
    for (std::size_t k = 1; k < fx.symmetry.poses.size(); ++k) {
        a = assess(fx.symmetry.poses[k].compose(T));
        EXPECT_EQ(a.label_fixed_ref, PoseLabel::SymmetryEquivalent) << k;
        EXPECT_EQ(a.label_sampling_relative, PoseLabel::SymmetryEquivalent) << k;
        EXPECT_EQ(a.best_symmetry_index, k);
        EXPECT_GT(a.raw_whole.disp_max_mm, 5.0);      // raw error is preserved
        EXPECT_LT(a.adjusted_whole.disp_max_mm, kTolMm);
        EXPECT_EQ(classify_result(true, a.label_fixed_ref), ResultClass::AcceptedSymmetryEquivalent);
    }
    // A genuinely incorrect pose: not equal to any symmetric image.
    const RigidTransform wrong = make_transform(Eigen::Matrix3d::Identity(), Vector3d(5.0, 0, 0))
                                     .compose(T);
    a = assess(wrong);
    EXPECT_EQ(a.label_fixed_ref, PoseLabel::Inaccurate);
    EXPECT_EQ(classify_result(true, a.label_fixed_ref), ResultClass::AcceptedInaccurate);
    // On the asymmetric L-prism the same box-style transformation is Inaccurate.
    const FixtureGeometry& lp = fixtures().lprism;
    const GeneratedCase gl = generate(make_spec(BenchmarkProtocol::AutomaticPipeline,
                                                BenchmarkFixture::LPrism, 1500, 0.0, 0.0,
                                                ViewKind::Disabled));
    const RigidTransform flip = fx.symmetry.poses[1];
    const PoseAssessment al =
        assess_pose(flip.compose(gl.truth.T_scan_to_cad_true), gl.truth.T_scan_to_cad_true,
                    lp.symmetry.poses, gl.truth.eval_whole_part, gl.truth.eval_visible, gl.truth.scales);
    EXPECT_EQ(al.label_fixed_ref, PoseLabel::Inaccurate);
}

// ---- record and CSV -----------------------------------------------------

std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool q = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (q) {
            if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') { cur += '"'; ++i; }
            else if (c == '"') q = false;
            else cur += c;
        } else if (c == '"') q = true;
        else if (c == ',') { out.push_back(cur); cur.clear(); }
        else cur += c;
    }
    out.push_back(cur);
    return out;
}

TEST(BenchmarkRecord, NotAvailableIsDistinctFromZeroAndNonFiniteIsRefused) {
    RunRecord r;
    EXPECT_TRUE(r.is_na("final_fitness"));
    r.set_real("final_fitness", 0.0);
    EXPECT_FALSE(r.is_na("final_fitness"));
    EXPECT_EQ(r.get("final_fitness"), "0");
    r.set_real("final_inlier_rmse_mm", std::optional<double>{});  // unavailable stays NA
    EXPECT_TRUE(r.is_na("final_inlier_rmse_mm"));
    EXPECT_TRUE(r.status().is_ok());
    std::string row;
    EXPECT_TRUE(serialize_csv_row(r, row).is_ok());

    RunRecord nan_rec;
    nan_rec.set_real("final_fitness", std::numeric_limits<double>::quiet_NaN());
    EXPECT_FALSE(nan_rec.status().is_ok());
    EXPECT_TRUE(nan_rec.is_na("final_fitness"));
    EXPECT_FALSE(serialize_csv_row(nan_rec, row).is_ok());
    RunRecord inf_rec;
    inf_rec.set_real("final_fitness", std::numeric_limits<double>::infinity());
    EXPECT_FALSE(serialize_csv_row(inf_rec, row).is_ok());
    RunRecord bad_col;
    bad_col.set_text("no_such_column", "x");
    EXPECT_FALSE(bad_col.status().is_ok());
    EXPECT_THROW((void)bad_col.get("no_such_column"), std::out_of_range);
}

TEST(BenchmarkRecord, CsvQuotingAndColumnConsistency) {
    EXPECT_EQ(csv_quote("plain"), "plain");
    EXPECT_EQ(csv_quote("a,b"), "\"a,b\"");
    EXPECT_EQ(csv_quote("say \"hi\""), "\"say \"\"hi\"\"\"");
    EXPECT_EQ(csv_quote("line\nbreak"), "\"line\nbreak\"");

    RunRecord r;
    r.set_text("message", "failed, \"quoted\"\nsecond line");
    std::string row;
    ASSERT_TRUE(serialize_csv_row(r, row).is_ok());
    EXPECT_EQ(std::count(row.begin(), row.end(), '\n'), 1);  // line breaks sanitised
    const std::vector<std::string> cells = split_csv_line(row.substr(0, row.size() - 1));
    const std::vector<std::string> header =
        split_csv_line(serialize_csv_header().substr(0, serialize_csv_header().size() - 1));
    ASSERT_EQ(cells.size(), header.size());
    ASSERT_EQ(header, benchmark_columns());
    const auto it = std::find(header.begin(), header.end(), "message");
    EXPECT_EQ(cells[static_cast<std::size_t>(it - header.begin())],
              "failed, \"quoted\" second line");
    // Unique column names; units appear in the names of dimensional columns.
    const std::set<std::string> uniq(header.begin(), header.end());
    EXPECT_EQ(uniq.size(), header.size());
}

TEST(BenchmarkRecord, SummaryKeepsEveryAttemptedRunInTheDenominator) {
    std::vector<RunRecord> v;
    const char* classes[] = {"ACCEPTED_ACCURATE", "ACCEPTED_SYMMETRY_EQUIVALENT",
                             "ACCEPTED_INACCURATE", "REJECTED", "REJECTED"};
    for (const char* c : classes) {
        RunRecord r;
        r.set_text("protocol", "A_local");
        r.set_text("config_id", "baseline");
        r.set_text("fixture", "box");
        r.set_text("condition_id", "base");
        r.set_text("method", "eigen_point_to_point");
        r.set_text("result_class", c);
        r.set_bool("quality_gate_accepted", std::string(c) != "REJECTED");
        v.push_back(r);
    }
    std::string csv;
    ASSERT_TRUE(serialize_summary_csv(v, csv).is_ok());
    std::istringstream in(csv);
    std::string header, line;
    std::getline(in, header);
    std::getline(in, line);
    const std::vector<std::string> h = split_csv_line(header), c = split_csv_line(line);
    const auto col = [&](const char* n) {
        return c[static_cast<std::size_t>(std::find(h.begin(), h.end(), n) - h.begin())];
    };
    EXPECT_EQ(col("n_attempted"), "5");
    EXPECT_EQ(col("n_true_pose_recovery"), "1");
    EXPECT_EQ(col("n_symmetry_equivalent_recovery"), "1");
    EXPECT_EQ(col("n_geometrically_correct"), "2");
    EXPECT_EQ(col("n_false_acceptance"), "1");
    EXPECT_EQ(col("n_rejected"), "2");
    EXPECT_EQ(col("n_quality_gate_accepted"), "3");
    RunRecord bad;
    bad.set_text("result_class", "SOMETHING_ELSE");
    std::vector<RunRecord> bv = {bad};
    EXPECT_FALSE(serialize_summary_csv(bv, csv).is_ok());
}

// ---- baseline preservation ---------------------------------------------

TEST(BenchmarkConfig, BaselineValuesAreThoseOfTheExistingValidation) {
    const auto p = make_baseline_auto_parameters('A', LocalRefinementMethod::Open3dPointToPlane, 5, 123.0);
    EXPECT_EQ(p.icp.correspondence.max_distance_mm, 12.0);
    EXPECT_EQ(p.icp.max_iterations, 1000u);
    EXPECT_EQ(p.icp.rotation_threshold_rad, 1e-8);
    EXPECT_EQ(p.icp.translation_threshold_mm, 1e-6);
    EXPECT_EQ(p.icp.min_fitness, 0.5);
    EXPECT_EQ(p.icp.max_inlier_rmse_mm, 2.0);
    EXPECT_EQ(p.icp.rmse_increase_tolerance_mm, 3.0 / 20.0);  // 0.15 mm
    EXPECT_EQ(p.icp.kabsch.coordinate_scale_mm, 123.0);
    EXPECT_EQ(p.global.max_inlier_rmse_mm, 1.5);
    EXPECT_EQ(p.global.seed, 5u);
    ASSERT_TRUE(p.point_to_plane.has_value());
    EXPECT_EQ(p.point_to_plane->target_normals.radius_mm, 7.5);
    EXPECT_EQ(p.point_to_plane->observability.tau_rel, 1e-4);
    const auto b = make_baseline_auto_parameters('B', LocalRefinementMethod::EigenPointToPoint, 6, 123.0);
    EXPECT_EQ(b.global.max_inlier_rmse_mm, 3.0);
    EXPECT_FALSE(b.point_to_plane.has_value());
    EXPECT_NEAR(b.icp.rmse_increase_tolerance_mm, 100.0 * 2.220446049250313e-16 * 123.0, 1e-30);
}

TEST(BenchmarkConfig, FrozenConfigurationIsPinnedValueByValue) {
    using registration::LocalRefinementMethod;
    const double scale = 123.0;
    const auto t = make_frozen_auto_parameters(LocalRefinementMethod::EigenTrimmedPointToPoint, 7, scale);
    // Global stage: FPFH + RANSAC at a 3 mm voxel, coarse configuration A.
    EXPECT_EQ(t.preprocessing.voxel_size_mm, 3.0);
    EXPECT_EQ(t.global.voxel_size_mm, 3.0);
    EXPECT_EQ(t.preprocessing.normal_radius_factor * t.preprocessing.voxel_size_mm, 7.5);
    EXPECT_EQ(t.preprocessing.fpfh_radius_factor * t.preprocessing.voxel_size_mm, 15.0);
    EXPECT_EQ(t.preprocessing.normal_max_nn, 50u);
    EXPECT_EQ(t.preprocessing.fpfh_max_nn, 300u);
    EXPECT_EQ(t.preprocessing.min_downsampled_points, 20u);
    EXPECT_EQ(t.preprocessing.rank_relative_tolerance, 0.01);
    EXPECT_EQ(t.preprocessing.rank_absolute_tolerance, 0.01);
    EXPECT_EQ(t.preprocessing.orientation_ambiguity_abs_cos, 0.05);
    ASSERT_TRUE(t.preprocessing.max_unsupported_exclusion_fraction.has_value());
    EXPECT_EQ(*t.preprocessing.max_unsupported_exclusion_fraction, 0.10);
    EXPECT_EQ(t.global.max_inlier_rmse_mm, 1.5);
    EXPECT_EQ(t.global.ransac_distance_factor, 1.5);
    EXPECT_EQ(t.global.evaluation_distance_factor, 1.0);
    EXPECT_EQ(t.global.edge_length_similarity, 0.9);
    EXPECT_EQ(t.global.sample_size, 3u);
    EXPECT_EQ(t.global.max_iterations, 100000u);
    EXPECT_EQ(t.global.confidence, 0.999);
    EXPECT_EQ(t.global.min_mutual_correspondences, 20u);
    EXPECT_EQ(t.global.min_geometric_correspondences, 20u);
    EXPECT_EQ(t.global.min_fitness, 0.5);
    EXPECT_EQ(t.global.kabsch.tau_rel, 1e-3);
    EXPECT_EQ(t.global.kabsch.tau_abs, 1e-6);
    EXPECT_EQ(t.global.kabsch.coordinate_scale_mm, 100.0);
    EXPECT_EQ(t.global.kabsch.rotation_tolerance, 1e-12);
    EXPECT_EQ(t.global.seed, 7u);
    // Local stage.
    EXPECT_EQ(t.icp.correspondence.max_distance_mm, 6.0);
    EXPECT_EQ(t.icp.correspondence.min_correspondences, 3u);
    EXPECT_EQ(t.icp.max_iterations, 1000u);
    EXPECT_EQ(t.icp.rotation_threshold_rad, 1e-8);
    EXPECT_EQ(t.icp.translation_threshold_mm, 1e-6);
    EXPECT_EQ(t.icp.min_fitness, 0.5);
    EXPECT_EQ(t.icp.max_inlier_rmse_mm, 2.0);
    EXPECT_EQ(t.icp.max_translation_from_initial_mm, 100.0);
    EXPECT_EQ(t.icp.max_rotation_from_initial_rad, 1.0);
    EXPECT_EQ(t.icp.kabsch.tau_rel, 1e-3);
    EXPECT_EQ(t.icp.kabsch.tau_abs, 1e-3);
    EXPECT_EQ(t.icp.kabsch.coordinate_scale_mm, scale);
    EXPECT_EQ(t.icp.kabsch.rotation_tolerance, 1e-12);
    // Selected method: trimmed point-to-point ICP.
    ASSERT_TRUE(t.trimmed.has_value());
    EXPECT_EQ(t.trimmed->retained_fraction, 0.90);
    EXPECT_EQ(t.trimmed->min_retained_correspondences, 20u);
    EXPECT_EQ(t.icp.rmse_increase_tolerance_mm, 0.15);
    EXPECT_FALSE(t.point_to_plane.has_value());
    // The other retained methods share the global stage, the exclusion and the
    // correspondence distance (matched configurations).
    for (LocalRefinementMethod m : {LocalRefinementMethod::EigenPointToPoint,
                                    LocalRefinementMethod::Open3dPointToPoint,
                                    LocalRefinementMethod::Open3dPointToPlane}) {
        const auto o = make_frozen_auto_parameters(m, 7, scale);
        EXPECT_FALSE(o.trimmed.has_value());
        EXPECT_EQ(o.icp.correspondence.max_distance_mm, 6.0);
        EXPECT_EQ(*o.preprocessing.max_unsupported_exclusion_fraction, 0.10);
        EXPECT_EQ(o.global.max_inlier_rmse_mm, 1.5);
        EXPECT_EQ(o.global.voxel_size_mm, 3.0);
        EXPECT_EQ(o.point_to_plane.has_value(), m == LocalRefinementMethod::Open3dPointToPlane);
    }
    EXPECT_EQ(make_frozen_auto_parameters(LocalRefinementMethod::Open3dPointToPlane, 7, scale)
                  .icp.rmse_increase_tolerance_mm, 3.0 / 20.0);
}

// ---- runs ---------------------------------------------------------------

// The mini plan: the smoke plan (one controlled Protocol A case with four
// methods and the automatic pipeline on both fixtures).
BenchmarkPlan mini_plan() { return make_benchmark_plan(BenchmarkSet::Smoke); }

class BenchmarkRuns : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        plan_ = new BenchmarkPlan(mini_plan());
        RunContext ctx;
        ctx.code_revision = "test-revision";
        ctx.set_name = "mini";
        out_root_ = new std::string((fs::temp_directory_path() /
                                     ("bench_mini_" + std::to_string(::getpid()))).string());
        first_ = new std::vector<RunRecord>();
        second_ = new std::vector<RunRecord>();
        const Status s1 = run_plan(*plan_, fixtures(), ctx, *out_root_, *first_);
        ASSERT_TRUE(s1.is_ok()) << s1.message();
        const Status s2 = run_plan(*plan_, fixtures(), ctx, "", *second_);
        ASSERT_TRUE(s2.is_ok()) << s2.message();
    }
    static void TearDownTestSuite() {
        std::error_code ec;
        if (out_root_) fs::remove_all(*out_root_, ec);
        delete plan_; delete out_root_; delete first_; delete second_;
    }
    static BenchmarkPlan* plan_;
    static std::string* out_root_;
    static std::vector<RunRecord>* first_;
    static std::vector<RunRecord>* second_;
};
BenchmarkPlan* BenchmarkRuns::plan_ = nullptr;
std::string* BenchmarkRuns::out_root_ = nullptr;
std::vector<RunRecord>* BenchmarkRuns::first_ = nullptr;
std::vector<RunRecord>* BenchmarkRuns::second_ = nullptr;

TEST_F(BenchmarkRuns, EveryAttemptedRunIsRecordedWithOneOfFourClasses) {
    ASSERT_EQ(first_->size(), plan_->runs.size());
    ASSERT_EQ(first_->size(), 6u);
    const std::set<std::string> classes = {"ACCEPTED_ACCURATE", "ACCEPTED_SYMMETRY_EQUIVALENT",
                                           "ACCEPTED_INACCURATE", "REJECTED"};
    std::set<std::string> ids;
    for (const RunRecord& r : *first_) {
        EXPECT_TRUE(classes.count(r.get("result_class"))) << r.get("run_id");
        EXPECT_TRUE(ids.insert(r.get("run_id")).second);
        // Consistency of the four distinct notions.
        const bool accepted = r.get("quality_gate_accepted") == "1";
        EXPECT_EQ(accepted, r.get("result_class") != "REJECTED") << r.get("run_id");
        EXPECT_EQ(accepted, !r.is_na("final_rotation_error_rad")) << r.get("run_id");
        EXPECT_EQ(accepted, !r.is_na("pose_label_fixed_ref")) << r.get("run_id");
        if (accepted) {
            EXPECT_TRUE(r.is_na("diag_pose_source"));
        }
        if (r.get("result_class") == "ACCEPTED_ACCURATE") {
            EXPECT_EQ(r.get("pose_label_fixed_ref"), "TRUE_POSE");
            // Label recomputed from the recorded numbers (L-prism: no symmetry).
            const double h = std::stod(r.get("accuracy_scale_fixed_ref_mm"));
            const double L = std::stod(r.get("bbox_diagonal_mm"));
            EXPECT_LE(std::stod(r.get("final_disp_max_whole_mm")), h);
            EXPECT_LE(std::stod(r.get("final_rotation_error_rad")), h / L);
        }
        if (!accepted) {
            EXPECT_TRUE(r.is_na("final_fitness"));
            EXPECT_TRUE(r.is_na("final_disp_rms_whole_mm"));
        }
        // Convergence is not acceptance: a rejected run may have met the rule.
        if (r.get("stopping_rule_met") == "0") {
            EXPECT_FALSE(accepted);
        }
    }
}

TEST_F(BenchmarkRuns, InputsAndInitialisationAreIdenticalAcrossMethods) {
    std::map<std::string, std::set<std::string>> scan, cad, init;
    for (const RunRecord& r : *first_) {
        scan[r.get("case_id")].insert(r.get("scan_input_hash"));
        cad[r.get("case_id")].insert(r.get("cad_input_hash"));
        init[r.get("case_id")].insert(r.get("local_init_hash"));
    }
    ASSERT_EQ(scan.size(), 3u);
    for (const auto& kv : scan) EXPECT_EQ(kv.second.size(), 1u) << kv.first;
    for (const auto& kv : cad) EXPECT_EQ(kv.second.size(), 1u) << kv.first;
    for (const auto& kv : init) EXPECT_EQ(kv.second.size(), 1u) << kv.first;
    // Protocol A carries the controlled initialisation, Protocol B none.
    EXPECT_NE(*init["A_smoke_l_prism_nominal_r00"].begin(), kNotAvailable);
    EXPECT_EQ(*init["B_smoke_l_prism_nominal_r00"].begin(), kNotAvailable);
    EXPECT_EQ(*init["B_smoke_box_nominal_r00"].begin(), kNotAvailable);
    std::set<std::string> methods;
    for (const RunRecord& r : *first_) {
        if (r.get("protocol") == "A_local") methods.insert(r.get("method"));
        // The configuration actually used is recorded, not assumed.
        EXPECT_EQ(r.get("icp_correspondence_distance_mm"), "6");
        EXPECT_EQ(r.get("config_id"), "frozen");
        EXPECT_EQ(r.get("icp_max_iterations"), "1000");
        if (r.get("protocol") == "A_local") {
            EXPECT_FALSE(r.is_na("init_rotation_requested_rad"));
            EXPECT_TRUE(r.is_na("ransac_seed"));
            EXPECT_TRUE(r.is_na("coarse_config"));
            EXPECT_TRUE(r.is_na("stage_global_registration"));
            EXPECT_TRUE(r.is_na("t_global_registration_s"));
            EXPECT_EQ(r.get("stage_local_refinement") == "NOT_RUN", false);
            // Controlled initialisation as requested.
            EXPECT_NEAR(std::stod(r.get("init_measured_rotation_error_rad")),
                        std::stod(r.get("init_rotation_requested_rad")), 1e-9);
            EXPECT_NEAR(std::stod(r.get("init_measured_centroid_displacement_mm")),
                        std::stod(r.get("init_centroid_translation_requested_mm")), 1e-9);
        } else {
            EXPECT_TRUE(r.is_na("init_seed"));
            EXPECT_TRUE(r.is_na("init_rotation_requested_rad"));
            EXPECT_TRUE(r.is_na("init_rotation_axis_x"));
            EXPECT_EQ(r.get("coarse_config"), "A");
            EXPECT_EQ(r.get("method"), "eigen_trimmed_point_to_point");
            EXPECT_FALSE(r.is_na("ransac_seed"));
        }
    }
    EXPECT_EQ(methods.size(), 4u);
}

TEST_F(BenchmarkRuns, TimingColumnsSeparateOptimizerNormalsAndTotal) {
    for (const RunRecord& r : *first_) {
        const bool plane = r.get("method") == "open3d_point_to_plane";
        // Point-to-point methods never prepare normals; point-to-plane always
        // does in Protocol A and only when the stage is reached in Protocol B.
        if (!plane) {
            EXPECT_TRUE(r.is_na("t_target_normals_s")) << r.get("run_id");
        }
        if (plane && r.get("protocol") == "A_local") {
            EXPECT_FALSE(r.is_na("t_target_normals_s")) << r.get("run_id");
        }
        if (!r.is_na("t_local_optimizer_s")) {
            const double normals = r.is_na("t_target_normals_s") ? 0.0 : std::stod(r.get("t_target_normals_s"));
            EXPECT_NEAR(std::stod(r.get("t_local_total_s")),
                        normals + std::stod(r.get("t_local_optimizer_s")), 1e-9);
        }
        EXPECT_FALSE(r.is_na("t_run_total_s"));
    }
}

TEST_F(BenchmarkRuns, NonTimingColumnsAreReproducibleInTheSameBuild) {
    ASSERT_EQ(first_->size(), second_->size());
    const std::vector<std::string>& cols = benchmark_columns();
    for (std::size_t i = 0; i < first_->size(); ++i) {
        for (std::size_t c = 0; c < cols.size(); ++c) {
            if (cols[c].rfind("t_", 0) == 0) continue;  // wall-clock times
            EXPECT_EQ((*first_)[i].cells()[c], (*second_)[i].cells()[c])
                << (*first_)[i].get("run_id") << " " << cols[c];
        }
    }
}

TEST_F(BenchmarkRuns, FilesAreWrittenWithMatchingRowsAndCompletionMarker) {
    const fs::path root(*out_root_);
    for (const char* f : {"manifest.json", "runs.csv", "summary.csv", "COMPLETE"}) {
        EXPECT_TRUE(fs::exists(root / f)) << f;
    }
    std::ifstream in(root / "runs.csv");
    std::string line;
    std::getline(in, line);
    EXPECT_EQ(line + "\n", serialize_csv_header());
    std::size_t rows = 0;
    while (std::getline(in, line)) {
        const std::vector<std::string> cells = split_csv_line(line);
        ASSERT_EQ(cells.size(), benchmark_columns().size());
        EXPECT_EQ(cells, (*first_)[rows].cells());
        for (const std::string& c : cells) {
            std::string lower = c;
            std::transform(lower.begin(), lower.end(), lower.begin(),
                           [](unsigned char ch) { return std::tolower(ch); });
            EXPECT_TRUE(lower != "nan" && lower != "-nan" && lower != "inf" && lower != "-inf") << c;
        }
        ++rows;
    }
    EXPECT_EQ(rows, first_->size());
    // An existing output root is refused (nothing is overwritten).
    std::vector<RunRecord> again;
    EXPECT_FALSE(run_plan(*plan_, fixtures(), RunContext{}, *out_root_, again).is_ok());
    // The configured backend thread limit is recorded for every run (both
    // protocols) and agrees with the manifest; no observed count is claimed.
    {
        std::ifstream mf0(root / "manifest.json");
        const std::string m0((std::istreambuf_iterator<char>(mf0)), std::istreambuf_iterator<char>());
        const std::string key = "\"backend_max_threads_configured\": ";
        const std::size_t pos = m0.find(key);
        ASSERT_NE(pos, std::string::npos);
        const std::string configured = m0.substr(pos + key.size(), m0.find(',', pos) - pos - key.size());
        ASSERT_FALSE(configured.empty());
        for (const RunRecord& r : *first_) {
            EXPECT_EQ(r.get("backend_max_threads"), configured) << r.get("run_id");
        }
        EXPECT_EQ(m0.find("observed_process_threads"), std::string::npos);
        const std::vector<std::string>& cc = benchmark_columns();
        EXPECT_EQ(std::count(cc.begin(), cc.end(), std::string("backend_max_threads")), 1);
    }
    // The manifest records the actual configuration values.
    std::ifstream mf(root / "manifest.json");
    const std::string manifest((std::istreambuf_iterator<char>(mf)), std::istreambuf_iterator<char>());
    for (const char* needle :
         {"\"icp.correspondence.max_distance_mm\": \"6\"", "\"icp.max_iterations\": \"1000\"",
          "\"icp.rmse_increase_tolerance_mm\": \"0.15\"", "\"global.max_inlier_rmse_mm\": \"1.5\"",
          "\"trimmed.retained_fraction\": \"0.9\"",
          "\"preprocessing.max_unsupported_exclusion_fraction\": \"0.1\"",
          "\"code_revision\": \"test-revision\"",
          "\"omp_num_threads_env\"", "\"open3d_version\": \"", "open3d_version_provenance",
          "configure time", "backend_max_threads_configured", "\"observed_worker_threads\": "
          "\"not measured", "rot180_about_bbox_x", "\"set\": \"mini\"",
          "not validated industrial scanner", "facing-only", "not ray-cast occlusion",
          "SUPPORT_FACE_REMOVED", "whole-part"}) {
        EXPECT_NE(manifest.find(needle), std::string::npos) << needle;
    }
}

TEST_F(BenchmarkRuns, TrimmedRunsRecordTheirConfigurationAndFiniteDiagnostics) {
    const RunRecord* trimmed_a = nullptr;
    const RunRecord* eigen_a = nullptr;
    for (const RunRecord& r : *first_) {
        if (r.get("protocol") != "A_local") continue;
        if (r.get("method") == "eigen_trimmed_point_to_point") trimmed_a = &r;
        if (r.get("method") == "eigen_point_to_point") eigen_a = &r;
    }
    ASSERT_NE(trimmed_a, nullptr);
    ASSERT_NE(eigen_a, nullptr);
    const RunRecord& tr = *trimmed_a;
    EXPECT_EQ(std::stod(tr.get("robust_retained_fraction_requested")), 0.9);
    EXPECT_EQ(tr.get("robust_min_retained_correspondences"), "20");
    EXPECT_EQ(std::stod(tr.get("icp_rmse_increase_tolerance_mm")), 0.15);
    EXPECT_EQ(std::stod(tr.get("icp_correspondence_distance_mm")), 6.0);
    EXPECT_EQ(tr.get("trim_rejection_stage"), "none");
    ASSERT_FALSE(tr.is_na("trim_final_retained_count"));
    const double fit = std::stod(tr.get("final_fitness"));
    const double ret_src = std::stod(tr.get("trim_final_retained_fraction_of_source"));
    const double ret_acc = std::stod(tr.get("trim_final_retained_fraction_of_accepted"));
    EXPECT_NEAR(ret_src, ret_acc * fit, 1e-12);  // h/N = (h/M)(M/N): distinct denominators
    EXPECT_LE(ret_acc, 1.0);
    // The other methods carry no trimmed configuration columns.
    EXPECT_TRUE(eigen_a->is_na("robust_retained_fraction_requested"));
    EXPECT_TRUE(eigen_a->is_na("trim_rejection_stage"));
    // CSV values are text with about 12 significant digits: relative comparison.
    const double expected_tol = 100.0 * 2.220446049250313e-16 * std::stod(eigen_a->get("kabsch_scale_mm"));
    EXPECT_NEAR(std::stod(eigen_a->get("icp_rmse_increase_tolerance_mm")), expected_tol,
                1e-9 * expected_tol);
    // Same inputs and initialisation for every method of the case.
    EXPECT_EQ(tr.get("scan_input_hash"), eigen_a->get("scan_input_hash"));
    EXPECT_EQ(tr.get("local_init_hash"), eigen_a->get("local_init_hash"));
}

TEST_F(BenchmarkRuns, ResultIntegrityIsRecordedForAcceptedAndRejectedRuns) {
    // Numerical-domain bound (SPEC 15.1, which allows a different multiplier c
    // with written justification): 1e-12, the rotation tolerance of
    // RigidTransform and of the ICP stages, i.e. about 4500 eps. Fixture: the
    // smoke runs; observed residuals of the final estimated rotation (an
    // accumulation of up to 1000 incremental rotations) are up to 3.3e-14 here
    // and up to 4.3e-14 over the 138 evaluation runs, so the safety factor is
    // about 23. The default c = 100 (2.2e-14) is exceeded by that accumulation.
    const double kOrthonormalityBound = 1e-12;
    for (const RunRecord& r : *first_) {
        const bool accepted = r.get("quality_gate_accepted") == "1";
        if (accepted) {
            EXPECT_EQ(r.get("transform_finite"), "1") << r.get("run_id");
            EXPECT_LE(std::stod(r.get("transform_orthonormality_error")), kOrthonormalityBound)
                << r.get("run_id");
            EXPECT_LE(std::stod(r.get("transform_determinant_error")), kOrthonormalityBound)
                << r.get("run_id");
            EXPECT_TRUE(r.is_na("failure_result_unchanged"));
        } else {
            EXPECT_EQ(r.get("failure_result_unchanged"), "1") << r.get("run_id");
            EXPECT_TRUE(r.is_na("transform_finite"));
            EXPECT_NE(r.get("outcome"), "Success");
            EXPECT_NE(r.get("failed_component"), "None");
        }
    }
}

TEST(BenchmarkFailures, RejectedGlobalResultNeverInitialisesLocalRefinement) {
    // An unsatisfiable coarse RMSE gate: RANSAC candidates are rejected, so the
    // pipeline must stop before local refinement and no pose is evaluated.
    const BenchmarkPlan smoke = make_benchmark_plan(BenchmarkSet::Smoke);
    const CaseSpec cs = smoke_case(smoke, "B_smoke_l_prism_nominal_r00");
    const GeneratedCase g = generate(cs);
    RunSpec rs;
    rs.coarse_config = 'A';
    rs.method = LocalRefinementMethod::EigenPointToPoint;
    auto params = make_frozen_auto_parameters(rs.method, cs.seeds.ransac, g.truth.kabsch_scale_mm);
    params.global.max_inlier_rmse_mm = 1e-9;
    RunRecord rec;
    ASSERT_TRUE(run_single_with(fixtures().lprism, g, cs, rs, params, RunContext{}, rec).is_ok());
    EXPECT_EQ(rec.get("outcome"), "GlobalRegistrationFailed");
    EXPECT_EQ(rec.get("failed_component"), "GlobalRegistration");
    EXPECT_EQ(rec.get("coarse_accepted"), "0");
    EXPECT_EQ(rec.get("stage_global_registration"), "FAILED");
    EXPECT_EQ(rec.get("stage_local_refinement"), "NOT_RUN");
    EXPECT_EQ(rec.get("stage_final_assessment"), "NOT_RUN");
    EXPECT_TRUE(rec.is_na("t_local_optimizer_s"));  // not run: NA, not 0
    EXPECT_TRUE(rec.is_na("iteration_count"));
    EXPECT_EQ(rec.get("result_class"), "REJECTED");
    EXPECT_TRUE(rec.is_na("diag_pose_source"));  // no transformation evaluated
    EXPECT_TRUE(rec.is_na("coarse_rotation_error_rad"));
    EXPECT_TRUE(rec.is_na("final_rotation_error_rad"));
    EXPECT_FALSE(rec.is_na("message"));
    EXPECT_EQ(rec.get("failure_result_unchanged"), "1");  // no usable transformation delivered
    std::string row;
    EXPECT_TRUE(serialize_csv_row(rec, row).is_ok());  // the failed run is exportable
}

TEST(BenchmarkFailures, AcceptedCoarseResultIsTheOnlyInitialiserOfRefinement) {
    // Find a replicate whose coarse result is accepted (configuration B), then
    // check independently that the pipeline's refined transformation equals a
    // direct ICP started from the accepted coarse transformation.
    bool checked = false;
    for (std::uint32_t rep = 0; rep < 6 && !checked; ++rep) {
        CaseSpec cs = make_spec(BenchmarkProtocol::AutomaticPipeline, BenchmarkFixture::LPrism, 6000,
                                0.0, 0.0, ViewKind::Disabled, rep);
        const GeneratedCase g = generate(cs);
        const auto params = make_baseline_auto_parameters('B', LocalRefinementMethod::EigenPointToPoint,
                                                          cs.seeds.ransac, g.truth.kabsch_scale_mm);
        registration::AutoRegistrationResult result;
        registration::AutoRegistrationDiagnostics d;
        (void)registration::run_auto_registration(g.inputs.scan_mm, g.inputs.cad_mm, params, result, d);
        if (!d.coarse_transform_valid || d.outcome != registration::AutoRegistrationOutcome::Success) continue;
        registration::IcpResult direct;
        registration::IcpDiagnostics dd;
        ASSERT_TRUE(registration::run_icp_point_to_point(g.inputs.scan_mm, g.inputs.cad_mm,
                                                         d.T_scan_to_cad_coarse, params.icp, direct, dd)
                        .is_ok());
        EXPECT_LT((direct.T_scan_to_cad_est.homogeneous() - result.T_scan_to_cad_est.homogeneous())
                      .cwiseAbs().maxCoeff(), 1e-12);
        EXPECT_EQ(direct.iteration_count, d.icp().iterations.size());
        checked = true;
    }
    EXPECT_TRUE(checked) << "no accepted coarse result in six replicates";
}

TEST(BenchmarkFailures, ConvergedButGateRejectedRunKeepsDiagnosticsSeparate) {
    // An unsatisfiable final RMSE gate: the optimizer may converge, but the
    // result is not accepted and is never counted as a recovery.
    const BenchmarkPlan smoke = make_benchmark_plan(BenchmarkSet::Smoke);
    const CaseSpec cs = smoke_case(smoke, "A_smoke_l_prism_nominal_r00");
    const GeneratedCase g = generate(cs);
    RunSpec rs;
    rs.coarse_config = '-';
    rs.method = LocalRefinementMethod::EigenPointToPoint;
    auto params = make_frozen_auto_parameters(rs.method, 0u, g.truth.kabsch_scale_mm);
    params.icp.max_inlier_rmse_mm = 1e-9;
    RunRecord rec;
    ASSERT_TRUE(run_single_with(fixtures().lprism, g, cs, rs, params, RunContext{}, rec).is_ok());
    EXPECT_EQ(rec.get("quality_gate_accepted"), "0");
    EXPECT_EQ(rec.get("result_class"), "REJECTED");
    EXPECT_EQ(rec.get("outcome"), "LocalRefinementFailed");
    EXPECT_EQ(rec.get("component_outcome"), "QualityFailed");
    EXPECT_EQ(rec.get("stopping_rule_met"), "1");  // numerical convergence != acceptance
    EXPECT_TRUE(rec.is_na("pose_label_fixed_ref"));
    EXPECT_TRUE(rec.is_na("final_disp_max_whole_mm"));
    // Diagnostic pose of the last evaluated transformation, clearly separate.
    EXPECT_EQ(rec.get("diag_pose_source"), "local_last_evaluated");
    EXPECT_FALSE(rec.is_na("diag_disp_max_whole_mm"));
    EXPECT_FALSE(rec.is_na("diag_rotation_error_rad"));
}

// ---- ground-truth separation --------------------------------------------

std::string read_text(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
}

TEST(BenchmarkIsolation, RegistrationSourcesDoNotReferenceSimulationOrBenchmark) {
    const fs::path src(SCAN_TO_CAD_SOURCE_DIR);
    std::size_t scanned = 0;
    for (const char* dir : {"include/registration", "src/registration", "include/adapters", "adapters"}) {
        for (const auto& e : fs::recursive_directory_iterator(src / dir)) {
            if (!e.is_regular_file()) continue;
            const std::string text = read_text(e.path());
            ++scanned;
            EXPECT_EQ(text.find("#include \"sim/"), std::string::npos) << e.path();
            EXPECT_EQ(text.find("#include \"validation/"), std::string::npos) << e.path();
            for (const char* token : {"T_scan_to_cad_true", "T_cad_to_scan_true", "ground_truth.csv",
                                      "simulation_manifest", "HarnessTruth", "GeneratedCase"}) {
                EXPECT_EQ(text.find(token), std::string::npos) << e.path() << " " << token;
            }
        }
    }
    EXPECT_GE(scanned, 15u);
}

TEST(BenchmarkIsolation, RegistrationCallsReceiveOnlyCloudsAndConfiguration) {
    // The runner passes registration components gc.inputs (two clouds), the
    // configuration and, for Protocol A, gc.local_init; the truth is touched
    // only after the call. Checked structurally on the runner source.
    const std::string text = read_text(fs::path(SCAN_TO_CAD_SOURCE_DIR) / "src/validation/benchmark_runner.cpp");
    EXPECT_NE(text.find("run_auto_registration(gc.inputs.scan_mm, gc.inputs.cad_mm,"), std::string::npos);
    EXPECT_NE(text.find("run_icp_point_to_point(gc.inputs.scan_mm, gc.inputs.cad_mm, *gc.local_init,"), std::string::npos);
    EXPECT_NE(text.find("run_icp_open3d(gc.inputs.scan_mm, gc.inputs.cad_mm, normals,"), std::string::npos);
    // The Protocol B function never mentions the controlled initialisation.
    const std::size_t b = text.find("Status run_protocol_b(");
    const std::size_t e = text.find("}  // namespace", b);
    ASSERT_NE(b, std::string::npos);
    ASSERT_NE(e, std::string::npos);
    const std::string body = text.substr(b, e - b);
    EXPECT_EQ(body.find("local_init"), std::string::npos);
    EXPECT_EQ(body.find("T_init"), std::string::npos);
}

}  // namespace
