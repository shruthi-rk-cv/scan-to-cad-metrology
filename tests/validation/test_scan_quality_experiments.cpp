// Focused tests of the scan-quality experiments (validation/scan_quality_*.hpp;
// docs/scan_quality_validation.md). Numerical test tolerances below are test
// domain constants (SPEC §12); they share nothing with the manufacturing
// tolerance of the experiments. The simulator assumptions behind the analytic
// references and the seed pairing are verified empirically here, not assumed.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "sim/scan_simulator.hpp"
#include "validation/scan_quality_experiments.hpp"
#include "validation/scan_quality_metrics.hpp"

namespace {

using namespace scan_to_cad;
using namespace scan_to_cad::validation;
namespace fs = std::filesystem;

const std::string kCad = std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";
constexpr double kTightMm = 1e-12;  // test-domain bound for double-precision identities

// ---------------------------------------------------------------- metrics

TEST(ScanQualityMetrics, Type7PercentilesMatchHandComputedValues) {
    const std::vector<double> v{1.0, 2.0, 3.0, 4.0};
    EXPECT_DOUBLE_EQ(percentile_type7(v, 0.50), 2.5);
    EXPECT_NEAR(percentile_type7(v, 0.95), 3.85, 1e-15);
    EXPECT_NEAR(percentile_type7(v, 0.99), 3.97, 1e-15);
    EXPECT_DOUBLE_EQ(percentile_type7({7.0}, 0.95), 7.0);
}

TEST(ScanQualityMetrics, ErrorSummaryUsesExplicitPopulationAndPoolsExactly) {
    const ErrorSummary s = summarize_errors({-1.0, 2.0, -3.0});
    EXPECT_EQ(s.n, 3u);
    EXPECT_NEAR(*s.bias, -2.0 / 3.0, 1e-15);
    EXPECT_NEAR(*s.mae, 2.0, 1e-15);
    EXPECT_NEAR(*s.rmse, std::sqrt(14.0 / 3.0), 1e-15);
    EXPECT_DOUBLE_EQ(*s.max_abs, 3.0);
    EXPECT_DOUBLE_EQ(*s.min_signed, -3.0);
    EXPECT_DOUBLE_EQ(*s.max_signed, 2.0);
    EXPECT_DOUBLE_EQ(*s.p50_abs, 2.0);
    // Pooling two populations through the stored sums equals the pooled summary.
    const ErrorSummary a = summarize_errors({1.0, 2.0});
    const ErrorSummary b = summarize_errors({-4.0, 0.5, 3.0});
    const ErrorSummary all = summarize_errors({1.0, 2.0, -4.0, 0.5, 3.0});
    EXPECT_NEAR((a.sum + b.sum) / 5.0, *all.bias, 1e-15);
    EXPECT_NEAR(std::sqrt((a.sum_sq + b.sum_sq) / 5.0), *all.rmse, 1e-15);
    EXPECT_NEAR((a.sum_abs + b.sum_abs) / 5.0, *all.mae, 1e-15);
    // An empty population has no statistics (never zero).
    const ErrorSummary e = summarize_errors({});
    EXPECT_EQ(e.n, 0u);
    EXPECT_FALSE(e.bias.has_value());
    EXPECT_FALSE(e.rmse.has_value());
    EXPECT_FALSE(e.p95_abs.has_value());
}

TEST(ScanQualityMetrics, ReferenceLabelsHaveABoundaryClass) {
    const double t = 0.25, g = 1e-9;
    EXPECT_EQ(reference_label(0.3, t, t, g), RefLabel::Positive);
    EXPECT_EQ(reference_label(-0.3, t, t, g), RefLabel::Positive);
    EXPECT_EQ(reference_label(0.1, t, t, g), RefLabel::Negative);
    EXPECT_EQ(reference_label(0.25, t, t, g), RefLabel::Boundary);
    EXPECT_EQ(reference_label(-0.25 + 5e-10, t, t, g), RefLabel::Boundary);
    EXPECT_EQ(reference_label(0.25 + 2e-9, t, t, g), RefLabel::Positive);
}

TEST(ScanQualityMetrics, ConfusionAccountsForEveryPointAndUsesNaForUndefined) {
    ConfusionCounts c;
    for (int i = 0; i < 8; ++i) c.add(RefLabel::Positive, Prediction::OutOfTolerance);   // TP
    for (int i = 0; i < 2; ++i) c.add(RefLabel::Positive, Prediction::InTolerance);      // FN
    c.add(RefLabel::Positive, Prediction::Indeterminate);                                // U+
    c.add(RefLabel::Positive, Prediction::QueryFailed);                                  // U+
    for (int i = 0; i < 3; ++i) c.add(RefLabel::Negative, Prediction::OutOfTolerance);   // FP
    for (int i = 0; i < 90; ++i) c.add(RefLabel::Negative, Prediction::InTolerance);     // TN
    c.add(RefLabel::Negative, Prediction::NonFinite);                                    // U-
    c.add(RefLabel::Boundary, Prediction::OutOfTolerance);
    c.add(RefLabel::Boundary, Prediction::Indeterminate);
    EXPECT_EQ(c.total(), 8u + 2u + 2u + 3u + 90u + 1u + 2u);
    EXPECT_TRUE(c.consistent());
    EXPECT_EQ(c.unresolved_total(), 2u + 1u + 1u);
    EXPECT_EQ(c.boundary_total(), 2u);
    EXPECT_NEAR(*c.precision_resolved(), 8.0 / 11.0, 1e-15);
    EXPECT_NEAR(*c.recall_resolved(), 8.0 / 10.0, 1e-15);
    EXPECT_NEAR(*c.recall_conservative(), 8.0 / 12.0, 1e-15);
    EXPECT_NEAR(*c.fpr_resolved(), 3.0 / 93.0, 1e-15);
    EXPECT_NEAR(*c.unresolved_rate_positive(), 2.0 / 12.0, 1e-15);
    EXPECT_NEAR(*c.unresolved_rate_negative(), 1.0 / 94.0, 1e-15);
    ConfusionCounts none;
    none.add(RefLabel::Negative, Prediction::InTolerance);
    EXPECT_FALSE(none.precision_resolved().has_value());  // no predicted positive
    EXPECT_FALSE(none.recall_resolved().has_value());     // no reference positive
    EXPECT_DOUBLE_EQ(*none.fpr_resolved(), 0.0);
}

TEST(ScanQualityMetrics, AnalyticBoxSignedDistanceAtKnownPoints) {
    EXPECT_DOUBLE_EQ(analytic_box_signed_distance({20.0, 12.5, 5.0}), -5.0);
    EXPECT_DOUBLE_EQ(analytic_box_signed_distance({20.0, 12.5, 10.6}), 0.6);
    EXPECT_DOUBLE_EQ(analytic_box_signed_distance({20.0, 12.5, 9.5}), -0.5);
    EXPECT_NEAR(analytic_box_signed_distance({-1.0, -1.0, -1.0}), std::sqrt(3.0), 1e-15);
    EXPECT_NEAR(analytic_box_signed_distance({-3.0, -4.0, 5.0}), 5.0, 1e-15);
    EXPECT_DOUBLE_EQ(analytic_box_signed_distance({0.0, 3.0, 4.0}), 0.0);
}

// ----------------------------------------------------------- design table

TEST(ScanQualityDesign, CellTableMatchesTheApprovedMatrix) {
    const std::vector<CellSpec> cells = experiment_cells();
    ASSERT_EQ(cells.size(), 66u);
    std::map<std::string, std::size_t> per_group;
    std::set<std::string> ids;
    for (const CellSpec& c : cells) {
        ++per_group[c.group];
        ids.insert(c.id);
        EXPECT_EQ(seeds_of(c), 5);
    }
    EXPECT_EQ(ids.size(), 66u);
    const std::map<std::string, std::size_t> expected{{"E", 12}, {"P", 12}, {"N", 12}, {"Z", 8},
                                                      {"O", 8},  {"A", 7},  {"C1", 4}, {"C2", 3}};
    EXPECT_EQ(per_group, expected);
    std::size_t runs = 0;
    for (const CellSpec& c : cells) runs += static_cast<std::size_t>(seeds_of(c));
    EXPECT_EQ(runs, 330u);
    for (const std::string& id : pilot_run_ids()) {
        const std::string cell = id.substr(0, id.find(':'));
        EXPECT_TRUE(ids.count(cell)) << id;
    }
    EXPECT_EQ(pilot_run_ids().size(), 10u);
    std::set<std::uint64_t> seed_values;
    for (int k = 1; k <= kSeedsPerCell; ++k) {
        const SeedSet s = seeds_for(k);
        seed_values.insert({s.sampling, s.noise, s.outlier});
    }
    EXPECT_EQ(seed_values.size(), 15u);
    // Analytic predictions of the design (predictions, not guarantees).
    const auto find = [&](const std::string& id) -> const CellSpec& {
        return *std::find_if(cells.begin(), cells.end(), [&](const CellSpec& c) { return c.id == id; });
    };
    EXPECT_NEAR(*expected_exceedance_count(find("E_A0.5_R5")), 99.0, 0.5);
    EXPECT_NEAR(*expected_exceedance_count(find("E_A0.35_R3.5")), 23.8, 0.3);
    EXPECT_DOUBLE_EQ(*expected_exceedance_count(find("E_A0.225_R5")), 0.0);
    EXPECT_NEAR(*expected_exceedance_count(find("P_R2.5_N20000")), 119.0, 0.5);
    EXPECT_FALSE(expected_exceedance_count(find("Z_s0.05_N20000")).has_value());
}

// -------------------------------------- simulator and analytic assumptions

class SimulatorAssumptions : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        mesh_ = new TriangleMesh();
        ASSERT_TRUE(load_stl(kCad, LengthUnit::Millimetre, *mesh_).is_ok());
    }
    static void TearDownTestSuite() {
        delete mesh_;
        mesh_ = nullptr;
    }
    static DefectSpec spec(DefectProfile p, double amp, double R) {
        DefectSpec d;
        d.id = "d1";
        d.centre_face = 3;
        d.centre_barycentric = Barycentric{0.25, 0.25, 0.5};
        d.profile = p;
        d.amplitude_mm = amp;
        d.support_radius_mm = R;
        d.sigma_mm = p == DefectProfile::GAUSSIAN ? R / 2.5 : 0.0;
        d.coplanarity_angle_tolerance_rad = 1e-6;
        d.coplanarity_distance_tolerance_mm = 1e-9;
        return d;
    }
    static TriangleMesh* mesh_;
};
TriangleMesh* SimulatorAssumptions::mesh_ = nullptr;

TEST_F(SimulatorAssumptions, DefectCentreIsTheDocumentedTopFacePoint) {
    Eigen::Vector3d c;
    ASSERT_TRUE(point_from_barycentric(*mesh_, 3, Barycentric{0.25, 0.25, 0.5}, c).is_ok());
    EXPECT_NEAR((c - Eigen::Vector3d(10.0, 12.5, 10.0)).norm(), 0.0, kTightMm);
}

TEST_F(SimulatorAssumptions, ProfilesGeometryAndAnalyticDistanceAgreeWithTheSimulator) {
    struct Case { DefectProfile p; double amp, R; };
    for (const Case& cs : {Case{DefectProfile::GAUSSIAN, 0.5, 3.5}, Case{DefectProfile::GAUSSIAN, 0.275, 5.0},
                           Case{DefectProfile::FLAT_POCKET, -0.5, 1.5}, Case{DefectProfile::FLAT_POCKET, -0.225, 2.5}}) {
        SimulationConfig cfg;
        cfg.sample_count = 20000;
        cfg.seed = seeds_for(1).sampling;
        cfg.defects = {spec(cs.p, cs.amp, cs.R)};
        PointCloud scan;
        SimulationGroundTruth truth;
        ASSERT_TRUE(simulate_ideal_scan(*mesh_, cfg, scan, truth).is_ok());
        const double sigma = cs.R / 2.5;
        const double b = cs.R * cs.R / (2.0 * sigma * sigma);
        std::size_t nonzero = 0, inside_disc = 0;
        for (std::size_t s = 0; s < truth.nominal_cad.points.size(); ++s) {
            const Eigen::Vector3d nom = truth.nominal_cad.points.point_mm(s);
            const Eigen::Vector3d def = truth.defected.defected_cad_mm[s];
            const double delta = truth.defected.displacement_mm[s];
            const double r = std::hypot(nom.x() - 10.0, nom.y() - 12.5);
            const bool on_top = std::fabs(nom.z() - 10.0) < kTightMm;
            if (on_top && r < cs.R) ++inside_disc;
            if (delta == 0.0) {
                EXPECT_LT((def - nom).norm(), kTightMm);
                continue;
            }
            ++nonzero;
            EXPECT_TRUE(on_top);
            EXPECT_LE(r, cs.R);
            EXPECT_NEAR((def - nom - Eigen::Vector3d(0.0, 0.0, delta)).norm(), 0.0, kTightMm);
            const double expected =
                cs.p == DefectProfile::FLAT_POCKET
                    ? cs.amp
                    : cs.amp * (std::exp(-r * r / (2.0 * sigma * sigma)) - std::exp(-b)) / (1.0 - std::exp(-b));
            EXPECT_NEAR(delta, expected, kTightMm);
            // The analytic box distance of the displaced point is |delta| with delta's sign.
            const double sd = analytic_box_signed_distance(def);
            EXPECT_NEAR(std::fabs(sd), std::fabs(delta), kTightMm);
            EXPECT_EQ(sd > 0.0, delta > 0.0);
            EXPECT_FALSE(truth.defected.defect_id[s].empty());
        }
        EXPECT_GT(nonzero, 0u);
        EXPECT_LE(nonzero, inside_disc);  // the Gaussian tail may round to exactly zero at r -> R
        // The defect disc lies inside the top face (x 0..40, y 0..25) for every R used.
        EXPECT_GE(10.0 - cs.R, 0.0);
        EXPECT_GE(12.5 - cs.R, 0.0);
        EXPECT_LE(12.5 + cs.R, 25.0);
    }
}

// ---------------------------------------------------------- seed pairing

namespace {
struct Sim {
    PointCloud scan;
    ScannerSimulationGroundTruth truth;
};
Sim simulate(const TriangleMesh& mesh, std::size_t n, std::uint64_t seed, std::vector<DefectSpec> defects,
             double sigma, double fraction, int k = 1) {
    SimulationConfig cfg;
    cfg.sample_count = n;
    cfg.seed = seed;
    cfg.defects = std::move(defects);
    ScannerImperfections imp;
    imp.noise_sigma_mm = sigma;
    imp.noise_seed = seeds_for(k).noise;
    imp.outlier_fraction = fraction;
    imp.outlier_seed = seeds_for(k).outlier;
    Sim s;
    EXPECT_TRUE(simulate_scan(mesh, cfg, imp, s.scan, s.truth).is_ok());
    return s;
}
}  // namespace

TEST_F(SimulatorAssumptions, EqualSeedsPairSamplesAndStandardizedNoiseAcrossCells) {
    const std::uint64_t seed = seeds_for(1).sampling;
    // (a) Amplitude cells share sample identities and positions.
    const Sim lo = simulate(*mesh_, 20000, seed, {spec(DefectProfile::GAUSSIAN, 0.225, 5.0)}, 0.0, 0.0);
    const Sim hi = simulate(*mesh_, 20000, seed, {spec(DefectProfile::GAUSSIAN, 0.5, 5.0)}, 0.0, 0.0);
    ASSERT_EQ(lo.scan.size(), hi.scan.size());
    for (std::size_t i = 0; i < lo.scan.size(); ++i) {
        EXPECT_EQ(*lo.truth.scan_points[i].source_sample_index, *hi.truth.scan_points[i].source_sample_index);
    }
    for (std::size_t s = 0; s < 20000; ++s) {
        EXPECT_EQ(lo.truth.sample_truth.nominal_cad.points.point_mm(s),
                  hi.truth.sample_truth.nominal_cad.points.point_mm(s));
    }
    // (b) Noise levels share standardized draws: realized noise scales with sigma.
    const Sim n1 = simulate(*mesh_, 20000, seed, {}, 0.05, 0.0);
    const Sim n2 = simulate(*mesh_, 20000, seed, {}, 0.10, 0.0);
    ASSERT_EQ(n1.scan.size(), n2.scan.size());
    double worst = 0.0;
    for (std::size_t i = 0; i < n1.scan.size(); ++i) {
        const Eigen::Vector3d a = *n1.truth.scan_points[i].realized_noise_mm;
        const Eigen::Vector3d b = *n2.truth.scan_points[i].realized_noise_mm;
        worst = std::max(worst, (b - 2.0 * a).norm());
    }
    EXPECT_LT(worst, kTightMm);
    // (c) Outlier fractions: identical inliers and a shared outlier prefix for equal inlier clouds.
    const Sim f1 = simulate(*mesh_, 20000, seed, {}, 0.0, 0.001);
    const Sim f2 = simulate(*mesh_, 20000, seed, {}, 0.0, 0.01);
    const std::size_t n_in = f1.truth.realization.visible_count;
    ASSERT_EQ(n_in, f2.truth.realization.visible_count);
    ASSERT_LT(f1.truth.realization.outlier_count, f2.truth.realization.outlier_count);
    for (std::size_t i = 0; i < n_in; ++i) EXPECT_EQ(f1.scan.point_mm(i), f2.scan.point_mm(i));
    for (std::size_t j = 0; j < f1.truth.realization.outlier_count; ++j) {
        EXPECT_EQ(f1.scan.point_mm(n_in + j), f2.scan.point_mm(n_in + j));
    }
    // Different inlier bounding boxes (a bump raises the top) do not give equal outliers.
    const Sim ob = simulate(*mesh_, 20000, seed, {spec(DefectProfile::GAUSSIAN, 0.5, 5.0)}, 0.0, 0.01);
    const std::size_t m_in = ob.truth.realization.visible_count;
    bool any_different = false;
    for (std::size_t j = 0; j < f2.truth.realization.outlier_count && !any_different; ++j) {
        any_different = ob.scan.point_mm(m_in + j) != f2.scan.point_mm(n_in + j);
    }
    EXPECT_TRUE(any_different);
}

// ------------------------------------------------------- experiment runs

class ExperimentRuns : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        ctx_ = new ExperimentContext();
        ASSERT_TRUE(ctx_->build(kCad).is_ok());
    }
    static void TearDownTestSuite() {
        delete ctx_;
        ctx_ = nullptr;
    }
    static RunRecord run(const std::string& cell_id, int k) {
        for (const CellSpec& c : experiment_cells()) {
            if (c.id == cell_id) {
                RunRecord r;
                const Status s = run_experiment(*ctx_, c, k, r);
                EXPECT_TRUE(s.is_ok()) << s.message();
                return r;
            }
        }
        ADD_FAILURE() << "unknown cell " << cell_id;
        return {};
    }
    static std::string col(const RunRecord& r, const std::string& name) {
        for (const auto& c : r.columns) {
            if (c.first == name) return c.second;
        }
        ADD_FAILURE() << "missing column " << name;
        return {};
    }
    static ExperimentContext* ctx_;
};
ExperimentContext* ExperimentRuns::ctx_ = nullptr;

TEST_F(ExperimentRuns, NoiselessSubToleranceDefectIsPassWithConsistentAccounting) {
    const RunRecord r = run("E_A0.225_R5", 1);
    EXPECT_EQ(col(r, "verdict"), "PASS");
    EXPECT_EQ(col(r, "acct_ok"), "1");
    EXPECT_EQ(col(r, "s_sample"), "0");
    EXPECT_EQ(col(r, "s_surface"), "0");
    EXPECT_EQ(col(r, "def_positive_inliers"), "0");
    EXPECT_EQ(col(r, "n_disc_magnitude"), "0");
    EXPECT_EQ(col(r, "n_disc_signed"), "0");
    EXPECT_EQ(col(r, "n_disc_m1"), "0");
    EXPECT_EQ(col(r, "n_disc_unresolved"), "0");
    EXPECT_EQ(col(r, "deviation_mode"), "SIGNED");
    EXPECT_GT(std::stoul(col(r, "injected_samples")), 0u);
    EXPECT_EQ(col(r, "injected_justified"), col(r, "injected_samples"));
    EXPECT_TRUE(r.discrepancies.empty());
    // Sign states of the inlier population sum to the inlier count.
    EXPECT_EQ(col(r, "inl_sign_total"), col(r, "inliers"));
    EXPECT_EQ(col(r, "m1_inl_total"), col(r, "inliers"));
    // Peak decomposition over one population: noiseless, so the noise effect is zero.
    EXPECT_LT(std::fabs(std::stod(col(r, "peak_eff_noise"))), kTightMm);
    EXPECT_LT(std::fabs(std::stod(col(r, "peak_eff_numeric"))), kTightMm);
    EXPECT_GT(std::stod(col(r, "peak_eff_sampling")), 0.0);  // sampling misses the continuum peak
}

TEST_F(ExperimentRuns, RepeatedRunsAreIdenticalAndFreeOfNonFiniteText) {
    const RunRecord a = run("N_A-0.225_s0.05", 2);
    const RunRecord b = run("N_A-0.225_s0.05", 2);
    EXPECT_EQ(a.columns, b.columns);
    std::string csv;
    ASSERT_TRUE(serialize_runs_csv({a, b}, csv).is_ok());
    std::string lower = csv;
    std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return std::tolower(c); });
    EXPECT_EQ(lower.find("nan"), std::string::npos);
    EXPECT_EQ(lower.find("inf"), std::string::npos);
    EXPECT_EQ(col(a, "acct_ok"), "1");
    EXPECT_NE(col(a, "h_noise_z"), "NA");
    // Error decomposition: total = algorithm + noise on one population (signed), same count.
    EXPECT_EQ(col(a, "e_total_signed_n"), col(a, "e_alg_signed_n"));
    EXPECT_EQ(col(a, "e_total_signed_n"), col(a, "e_noise_signed_n"));
    EXPECT_NEAR(std::stod(col(a, "e_total_signed_sum")),
                std::stod(col(a, "e_alg_signed_sum")) + std::stod(col(a, "e_noise_signed_sum")), 1e-9);
}

TEST_F(ExperimentRuns, OutliersDoNotChangePairedInlierMeasurementsOrClassification) {
    const RunRecord base = run("O_none_f0", 1);
    const RunRecord out = run("O_none_f0.01", 1);
    EXPECT_GT(std::stoul(col(out, "outliers")), 0u);
    EXPECT_EQ(col(base, "h_nominal"), col(out, "h_nominal"));
    EXPECT_EQ(col(base, "h_inlier_scan"), col(out, "h_inlier_scan"));
    std::size_t compared = 0;
    for (std::size_t j = 0; j < base.columns.size(); ++j) {
        const std::string& name = base.columns[j].first;
        if (name.rfind("e_", 0) == 0 || name.rfind("m1_inl", 0) == 0 || name.rfind("m2_inl", 0) == 0 ||
            name.rfind("inl_sign", 0) == 0 || name.rfind("geo_inl", 0) == 0) {
            EXPECT_EQ(base.columns[j].second, col(out, name)) << name;
            ++compared;
        }
    }
    EXPECT_GT(compared, 100u);
    EXPECT_EQ(col(base, "verdict"), "PASS");
    EXPECT_EQ(col(out, "acct_ok"), "1");
}

// ------------------------------------------------------ module boundaries

TEST(ScanQualityBoundaries, InspectionPathDoesNotIncludeSimulatorOrExperimentCode) {
    const fs::path root(SCAN_TO_CAD_SOURCE_DIR);
    for (const char* module : {"registration", "deviation", "inspection", "report"}) {
        for (const char* base : {"src", "include"}) {
            const fs::path dir = root / base / module;
            ASSERT_TRUE(fs::exists(dir)) << dir;
            for (const auto& e : fs::recursive_directory_iterator(dir)) {
                if (!e.is_regular_file()) continue;
                std::ifstream f(e.path());
                std::string line;
                while (std::getline(f, line)) {
                    if (line.find("#include") == std::string::npos) continue;
                    EXPECT_EQ(line.find("\"sim/"), std::string::npos) << e.path();
                    EXPECT_EQ(line.find("\"validation/"), std::string::npos) << e.path();
                }
            }
        }
    }
}

}  // namespace
