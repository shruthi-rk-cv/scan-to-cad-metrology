// Unit tests for scan_to_cad::registration::run_icp_trimmed_point_to_point
// (SPEC §8.2, §8.3, §8.5, §10.4, §13, §14, §15.1).
//
// Bounds. epsilon = DBL_EPSILON, c = 100 (SPEC §15.1 initial multiplier).
// Fixtures use SeededRng (std::mt19937_64) with fixed seeds; no
// std::random_device.
//
// Recovery fixture ("surface"). A 36 x 36 jittered, smoothly curved height
// field (spacing 3 mm, about 1296 CAD points, scale m ~ 120 mm); the source is
// every second CAD point mapped through T_true^-1, so every source point has an
// exact counterpart. T_0 = D T_true with D a rotation of 0.02 rad and a
// translation of about 1.3 mm. Fixture-specific recovery tolerances
// (kRecoveryRotRad, kRecoveryTransMm) are set to 1e-9 rad and 1e-8 mm; the
// observed residuals of the clean and contaminated cases are printed as
// "[residual]" lines and are 1e-3 or smaller than these bounds (safety factor
// stated in the lines; the bounds are not derived from the observation).
//
// Contaminated fixture. 15 % of the scan are outliers placed 6 to 9 mm above the
// surface (all in +z of the CAD frame, a coherent bias), within the 12 mm
// correspondence distance, so distance filtering alone does not remove them.
//
// Objective checks. Fixed-subset objectives are recomputed independently from
// brute-force pairs; they are fixed-pair residuals and are not compared with
// recomputed nearest-neighbour residuals.

#include <gtest/gtest.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/status.hpp"
#include "registration/correspondences.hpp"
#include "registration/icp_eigen.hpp"
#include "registration/icp_trimmed.hpp"

namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using scan_to_cad::PointCloud;
using scan_to_cad::RigidTransform;
using scan_to_cad::SeededRng;
using scan_to_cad::Status;
using namespace scan_to_cad::registration;  // NOLINT: test-local convenience

using Points = std::vector<Vector3d>;

constexpr double kEps = DBL_EPSILON;
constexpr double kC = 100.0;
constexpr double kRecoveryRotRad = 1e-9;
constexpr double kRecoveryTransMm = 1e-8;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

PointCloud make_cloud(const Points& pts) {
    PointCloud c;
    EXPECT_TRUE(PointCloud::from_points(pts, c).is_ok());
    return c;
}

RigidTransform make_transform(const Matrix3d& R, const Vector3d& t) {
    RigidTransform T;
    EXPECT_TRUE(RigidTransform::from_rotation_translation(R, t, 1e-12, T).is_ok());
    return T;
}

Matrix3d rot(const Vector3d& axis, double angle) {
    return Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
}

double geodesic_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A.transpose() * B;
    const Vector3d v(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * v.norm(), 0.5 * (D.trace() - 1.0));
}

double draw(SeededRng& rng, double lo, double hi) {
    double v = 0.0;
    EXPECT_TRUE(rng.uniform(lo, hi, v).is_ok());
    return v;
}

Points apply_all(const RigidTransform& T, const Points& pts) {
    Points out;
    for (const Vector3d& p : pts) out.push_back(T.apply(p));
    return out;
}

struct Fixture {
    Points target;  // CAD
    Points scan;    // scan frame
    RigidTransform T_true;
    RigidTransform T0;
    double scale_mm = 150.0;
};

Fixture surface_fixture(double outlier_fraction) {
    Fixture f;
    SeededRng rng(20260401u);
    for (int ix = 0; ix < 36; ++ix) {
        for (int iy = 0; iy < 36; ++iy) {
            const double x = 3.0 * (ix - 17.5) + draw(rng, -0.6, 0.6);
            const double y = 3.0 * (iy - 17.5) + draw(rng, -0.6, 0.6);
            const double bump =
                std::exp(-((x - 15.0) * (x - 15.0) + (y + 10.0) * (y + 10.0)) / 150.0);
            const double z = 10.0 * std::sin(x / 9.0 + 0.5) + 7.0 * std::cos(y / 7.0) +
                             0.004 * x * y + 6.0 * bump;
            f.target.emplace_back(x, y, z);
        }
    }
    f.T_true = make_transform(rot(Vector3d(1, 1, 2), 0.15), Vector3d(5, -8, 12));
    const RigidTransform inv = f.T_true.inverse();
    Points cad_src;
    for (std::size_t i = 0; i < f.target.size(); i += 2) cad_src.push_back(f.target[i]);
    const std::size_t n_in = cad_src.size();
    if (outlier_fraction > 0.0) {
        // f = n_out / (n_in + n_out)
        const std::size_t n_out = static_cast<std::size_t>(
            std::llround(outlier_fraction * static_cast<double>(n_in) /
                         (1.0 - outlier_fraction)));
        SeededRng ro(20260402u);
        for (std::size_t k = 0; k < n_out; ++k) {
            const std::size_t j = static_cast<std::size_t>(ro.next_u64() % f.target.size());
            cad_src.push_back(f.target[j] + Vector3d(0.0, 0.0, draw(ro, 6.0, 9.0)));
        }
    }
    f.scan = apply_all(inv, cad_src);
    const Matrix3d R = rot(Vector3d(0.3, -1, 0.5), 0.02);
    f.T0 = make_transform(R, -R * Vector3d::Zero() + Vector3d(1.0, -0.8, 0.6)).compose(f.T_true);
    return f;
}

IcpParameters base_params(double scale_mm, double d_mm) {
    IcpParameters p{};
    p.correspondence.max_distance_mm = d_mm;
    p.correspondence.min_correspondences = 3;
    p.kabsch.tau_rel = 1e-3;
    p.kabsch.tau_abs = 1e-3;
    p.kabsch.coordinate_scale_mm = scale_mm;
    p.kabsch.rotation_tolerance = 1e-12;
    p.max_iterations = 200;
    p.rotation_threshold_rad = 1e-12;
    p.translation_threshold_mm = 1e-10;
    p.min_fitness = 0.5;
    p.max_inlier_rmse_mm = 6.0;
    p.rmse_increase_tolerance_mm = 0.15;  // robust-method configuration value
    p.max_translation_from_initial_mm = 1e4;
    p.max_rotation_from_initial_rad = 4.0;
    return p;
}

TrimmedIcpParameters trimmed_params(const Fixture& f, double rho, double d_mm = 12.0) {
    TrimmedIcpParameters tp{};
    tp.icp = base_params(f.scale_mm, d_mm);
    tp.retained_fraction = rho;
    tp.min_retained_correspondences = 20;
    return tp;
}

struct Trial {
    Status status;
    IcpResult out;
    TrimmedIcpDiagnostics diag;
};

Trial run(const Fixture& f, const TrimmedIcpParameters& tp) {
    Trial r;
    r.status = run_icp_trimmed_point_to_point(make_cloud(f.scan), make_cloud(f.target), f.T0, tp,
                                              r.out, r.diag);
    return r;
}

void expect_valid_rigid(const RigidTransform& T) {
    const Matrix3d R = T.rotation();
    EXPECT_TRUE(R.allFinite());
    EXPECT_TRUE(T.translation_mm().allFinite());
    EXPECT_LE((R.transpose() * R - Matrix3d::Identity()).cwiseAbs().maxCoeff(), kC * kEps);
    EXPECT_LE(std::abs(R.determinant() - 1.0), kC * kEps);
    const RigidTransform I = T.compose(T.inverse());
    EXPECT_LE((I.rotation() - Matrix3d::Identity()).cwiseAbs().maxCoeff(), kC * kEps);
}

struct Err {
    double rot, trans;
};
Err pose_error(const RigidTransform& est, const RigidTransform& ref) {
    return {geodesic_rad(est.rotation(), ref.rotation()),
            (est.translation_mm() - ref.translation_mm()).norm()};
}

struct Brute {
    std::vector<Correspondence> pairs;
    std::size_t accepted = 0;
    double rmse = 0.0;
};
Brute brute(const Points& src, const Points& tgt, const RigidTransform& T, double d) {
    Brute b;
    double sum = 0.0;
    for (std::size_t i = 0; i < src.size(); ++i) {
        const Vector3d p = T.apply(src[i]);
        std::size_t best = 0;
        double bd = std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j < tgt.size(); ++j) {
            const double s = (p - tgt[j]).squaredNorm();
            if (s < bd) {
                bd = s;
                best = j;
            }
        }
        if (bd <= d * d) {
            b.pairs.push_back({i, best, bd});
            sum += bd;
        }
    }
    b.accepted = b.pairs.size();
    b.rmse = b.accepted ? std::sqrt(sum / static_cast<double>(b.accepted)) : 0.0;
    return b;
}

bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

// ---------------------------------------------------------------------------

TEST(IcpTrimmedTest, RetainedCountRuleMatchesExactIntegerArithmetic) {
    // rho = p / 100 for integer p; h = ceil(p M / 100) in exact integer
    // arithmetic is the reference. Covers the floating-point products that
    // are not exact (for example 0.7 * M, 0.9 * M).
    for (int p : {1, 10, 30, 70, 75, 90, 99}) {
        const double rho = static_cast<double>(p) / 100.0;
        for (std::size_t m = 1; m <= 3000; ++m) {
            const std::size_t exact = (static_cast<std::size_t>(p) * m + 99) / 100;
            ASSERT_EQ(trimmed_retained_count(rho, m), std::max<std::size_t>(1, exact))
                << "rho=" << rho << " M=" << m;
        }
    }
    EXPECT_EQ(trimmed_retained_count(1.0, 777), 777u);  // rho = 1 is exactly M
    EXPECT_EQ(trimmed_retained_count(0.5, 0), 0u);
    EXPECT_EQ(trimmed_retained_count(1e-300, 10), 1u);  // clamped to >= 1
    EXPECT_EQ(trimmed_retained_count(0.999999999999, 3), 3u);
}

TEST(IcpTrimmedTest, SelectionUsesTheTotalOrderAndIsRepeatableForIdenticalInput) {
    // Ties in squared distance are resolved by ascending source_index.
    CorrespondenceSet set;
    const double d2[] = {4.0, 1.0, 1.0, 9.0, 1.0, 4.0, 0.0, 1.0};
    for (std::size_t i = 0; i < 8; ++i) set.pairs.push_back({i, i, d2[i]});
    // order: 6 (0), 1,2,4,7 (1), 0,5 (4), 3 (9)
    EXPECT_EQ(select_trimmed_positions(set, 1), (std::vector<std::size_t>{6}));
    EXPECT_EQ(select_trimmed_positions(set, 3), (std::vector<std::size_t>{1, 2, 6}));
    EXPECT_EQ(select_trimmed_positions(set, 5), (std::vector<std::size_t>{1, 2, 4, 6, 7}));
    EXPECT_EQ(select_trimmed_positions(set, 6), (std::vector<std::size_t>{0, 1, 2, 4, 6, 7}));
    EXPECT_EQ(select_trimmed_positions(set, 8).size(), 8u);
    EXPECT_TRUE(select_trimmed_positions(set, 0).empty());
    EXPECT_TRUE(select_trimmed_positions(set, 9).empty());
    // Repeatable for the identical ordered input. (Source permutations are NOT
    // claimed to give the same retained set when residual ties exist: the
    // tie-break uses the position-dependent source_index.)
    EXPECT_EQ(select_trimmed_positions(set, 4), select_trimmed_positions(set, 4));
}

TEST(IcpTrimmedTest, ParametersAreValidatedAndInvalidCallsLeaveOutputUntouched) {
    const Fixture f = surface_fixture(0.0);
    const TrimmedIcpParameters good = trimmed_params(f, 0.9);
    for (double rho : {0.0, -0.1, 1.0000001, kNaN, kInf, -kInf}) {
        TrimmedIcpParameters tp = good;
        tp.retained_fraction = rho;
        const Trial r = run(f, tp);
        EXPECT_FALSE(r.status.is_ok()) << rho;
        EXPECT_EQ(r.diag.icp.outcome, IcpOutcome::InvalidInput) << rho;
    }
    {
        TrimmedIcpParameters tp = good;
        tp.min_retained_correspondences = 2;
        EXPECT_EQ(run(f, tp).diag.icp.outcome, IcpOutcome::InvalidInput);
    }
    {
        TrimmedIcpParameters tp = good;
        tp.icp.max_iterations = 0;
        EXPECT_EQ(run(f, tp).diag.icp.outcome, IcpOutcome::InvalidInput);
    }
    {
        TrimmedIcpParameters tp = good;
        tp.icp.rmse_increase_tolerance_mm = kNaN;
        EXPECT_EQ(run(f, tp).diag.icp.outcome, IcpOutcome::InvalidInput);
    }
    // Output and diagnostics: sentinel result preserved, diagnostics reset.
    IcpResult out;
    out.iteration_count = 4242;
    TrimmedIcpDiagnostics diag;
    diag.rejection_stage = RejectionStage::Geometry;
    diag.details.resize(3);
    diag.final_summary = TrimmedFinalSummary{};
    diag.icp.iterations.resize(2);
    TrimmedIcpParameters bad = good;
    bad.retained_fraction = 0.0;
    EXPECT_FALSE(run_icp_trimmed_point_to_point(make_cloud(f.scan), make_cloud(f.target), f.T0,
                                                bad, out, diag)
                     .is_ok());
    EXPECT_EQ(out.iteration_count, 4242u);
    EXPECT_TRUE(diag.details.empty());
    EXPECT_FALSE(diag.final_summary.has_value());
    EXPECT_TRUE(diag.icp.iterations.empty());
    EXPECT_EQ(diag.rejection_stage, RejectionStage::None);
}

TEST(IcpTrimmedTest, NonFiniteSourceIsAnErrorAndNeverRemoved) {
    Fixture f = surface_fixture(0.0);
    f.scan[5] = Vector3d(kNaN, 0.0, 0.0);
    PointCloud src;  // from_points may reject NaN; use the library check path
    const Status st = PointCloud::from_points(f.scan, src);
    if (!st.is_ok()) GTEST_SKIP() << "PointCloud rejects non-finite points at construction";
    IcpResult out;
    TrimmedIcpDiagnostics diag;
    const TrimmedIcpParameters tp = trimmed_params(f, 0.9);
    EXPECT_FALSE(run_icp_trimmed_point_to_point(src, make_cloud(f.target), f.T0, tp, out, diag)
                     .is_ok());
    EXPECT_EQ(diag.icp.outcome, IcpOutcome::NonFinite);
}

TEST(IcpTrimmedTest, CleanRigidTransformIsRecoveredAndTransformsAreValid) {
    const Fixture f = surface_fixture(0.0);
    for (double rho : {1.0, 0.9, 0.75}) {
        SCOPED_TRACE(rho);
        const Trial r = run(f, trimmed_params(f, rho));
        ASSERT_TRUE(r.status.is_ok()) << r.status.message();
        ASSERT_EQ(r.diag.icp.outcome, IcpOutcome::Success);
        expect_valid_rigid(r.out.T_scan_to_cad_est);
        const Err e = pose_error(r.out.T_scan_to_cad_est, f.T_true);
        std::cout << "[residual] clean rho=" << rho << " rot=" << e.rot << " rad (bound "
                  << kRecoveryRotRad << "), trans=" << e.trans << " mm (bound "
                  << kRecoveryTransMm << ")\n";
        EXPECT_LE(e.rot, kRecoveryRotRad);
        EXPECT_LE(e.trans, kRecoveryTransMm);
        EXPECT_EQ(r.diag.icp.iterations.size(), r.diag.details.size());
    }
}

TEST(IcpTrimmedTest, ControlledOutliersAreIgnoredWhereTheUntrimmedFitIsBiased) {
    const Fixture f = surface_fixture(0.15);
    // Untrimmed reference: the baseline estimator, identical parameters.
    IcpResult base_out;
    IcpDiagnostics base_diag;
    const IcpParameters bp = base_params(f.scale_mm, 12.0);
    const Status bst = run_icp_point_to_point(make_cloud(f.scan), make_cloud(f.target), f.T0,
                                              bp, base_out, base_diag);
    // The baseline may stop on its own divergence guard; the bias is evaluated
    // on the last evaluated transform in that case.
    const RigidTransform T_base =
        bst.is_ok() ? base_out.T_scan_to_cad_est : base_diag.last_evaluated_transform;
    ASSERT_TRUE(bst.is_ok() || base_diag.has_last_evaluated_transform);
    const Err eb = pose_error(T_base, f.T_true);

    const Trial r = run(f, trimmed_params(f, 0.80));
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    const Err et = pose_error(r.out.T_scan_to_cad_est, f.T_true);
    std::cout << "[residual] 15% outliers: untrimmed rot=" << eb.rot << " trans=" << eb.trans
              << "; trimmed(0.80) rot=" << et.rot << " rad (bound " << kRecoveryRotRad
              << "), trans=" << et.trans << " mm (bound " << kRecoveryTransMm << ")\n";
    EXPECT_GT(eb.trans, 100.0 * kRecoveryTransMm);  // the contamination biases the fit
    EXPECT_LE(et.rot, kRecoveryRotRad);
    EXPECT_LE(et.trans, kRecoveryTransMm);
    expect_valid_rigid(r.out.T_scan_to_cad_est);
}

TEST(IcpTrimmedTest, FullInputFitnessKeepsTheOriginalDenominatorAndMetricsStayDistinct) {
    const Fixture f = surface_fixture(0.15);
    const Trial r = run(f, trimmed_params(f, 0.80));
    ASSERT_TRUE(r.status.is_ok()) << r.status.message();
    const IcpEvaluation& e = r.out.final_evaluation;
    const std::size_t n = f.scan.size();
    EXPECT_EQ(e.source_count, n);
    ASSERT_TRUE(e.fitness && e.inlier_rmse_mm);
    EXPECT_EQ(*e.fitness, static_cast<double>(e.accepted_count) / static_cast<double>(n));
    ASSERT_TRUE(r.diag.final_summary.has_value());
    const TrimmedFinalSummary& s = *r.diag.final_summary;
    EXPECT_EQ(s.accepted_count, e.accepted_count);
    EXPECT_EQ(s.retained_count, trimmed_retained_count(0.80, s.accepted_count));
    EXPECT_DOUBLE_EQ(s.retained_fraction_of_accepted,
                     static_cast<double>(s.retained_count) / static_cast<double>(s.accepted_count));
    EXPECT_DOUBLE_EQ(s.retained_fraction_of_source,
                     static_cast<double>(s.retained_count) / static_cast<double>(n));
    // The fitness is not the retained-subset fraction, and the full-input RMSE
    // (outliers included) is distinct from the retained-subset RMSE.
    EXPECT_NE(*e.fitness, s.retained_fraction_of_source);
    EXPECT_GT(*e.inlier_rmse_mm, 10.0 * s.retained_rmse_mm);
    // Independent brute-force evaluation at the returned transform.
    const Brute b = brute(f.scan, f.target, r.out.T_scan_to_cad_est, 12.0);
    EXPECT_EQ(b.accepted, e.accepted_count);
    EXPECT_NEAR(b.rmse, *e.inlier_rmse_mm, kC * kEps * f.scale_mm);
}

TEST(IcpTrimmedTest, FixedSubsetObjectiveIsCheckedOnFixedPairsAndMatchesAnIndependentComputation) {
    const Fixture f = surface_fixture(0.15);
    TrimmedIcpParameters tp = trimmed_params(f, 0.80);
    tp.icp.max_iterations = 1;  // one update; the last evaluated transform is T_1
    const Trial r = run(f, tp);
    ASSERT_EQ(r.diag.icp.outcome, IcpOutcome::NotConverged);
    ASSERT_EQ(r.diag.details.size(), 1u);
    const TrimmedIterationDetail& d = r.diag.details[0];
    ASSERT_TRUE(r.diag.icp.has_last_evaluated_transform);
    const RigidTransform delta = r.diag.icp.last_evaluated_transform.compose(f.T0.inverse());

    const Brute b = brute(f.scan, f.target, f.T0, 12.0);
    ASSERT_EQ(b.accepted, d.accepted_count);
    CorrespondenceSet set;
    for (const Correspondence& c : b.pairs) {
        set.pairs.push_back(c);
        set.source_mm.push_back(f.T0.apply(f.scan[c.source_index]));
        set.target_mm.push_back(f.target[c.target_index]);
    }
    const std::size_t h = trimmed_retained_count(0.80, b.accepted);
    ASSERT_EQ(h, d.retained_count);
    EXPECT_EQ(d.trimmed_count, b.accepted - h);
    double fb = 0.0, fa = 0.0, sc = 0.0;
    for (std::size_t pos : select_trimmed_positions(set, h)) {
        fb += (set.source_mm[pos] - set.target_mm[pos]).squaredNorm();
        fa += (delta.apply(set.source_mm[pos]) - set.target_mm[pos]).squaredNorm();
        const double m = set.source_mm[pos].norm() + set.target_mm[pos].norm();
        sc += m * m;
    }
    const double allowance = (static_cast<double>(h) + 16.0) * kEps * sc;
    std::cout << "[residual] fixed-subset objective before=" << d.fixed_subset_objective_before_mm2
              << " after=" << d.fixed_subset_objective_after_mm2
              << " mm^2, allowance=" << d.fixed_subset_allowance_mm2 << " mm^2\n";
    EXPECT_NEAR(d.fixed_subset_objective_before_mm2, fb, 4.0 * allowance);
    EXPECT_NEAR(d.fixed_subset_objective_after_mm2, fa, 4.0 * allowance);
    EXPECT_NEAR(d.fixed_subset_allowance_mm2, allowance, 4.0 * allowance * kEps * 1e3 + 1e-30);
    EXPECT_LE(d.fixed_subset_objective_after_mm2,
              d.fixed_subset_objective_before_mm2 + d.fixed_subset_allowance_mm2);
    EXPECT_LT(d.fixed_subset_objective_after_mm2, d.fixed_subset_objective_before_mm2);
    // Dimensional consistency: the allowance is in mm^2 (sum of squared
    // lengths), far smaller than the objective yet not an RMSE-scale value.
    EXPECT_LT(d.fixed_subset_allowance_mm2, 1e-6 * d.fixed_subset_objective_before_mm2);
    EXPECT_NEAR(d.retained_rmse_pre_mm, std::sqrt(fb / static_cast<double>(h)), 1e-9);
    // Every recorded update obeys the same bound.
    const Trial full = run(f, trimmed_params(f, 0.80));
    for (const TrimmedIterationDetail& x : full.diag.details) {
        EXPECT_LE(x.fixed_subset_objective_after_mm2,
                  x.fixed_subset_objective_before_mm2 + x.fixed_subset_allowance_mm2);
        EXPECT_LE(x.retained_count, x.accepted_count);
        EXPECT_EQ(x.trimmed_count, x.accepted_count - x.retained_count);
    }
}

TEST(IcpTrimmedTest, RepeatedRunsOnIdenticalOrderedInputAreIdentical) {
    const Fixture f = surface_fixture(0.15);
    const Trial a = run(f, trimmed_params(f, 0.80));
    const Trial b = run(f, trimmed_params(f, 0.80));
    ASSERT_TRUE(a.status.is_ok());
    ASSERT_TRUE(b.status.is_ok());
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            EXPECT_TRUE(same_bits(a.out.T_scan_to_cad_est.rotation()(i, j),
                                  b.out.T_scan_to_cad_est.rotation()(i, j)));
        }
        EXPECT_TRUE(same_bits(a.out.T_scan_to_cad_est.translation_mm()(i),
                              b.out.T_scan_to_cad_est.translation_mm()(i)));
    }
    ASSERT_EQ(a.diag.details.size(), b.diag.details.size());
    for (std::size_t k = 0; k < a.diag.details.size(); ++k) {
        EXPECT_EQ(a.diag.details[k].retained_count, b.diag.details[k].retained_count);
        EXPECT_TRUE(same_bits(a.diag.details[k].retained_rmse_pre_mm,
                              b.diag.details[k].retained_rmse_pre_mm));
    }
}

TEST(IcpTrimmedTest, RhoOneEqualsTheBaselineWhenNeitherDivergencePolicyActs) {
    const Fixture f = surface_fixture(0.0);
    const TrimmedIcpParameters tp = trimmed_params(f, 1.0, 6.0);
    const Trial t = run(f, tp);
    IcpResult base_out;
    IcpDiagnostics base_diag;
    ASSERT_TRUE(run_icp_point_to_point(make_cloud(f.scan), make_cloud(f.target), f.T0, tp.icp,
                                       base_out, base_diag)
                    .is_ok());
    ASSERT_TRUE(t.status.is_ok());
    // Condition of the claim: the accepted set is the full source at every
    // update (so the common-count RMSE equals the baseline RMSE).
    for (const TrimmedIterationDetail& d : t.diag.details) {
        EXPECT_EQ(d.accepted_count, f.scan.size());
        EXPECT_EQ(d.retained_count, d.accepted_count);
    }
    EXPECT_EQ(t.out.iteration_count, base_out.iteration_count);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            EXPECT_TRUE(same_bits(t.out.T_scan_to_cad_est.rotation()(i, j),
                                  base_out.T_scan_to_cad_est.rotation()(i, j)));
        }
        EXPECT_TRUE(same_bits(t.out.T_scan_to_cad_est.translation_mm()(i),
                              base_out.T_scan_to_cad_est.translation_mm()(i)));
    }
}

// ---- Insufficient and degenerate retained support --------------------------

struct Synthetic {
    Points target, scan;
};
// 12 exactly matching collinear points plus 40 planar points offset by 1 mm.
Synthetic line_plus_plane() {
    Synthetic s;
    for (int i = 0; i < 12; ++i) {
        const Vector3d p(-27.5 + 5.0 * i, 0.0, 0.0);
        s.target.push_back(p);
        s.scan.push_back(p);
    }
    for (int ix = 0; ix < 8; ++ix) {
        for (int iy = 0; iy < 5; ++iy) {
            const Vector3d q(-35.0 + 10.0 * ix, 10.0 + 10.0 * iy, 3.0 * ((ix + iy) % 3));
            s.target.push_back(q);
            s.scan.push_back(q + Vector3d(0.0, 0.0, 1.0));
        }
    }
    return s;
}

IcpParameters synthetic_icp() {
    IcpParameters p = base_params(100.0, 5.0);
    p.correspondence.min_correspondences = 3;
    p.max_iterations = 20;
    return p;
}

Trial run_synthetic(const Synthetic& s, const TrimmedIcpParameters& tp) {
    Trial r;
    r.status = run_icp_trimmed_point_to_point(make_cloud(s.scan), make_cloud(s.target),
                                              RigidTransform(), tp, r.out, r.diag);
    return r;
}

TEST(IcpTrimmedTest, DistanceRejectionTrimmingRejectionAndTrimmingDegeneracyAreDistinguished) {
    const Synthetic s = line_plus_plane();  // M = 52 at d = 5 mm
    TrimmedIcpParameters tp{};
    tp.icp = synthetic_icp();
    tp.min_retained_correspondences = 3;

    // Distance rejection: no pair within the distance.
    {
        TrimmedIcpParameters t = tp;
        t.retained_fraction = 0.9;
        t.icp.correspondence.max_distance_mm = 1e-6;
        t.icp.correspondence.min_correspondences = 3;
        // line points match exactly (distance 0) -> 12 pairs remain; require more
        t.icp.correspondence.min_correspondences = 20;
        const Trial r = run_synthetic(s, t);
        EXPECT_EQ(r.diag.icp.outcome, IcpOutcome::InsufficientCorrespondences);
        EXPECT_EQ(r.diag.rejection_stage, RejectionStage::Distance);
    }
    // Trimming rejection: h = ceil(0.23 * 52) = 12 < min_retained = 13. The
    // count is not silently raised.
    {
        TrimmedIcpParameters t = tp;
        t.retained_fraction = 0.23;
        t.min_retained_correspondences = 13;
        ASSERT_EQ(trimmed_retained_count(0.23, 52), 12u);
        IcpResult out;
        out.iteration_count = 77;
        TrimmedIcpDiagnostics diag;
        const Status st = run_icp_trimmed_point_to_point(
            make_cloud(s.scan), make_cloud(s.target), RigidTransform(), t, out, diag);
        EXPECT_FALSE(st.is_ok());
        EXPECT_EQ(diag.icp.outcome, IcpOutcome::InsufficientCorrespondences);
        EXPECT_EQ(diag.rejection_stage, RejectionStage::Trimming);
        EXPECT_EQ(out.iteration_count, 77u);  // atomic: output untouched
        EXPECT_TRUE(diag.icp.iterations.empty());
    }
    // Trimming-induced degeneracy: the 12 smallest residuals are collinear; the
    // full accepted set is not degenerate.
    {
        TrimmedIcpParameters t = tp;
        t.retained_fraction = 0.23;
        t.min_retained_correspondences = 12;
        const Trial r = run_synthetic(s, t);
        EXPECT_EQ(r.diag.icp.outcome, IcpOutcome::EstimatorDegenerate);
        EXPECT_EQ(r.diag.rejection_stage, RejectionStage::TrimmingDegenerate);
        EXPECT_EQ(r.diag.icp.last_kabsch.outcome, KabschOutcome::Degenerate);
        // Untrimmed (rho = 1): the same data are not degenerate.
        t.retained_fraction = 1.0;
        const Trial u = run_synthetic(s, t);
        EXPECT_NE(u.diag.icp.outcome, IcpOutcome::EstimatorDegenerate);
    }
    // Geometric degeneracy: collinear data stay degenerate without trimming.
    {
        Synthetic line;
        for (int i = 0; i < 12; ++i) {
            line.target.emplace_back(-27.5 + 5.0 * i, 0.0, 0.0);
            line.scan.emplace_back(-27.5 + 5.0 * i, 0.0, 0.0);
        }
        TrimmedIcpParameters t = tp;
        t.retained_fraction = 1.0;
        t.min_retained_correspondences = 3;
        const Trial r = run_synthetic(line, t);
        EXPECT_EQ(r.diag.icp.outcome, IcpOutcome::EstimatorDegenerate);
        EXPECT_EQ(r.diag.rejection_stage, RejectionStage::Geometry);
    }
}

TEST(IcpTrimmedTest, FailureOutcomesLeaveOutputUntouchedAndDiagnosticsReset) {
    const Fixture f = surface_fixture(0.15);
    TrimmedIcpParameters tp = trimmed_params(f, 0.80);
    tp.icp.max_iterations = 1;  // NotConverged
    IcpResult out;
    out.iteration_count = 99;
    TrimmedIcpDiagnostics diag;
    diag.rejection_stage = RejectionStage::Geometry;
    diag.details.resize(7);
    diag.final_summary = TrimmedFinalSummary{};
    const Status st = run_icp_trimmed_point_to_point(make_cloud(f.scan), make_cloud(f.target),
                                                     f.T0, tp, out, diag);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(diag.icp.outcome, IcpOutcome::NotConverged);
    EXPECT_EQ(out.iteration_count, 99u);
    EXPECT_EQ(diag.details.size(), 1u);  // reset, then one update
    EXPECT_FALSE(diag.final_summary.has_value());
    EXPECT_EQ(diag.rejection_stage, RejectionStage::None);
}

// ---- Ground-truth separation (interfaces, call paths, dependencies) --------

using ExpectedSignature = Status (*)(const PointCloud&, const PointCloud&, const RigidTransform&,
                                     const TrimmedIcpParameters&, IcpResult&,
                                     TrimmedIcpDiagnostics&);
static_assert(std::is_same<decltype(&run_icp_trimmed_point_to_point), ExpectedSignature>::value,
              "the trimmed estimator receives only the two clouds, an initial transform and "
              "its parameters");

std::string read_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

TEST(IcpTrimmedTest, InspectionPathHasNoGroundTruthOrSimulatorDependency) {
    const std::string root = SCAN_TO_CAD_SOURCE_DIR;
    // (1) Source text (necessary, not sufficient).
    for (const char* rel :
         {"/include/registration/icp_trimmed.hpp", "/src/registration/icp_trimmed.cpp",
          "/src/registration/auto_registration.cpp", "/include/registration/auto_registration.hpp"}) {
        SCOPED_TRACE(rel);
        const std::string text = read_file(root + rel);
        ASSERT_FALSE(text.empty());
        for (const char* forbidden :
             {"#include \"sim/", "#include \"cli/", "#include \"validation/", "#include <open3d",
              "simulation/", "T_scan_to_cad_true", "T_cad_to_scan_true"}) {
            EXPECT_EQ(text.find(forbidden), std::string::npos) << forbidden;
        }
    }
    // (2) Target dependencies: the registration library links only core and the
    // adapters (no sim, cli, validation, io or cad target).
    const std::string libs = SCAN_TO_CAD_REGISTRATION_LINK_LIBRARIES;
    EXPECT_NE(libs.find("scan_to_cad_core"), std::string::npos) << libs;
    for (const char* forbidden : {"scan_to_cad_sim", "scan_to_cad_cli", "validation",
                                  "scan_to_cad_simulate", "scan_to_cad_io", "scan_to_cad_cad"}) {
        EXPECT_EQ(libs.find(forbidden), std::string::npos) << forbidden << " in " << libs;
    }
    // (3) Call path: the only caller supplying an initial transformation in the
    // benchmark is the harness; the estimator signature (static_assert above)
    // has no parameter through which a truth transform could be named.
}

}  // namespace
