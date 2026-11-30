// Unit tests for inspection/tolerance_band.hpp and
// inspection/tolerance_classification.hpp (SPEC §9.1, §9.2, §11, §12, §15.1).
//
// Numerical bounds. The classifier compares exactly: no epsilon is added to a
// manufacturing limit, so every expectation here is an exact comparison
// (observed residual 0; no safety factor applies). Boundary cases use values
// exactly on a limit and std::nextafter values on either side. Hand-built
// records carry exactly representable values. The pipeline fixtures use the
// 8 mm cube of report_fixture.hpp with integer or dyadic query points, whose
// distances are exact in double (the distance of a point to a cube face is
// the exact coordinate difference), and every limit used with them is dyadic.
// No RNG is used.
//
// Manufacturing limits are defined in this file only for the fixtures; no
// numerical test tolerance or backend allowance is shared with the production
// code (SPEC §12).

#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "inspection/tolerance_classification.hpp"
#include "../report/report_fixture.hpp"

namespace {

using cad_test::Vector3d;
using namespace scan_to_cad;
using report_test::cube8;

constexpr double kInf = std::numeric_limits<double>::infinity();

ToleranceBand band(double t_minus, double t_plus) {
    ToleranceBand b;
    EXPECT_TRUE(ToleranceBand::create(t_minus, t_plus, b).is_ok());
    return b;
}

double up(double x) { return std::nextafter(x, kInf); }
double down(double x) { return std::nextafter(x, -kInf); }

// ---------------------------------------------------------------- band

TEST(ToleranceBandTest, RejectsInvalidLimitsAndLeavesOutputUnchanged) {
    const double bad[] = {std::nan(""), kInf, -kInf, -1.0, -std::numeric_limits<double>::denorm_min()};
    for (const double v : bad) {
        ToleranceBand b = band(1.0, 2.0);
        EXPECT_FALSE(ToleranceBand::create(v, 1.0, b).is_ok());
        EXPECT_FALSE(ToleranceBand::create(1.0, v, b).is_ok());
        EXPECT_FALSE(ToleranceBand::create_symmetric(v, b).is_ok());
        EXPECT_EQ(b.t_minus_mm(), 1.0);
        EXPECT_EQ(b.t_plus_mm(), 2.0);
    }
}

TEST(ToleranceBandTest, AcceptsZeroNormalizesNegativeZeroAndReportsSymmetry) {
    EXPECT_FALSE(ToleranceBand().is_set());
    EXPECT_FALSE(ToleranceBand().is_symmetric());
    const ToleranceBand z = band(-0.0, 0.0);
    EXPECT_TRUE(z.is_set());
    EXPECT_FALSE(std::signbit(z.t_minus_mm()));
    EXPECT_FALSE(std::signbit(z.t_plus_mm()));
    EXPECT_TRUE(z.is_symmetric());
    EXPECT_FALSE(band(0.5, 0.25).is_symmetric());
    ToleranceBand s;
    ASSERT_TRUE(ToleranceBand::create_symmetric(0.75, s).is_ok());
    EXPECT_TRUE(s.is_symmetric());
    EXPECT_EQ(s.t_minus_mm(), 0.75);
    EXPECT_EQ(s.t_plus_mm(), 0.75);
    EXPECT_TRUE(band(1e300, 1e300).is_set());  // no upper bound beyond finiteness
}

// ----------------------------------------------- hand-built records

enum class Kind { NonFinite, Failed, Det, Amb, NotAttempted };

struct Spec {
    Kind kind;
    double value_mm = 0.0;  // Det: signed value; Amb, NotAttempted: magnitude
    SignAmbiguity ambiguity = SignAmbiguity::WithinFloat32Band;
    bool with_np = false;
    double np_mm = 0.0;
};

struct Records {
    UnsignedDeviationResult u;
    SignedDeviationResult g;
    DeviationModeDecision decision;
    TriangleMesh mesh = cube8();
};

Records build(const std::vector<Spec>& specs, bool signed_mode) {
    Records r;
    r.u.mesh_fingerprint = mesh_fingerprint(r.mesh);
    r.decision.mesh_fingerprint = r.u.mesh_fingerprint;
    r.decision.mode = signed_mode ? DeviationMode::Signed : DeviationMode::UnsignedFallback;
    if (signed_mode) {
        r.decision.topology_prerequisites_met = true;
        r.decision.sign_verification = CheckResult::Pass;
    } else {
        r.decision.reasons = {"fixture fallback"};
    }
    DeviationCounts& uc = r.u.counts;
    SignCounts& sc = r.g.counts;
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const Spec& s = specs[i];
        PointDeviation pu;
        PointSignedDeviation pg;
        pu.index = pg.index = i;
        if (s.kind == Kind::NonFinite || s.kind == Kind::Failed) {
            pu.validity = s.kind == Kind::NonFinite ? DeviationValidity::NonFinitePoint
                                                    : DeviationValidity::QueryFailed;
            ++(s.kind == Kind::NonFinite ? uc.excluded_non_finite : uc.query_failed);
            pg.sign_state = SignState::NoUnsignedMeasurement;
            ++sc.no_unsigned_measurement;
        } else {
            pu.validity = DeviationValidity::Valid;
            SurfaceMeasurement m;
            m.distance_mm = std::fabs(s.value_mm);
            m.face = 0;
            pu.measurement = m;
            ++uc.measured;
            ++sc.unsigned_valid;
            if (s.kind == Kind::Det) {
                pg.sign_state = SignState::Determined;
                const SideOfSurface side = s.value_mm > 0   ? SideOfSurface::Outside
                                           : s.value_mm < 0 ? SideOfSurface::Inside
                                                            : SideOfSurface::OnSurface;
                pg.signed_measurement = SignedMeasurement{s.value_mm, side};
                ++sc.determined;
            } else if (s.kind == Kind::Amb) {
                pg.sign_state = SignState::Ambiguous;
                pg.ambiguity = s.ambiguity;
                ++sc.ambiguous;
            } else {
                pg.sign_state = SignState::NotAttempted;
                ++sc.not_attempted;
            }
            if (s.with_np) {
                pg.normal_projected = NormalProjectedDeviation{
                    s.np_mm, NormalSource::Face, Vector3d(0, 0, 1)};
            }
        }
        r.u.points.push_back(pu);
        r.g.points.push_back(pg);
    }
    uc.input_points = sc.input_points = specs.size();
    return r;
}

Status classify(const Records& r, const ToleranceBand& b, ToleranceClassificationResult& out) {
    return classify_tolerance(r.u, r.g, r.mesh, r.decision, b, out);
}

Spec det(double v) { return {Kind::Det, v}; }
Spec amb(double a, SignAmbiguity why = SignAmbiguity::WithinFloat32Band) {
    return {Kind::Amb, a, why};
}
Spec na(double a) { return {Kind::NotAttempted, a}; }

std::vector<ToleranceState> states(const ToleranceClassificationResult& c) {
    std::vector<ToleranceState> s;
    for (const auto& p : c.points) {
        s.push_back(p.state);
    }
    return s;
}

constexpr ToleranceState kIn = ToleranceState::InTolerance;
constexpr ToleranceState kOut = ToleranceState::OutOfTolerance;
constexpr ToleranceState kInd = ToleranceState::Indeterminate;
constexpr ToleranceState kNone = ToleranceState::Unavailable;

TEST(ToleranceClassificationTest, SignedBoundariesAreInclusiveAndExact) {
    // Band [-1.5, +2]; positive and negative sides, on and either side of each limit.
    const Records r = build({det(2.0), det(up(2.0)), det(down(2.0)), det(-1.5),
                             det(down(-1.5)), det(up(-1.5)), det(0.0), det(-0.0)},
                            true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.5, 2.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn, kIn, kOut, kIn, kIn, kIn}));
    for (const auto& p : c.points) {
        EXPECT_EQ(p.basis, ToleranceBasis::SignedDistance);
        EXPECT_EQ(p.reason, ToleranceReason::None);
    }
    EXPECT_EQ(c.ledger.classified_by_signed, 8u);
    EXPECT_EQ(c.t_minus_mm, 1.5);
    EXPECT_EQ(c.t_plus_mm, 2.0);
}

TEST(ToleranceClassificationTest, ZeroToleranceAcceptsOnlyExactZero) {
    const double tiny = std::numeric_limits<double>::denorm_min();
    const Records r = build({det(0.0), det(tiny), det(-tiny), amb(tiny)}, true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(0.0, 0.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kOut, kOut}));
}

TEST(ToleranceClassificationTest, AsymmetricBandUsesTheSignOfDeterminedValues) {
    const Records r = build({det(2.0), det(-2.0), det(-1.0), det(up(1.0)), det(-up(1.0))}, true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 2.5), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn, kIn, kOut}));
    // One-sided: nothing may lie inward of the nominal surface.
    ASSERT_TRUE(classify(r, band(0.0, 2.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kOut, kIn, kOut}));
}

TEST(ToleranceClassificationTest, AmbiguousSignUsesTheMagnitudeOnlyRule) {
    // m = 1, M = 2.5 (asymmetric band).
    const Records r = build({amb(1.0), amb(up(1.0)), amb(2.5), amb(up(2.5)), amb(0.25),
                             amb(1e12)},
                            true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 2.5), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kInd, kInd, kOut, kIn, kOut}));
    EXPECT_EQ(c.points[0].basis, ToleranceBasis::UnsignedMagnitude);
    EXPECT_EQ(c.points[1].basis, ToleranceBasis::None);
    EXPECT_EQ(c.points[1].reason, ToleranceReason::SignDependentOutcome);
    EXPECT_FALSE(c.points[1].in_tolerance().has_value());
    EXPECT_EQ(c.points[5].state, ToleranceState::OutOfTolerance);  // never removed for being large
    // The rule is symmetric in the two limits.
    ASSERT_TRUE(classify(r, band(2.5, 1.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kInd, kInd, kOut, kIn, kOut}));
}

TEST(ToleranceClassificationTest, EveryAmbiguityReasonIsClassifiedByMagnitude) {
    const Records r = build({amb(1.0, SignAmbiguity::WithinFloat32Band),
                             amb(1.0, SignAmbiguity::ReferenceNormalUndefined),
                             amb(1.0, SignAmbiguity::DotProductNotDetermined)},
                            true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 1.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kIn, kIn}));
}

TEST(ToleranceClassificationTest, SymmetricAmbiguousSignNeverIndeterminate) {
    const Records r = build({amb(2.0), amb(up(2.0)), amb(down(2.0))}, true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(2.0, 2.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn}));
    EXPECT_EQ(c.ledger.indeterminate, 0u);
}

TEST(ToleranceClassificationTest, UnsignedFallbackUsesTheAbsoluteLimit) {
    const Records r = build({na(2.0), na(up(2.0)), na(down(2.0)), na(0.0)}, false);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(2.0, 2.0), c).is_ok());
    EXPECT_EQ(c.mode, DeviationMode::UnsignedFallback);
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn, kIn}));
    for (const auto& p : c.points) {
        EXPECT_EQ(p.basis, ToleranceBasis::UnsignedMagnitude);
    }
    EXPECT_EQ(c.ledger.classified_by_magnitude, 4u);
    EXPECT_EQ(c.ledger.classified_by_signed, 0u);
}

TEST(ToleranceClassificationTest, AsymmetricBandIsAnErrorInFallbackAndOutputIsUnchanged) {
    const Records r = build({na(1.0)}, false);
    ToleranceClassificationResult c;
    c.ledger.input_points = 77;
    const Status s = classify(r, band(1.0, 2.0), c);
    EXPECT_FALSE(s.is_ok());
    EXPECT_NE(s.message().find("UNSIGNED_FALLBACK"), std::string::npos);
    EXPECT_EQ(c.ledger.input_points, 77u);
    EXPECT_TRUE(c.points.empty());
}

TEST(ToleranceClassificationTest, UnavailableMeasurementsAreRetainedNeverClassified) {
    const Records r = build({{Kind::Failed}, {Kind::NonFinite}, det(0.0)}, true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 1.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kNone, kNone, kIn}));
    EXPECT_EQ(c.points[0].reason, ToleranceReason::QueryFailed);
    EXPECT_EQ(c.points[1].reason, ToleranceReason::ExcludedNonFinite);
    EXPECT_EQ(c.points[0].basis, ToleranceBasis::None);
    EXPECT_FALSE(c.points[0].in_tolerance().has_value());
    EXPECT_EQ(c.points[2].in_tolerance(), std::optional<bool>(true));  // measured zero
    EXPECT_EQ(c.ledger.query_failed, 1u);
    EXPECT_EQ(c.ledger.excluded_non_finite, 1u);
}

TEST(ToleranceClassificationTest, LedgerIdentitiesAndFraction) {
    // Band [-1, +2.5]: Det: in, in, out(+3), out(-2); Amb: in (0.5), indeterminate (2),
    // out (4); failed; non-finite.
    const Records r = build({det(1.0), det(-1.0), det(3.0), det(-2.0), amb(0.5), amb(2.0),
                             amb(4.0), {Kind::Failed}, {Kind::NonFinite}},
                            true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 2.5), c).is_ok());
    const ToleranceLedger& l = c.ledger;
    EXPECT_EQ(l.input_points, 9u);
    EXPECT_EQ(l.excluded_non_finite, 1u);
    EXPECT_EQ(l.query_failed, 1u);
    EXPECT_EQ(l.measured, 7u);
    EXPECT_EQ(l.in_tolerance, 3u);
    EXPECT_EQ(l.out_of_tolerance, 3u);
    EXPECT_EQ(l.indeterminate, 1u);
    EXPECT_EQ(l.classified, 6u);
    EXPECT_EQ(l.classified_by_signed, 4u);
    EXPECT_EQ(l.classified_by_magnitude, 2u);
    EXPECT_EQ(l.input_points, l.excluded_non_finite + l.query_failed + l.measured);
    EXPECT_EQ(l.measured, l.classified + l.indeterminate);
    EXPECT_EQ(l.classified, l.in_tolerance + l.out_of_tolerance);
    EXPECT_EQ(l.classified, l.classified_by_signed + l.classified_by_magnitude);
    EXPECT_EQ(l.input_points, l.excluded_non_finite + l.query_failed + l.in_tolerance +
                                  l.out_of_tolerance + l.indeterminate);
    ASSERT_TRUE(c.out_of_tolerance_fraction.has_value());
    EXPECT_EQ(*c.out_of_tolerance_fraction, 3.0 / 6.0);  // out / classified
    EXPECT_EQ(c.mesh_fingerprint, mesh_fingerprint(r.mesh));
}

TEST(ToleranceClassificationTest, EmptyClassifiedPopulationHasNoFraction) {
    ToleranceClassificationResult c;
    const Records none = build({{Kind::Failed}, {Kind::NonFinite}}, true);
    ASSERT_TRUE(classify(none, band(1.0, 1.0), c).is_ok());
    EXPECT_EQ(c.ledger.classified, 0u);
    EXPECT_FALSE(c.out_of_tolerance_fraction.has_value());
    // Measured but all indeterminate: still no classified point.
    const Records ind = build({amb(1.5), amb(2.0)}, true);
    ASSERT_TRUE(classify(ind, band(1.0, 2.5), c).is_ok());
    EXPECT_EQ(c.ledger.measured, 2u);
    EXPECT_EQ(c.ledger.indeterminate, 2u);
    EXPECT_EQ(c.ledger.classified, 0u);
    EXPECT_FALSE(c.out_of_tolerance_fraction.has_value());
}

TEST(ToleranceClassificationTest, OneRecordPerPointInOriginalOrder) {
    const Records r = build({det(5.0), {Kind::NonFinite}, amb(0.1), {Kind::Failed}, det(-0.5)}, true);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify(r, band(1.0, 1.0), c).is_ok());
    ASSERT_EQ(c.points.size(), 5u);
    for (std::size_t i = 0; i < c.points.size(); ++i) {
        EXPECT_EQ(c.points[i].index, i);
    }
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kOut, kNone, kIn, kNone, kIn}));
}

TEST(ToleranceClassificationTest, RejectsUnsetBandAndInconsistentGeometryOrRecords) {
    ToleranceClassificationResult c;
    c.ledger.input_points = 77;
    const Records r = build({det(0.5), det(1.5)}, true);
    EXPECT_FALSE(classify(r, ToleranceBand(), c).is_ok());

    Records other_mesh = r;  // same triangle count, different geometry
    other_mesh.mesh = cad_test::make_mesh(cad_test::cube_vertices(Vector3d::Zero(), 9.0),
                                          cad_test::cube_triangles());
    EXPECT_FALSE(classify(other_mesh, band(1.0, 1.0), c).is_ok());

    Records stale_fingerprint = r;
    ++stale_fingerprint.u.mesh_fingerprint;
    EXPECT_FALSE(classify(stale_fingerprint, band(1.0, 1.0), c).is_ok());

    Records bad_count = r;
    ++bad_count.u.counts.measured;
    EXPECT_FALSE(classify(bad_count, band(1.0, 1.0), c).is_ok());

    Records bad_index = r;
    bad_index.g.points[1].index = 0;
    EXPECT_FALSE(classify(bad_index, band(1.0, 1.0), c).is_ok());

    Records mode_mismatch = r;  // Determined record under a fallback decision
    mode_mismatch.decision.mode = DeviationMode::UnsignedFallback;
    EXPECT_FALSE(classify(mode_mismatch, band(1.0, 1.0), c).is_ok());

    EXPECT_EQ(c.ledger.input_points, 77u);
    EXPECT_TRUE(c.points.empty());
}

TEST(ToleranceClassificationTest, NormalProjectedDeviationIsNotAToleranceQuantity) {
    // Same measurements; the normal-projected values differ widely but stay
    // within the valid-record contract (finite, unit reference normal, sign
    // agreeing with the side of a Determined record).
    std::vector<Spec> a = {det(1.0), det(3.0), amb(0.5), amb(1.5)};
    std::vector<Spec> b = a;
    for (Spec& s : a) { s.with_np = true; s.np_mm = 0.25; }  // sign agrees with Outside
    for (Spec& s : b) { s.with_np = true; s.np_mm = 1e6; }
    const std::vector<Spec> none = {det(1.0), det(3.0), amb(0.5), amb(1.5)};
    ToleranceClassificationResult ca, cb, cn;
    ASSERT_TRUE(classify(build(a, true), band(1.0, 2.0), ca).is_ok());
    ASSERT_TRUE(classify(build(b, true), band(1.0, 2.0), cb).is_ok());
    ASSERT_TRUE(classify(build(none, true), band(1.0, 2.0), cn).is_ok());
    EXPECT_EQ(states(ca), states(cb));
    EXPECT_EQ(states(ca), states(cn));
    EXPECT_EQ(states(ca), (std::vector<ToleranceState>{kIn, kOut, kIn, kInd}));

    // Malformed projections are rejected by the shared record validation.
    Records nonfinite = build(a, true);
    nonfinite.g.points[0].normal_projected->value_mm = std::nan("");
    EXPECT_FALSE(classify(nonfinite, band(1.0, 2.0), ca).is_ok());
    Records wrong_sign = build(a, true);
    wrong_sign.g.points[0].normal_projected->value_mm = -0.25;  // Outside, negative
    EXPECT_FALSE(classify(wrong_sign, band(1.0, 2.0), ca).is_ok());
}

// ------------------------------------------- measured cube pipeline

TEST(ToleranceClassificationPipelineTest, SignedModeSymmetricAndAsymmetric) {
    const report_test::Measured m = report_test::measure(cube8(), report_test::mixed_points());
    ASSERT_EQ(m.decision.mode, DeviationMode::Signed);
    ToleranceClassificationResult c;
    // Signed distances: +2, +3, -2, NaN, failed, 0, 2^-20 (ambiguous), +0.5.
    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(2.0, 2.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn, kNone, kNone, kIn,
                                                      kIn, kIn}));
    EXPECT_EQ(c.points[6].basis, ToleranceBasis::UnsignedMagnitude);
    EXPECT_EQ(c.ledger.in_tolerance, 5u);
    EXPECT_EQ(c.ledger.out_of_tolerance, 1u);
    EXPECT_EQ(*c.out_of_tolerance_fraction, 1.0 / 6.0);

    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(1.0, 2.5), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kOut, kNone, kNone, kIn,
                                                      kIn, kIn}));

    // Ambiguous point with |d| = 2^-20 between the limits: sign-dependent.
    const double lo = std::ldexp(1.0, -21);
    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(lo, 1.0), c).is_ok());
    EXPECT_EQ(c.points[6].state, ToleranceState::Indeterminate);
    EXPECT_EQ(c.ledger.indeterminate, 1u);
    // On the inner limit exactly: inside.
    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision,
                                   band(std::ldexp(1.0, -20), 1.0), c).is_ok());
    EXPECT_EQ(c.points[6].state, ToleranceState::InTolerance);
}

TEST(ToleranceClassificationPipelineTest, FallbackModeUsesTheAbsoluteLimit) {
    const report_test::Measured m =
        report_test::measure(cad_test::reversed_winding(cube8()), report_test::mixed_points());
    ASSERT_EQ(m.decision.mode, DeviationMode::UnsignedFallback);
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(2.0, 2.0), c).is_ok());
    EXPECT_EQ(states(c), (std::vector<ToleranceState>{kIn, kOut, kIn, kNone, kNone, kIn,
                                                      kIn, kIn}));
    EXPECT_EQ(c.ledger.classified_by_signed, 0u);
    EXPECT_FALSE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(1.0, 2.0), c).is_ok());
}

TEST(ToleranceClassificationPipelineTest, PreservesTheDeviationRecords) {
    const report_test::Measured m = report_test::measure(cube8(), report_test::mixed_points());
    DeviationStatisticsSummary before;
    ASSERT_TRUE(summarize_deviation_statistics(m.u, m.g, m.mesh, m.decision, before).is_ok());
    ToleranceClassificationResult c;
    ASSERT_TRUE(classify_tolerance(m.u, m.g, m.mesh, m.decision, band(2.0, 2.0), c).is_ok());
    DeviationStatisticsSummary after;
    ASSERT_TRUE(summarize_deviation_statistics(m.u, m.g, m.mesh, m.decision, after).is_ok());
    EXPECT_EQ(before.ledger.measured, after.ledger.measured);
    EXPECT_EQ(before.unsigned_magnitude.count, after.unsigned_magnitude.count);
    EXPECT_EQ(before.unsigned_magnitude.max_abs_mm, after.unsigned_magnitude.max_abs_mm);
    EXPECT_EQ(before.normal_projected_directional.count, after.normal_projected_directional.count);
    // Large deviations stay measured and classified; none is dropped.
    EXPECT_EQ(c.ledger.input_points, m.u.points.size());
}

// ------------------------------------------------- SPEC §12 separation

std::string read_text(const std::string& relative) {
    std::ifstream in(std::string(SCAN_TO_CAD_SOURCE_DIR) + "/" + relative);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

TEST(ToleranceSeparationTest, InspectionSourcesImportNoSimulatorTestOrNumericalAllowance) {
    const char* const files[] = {
        "include/inspection/tolerance_band.hpp",
        "include/inspection/tolerance_classification.hpp",
        "src/inspection/tolerance_band.cpp",
        "src/inspection/tolerance_classification.cpp"};
    for (const char* f : files) {
        const std::string text = read_text(f);
        ASSERT_FALSE(text.empty()) << f;
        std::istringstream lines(text);
        std::string line;
        while (std::getline(lines, line)) {
            if (line.rfind("#include", 0) != 0) {
                continue;
            }
            EXPECT_EQ(line.find("sim/"), std::string::npos) << f << ": " << line;
            EXPECT_EQ(line.find("validation/"), std::string::npos) << f << ": " << line;
            EXPECT_EQ(line.find("test"), std::string::npos) << f << ": " << line;
            EXPECT_EQ(line.find("open3d"), std::string::npos) << f << ": " << line;
            EXPECT_EQ(line.find("Open3D"), std::string::npos) << f << ": " << line;
            EXPECT_EQ(line.find("adapters/"), std::string::npos) << f << ": " << line;
        }
        for (const char* banned :
             {"backend_consistency_tolerance_mm", "T_scan_to_cad_true",
              "T_cad_to_scan_true", "simulation/", "ground_truth"}) {
            EXPECT_EQ(text.find(banned), std::string::npos) << f << ": " << banned;
        }
    }
}

}  // namespace
