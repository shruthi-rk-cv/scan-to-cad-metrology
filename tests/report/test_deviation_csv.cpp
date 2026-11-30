// Tests of the per-point deviation CSV (report/deviation_csv.hpp; SPEC §5.2,
// §11.3, §11.4, §14, §15.1, §17, §18.2). Structure checks are exact (SPEC
// §15.1: CSV validity). Values are parsed back and compared for exact
// equality: the writer uses the shortest round-trip digits (observed residual
// 0, no tolerance needed). Fixtures: report_fixture.hpp (8 mm cube, dyadic
// points, deterministic). The test file imports no manufacturing tolerance.

#include <unistd.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "report/deviation_csv.hpp"
#include "inspection_report_fixture.hpp"

namespace {

using namespace report_test;
namespace fs = std::filesystem;

const char* const kHeader =
    "index,point_source,x_scan,y_scan,z_scan,x_cad_aligned,y_cad_aligned,"
    "z_cad_aligned,cad_face,signed_dev_mm,abs_dev_mm,in_tolerance,"
    "deviation_mode,point_disposition,measurement_status,x_cad_closest,"
    "y_cad_closest,z_cad_closest,sign_state,sign_ambiguity,"
    "normal_projected_dev_mm,normal_source,normal_projected_sign_reliable";

enum Col {
    kIndex, kSource, kXs, kYs, kZs, kXa, kYa, kZa, kFace, kSigned, kAbs, kInTol,
    kMode, kDisposition, kStatus, kXc, kYc, kZc, kSignState, kAmbiguity, kNp,
    kNpSource, kNpReliable, kColumns
};

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> f;
    std::string cur;
    for (const char c : line) {
        if (c == ',') {
            f.push_back(cur);
            cur.clear();
        } else {
            cur.push_back(c);
        }
    }
    f.push_back(cur);
    return f;
}

std::vector<std::vector<std::string>> parse(const std::string& csv) {
    std::vector<std::vector<std::string>> rows;
    std::istringstream in(csv);
    std::string line;
    while (std::getline(in, line)) {
        rows.push_back(split(line));
    }
    return rows;
}

class DeviationCsvTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = fs::temp_directory_path() / "scan_to_cad_report_tests_csv";
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override { fs::remove_all(dir_); }
    fs::path dir_;
};

TEST_F(DeviationCsvTest, SignedSchemaOrderAndUnavailableValues) {
    const Measured m = measure(cube8(), mixed_points());
    ASSERT_EQ(m.decision.mode, DeviationMode::Signed);
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(m.input(), csv).is_ok());
    EXPECT_EQ(csv.find("nan"), std::string::npos);
    EXPECT_EQ(csv.find("inf"), std::string::npos);
    EXPECT_EQ(csv.back(), '\n');
    EXPECT_EQ(csv.find('\r'), std::string::npos);

    const auto rows = parse(csv);
    ASSERT_EQ(rows.size(), 9u);  // header + one row per input point
    EXPECT_EQ(csv.substr(0, csv.find('\n')), kHeader);
    for (std::size_t i = 1; i < rows.size(); ++i) {
        ASSERT_EQ(rows[i].size(), static_cast<std::size_t>(kColumns));
        EXPECT_EQ(rows[i][kIndex], std::to_string(i - 1));  // input order
        EXPECT_EQ(rows[i][kSource], "SYNTHETIC");
        EXPECT_EQ(rows[i][kMode], "SIGNED");
        EXPECT_EQ(rows[i][kInTol], "");  // never classified
    }
    const auto row = [&](std::size_t i) -> const std::vector<std::string>& { return rows[i + 1]; };

    // 0: determined outside.
    EXPECT_EQ(row(0)[kDisposition], "EVALUATED");
    EXPECT_EQ(row(0)[kStatus], "VALID");
    EXPECT_EQ(row(0)[kSigned], "2.000000000");
    EXPECT_EQ(row(0)[kAbs], "2.000000000");
    EXPECT_EQ(row(0)[kSignState], "DETERMINED");
    EXPECT_EQ(row(0)[kAmbiguity], "");
    EXPECT_EQ(row(0)[kNp], "2.000000000");
    EXPECT_EQ(row(0)[kNpSource], "FACE");
    EXPECT_EQ(row(0)[kNpReliable], "true");
    EXPECT_EQ(row(0)[kXc], "4.000000000");
    EXPECT_EQ(row(0)[kZc], "8.000000000");
    // 2: inside is negative.
    EXPECT_EQ(row(2)[kSigned], "-2.000000000");
    // 3: non-finite point: excluded, nothing fabricated.
    EXPECT_EQ(row(3)[kDisposition], "EXCLUDED_NON_FINITE");
    EXPECT_EQ(row(3)[kStatus], "NOT_EVALUATED");
    for (const int c : {kXs, kYs, kZs, kXa, kYa, kZa, kFace, kSigned, kAbs, kXc, kYc,
                        kZc, kAmbiguity, kNp, kNpSource, kNpReliable}) {
        EXPECT_EQ(row(3)[c], "") << "column " << c;
    }
    EXPECT_EQ(row(3)[kSignState], "NO_UNSIGNED_MEASUREMENT");
    // 4: finite point whose query failed: evaluated, no measurement.
    EXPECT_EQ(row(4)[kDisposition], "EVALUATED");
    EXPECT_EQ(row(4)[kStatus], "QUERY_FAILED");
    EXPECT_NE(row(4)[kXs], "");
    EXPECT_NE(row(4)[kXa], "");
    for (const int c : {kFace, kSigned, kAbs, kXc, kNp}) {
        EXPECT_EQ(row(4)[c], "") << "column " << c;
    }
    EXPECT_EQ(row(4)[kSignState], "NO_UNSIGNED_MEASUREMENT");
    // 5: exactly on the surface: a genuine measured zero.
    EXPECT_EQ(row(5)[kSigned], "0.000000000");
    EXPECT_EQ(row(5)[kAbs], "0.000000000");
    EXPECT_EQ(row(5)[kSignState], "DETERMINED");
    // 6: inside the Float32 band: magnitude kept, no signed value, never 0.
    EXPECT_EQ(row(6)[kSigned], "");
    EXPECT_EQ(std::strtod(row(6)[kAbs].c_str(), nullptr), std::ldexp(1.0, -20));
    EXPECT_EQ(row(6)[kSignState], "AMBIGUOUS");
    EXPECT_EQ(row(6)[kAmbiguity], "WITHIN_FLOAT32_BAND");
    EXPECT_NE(row(6)[kNp], "");
    EXPECT_EQ(row(6)[kNpReliable], "false");  // directional use is excluded
}

TEST_F(DeviationCsvTest, NumbersUseFixedNotationAndRoundTripExactly) {
    const Measured m = measure(cube8(), mixed_points());
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(m.input(), csv).is_ok());
    const auto rows = parse(csv);
    const std::regex fixed("-?[0-9]+\\.[0-9]{9,}");
    for (std::size_t i = 1; i < rows.size(); ++i) {
        for (const int c : {kXs, kYs, kZs, kXa, kYa, kZa, kSigned, kAbs, kXc, kYc, kZc, kNp}) {
            if (!rows[i][c].empty()) {
                EXPECT_TRUE(std::regex_match(rows[i][c], fixed))
                    << rows[i][c] << " row " << i << " col " << c;
            }
        }
    }
    // Parsed values equal the stored doubles exactly.
    for (std::size_t i = 0; i < m.u.points.size(); ++i) {
        if (!m.u.points[i].is_valid()) {
            continue;
        }
        const SurfaceMeasurement& s = *m.u.points[i].measurement;
        EXPECT_EQ(std::strtod(rows[i + 1][kAbs].c_str(), nullptr), s.distance_mm);
        EXPECT_EQ(std::strtod(rows[i + 1][kXa].c_str(), nullptr), s.point_cad_mm.x());
        EXPECT_EQ(std::strtod(rows[i + 1][kZc].c_str(), nullptr), s.closest_cad_mm.z());
    }
}

TEST_F(DeviationCsvTest, FallbackModeHasNoSignedValuesAndIsLabelled) {
    const Measured m = measure(cad_test::reversed_winding(cube8()), mixed_points());
    ASSERT_EQ(m.decision.mode, DeviationMode::UnsignedFallback);
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(m.input(), csv).is_ok());
    const auto rows = parse(csv);
    ASSERT_EQ(rows.size(), 9u);
    for (std::size_t i = 1; i < rows.size(); ++i) {
        EXPECT_EQ(rows[i][kMode], "UNSIGNED_FALLBACK");
        EXPECT_EQ(rows[i][kSigned], "");
        EXPECT_EQ(rows[i][kInTol], "");
        EXPECT_EQ(rows[i][kNp], "");  // no reference normals without orientation
        EXPECT_EQ(rows[i][kNpSource], "");
    }
    EXPECT_EQ(rows[1][kSignState], "NOT_ATTEMPTED");
    EXPECT_EQ(rows[1][kAbs], "2.000000000");
    EXPECT_EQ(rows[4][kSignState], "NO_UNSIGNED_MEASUREMENT");
    EXPECT_EQ(rows[6][kAbs], "0.000000000");  // measured zero, not unavailable
}

TEST_F(DeviationCsvTest, PointSourceComesFromTheRunConfiguration) {
    const Measured m = measure(cube8(), {Vector3d(4, 4, 10)});
    DeviationExportInput in = m.input();
    in.point_source = PointSource::Real;
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(in, csv).is_ok());
    EXPECT_EQ(parse(csv)[1][kSource], "REAL");
}

TEST_F(DeviationCsvTest, OutputIsDeterministic) {
    const Measured m = measure(cube8(), mixed_points());
    std::string a, b;
    ASSERT_TRUE(serialize_deviation_csv(m.input(), a).is_ok());
    ASSERT_TRUE(serialize_deviation_csv(m.input(), b).is_ok());
    EXPECT_EQ(a, b);
}

TEST_F(DeviationCsvTest, GeometryIdentityLedgerAndAlignmentAreValidatedBeforeExport) {
    const Measured m = measure(cube8(), mixed_points());
    const std::string sentinel = "unchanged";
    const auto rejected = [&](const DeviationExportInput& in, const char* why) {
        std::string csv = sentinel;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok()) << why;
        EXPECT_EQ(csv, sentinel) << why;
        const fs::path p = dir_ / "never.csv";
        EXPECT_FALSE(write_deviation_csv(p.string(), in).is_ok()) << why;
        EXPECT_FALSE(fs::exists(p)) << why;
    };
    {  // same triangle count, different geometry
        const TriangleMesh other = cad_test::make_mesh(
            cad_test::cube_vertices(Vector3d::Zero(), 9.0), cad_test::cube_triangles());
        DeviationExportInput in = m.input();
        DeviationExportInput bad{in.scan_mm, in.T_scan_to_cad, other, in.unsigned_result,
                                 in.signed_result, in.decision, in.point_source};
        rejected(bad, "different mesh");
    }
    {  // stored unsigned ledger counts
        Measured t = m;
        t.u.counts.measured += 1;
        rejected(t.input(), "unsigned counts");
    }
    {  // stored sign ledger counts
        Measured t = m;
        t.g.counts.ambiguous += 1;
        rejected(t.input(), "sign counts");
    }
    {  // scan with a different number of points
        Measured t = m;
        std::vector<Vector3d> pts = mixed_points();
        pts.pop_back();
        ASSERT_TRUE(PointCloud::from_points(pts, t.scan).is_ok());
        rejected(t.input(), "scan size");
    }
    {  // transform that does not reproduce the stored aligned points
        Measured t = m;
        RigidTransform shifted;
        ASSERT_TRUE(RigidTransform::from_rotation_translation(
                        Eigen::Matrix3d::Identity(), Vector3d(0.5, 0, 0), 1e-12, shifted)
                        .is_ok());
        t.T = shifted;
        rejected(t.input(), "alignment");
    }
    {  // scan finiteness disagrees with the record
        Measured t = m;
        std::vector<Vector3d> pts = mixed_points();
        pts[3] = Vector3d(1, 1, 1);
        ASSERT_TRUE(PointCloud::from_points(pts, t.scan).is_ok());
        rejected(t.input(), "finiteness");
    }
}

TEST_F(DeviationCsvTest, WriteIsAtomicAndSafe) {
    const Measured m = measure(cube8(), mixed_points());
    const fs::path path = dir_ / "deviations.csv";
    ASSERT_TRUE(write_deviation_csv(path.string(), m.input()).is_ok());
    std::string expected;
    ASSERT_TRUE(serialize_deviation_csv(m.input(), expected).is_ok());
    std::ifstream in(path, std::ios::binary);
    const std::string content((std::istreambuf_iterator<char>(in)), {});
    EXPECT_EQ(content, expected);

    // Invalid paths.
    EXPECT_FALSE(write_deviation_csv("", m.input()).is_ok());
    EXPECT_FALSE(write_deviation_csv((dir_ / "x.txt").string(), m.input()).is_ok());
    EXPECT_FALSE(write_deviation_csv((dir_ / "missing" / "x.csv").string(), m.input()).is_ok());
    fs::create_directory(dir_ / "dir.csv");
    EXPECT_FALSE(write_deviation_csv((dir_ / "dir.csv").string(), m.input()).is_ok());

    // A failed export leaves an existing destination unchanged.
    Measured bad = m;
    bad.u.counts.measured += 1;
    EXPECT_FALSE(write_deviation_csv(path.string(), bad.input()).is_ok());
    std::ifstream again(path, std::ios::binary);
    EXPECT_EQ(std::string((std::istreambuf_iterator<char>(again)), {}), expected);
    // No temporary file remains.
    for (const auto& e : fs::directory_iterator(dir_)) {
        EXPECT_EQ(e.path().string().find(".tmp."), std::string::npos) << e.path();
    }
}

// ---------------------------------------------------------------------------
// Inspection results attached to the export (SPEC §9.2, §11.3).
// Fixture: mixed_points() on the 8 mm cube; signed distances 0:+2, 1:+3, 2:-2,
// 3: non-finite, 4: query failed, 5: 0 (on surface), 6: ambiguous (2^-20),
// 7: +0.5. Manufacturing limits are chosen by each test (SPEC §12).
// ---------------------------------------------------------------------------

struct WithInspection {
    Pipeline p;
    std::optional<InspectionRegion> region;
    InspectionPopulation pop;
    InspectionExportContext ctx;
    DeviationExportInput in;
    WithInspection(const ToleranceBand& b, std::optional<InspectionRegion> r = std::nullopt)
        : p(cube8(), mixed_points(), b),
          region(r),
          pop(p.population(r)),
          ctx{p.band_, p.cls, pop, r},
          in{p.m.scan, p.m.T, p.m.mesh, p.m.u, p.m.g, p.m.decision, PointSource::Synthetic, &ctx} {}
};

TEST_F(DeviationCsvTest, InspectionToleranceValuesAndBlankSemantics) {
    WithInspection w(band(1.0, 1.0));
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(w.in, csv).is_ok());
    const auto rows = parse(csv);
    ASSERT_EQ(rows.size(), 9u);
    const char* expected[8] = {"false", "false", "false", "", "", "true", "true", "true"};
    for (std::size_t i = 0; i < 8; ++i) {
        EXPECT_EQ(rows[i + 1][kInTol], expected[i]) << "row " << i;
    }
    EXPECT_EQ(rows[4][kDisposition], "EXCLUDED_NON_FINITE");  // blank: non-finite
    EXPECT_EQ(rows[5][kStatus], "QUERY_FAILED");              // blank: query failed
    EXPECT_EQ(rows[1][kStatus], "VALID");
    // Counts equal the classification ledger.
    std::size_t t = 0, f = 0, e = 0;
    for (std::size_t i = 1; i < rows.size(); ++i) {
        (rows[i][kInTol] == "true" ? t : rows[i][kInTol] == "false" ? f : e)++;
    }
    EXPECT_EQ(t, w.p.cls.ledger.in_tolerance);
    EXPECT_EQ(f, w.p.cls.ledger.out_of_tolerance);
    EXPECT_EQ(e, w.p.cls.ledger.indeterminate + w.p.cls.ledger.query_failed +
                     w.p.cls.ledger.excluded_non_finite);
}

TEST_F(DeviationCsvTest, IndeterminateStaysValidWithBlankToleranceAndSeparateSignState) {
    WithInspection w(band(0.0, 1.0));  // ambiguous sign with 0 < a <= 1: Indeterminate
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(w.in, csv).is_ok());
    const auto rows = parse(csv);
    EXPECT_EQ(rows[7][kInTol], "");
    EXPECT_EQ(rows[7][kStatus], "VALID");
    EXPECT_EQ(rows[7][kSignState], "AMBIGUOUS");
    EXPECT_EQ(rows[7][kDisposition], "EVALUATED");
    EXPECT_NE(rows[7][kAbs], "");  // the measurement is kept
    EXPECT_EQ(w.pop.ledger.indeterminate, 1u);
}

TEST_F(DeviationCsvTest, OutsideRoiMeasurementsKeepClassificationButDoNotCountInTheVerdictLedger) {
    WithInspection w(band(1.0, 1.0), box(Vector3d(0, 0, 5), Vector3d(8, 8, 8)));
    std::string csv;
    ASSERT_TRUE(serialize_deviation_csv(w.in, csv).is_ok());
    const auto rows = parse(csv);
    // 1 (+3, closest point (4,4,0)) and 7 (+0.5, closest point (0,4,4)) lie outside the ROI.
    EXPECT_EQ(rows[2][kDisposition], "EXCLUDED_OUTSIDE_ROI");
    EXPECT_EQ(rows[2][kInTol], "false");  // original pre-ROI classification retained
    EXPECT_EQ(rows[2][kStatus], "VALID");
    EXPECT_EQ(rows[2][kAbs], "3.000000000");  // measurement preserved
    EXPECT_EQ(rows[8][kDisposition], "EXCLUDED_OUTSIDE_ROI");
    EXPECT_EQ(rows[8][kInTol], "true");
    // The failed query is conservatively retained as evaluated (SPEC §9.4).
    EXPECT_EQ(rows[5][kDisposition], "EVALUATED");
    const InspectionLedger& l = w.pop.ledger;
    EXPECT_EQ(l.excluded_outside_roi, 2u);
    EXPECT_EQ(l.outside_roi_out_of_tolerance, 1u);
    EXPECT_EQ(l.outside_roi_in_tolerance, 1u);
    // Inside the ROI only points 0 and 2 are out of tolerance: the outside one
    // does not enter the required-region ledger.
    EXPECT_EQ(l.out_of_tolerance, 2u);
    std::size_t outside = 0, evaluated = 0;
    for (std::size_t i = 1; i < rows.size(); ++i) {
        outside += rows[i][kDisposition] == "EXCLUDED_OUTSIDE_ROI";
        evaluated += rows[i][kDisposition] == "EVALUATED";
    }
    EXPECT_EQ(outside, l.excluded_outside_roi);
    EXPECT_EQ(evaluated, l.evaluated);
}

TEST_F(DeviationCsvTest, InspectionContextOnlyChangesToleranceAndDispositionColumns) {
    WithInspection w(band(1.0, 1.0));
    std::string with_ctx, without;
    ASSERT_TRUE(serialize_deviation_csv(w.in, with_ctx).is_ok());
    DeviationExportInput plain = w.in;
    plain.inspection = nullptr;
    ASSERT_TRUE(serialize_deviation_csv(plain, without).is_ok());
    const auto a = parse(with_ctx), b = parse(without);
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (int c = 0; c < kColumns; ++c) {
            if (c == kInTol && i > 0) {
                EXPECT_EQ(b[i][c], "");  // deviation-only: always unavailable
                continue;
            }
            EXPECT_EQ(a[i][c], b[i][c]) << "row " << i << " col " << c;
        }
    }
}

TEST_F(DeviationCsvTest, MismatchedInspectionResultsAreRejected) {
    WithInspection w(band(1.0, 1.0));
    std::string csv = "unchanged";
    // A classification that agrees in fingerprint and size but used another band.
    {
        const ToleranceBand other = band(0.1, 0.1);
        InspectionExportContext c{other, w.p.cls, w.pop, std::nullopt};
        DeviationExportInput in = w.in;
        in.inspection = &c;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
        EXPECT_EQ(csv, "unchanged");
    }
    // A classification (and population) of another scan with the same size and mesh.
    {
        Pipeline q(cube8(), {Vector3d(4, 2, 10), Vector3d(4, 4, -3), Vector3d(4, 4, 6),
                             Vector3d(std::nan(""), 0, 0), Vector3d(1e39, 0, 0), Vector3d(4, 4, 9),
                             Vector3d(4, 4, 7), Vector3d(-0.5, 4, 4)},
                   band(1.0, 1.0));
        const InspectionPopulation qp = q.population();
        InspectionExportContext c{q.band_, q.cls, qp, std::nullopt};
        DeviationExportInput in = w.in;
        in.inspection = &c;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
    }
    // Population computed without the ROI that the context declares, and vice versa.
    {
        InspectionExportContext c{w.p.band_, w.p.cls, w.pop,
                                  box(Vector3d(0, 0, 5), Vector3d(8, 8, 8))};
        DeviationExportInput in = w.in;
        in.inspection = &c;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
        const InspectionPopulation roi_pop = w.p.population(box(Vector3d(0, 0, 5), Vector3d(8, 8, 8)));
        InspectionExportContext d{w.p.band_, w.p.cls, roi_pop, std::nullopt};
        in.inspection = &d;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
    }
    // Tampered disposition and tampered ledger.
    {
        InspectionPopulation bad = w.pop;
        bad.dispositions[0] = PointDisposition::ExcludedOutsideRoi;
        InspectionExportContext c{w.p.band_, w.p.cls, bad, std::nullopt};
        DeviationExportInput in = w.in;
        in.inspection = &c;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
        InspectionPopulation bad2 = w.pop;
        bad2.ledger.in_tolerance += 1;
        InspectionExportContext d{w.p.band_, w.p.cls, bad2, std::nullopt};
        in.inspection = &d;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
        InspectionPopulation bad3 = w.pop;
        bad3.mesh_fingerprint ^= 1;
        InspectionExportContext e{w.p.band_, w.p.cls, bad3, std::nullopt};
        in.inspection = &e;
        EXPECT_FALSE(serialize_deviation_csv(in, csv).is_ok());
    }
    EXPECT_EQ(csv, "unchanged");
}

}  // namespace
