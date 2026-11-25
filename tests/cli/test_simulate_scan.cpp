// Category: integration.
//
// End-to-end tests of the synthetic scan workflow run_simulate_scan() and of
// the `simulate` command (SPEC §5.1, §6.9, §10, §14, §15.1) on
// data/fixtures/package_box_40x25x10.stl: load, validate, transform, defects,
// scanner imperfections, then the three artifacts scan.ply,
// simulation/ground_truth.csv and simulation/simulation_manifest.json. The
// artifacts are read back and checked against the CAD mesh.
//
// Fixture (same as the reference-surface and simulator tests): an
// axis-aligned box 40 x 25 x 10 mm with its minimum corner at the origin,
// 12 triangles. Triangles 2 and 3 are the coplanar halves of the top face
// z = 10 mm (outward normal +z). Defect centres on the top face:
//   bump   : triangle 3, barycentric (u, v, w) = (0.25, 0.25, 0.5),
//            centre (10, 12.5, 10) mm, Gaussian, amplitude +0.5 mm,
//            support radius 5 mm, sigma 2 mm;
//   pocket : triangle 2, barycentric (0.25, 0.5, 0.25),
//            centre (30, 12.5, 10) mm, flat pocket, amplitude -0.3 mm,
//            support radius 5 mm.
// The centres are 20 mm apart (> 5 + 5 mm), so the defects do not overlap.
//
// Numerical bounds (SPEC §15.1, c = 100, eps = DBL_EPSILON):
//   - barycentric sum |u + v + w - 1| <= c*eps = 2.2e-14 (observed in the
//     simulator tests 1.1e-16, factor 200; the CSV round-trips the doubles
//     exactly);
//   - noise-free correspondence |T_scan_to_cad(scan_i) - nominal_i| <=
//     c*eps*s = 2.2e-12 mm with s = 100 mm, which bounds every coordinate
//     (box diagonal 48 mm, translation norm below 15 mm). The same fixture
//     and bound are used in test_scan_simulator.cpp, where the observed
//     residual is 1.4e-14 mm (factor 156); this test prints its own
//     "[residual]" line and records it as an XML property;
//   - pocket displacement |d + 0.3| <= c*eps*1 mm (the profile value is
//     exactly 1, the residual is the CSV round trip, 0).
// Noisy correspondence (sigma = 0.05 mm per axis, scan frame): each noise
// component is N(0, sigma^2); the check |residual| <= 8 sigma sqrt(3) = 0.69
// mm bounds the norm by 8 sigma per axis (a correct run exceeds it with
// probability below 1e-14 per point). A scan/sample index mix-up would put the
// residual at the mm to cm scale and fail by more than an order of magnitude.
// These are numerical-test bounds, unrelated to any manufacturing tolerance
// (SPEC §12).

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <regex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <gtest/gtest.h>

#include <iostream>
#include <sstream>

#include <Eigen/Geometry>

#include <unistd.h>

#include "cad/triangle_mesh.hpp"
#include "cli/exit_codes.hpp"
#include "cli/simulate_command.hpp"
#include "cli/simulate_scan.hpp"
#include "core/rigid_transform.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"

#ifndef SCAN_TO_CAD_FIXTURE_DIR
#error "SCAN_TO_CAD_FIXTURE_DIR must be defined by the build"
#endif

// Redirects std::cout and std::cerr into memory for the lifetime of the object.
// gtest's stream capture writes under /tmp, which is avoided here.
class StreamRedirect {
public:
    StreamRedirect()
        : old_out_(std::cout.rdbuf(out_.rdbuf())),
          old_err_(std::cerr.rdbuf(err_.rdbuf())) {}
    ~StreamRedirect() {
        std::cout.rdbuf(old_out_);
        std::cerr.rdbuf(old_err_);
    }
    StreamRedirect(const StreamRedirect&) = delete;
    StreamRedirect& operator=(const StreamRedirect&) = delete;
    std::string out() const { return out_.str(); }
    std::string err() const { return err_.str(); }
private:
    std::ostringstream out_;
    std::ostringstream err_;
    std::streambuf* old_out_;
    std::streambuf* old_err_;
};

namespace {

namespace fs = std::filesystem;
using scan_to_cad::Barycentric;
using scan_to_cad::DefectProfile;
using scan_to_cad::DefectSpec;
using scan_to_cad::LengthUnit;
using scan_to_cad::RigidTransform;
using scan_to_cad::SampledTransform;
using scan_to_cad::SimulateErrorKind;
using scan_to_cad::SimulateScanConfig;
using scan_to_cad::SimulateScanResult;
using scan_to_cad::TransformMode;
using scan_to_cad::TriangleMesh;
using scan_to_cad::VisibilityMode;
using scan_to_cad::run_simulate_scan;
using Eigen::Vector3d;

constexpr double kC = 100.0;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kSMm = 100.0;  // max coordinate magnitude of every fixture
constexpr std::size_t kImperfectSamples = 1500;
constexpr double kNoiseSigmaMm = 0.05;
constexpr double kOutlierFraction = 0.1;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

std::string fixture_path() {
    return std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl";
}

std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
}

void write_file(const fs::path& p, const std::string& content) {
    std::ofstream out(p, std::ios::binary);
    out << content;
}

// Entry type and content of every file below `root`; symlinks are recorded,
// not followed.
using Snapshot = std::map<std::string, std::string>;
Snapshot snapshot(const fs::path& root) {
    Snapshot s;
    for (const auto& e : fs::recursive_directory_iterator(root)) {
        const std::string rel = e.path().lexically_relative(root).string();
        const fs::file_status st = e.symlink_status();
        if (fs::is_symlink(st)) {
            s[rel] = "L:" + fs::read_symlink(e.path()).string();
        } else if (fs::is_directory(st)) {
            s[rel] = "D";
        } else if (fs::is_regular_file(st)) {
            s[rel] = "F:" + read_file(e.path());
        } else {
            s[rel] = "O";
        }
    }
    return s;
}

std::vector<Vector3d> read_ply_points(const std::string& text,
                                      std::size_t& declared) {
    const std::string key = "element vertex ";
    const std::size_t k = text.find(key);
    EXPECT_NE(k, std::string::npos);
    declared = 0;
    std::from_chars(text.data() + k + key.size(), text.data() + text.size(),
                    declared);
    const std::string end = "end_header\n";
    std::size_t pos = text.find(end);
    EXPECT_NE(pos, std::string::npos);
    pos += end.size();
    std::vector<Vector3d> pts;
    while (pos < text.size()) {
        const std::size_t nl = text.find('\n', pos);
        Vector3d p;
        const char* cur = text.data() + pos;
        const char* const stop = text.data() + nl;
        for (int a = 0; a < 3; ++a) {
            const auto r = std::from_chars(cur, stop, p[a]);
            EXPECT_EQ(r.ec, std::errc());
            cur = r.ptr + (a < 2 ? 1 : 0);
        }
        pts.push_back(p);
        pos = nl + 1;
    }
    return pts;
}

std::vector<std::string> split(const std::string& line, char sep) {
    std::vector<std::string> f;
    std::size_t start = 0;
    while (true) {
        const std::size_t p = line.find(sep, start);
        if (p == std::string::npos) {
            f.push_back(line.substr(start));
            return f;
        }
        f.push_back(line.substr(start, p - start));
        start = p + 1;
    }
}

// Rows of the ground-truth CSV (the defect ids used here need no quoting).
std::vector<std::vector<std::string>> read_csv_rows(const fs::path& p) {
    const std::string text = read_file(p);
    std::vector<std::vector<std::string>> rows;
    EXPECT_FALSE(text.empty());
    if (text.empty()) {
        return rows;
    }
    EXPECT_EQ(text.back(), '\n');
    std::size_t start = 0;
    while (start < text.size()) {
        const std::size_t nl = text.find('\n', start);
        rows.push_back(split(text.substr(start, nl - start), ','));
        start = nl + 1;
    }
    return rows;
}

double to_double(const std::string& s) {
    double v = 0.0;
    const auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    EXPECT_TRUE(r.ec == std::errc() && r.ptr == s.data() + s.size()) << s;
    return v;
}

bool has(const std::string& text, const std::string& pattern) {
    return std::regex_search(text, std::regex(pattern));
}

bool has_non_finite_token(const std::string& text) {
    return std::regex_search(
        text, std::regex("(^|[^A-Za-z_])(nan|inf|infinity)([^A-Za-z_]|$)",
                         std::regex::icase));
}

DefectSpec bump_defect() {
    DefectSpec d;
    d.id = "bump";
    d.centre_face = 3;
    d.centre_barycentric = Barycentric{0.25, 0.25, 0.5};
    d.profile = DefectProfile::GAUSSIAN;
    d.amplitude_mm = 0.5;
    d.support_radius_mm = 5.0;
    d.sigma_mm = 2.0;
    d.coplanarity_angle_tolerance_rad = 1e-6;
    d.coplanarity_distance_tolerance_mm = 1e-9;
    return d;
}

DefectSpec pocket_defect() {
    DefectSpec d = bump_defect();
    d.id = "pocket";
    d.centre_face = 2;
    d.centre_barycentric = Barycentric{0.25, 0.5, 0.25};
    d.profile = DefectProfile::FLAT_POCKET;
    d.amplitude_mm = -0.3;
    d.sigma_mm = 0.0;
    return d;
}

RigidTransform make_transform(const Eigen::Matrix3d& R, const Vector3d& t) {
    RigidTransform T;
    const auto st =
        RigidTransform::from_rotation_translation(R, t, kC * kEps, T);
    if (!st.is_ok()) {
        throw std::logic_error(st.message());
    }
    return T;
}

// Ideal scan: explicit transform, no defects, no imperfections.
SimulateScanConfig ideal_config(const fs::path& out_dir, std::size_t samples) {
    SimulateScanConfig c;
    c.cad_path = fixture_path();
    c.cad_unit = LengthUnit::Millimetre;
    c.cad_unit_label = "mm";
    c.out_dir = out_dir.string();
    c.sample_count = samples;
    c.seed = 20240611;
    c.rotation_tolerance = kC * kEps;
    c.transform_mode = TransformMode::EXPLICIT;
    c.explicit_T_scan_to_cad = make_transform(
        Eigen::AngleAxisd(0.5, Vector3d(1.0, 2.0, 3.0).normalized())
            .toRotationMatrix(),
        Vector3d(12.0, -8.0, 5.0));
    return c;
}

// Sampled transform, two defects, view-direction visibility, noise, outliers.
SimulateScanConfig imperfect_config(const fs::path& out_dir) {
    SimulateScanConfig c = ideal_config(out_dir, kImperfectSamples);
    c.transform_mode = TransformMode::SAMPLED;
    c.sampling.seed = 99;
    c.sampling.theta_max_rad = 0.4;
    c.sampling.t_max_mm = 5.0;
    c.sampling.max_rotation_attempts = 10000;
    c.defects = {bump_defect(), pocket_defect()};
    auto& v = c.imperfections.visibility;
    v.mode = VisibilityMode::VIEW_DIRECTION;
    v.view_direction_scan = Vector3d(0.0, 0.0, -1.0);
    v.grazing_tolerance = 0.1;
    c.imperfections.noise_sigma_mm = kNoiseSigmaMm;
    c.imperfections.noise_seed = 5;
    c.imperfections.outlier_fraction = kOutlierFraction;
    c.imperfections.outlier_seed = 6;
    return c;
}

class SimulateScanTest : public ::testing::Test {
protected:
    void SetUp() override {
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        dir_ = fs::temp_directory_path() /
               (std::string("scan_to_cad_simulate_scan_") + info->name() + "_" +
                std::to_string(::getpid()));
        fs::remove_all(dir_);
        fs::create_directories(dir_);
    }
    void TearDown() override {
        // Restore permissions a test may have removed, then delete only the
        // directory this test created.
        std::error_code ec;
        for (const auto& e : fs::recursive_directory_iterator(
                 dir_, fs::directory_options::skip_permission_denied, ec)) {
            if (e.is_directory(ec) && !e.is_symlink(ec)) {
                fs::permissions(e.path(), fs::perms::owner_all,
                                fs::perm_options::add, ec);
            }
        }
        fs::remove_all(dir_, ec);
    }
    fs::path out(const std::string& name = "out") const { return dir_ / name; }
    fs::path dir_;
};

// ---------------------------------------------------------------------------
// Successful runs
// ---------------------------------------------------------------------------

TEST_F(SimulateScanTest, ImperfectSampledRunWritesConsistentArtifacts) {
    const SimulateScanConfig cfg = imperfect_config(out());
    SimulateScanResult r;
    const auto st = run_simulate_scan(cfg, r);
    ASSERT_TRUE(st.is_ok()) << st.message();
    EXPECT_EQ(r.error_kind, SimulateErrorKind::NONE);
    EXPECT_TRUE(r.incomplete_paths.empty());

    ASSERT_TRUE(fs::is_regular_file(out() / "scan.ply"));
    ASSERT_TRUE(fs::is_regular_file(out() / "simulation" / "ground_truth.csv"));
    ASSERT_TRUE(fs::is_regular_file(out() / "simulation" / "simulation_manifest.json"));
    EXPECT_TRUE(fs::equivalent(r.scan_path, out() / "scan.ply"));
    EXPECT_TRUE(fs::equivalent(r.ground_truth_path,
                               out() / "simulation" / "ground_truth.csv"));
    EXPECT_TRUE(fs::equivalent(r.manifest_path,
                               out() / "simulation" / "simulation_manifest.json"));

    // Accounting (SPEC §10.1 step 4, §11.4).
    const auto& z = r.realization;
    EXPECT_EQ(z.sample_count, kImperfectSamples);
    EXPECT_EQ(z.visible_count + z.removed_by_visibility, z.sample_count);
    EXPECT_GT(z.removed_by_visibility, 0u);
    EXPECT_GT(z.visible_count, 0u);
    EXPECT_EQ(z.outlier_count,
              static_cast<std::size_t>(std::floor(
                  kOutlierFraction * static_cast<double>(z.visible_count) /
                      (1.0 - kOutlierFraction) +
                  0.5)));
    EXPECT_EQ(r.scan_point_count, z.visible_count + z.outlier_count);

    // The reported transform is the one sample_rigid_transform() yields for
    // the configured transform stream.
    scan_to_cad::TransformSamplingConfig sc = cfg.sampling;
    sc.rotation_tolerance = cfg.rotation_tolerance;
    SampledTransform expected;
    ASSERT_TRUE(scan_to_cad::sample_rigid_transform(sc, expected).is_ok());
    EXPECT_TRUE(r.T_scan_to_cad_true.homogeneous() ==
                expected.T_scan_to_cad_true.homogeneous());
    EXPECT_EQ(r.rotation_attempts, expected.rotation_attempts);

    // PLY: declared count, row count and finiteness agree with the result.
    std::size_t declared = 0;
    const auto pts = read_ply_points(read_file(r.scan_path), declared);
    EXPECT_EQ(declared, r.scan_point_count);
    ASSERT_EQ(pts.size(), r.scan_point_count);
    for (const Vector3d& p : pts) {
        ASSERT_TRUE(p.allFinite());
    }

    // CSV: one row per scan point in scan order; inliers first, then
    // outliers with empty ground-truth fields.
    const auto rows = read_csv_rows(r.ground_truth_path);
    ASSERT_EQ(rows.size(), r.scan_point_count + 1);
    for (std::size_t i = 0; i < r.scan_point_count; ++i) {
        const auto& row = rows[i + 1];
        ASSERT_EQ(row.size(), 8u) << "row " << i;
        EXPECT_EQ(row[0], std::to_string(i));
        if (i < z.visible_count) {
            EXPECT_EQ(row[1], "INLIER");
        } else {
            EXPECT_EQ(row[1], "OUTLIER");
            for (std::size_t c = 2; c < 8; ++c) {
                EXPECT_TRUE(row[c].empty()) << "row " << i << " col " << c;
            }
        }
    }

    // Outliers lie in the tight bounding box of the noisy inliers, in the
    // scan frame (SPEC §10.1 step 6).
    Vector3d lo = pts[0];
    Vector3d hi = pts[0];
    for (std::size_t i = 0; i < z.visible_count; ++i) {
        lo = lo.cwiseMin(pts[i]);
        hi = hi.cwiseMax(pts[i]);
    }
    const double bound = kC * kEps * kSMm;
    for (std::size_t i = z.visible_count; i < pts.size(); ++i) {
        for (int a = 0; a < 3; ++a) {
            EXPECT_GE(pts[i][a], lo[a] - bound);
            EXPECT_LE(pts[i][a], hi[a] + bound);
        }
    }
}

TEST_F(SimulateScanTest, GroundTruthRowsMatchMeshScanAndDefects) {
    const SimulateScanConfig cfg = imperfect_config(out());
    SimulateScanResult r;
    ASSERT_TRUE(run_simulate_scan(cfg, r).is_ok());

    TriangleMesh mesh;
    ASSERT_TRUE(scan_to_cad::load_stl(fixture_path(), LengthUnit::Millimetre, mesh)
                    .is_ok());
    std::size_t declared = 0;
    const auto pts = read_ply_points(read_file(r.scan_path), declared);
    const auto rows = read_csv_rows(r.ground_truth_path);
    ASSERT_EQ(rows.size(), pts.size() + 1);
    ASSERT_EQ(rows[0],
              (std::vector<std::string>{
                  "index", "gt_role", "gt_cad_face", "gt_cad_barycentric_u",
                  "gt_cad_barycentric_v", "gt_cad_barycentric_w",
                  "gt_defect_displacement_mm", "gt_defect_id"}));

    const double noise_bound = 8.0 * kNoiseSigmaMm * std::sqrt(3.0);
    const double sum_bound = kC * kEps;
    double worst = 0.0;
    std::size_t bump_rows = 0;
    std::size_t pocket_rows = 0;
    for (std::size_t i = 0; i < r.realization.visible_count; ++i) {
        const auto& row = rows[i + 1];
        const std::size_t face = std::stoull(row[2]);
        ASSERT_LT(face, mesh.triangle_count());
        const double u = to_double(row[3]);
        const double v = to_double(row[4]);
        const double w = to_double(row[5]);
        const double disp = to_double(row[6]);
        EXPECT_LE(std::abs(u + v + w - 1.0), sum_bound) << "row " << i;

        const auto& tri = mesh.triangle(face);
        const Vector3d& v0 = mesh.vertex_mm(static_cast<std::size_t>(tri[0]));
        const Vector3d& v1 = mesh.vertex_mm(static_cast<std::size_t>(tri[1]));
        const Vector3d& v2 = mesh.vertex_mm(static_cast<std::size_t>(tri[2]));
        const Vector3d nominal = w * v0 + u * v1 + v * v2;
        const Vector3d normal = (v1 - v0).cross(v2 - v0).normalized();
        const Vector3d expected_cad = nominal + disp * normal;
        const Vector3d diff = r.T_scan_to_cad_true.apply(pts[i]) - expected_cad;
        worst = std::max(worst, diff.norm());
        EXPECT_LE(diff.norm(), noise_bound) << "row " << i << " face " << face;

        // Defect labelling: an id is present exactly where the displacement
        // is non-zero, and only on the top-face patch.
        const std::string& id = row[7];
        EXPECT_EQ(id.empty(), disp == 0.0) << "row " << i;
        if (id == "bump") {
            ++bump_rows;
            EXPECT_TRUE(face == 2 || face == 3);
            EXPECT_GT(disp, 0.0);
            EXPECT_LE(disp, 0.5 + kC * kEps);
        } else if (id == "pocket") {
            ++pocket_rows;
            EXPECT_TRUE(face == 2 || face == 3);
            EXPECT_NEAR(disp, -0.3, kC * kEps);
        } else {
            EXPECT_TRUE(id.empty()) << "unexpected id '" << id << "'";
        }
    }
    EXPECT_GT(bump_rows, 0u);
    EXPECT_GT(pocket_rows, 0u);
    std::cout << "[residual] max |T_scan_to_cad(scan) - (nominal + d n)| = " << worst
              << " mm, noise bound " << noise_bound << " mm\n";
}

TEST_F(SimulateScanTest, NoiseFreeScanRecoversNominalSurfaceWithinBound) {
    const SimulateScanConfig cfg = ideal_config(out(), 800);
    SimulateScanResult r;
    ASSERT_TRUE(run_simulate_scan(cfg, r).is_ok());
    EXPECT_TRUE(r.T_scan_to_cad_true.homogeneous() ==
                cfg.explicit_T_scan_to_cad.homogeneous());
    EXPECT_EQ(r.rotation_attempts, 0u);
    EXPECT_EQ(r.scan_point_count, 800u);
    EXPECT_EQ(r.realization.visible_count, 800u);
    EXPECT_EQ(r.realization.outlier_count, 0u);

    TriangleMesh mesh;
    ASSERT_TRUE(scan_to_cad::load_stl(fixture_path(), LengthUnit::Millimetre, mesh)
                    .is_ok());
    std::size_t declared = 0;
    const auto pts = read_ply_points(read_file(r.scan_path), declared);
    const auto rows = read_csv_rows(r.ground_truth_path);
    ASSERT_EQ(pts.size(), 800u);
    ASSERT_EQ(rows.size(), 801u);

    const double bound = kC * kEps * kSMm;  // 2.2e-12 mm
    double worst = 0.0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const auto& row = rows[i + 1];
        EXPECT_EQ(row[1], "INLIER");
        EXPECT_EQ(to_double(row[6]), 0.0);
        EXPECT_TRUE(row[7].empty());
        const auto& tri = mesh.triangle(std::stoull(row[2]));
        const Vector3d nominal =
            to_double(row[5]) * mesh.vertex_mm(static_cast<std::size_t>(tri[0])) +
            to_double(row[3]) * mesh.vertex_mm(static_cast<std::size_t>(tri[1])) +
            to_double(row[4]) * mesh.vertex_mm(static_cast<std::size_t>(tri[2]));
        const Vector3d diff = cfg.explicit_T_scan_to_cad.apply(pts[i]) - nominal;
        worst = std::max(worst, diff.cwiseAbs().maxCoeff());
    }
    std::cout << "[residual] max |T_scan_to_cad(scan) - nominal| = " << worst
              << " mm, bound " << bound << " mm\n";
    RecordProperty("max_recovery_residual_mm", std::to_string(worst));
    EXPECT_LE(worst, bound);

    // Explicit mode: transform provenance and inactive streams are null.
    const std::string manifest = read_file(r.manifest_path);
    EXPECT_TRUE(has(manifest, "\"source\"\\s*:\\s*\"EXPLICIT\""));
    EXPECT_TRUE(has(manifest, "\"transform_seed\"\\s*:\\s*null"));
    EXPECT_TRUE(has(manifest, "\"noise_seed\"\\s*:\\s*null"));
    EXPECT_TRUE(has(manifest, "\"outlier_seed\"\\s*:\\s*null"));
    EXPECT_TRUE(has(manifest, "\"theta_max_rad\"\\s*:\\s*null"));
    EXPECT_TRUE(has(manifest, "\"mode\"\\s*:\\s*\"DISABLED\""));
    EXPECT_TRUE(has(manifest, "\"active_streams\"\\s*:\\s*\\[\\s*\"sampling\"\\s*\\]"));
    EXPECT_FALSE(has_non_finite_token(manifest));
}

TEST_F(SimulateScanTest, ManifestRecordsConfigurationWithoutPathsOrNonFiniteValues) {
    const SimulateScanConfig cfg = imperfect_config(out());
    SimulateScanResult r;
    ASSERT_TRUE(run_simulate_scan(cfg, r).is_ok());
    const std::string m = read_file(r.manifest_path);

    EXPECT_TRUE(has(m, "\"schema_version\"\\s*:\\s*1\\b"));
    EXPECT_TRUE(has(m, "\"engine\"\\s*:\\s*\"std::mt19937_64\""));
    EXPECT_TRUE(has(m, "\"seed\"\\s*:\\s*20240611\\b"));
    EXPECT_TRUE(has(m, "\"transform_seed\"\\s*:\\s*99\\b"));
    EXPECT_TRUE(has(m, "\"noise_seed\"\\s*:\\s*5\\b"));
    EXPECT_TRUE(has(m, "\"outlier_seed\"\\s*:\\s*6\\b"));
    EXPECT_TRUE(has(m, "\"active_streams\"\\s*:\\s*\\[\\s*\"sampling\"\\s*,\\s*"
                       "\"transform\"\\s*,\\s*\"noise\"\\s*,\\s*\"outlier\"\\s*\\]"));
    EXPECT_TRUE(has(m, "\"source\"\\s*:\\s*\"SAMPLED\""));
    EXPECT_TRUE(has(m, "\"theta_max_rad\"\\s*:\\s*0\\.4"));
    EXPECT_TRUE(has(m, "\"max_rotation_attempts\"\\s*:\\s*10000\\b"));
    EXPECT_TRUE(has(m, "\"mode\"\\s*:\\s*\"VIEW_DIRECTION\""));
    EXPECT_TRUE(has(m, "\"profile\"\\s*:\\s*\"GAUSSIAN\""));
    EXPECT_TRUE(has(m, "\"profile\"\\s*:\\s*\"FLAT_POCKET\""));
    EXPECT_TRUE(has(m, "\"file_name\"\\s*:\\s*\"package_box_40x25x10\\.stl\""));
    EXPECT_TRUE(has(m, "\"sample_count\"\\s*:\\s*1500\\b"));
    EXPECT_TRUE(has(m, "\"point_count\"\\s*:\\s*" +
                            std::to_string(r.scan_point_count) + "\\b"));

    // No absolute paths (the manifest is location independent) and no
    // non-finite tokens (SPEC §17).
    EXPECT_EQ(m.find(out().string()), std::string::npos);
    EXPECT_EQ(m.find(SCAN_TO_CAD_FIXTURE_DIR), std::string::npos);
    EXPECT_FALSE(has_non_finite_token(m));
}

TEST_F(SimulateScanTest, IdenticalConfigurationGivesByteIdenticalArtifacts) {
    SimulateScanResult a;
    SimulateScanResult b;
    ASSERT_TRUE(run_simulate_scan(imperfect_config(out("run_a")), a).is_ok());
    ASSERT_TRUE(run_simulate_scan(imperfect_config(out("run_b")), b).is_ok());
    EXPECT_EQ(a.scan_point_count, b.scan_point_count);
    EXPECT_FALSE(read_file(a.scan_path).empty());
    EXPECT_EQ(read_file(a.scan_path), read_file(b.scan_path));
    EXPECT_FALSE(read_file(a.ground_truth_path).empty());
    EXPECT_EQ(read_file(a.ground_truth_path), read_file(b.ground_truth_path));
    EXPECT_FALSE(read_file(a.manifest_path).empty());
    EXPECT_EQ(read_file(a.manifest_path), read_file(b.manifest_path));
}

// ---------------------------------------------------------------------------
// Refusals: nothing is replaced and nothing is created
// ---------------------------------------------------------------------------

struct Refusal {
    const char* name;
    // Prepares the pre-existing state below `base`; may override the config.
    std::function<void(const fs::path& base, SimulateScanConfig& cfg)> setup;
};

TEST_F(SimulateScanTest, ExistingOrUnsafeOutputsAreRefusedAndLeftUntouched) {
    const std::vector<Refusal> refusals = {
        {"scan_file",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out");
             write_file(b / "out" / "scan.ply", "keep-scan");
         }},
        {"csv_file",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out" / "simulation");
             write_file(b / "out" / "simulation" / "ground_truth.csv", "keep-csv");
         }},
        {"manifest_file",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out" / "simulation");
             write_file(b / "out" / "simulation" / "simulation_manifest.json",
                        "keep-manifest");
         }},
        {"scan_dangling_symlink",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out");
             fs::create_symlink(b / "nowhere", b / "out" / "scan.ply");
         }},
        {"scan_live_symlink",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out");
             write_file(b / "target.txt", "keep-target");
             fs::create_symlink(b / "target.txt", b / "out" / "scan.ply");
         }},
        {"csv_dangling_symlink",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out" / "simulation");
             fs::create_symlink(b / "nowhere",
                                b / "out" / "simulation" / "ground_truth.csv");
         }},
        {"simulation_symlink",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "elsewhere");
             write_file(b / "elsewhere" / "keep.txt", "keep-elsewhere");
             fs::create_directories(b / "out");
             fs::create_directory_symlink(b / "elsewhere", b / "out" / "simulation");
         }},
        {"scan_is_directory",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out" / "scan.ply");
         }},
        {"simulation_is_file",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b / "out");
             write_file(b / "out" / "simulation", "keep-file");
         }},
        {"out_dir_is_file",
         [](const fs::path& b, SimulateScanConfig&) {
             fs::create_directories(b);
             write_file(b / "out", "keep-file");
         }},
        {"output_is_cad_file",
         [](const fs::path& b, SimulateScanConfig& cfg) {
             fs::create_directories(b / "out");
             fs::copy_file(fixture_path(), b / "out" / "scan.ply");
             cfg.cad_path = (b / "out" / "scan.ply").string();
         }},
        {"empty_out_dir",
         [](const fs::path& b, SimulateScanConfig& cfg) {
             fs::create_directories(b);
             cfg.out_dir.clear();
         }},
    };
    for (const Refusal& c : refusals) {
        const fs::path base = dir_ / c.name;
        fs::create_directories(base);
        SimulateScanConfig cfg = ideal_config(base / "out", 50);
        c.setup(base, cfg);
        const Snapshot before = snapshot(dir_);
        SimulateScanResult r;
        const auto st = run_simulate_scan(cfg, r);
        EXPECT_FALSE(st.is_ok()) << c.name;
        EXPECT_FALSE(st.message().empty()) << c.name;
        EXPECT_EQ(r.error_kind, SimulateErrorKind::INPUT_OR_CONFIG) << c.name;
        EXPECT_TRUE(r.incomplete_paths.empty()) << c.name;
        EXPECT_TRUE(snapshot(dir_) == before) << c.name;
    }
}

// ---------------------------------------------------------------------------
// Failures after validation: no artifacts remain, pre-existing files stay
// ---------------------------------------------------------------------------

TEST_F(SimulateScanTest, FailuresBeforePublishingLeaveNoTrace) {
    struct Failure {
        const char* name;
        std::function<void(SimulateScanConfig&)> mutate;
    };
    const std::vector<Failure> failures = {
        {"missing_cad",
         [this](SimulateScanConfig& c) { c.cad_path = (dir_ / "missing.stl").string(); }},
        {"defect_face_out_of_range",
         [](SimulateScanConfig& c) {
             DefectSpec d = bump_defect();
             d.centre_face = 9999;
             c.defects = {d};
         }},
        {"no_retained_sample",
         [](SimulateScanConfig& c) {
             // Cone apex 1 m above the part, axis pointing away from it.
             auto& v = c.imperfections.visibility;
             v.mode = VisibilityMode::CONE;
             v.cone_apex_mm = Vector3d(0.0, 0.0, 1000.0);
             v.cone_axis_scan = Vector3d(0.0, 0.0, 1.0);
             v.cone_half_angle_rad = 0.1;
             v.grazing_tolerance = 0.1;
         }},
    };
    for (const bool existing_out_dir : {false, true}) {
        for (const Failure& f : failures) {
            const fs::path base =
                dir_ / (std::string(f.name) + (existing_out_dir ? "_existing" : "_new"));
            fs::create_directories(base);
            if (existing_out_dir) {
                fs::create_directories(base / "out");
                write_file(base / "out" / "keep.txt", "keep");
            }
            SimulateScanConfig cfg = ideal_config(base / "out", 100);
            f.mutate(cfg);
            const Snapshot before = snapshot(dir_);
            SimulateScanResult r;
            const auto st = run_simulate_scan(cfg, r);
            EXPECT_FALSE(st.is_ok()) << f.name;
            EXPECT_FALSE(st.message().empty()) << f.name;
            EXPECT_NE(r.error_kind, SimulateErrorKind::NONE) << f.name;
            EXPECT_TRUE(r.incomplete_paths.empty()) << f.name;
            EXPECT_TRUE(snapshot(dir_) == before)
                << f.name << (existing_out_dir ? " (existing out_dir)" : " (new out_dir)");
        }
    }
}

TEST_F(SimulateScanTest, WriteFailureRemovesOnlyWhatThisRunCreated) {
    if (::geteuid() == 0) {
        GTEST_SKIP() << "directory permissions do not restrict the superuser";
    }
    // The scan can be written; the simulation directory is not writable, so
    // the ground-truth CSV cannot be created and the scan must be removed.
    fs::create_directories(out() / "simulation");
    write_file(out() / "keep.txt", "keep-out");
    write_file(out() / "simulation" / "keep.txt", "keep-simulation");
    fs::permissions(out() / "simulation",
                    fs::perms::owner_read | fs::perms::owner_exec,
                    fs::perm_options::replace);
    const Snapshot before = snapshot(dir_);

    SimulateScanResult r;
    const auto st = run_simulate_scan(ideal_config(out(), 50), r);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(r.error_kind, SimulateErrorKind::INTERNAL);
    EXPECT_TRUE(r.incomplete_paths.empty());
    EXPECT_TRUE(snapshot(dir_) == before);
    EXPECT_FALSE(fs::exists(out() / "scan.ply"));
}

// Regression: the scan PLY is published without replacement. An entry that
// exists at the target when publication starts (as when it appears after the
// path check) must survive unchanged and no staging entry may remain. The
// state is constructed directly, so the test has no timing dependence.
TEST_F(SimulateScanTest, PlyPublicationNeverReplacesAnExistingEntry) {
    using scan_to_cad::PointCloud;
    using scan_to_cad::publish_ply_no_replace;
    PointCloud cloud;
    ASSERT_TRUE(PointCloud::from_points({Eigen::Vector3d(0.0, 0.0, 0.0),
                                         Eigen::Vector3d(1.0, 2.0, 3.0),
                                         Eigen::Vector3d(-4.0, 5.5, 6.25)},
                                        cloud)
                    .is_ok());
    fs::create_directories(out());

    // An existing regular file is refused and keeps its content.
    const fs::path target = out() / "scan.ply";
    write_file(target, "created-by-another-process");
    const Snapshot with_file = snapshot(dir_);
    std::vector<std::string> leftovers;
    EXPECT_FALSE(publish_ply_no_replace(target.string(), cloud, leftovers).is_ok());
    EXPECT_TRUE(leftovers.empty());
    EXPECT_TRUE(snapshot(dir_) == with_file);

    // A dangling symbolic link is also an existing entry and is refused.
    const fs::path link = out() / "linked.ply";
    fs::create_symlink(dir_ / "no_such_target", link);
    const Snapshot with_link = snapshot(dir_);
    EXPECT_FALSE(publish_ply_no_replace(link.string(), cloud, leftovers).is_ok());
    EXPECT_TRUE(leftovers.empty());
    EXPECT_TRUE(fs::is_symlink(link));
    EXPECT_FALSE(fs::exists(dir_ / "no_such_target"));
    EXPECT_TRUE(snapshot(dir_) == with_link);

    // An absent target is created and leaves no staging entry behind.
    const fs::path fresh = out() / "fresh.ply";
    EXPECT_TRUE(publish_ply_no_replace(fresh.string(), cloud, leftovers).is_ok());
    EXPECT_TRUE(leftovers.empty());
    EXPECT_TRUE(fs::is_regular_file(fresh));
    std::size_t entries = 0;
    for (const auto& e : fs::directory_iterator(out())) {
        (void)e;
        ++entries;
    }
    EXPECT_EQ(entries, 3u);  // scan.ply, linked.ply, fresh.ply
}

// ---------------------------------------------------------------------------
// The command
// ---------------------------------------------------------------------------

TEST_F(SimulateScanTest, CommandWritesArtifactsAndRefusesASecondRun) {
    const std::string out_dir = out("cmd").string();
    const std::vector<std::string> args = {
        "--cad", fixture_path(),
        "--unit", "mm",
        "--out-dir", out_dir,
        "--samples", "300",
        "--seed", "7",
        "--rotation-tolerance", "2.2e-14",
        "--noise-sigma-mm", "0",
        "--outlier-fraction", "0",
        "--transform-mode", "explicit",
        "--transform", "0,-1,0,5,1,0,0,-2,0,0,1,3,0,0,0,1",
        "--visibility", "off",
        "--defect", "bump,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2"};
    auto run = [](const std::vector<std::string>& a, std::string& so,
                  std::string& se) {
        std::vector<std::string> storage = {"scan-to-cad-metrology", "simulate"};
        storage.insert(storage.end(), a.begin(), a.end());
        std::vector<char*> argv;
        for (std::string& s : storage) {
            argv.push_back(s.data());
        }
        argv.push_back(nullptr);
        int code = 0;
        {
            StreamRedirect redirect;
            code = scan_to_cad::run_simulate_command(
                static_cast<int>(storage.size()), argv.data());
            so = redirect.out();
            se = redirect.err();
        }
        return code;
    };

    std::string so;
    std::string se;
    ASSERT_EQ(run(args, so, se), scan_to_cad::cli_exit::kPass) << se;
    EXPECT_NE(so.find("scan_point_count"), std::string::npos);
    EXPECT_NE(so.find("removed_by_visibility"), std::string::npos);
    EXPECT_NE(so.find("outlier_count"), std::string::npos);
    ASSERT_TRUE(fs::is_regular_file(out("cmd") / "scan.ply"));
    ASSERT_TRUE(fs::is_regular_file(out("cmd") / "simulation" / "ground_truth.csv"));
    ASSERT_TRUE(fs::is_regular_file(out("cmd") / "simulation" / "simulation_manifest.json"));

    // 300 samples, no visibility removal and no outliers: one row each.
    std::size_t declared = 0;
    const auto pts = read_ply_points(read_file(out("cmd") / "scan.ply"), declared);
    EXPECT_EQ(declared, 300u);
    EXPECT_EQ(pts.size(), 300u);
    EXPECT_EQ(read_csv_rows(out("cmd") / "simulation" / "ground_truth.csv").size(), 301u);

    // A second run into the same directory is an input error and replaces
    // nothing.
    const Snapshot before = snapshot(dir_);
    EXPECT_EQ(run(args, so, se), scan_to_cad::cli_exit::kInputOrConfigError);
    EXPECT_FALSE(se.empty());
    EXPECT_TRUE(snapshot(dir_) == before);
}

}  // namespace
