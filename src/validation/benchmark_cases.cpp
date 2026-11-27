#include "validation/benchmark_cases.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>

#include <Eigen/Geometry>

#include "cad/mesh_geometry.hpp"
#include "cad/surface_sampling.hpp"
#include "core/rng.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "sim/transform_sampling.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation {

using Eigen::Vector3d;
using registration::LocalRefinementMethod;

const char* protocol_name(BenchmarkProtocol p) {
    return p == BenchmarkProtocol::LocalOptimizer ? "A_local" : "B_pipeline";
}
const char* split_name(BenchmarkSplit s) {
    switch (s) {
        case BenchmarkSplit::Smoke: return "smoke";
        case BenchmarkSplit::Development: return "development";
    }
    return "unknown";
}
const char* fixture_name(BenchmarkFixture f) {
    return f == BenchmarkFixture::LPrism ? "l_prism" : "box";
}
const char* view_kind_name(ViewKind v) {
    switch (v) {
        case ViewKind::Disabled: return "DISABLED";
        case ViewKind::CadOblique: return "CAD_OBLIQUE";
        case ViewKind::SupportFaceRemoved: return "SUPPORT_FACE_REMOVED";
    }
    return "unknown";
}
const char* fixture_file_name(BenchmarkFixture f) {
    return f == BenchmarkFixture::LPrism ? "l_prism_40x25x10.stl" : "package_box_40x25x10.stl";
}

CaseSeeds derive_case_seeds(BenchmarkSplit split, std::uint32_t replicate) {
    const std::uint64_t base = split == BenchmarkSplit::Smoke ? 90000 : 10000;
    const std::uint64_t b = base + 1000ull * replicate;
    CaseSeeds s;
    s.cad = b + 1;
    s.scan = b + 2;
    s.noise = b + 3;
    s.outlier = b + 4;
    s.pose = b + 5;
    s.init = b + 6;
    s.ransac = static_cast<std::uint32_t>(b + 7);
    return s;
}

namespace {

constexpr double kPi = 3.14159265358979323846;

// Imperfection levels of one case (the case-independent part of a condition).
struct Levels {
    std::size_t n;
    double sigma;
    double outliers;
    ViewKind view;
};

struct Condition {
    const char* id;
    Levels levels;
};

// Controlled initial perturbation of Protocol A (rotation about the CAD
// centroid in degrees, centroid translation in mm).
constexpr double kInitRotationDeg = 10.0;
constexpr double kInitTranslationMm = 6.0;

constexpr Condition kNominal = {"nominal", {6000, 0.0, 0.0, ViewKind::Disabled}};
constexpr Condition kOutliers5 = {"outl_0p05", {6000, 0.0, 0.05, ViewKind::Disabled}};

// Operating-boundary screening cells (all Protocol B, frozen method). The three
// combined conditions are defined explicitly and screened as combinations.
constexpr Condition kBoundaryCells[] = {
    {"noise_0p005", {6000, 0.005, 0.0, ViewKind::Disabled}},
    {"noise_0p03", {6000, 0.03, 0.0, ViewKind::Disabled}},
    {"noise_0p1", {6000, 0.1, 0.0, ViewKind::Disabled}},
    {"outl_0p01", {6000, 0.0, 0.01, ViewKind::Disabled}},
    {"outl_0p02", {6000, 0.0, 0.02, ViewKind::Disabled}},
    {"outl_0p05", {6000, 0.0, 0.05, ViewKind::Disabled}},
    {"outl_0p15", {6000, 0.0, 0.15, ViewKind::Disabled}},
    {"cov_support_face", {6000, 0.0, 0.0, ViewKind::SupportFaceRemoved}},
    {"cov_single_view", {6000, 0.0, 0.0, ViewKind::CadOblique}},
    {"n_1500", {1500, 0.0, 0.0, ViewKind::Disabled}},
    {"n_24000", {24000, 0.0, 0.0, ViewKind::Disabled}},
    {"comb_intended", {6000, 0.03, 0.01, ViewKind::SupportFaceRemoved}},
    {"comb_boundary", {6000, 0.1, 0.02, ViewKind::SupportFaceRemoved}},
    {"comb_severe", {6000, 0.1, 0.05, ViewKind::CadOblique}}};

std::size_t add_case(BenchmarkPlan& plan, BenchmarkProtocol protocol, BenchmarkSplit split,
                     BenchmarkFixture fixture, const char* condition_id, const Levels& l,
                     std::uint32_t replicate) {
    CaseSpec s;
    s.protocol = protocol;
    s.split = split;
    s.fixture = fixture;
    s.condition_id = condition_id;
    s.replicate = replicate;
    s.nominal_count = l.n;
    s.noise_sigma_mm = l.sigma;
    s.outlier_fraction = l.outliers;
    s.view = l.view;
    if (protocol == BenchmarkProtocol::LocalOptimizer) {
        s.init_level = "controlled";
        s.init_rotation_rad = kInitRotationDeg * kPi / 180.0;
        s.init_centroid_translation_mm = kInitTranslationMm;
    }
    s.seeds = derive_case_seeds(split, replicate);
    char buf[32];
    std::snprintf(buf, sizeof buf, "_r%02u", replicate);
    s.case_id = std::string(protocol == BenchmarkProtocol::LocalOptimizer ? "A" : "B") + "_" +
                split_name(split) + "_" + fixture_name(fixture) + "_" + condition_id + buf;
    plan.cases.push_back(std::move(s));
    return plan.cases.size() - 1;
}

constexpr LocalRefinementMethod kFrozenMethod = LocalRefinementMethod::EigenTrimmedPointToPoint;
constexpr LocalRefinementMethod kAllMethods[] = {
    LocalRefinementMethod::EigenPointToPoint, LocalRefinementMethod::Open3dPointToPoint,
    LocalRefinementMethod::Open3dPointToPlane, LocalRefinementMethod::EigenTrimmedPointToPoint};
constexpr LocalRefinementMethod kOtherMethods[] = {LocalRefinementMethod::EigenPointToPoint,
                                                   LocalRefinementMethod::Open3dPointToPoint,
                                                   LocalRefinementMethod::Open3dPointToPlane};
constexpr BenchmarkFixture kFixtures[] = {BenchmarkFixture::LPrism, BenchmarkFixture::Box};

void add_run(BenchmarkPlan& plan, std::size_t ci, LocalRefinementMethod m) {
    RunSpec r;
    r.case_index = ci;
    r.coarse_config = plan.cases[ci].protocol == BenchmarkProtocol::LocalOptimizer ? '-' : 'A';
    r.method = m;
    plan.runs.push_back(r);
}

}  // namespace

// Development replicates 5 to 9 only: replicates 0 to 4 are the cases on
// which the registration configuration was selected.
BenchmarkPlan make_benchmark_plan(BenchmarkSet set) {
    BenchmarkPlan plan;
    const BenchmarkProtocol B = BenchmarkProtocol::AutomaticPipeline;
    const BenchmarkProtocol A = BenchmarkProtocol::LocalOptimizer;
    switch (set) {
        case BenchmarkSet::Smoke:
            {
                const std::size_t ci = add_case(plan, A, BenchmarkSplit::Smoke,
                                                BenchmarkFixture::LPrism, kNominal.id,
                                                kNominal.levels, 0);
                for (LocalRefinementMethod m : kAllMethods) add_run(plan, ci, m);
            }
            for (BenchmarkFixture fx : kFixtures) {
                add_run(plan, add_case(plan, B, BenchmarkSplit::Smoke, fx, kNominal.id,
                                       kNominal.levels, 0), kFrozenMethod);
            }
            break;
        case BenchmarkSet::Nominal:
            for (BenchmarkFixture fx : kFixtures) {
                for (std::uint32_t r = 5; r < 10; ++r) {
                    add_run(plan, add_case(plan, B, BenchmarkSplit::Development, fx, kNominal.id,
                                           kNominal.levels, r), kFrozenMethod);
                }
            }
            break;
        case BenchmarkSet::Comparative:
            // Automatic pipeline: the three other methods on the first two
            // nominal cases of each fixture (the frozen method is the Nominal
            // run of the same case).
            for (BenchmarkFixture fx : kFixtures) {
                for (std::uint32_t r = 5; r < 7; ++r) {
                    const std::size_t ci = add_case(plan, B, BenchmarkSplit::Development, fx,
                                                    kNominal.id, kNominal.levels, r);
                    for (LocalRefinementMethod m : kOtherMethods) add_run(plan, ci, m);
                }
            }
            // Controlled local optimisation: all four methods, one identical
            // initial pose per case.
            for (const Condition* c : {&kNominal, &kOutliers5}) {
                for (BenchmarkFixture fx : kFixtures) {
                    for (std::uint32_t r = 5; r < 7; ++r) {
                        const std::size_t ci = add_case(plan, A, BenchmarkSplit::Development, fx,
                                                        c->id, c->levels, r);
                        for (LocalRefinementMethod m : kAllMethods) add_run(plan, ci, m);
                    }
                }
            }
            break;
        case BenchmarkSet::Boundary:
            for (const Condition& c : kBoundaryCells) {
                for (BenchmarkFixture fx : kFixtures) {
                    for (std::uint32_t r = 5; r < 8; ++r) {
                        add_run(plan, add_case(plan, B, BenchmarkSplit::Development, fx, c.id,
                                               c.levels, r), kFrozenMethod);
                    }
                }
            }
            break;
    }
    return plan;
}

Status check_plan(const BenchmarkPlan& plan) {
    std::set<std::string> ids;
    for (const CaseSpec& c : plan.cases) {
        if (c.case_id.empty() || !ids.insert(c.case_id).second) {
            return Status::error("duplicate or empty case id: " + c.case_id);
        }
        if (c.nominal_count == 0) return Status::error("zero sample count: " + c.case_id);
        if (!(c.pose_theta_max_rad > 0.0) || !(c.pose_t_max_mm >= 0.0)) {
            return Status::error("invalid pose range: " + c.case_id);
        }
    }
    std::set<std::string> keys;
    for (const RunSpec& r : plan.runs) {
        if (r.case_index >= plan.cases.size()) return Status::error("run with invalid case index");
        const CaseSpec& c = plan.cases[r.case_index];
        const bool a = c.protocol == BenchmarkProtocol::LocalOptimizer;
        if (a && r.coarse_config != '-') return Status::error("Protocol A run with a coarse config");
        if (!a && r.coarse_config != 'A') {
            return Status::error("Protocol B run without the frozen coarse configuration A");
        }
        const std::string key = c.case_id + "|" + std::string(1, r.coarse_config) + "|" +
                                registration::local_refinement_method_name(r.method);
        if (!keys.insert(key).second) return Status::error("duplicate run: " + key);
    }
    return Status::ok();
}

PlanCounts count_plan(const BenchmarkPlan& plan) {
    PlanCounts n;
    for (const CaseSpec& c : plan.cases) {
        (c.protocol == BenchmarkProtocol::LocalOptimizer ? n.cases_a : n.cases_b)++;
    }
    for (const RunSpec& r : plan.runs) {
        (plan.cases[r.case_index].protocol == BenchmarkProtocol::LocalOptimizer ? n.runs_a
                                                                                : n.runs_b)++;
    }
    return n;
}

BenchmarkPlan filter_plan(const BenchmarkPlan& plan, const std::string& substring) {
    if (substring.empty()) return plan;
    BenchmarkPlan out;
    std::map<std::size_t, std::size_t> remap;
    for (std::size_t i = 0; i < plan.cases.size(); ++i) {
        if (plan.cases[i].case_id.find(substring) != std::string::npos) {
            remap[i] = out.cases.size();
            out.cases.push_back(plan.cases[i]);
        }
    }
    for (RunSpec r : plan.runs) {
        const auto it = remap.find(r.case_index);
        if (it == remap.end()) continue;
        r.case_index = it->second;
        out.runs.push_back(r);
    }
    return out;
}

// ---------------------------------------------------------------------------

Status load_fixture(const std::string& cad_dir, BenchmarkFixture fixture, FixtureGeometry& out) {
    FixtureGeometry g;
    g.fixture = fixture;
    Status st = load_stl(cad_dir + "/" + fixture_file_name(fixture), LengthUnit::Millimetre,
                         g.mesh);
    if (!st.is_ok()) return st;
    st = total_area_mm2(g.mesh, g.surface_area_mm2);
    if (!st.is_ok()) return st;
    MeshBounds b;
    st = mesh_bounds(g.mesh, b);
    if (!st.is_ok()) return st;
    g.bbox_diagonal_mm = b.extent_mm.norm();
    st = verify_symmetry_candidates(g.mesh, kSymmetrySurfaceSamples, kSymmetryToleranceMm,
                                    g.symmetry);
    if (!st.is_ok()) return st;
    out = std::move(g);
    return Status::ok();
}

Status load_fixtures(const std::string& cad_dir, FixtureSet& out) {
    FixtureSet s;
    Status st = load_fixture(cad_dir, BenchmarkFixture::LPrism, s.lprism);
    if (!st.is_ok()) return st;
    st = load_fixture(cad_dir, BenchmarkFixture::Box, s.box);
    if (!st.is_ok()) return st;
    out = std::move(s);
    return Status::ok();
}

namespace {

std::uint64_t fnv_step(std::uint64_t h, double v) {
    std::uint64_t bits;
    std::memcpy(&bits, &v, sizeof bits);
    for (int i = 0; i < 8; ++i) {
        h ^= (bits >> (8 * i)) & 0xffu;
        h *= 1099511628211ull;
    }
    return h;
}

std::string hex(std::uint64_t h) {
    char buf[24];
    std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(h));
    return buf;
}

Status random_unit_vector(SeededRng& rng, Vector3d& out) {
    for (int attempt = 0; attempt < 100; ++attempt) {
        Vector3d v;
        for (int k = 0; k < 3; ++k) {
            Status st = rng.normal(0.0, 1.0, v[k]);
            if (!st.is_ok()) return st;
        }
        if (v.norm() > 1e-6) {
            out = v.normalized();
            return Status::ok();
        }
    }
    return Status::error("could not draw a non-degenerate unit vector");
}

// Copy of `mesh` without the triangles lying in the CAD-frame minimum-z plane
// (the face resting on a support); `retained_area_fraction` is the area
// fraction of the remaining surface.
Status remove_support_face(const TriangleMesh& mesh, TriangleMesh& out,
                           double& retained_area_fraction) {
    MeshBounds b;
    Status st = mesh_bounds(mesh, b);
    if (!st.is_ok()) return st;
    const double z_cut = b.min_mm.z() + kSupportFaceToleranceMm;
    std::vector<TriangleMesh::Triangle> kept;
    for (const TriangleMesh::Triangle& t : mesh.triangles()) {
        bool on_support = true;
        for (int k = 0; k < 3; ++k) {
            if (mesh.vertex_mm(static_cast<std::size_t>(t[k])).z() > z_cut) on_support = false;
        }
        if (!on_support) kept.push_back(t);
    }
    if (kept.empty() || kept.size() == mesh.triangle_count()) {
        return Status::error("support-face removal selected no triangle or all triangles");
    }
    st = TriangleMesh::from_arrays(mesh.vertices_mm(), kept, out);
    if (!st.is_ok()) return st;
    double total = 0.0, rest = 0.0;
    st = total_area_mm2(mesh, total);
    if (!st.is_ok()) return st;
    st = total_area_mm2(out, rest);
    if (!st.is_ok()) return st;
    if (!(total > 0.0) || !(rest > 0.0)) return Status::error("non-positive surface area");
    retained_area_fraction = rest / total;
    return Status::ok();
}

}  // namespace

std::string hash_point_cloud(const PointCloud& cloud) {
    std::uint64_t h = 1469598103934665603ull;
    for (std::size_t i = 0; i < cloud.size(); ++i) {
        const Vector3d& p = cloud.point_mm(i);
        for (int k = 0; k < 3; ++k) h = fnv_step(h, p[k]);
    }
    return hex(h);
}

std::string hash_transform(const RigidTransform& T) {
    std::uint64_t h = 1469598103934665603ull;
    const Eigen::Matrix4d M = T.homogeneous();
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) h = fnv_step(h, M(r, c));
    }
    return hex(h);
}

Status generate_case(const FixtureGeometry& fx, const CaseSpec& spec, GeneratedCase& out) {
    if (fx.fixture != spec.fixture) return Status::error("fixture does not match the case");
    if (spec.nominal_count == 0) return Status::error("zero nominal sample count");
    GeneratedCase g;
    HarnessTruth& t = g.truth;

    // Actual scan pose.
    TransformSamplingConfig tc;
    tc.seed = spec.seeds.pose;
    tc.theta_max_rad = spec.pose_theta_max_rad;
    tc.t_max_mm = spec.pose_t_max_mm;
    tc.max_rotation_attempts = 1000;
    tc.rotation_tolerance = 1e-12;
    SampledTransform pose;
    Status st = sample_rigid_transform(tc, pose);
    if (!st.is_ok()) return st;
    t.T_scan_to_cad_true = pose.T_scan_to_cad_true;
    const RigidTransform T_cad_to_scan = t.T_scan_to_cad_true.inverse();

    // Scan with imperfections.
    ScannerImperfections imp;
    imp.noise_sigma_mm = spec.noise_sigma_mm;
    imp.noise_seed = spec.seeds.noise;
    imp.outlier_fraction = spec.outlier_fraction;
    imp.outlier_seed = spec.seeds.outlier;
    if (spec.view == ViewKind::CadOblique) {
        t.view_direction_cad = Vector3d(-0.5, -0.35, -1.0).normalized();
        t.view_direction_scan = T_cad_to_scan.rotation() * t.view_direction_cad;
        imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
        imp.visibility.view_direction_scan = t.view_direction_scan;
        imp.visibility.grazing_tolerance = kGrazingTolerance;
    }
    // Support-face removal: the scan is sampled on the surface without the
    // CAD-frame minimum-z face, with the sample count scaled by the retained
    // area fraction (same sampling density as full coverage).
    const bool support = spec.view == ViewKind::SupportFaceRemoved;
    TriangleMesh reduced;
    std::size_t scan_samples = spec.nominal_count;
    t.coverage_area_fraction = 1.0;
    if (support) {
        double retained_fraction = 0.0;
        st = remove_support_face(fx.mesh, reduced, retained_fraction);
        if (!st.is_ok()) return st;
        t.coverage_area_fraction = retained_fraction;
        scan_samples = std::max<std::size_t>(
            1, static_cast<std::size_t>(std::llround(retained_fraction *
                                                     static_cast<double>(spec.nominal_count))));
    }
    SimulationConfig sc;
    sc.sample_count = scan_samples;
    sc.seed = spec.seeds.scan;
    sc.T_scan_to_cad_true = t.T_scan_to_cad_true;
    ScannerSimulationGroundTruth sim;
    st = simulate_scan(support ? reduced : fx.mesh, sc, imp, g.inputs.scan_mm, sim);
    if (!st.is_ok()) return st;
    t.realization = sim.realization;
    if (spec.view == ViewKind::CadOblique && sim.realization.nominal_facing_area_fraction) {
        t.coverage_area_fraction = *sim.realization.nominal_facing_area_fraction;
    }

    // Independent CAD target draw.
    SurfaceSamples cad;
    st = sample_surface(fx.mesh, spec.nominal_count, spec.seeds.cad, cad);
    if (!st.is_ok()) return st;
    g.inputs.cad_mm = cad.points;

    // Noise-free evaluation sets (scan frame).
    const PointCloud& nominal = sim.sample_truth.nominal_cad.points;
    std::vector<Vector3d> nominal_scan;
    nominal_scan.reserve(nominal.size());
    for (std::size_t i = 0; i < nominal.size(); ++i) {
        nominal_scan.push_back(T_cad_to_scan.apply(nominal.point_mm(i)));
    }
    if (support) {
        // The whole-part set always covers the complete CAD surface.
        SurfaceSamples whole;
        st = sample_surface(fx.mesh, spec.nominal_count, spec.seeds.scan, whole);
        if (!st.is_ok()) return st;
        t.eval_whole_part.reserve(whole.points.size());
        for (std::size_t i = 0; i < whole.points.size(); ++i) {
            t.eval_whole_part.push_back(T_cad_to_scan.apply(whole.points.point_mm(i)));
        }
    } else {
        t.eval_whole_part = nominal_scan;
    }
    std::vector<Vector3d> noise;
    for (const ScanPointTruth& p : sim.scan_points) {
        if (p.role != ScanPointRole::INLIER) continue;
        t.eval_visible.push_back(nominal_scan[*p.source_sample_index]);
        noise.push_back(*p.realized_noise_mm);
    }
    if (t.eval_visible.empty()) return Status::error("no retained inlier sample");
    {
        const double n = static_cast<double>(noise.size());
        Vector3d mean = Vector3d::Zero();
        double sumsq = 0.0;
        for (const Vector3d& v : noise) {
            mean += v;
            sumsq += v.squaredNorm();
        }
        mean /= n;
        t.noise_vector_rms_mm = std::sqrt(sumsq / n);
        for (int k = 0; k < 3; ++k) {
            double s = 0.0;
            for (const Vector3d& v : noise) s += (v[k] - mean[k]) * (v[k] - mean[k]);
            t.noise_std_axis_mm[k] = noise.size() > 1 ? std::sqrt(s / (n - 1.0)) : 0.0;
        }
    }

    // Accuracy scales and the Kabsch coordinate scale (inputs only).
    t.scales.h_fixed_ref_mm =
        std::sqrt(fx.surface_area_mm2 / static_cast<double>(kReferenceSampleCount));
    t.scales.h_sampling_relative_mm =
        std::sqrt(fx.surface_area_mm2 / static_cast<double>(spec.nominal_count));
    t.scales.bbox_diagonal_mm = fx.bbox_diagonal_mm;
    for (std::size_t i = 0; i < g.inputs.scan_mm.size(); ++i) {
        t.kabsch_scale_mm = std::max(t.kabsch_scale_mm, g.inputs.scan_mm.point_mm(i).cwiseAbs().maxCoeff());
    }
    for (std::size_t i = 0; i < g.inputs.cad_mm.size(); ++i) {
        t.kabsch_scale_mm = std::max(t.kabsch_scale_mm, g.inputs.cad_mm.point_mm(i).cwiseAbs().maxCoeff());
    }

    // Protocol A: controlled initialisation T_init = D . T_true, D about the
    // centroid c of the CAD target cloud: D p = R_d (p - c) + c + t d.
    if (spec.protocol == BenchmarkProtocol::LocalOptimizer) {
        if (!(spec.init_rotation_rad >= 0.0) || !(spec.init_centroid_translation_mm >= 0.0)) {
            return Status::error("invalid initial perturbation magnitude");
        }
        InitDescription d;
        SeededRng rng(spec.seeds.init);
        st = random_unit_vector(rng, d.rotation_axis);
        if (!st.is_ok()) return st;
        st = random_unit_vector(rng, d.translation_direction);
        if (!st.is_ok()) return st;
        Vector3d c = Vector3d::Zero();
        for (std::size_t i = 0; i < g.inputs.cad_mm.size(); ++i) c += g.inputs.cad_mm.point_mm(i);
        c /= static_cast<double>(g.inputs.cad_mm.size());
        d.target_centroid_mm = c;
        const Eigen::Matrix3d Rd =
            Eigen::AngleAxisd(spec.init_rotation_rad, d.rotation_axis).toRotationMatrix();
        const Vector3d tD =
            c - Rd * c + spec.init_centroid_translation_mm * d.translation_direction;
        RigidTransform D;
        st = RigidTransform::from_rotation_translation(Rd, tD, 1e-12, D);
        if (!st.is_ok()) return st;
        d.homogeneous_translation_norm_mm = tD.norm();
        const RigidTransform T_init = D.compose(t.T_scan_to_cad_true);
        d.measured_rotation_error_rad = rotation_error_rad(T_init, t.T_scan_to_cad_true);
        d.measured_centroid_displacement_mm = (D.apply(c) - c).norm();
        d.disp_whole = evaluate_pose(T_init, t.T_scan_to_cad_true, t.eval_whole_part);
        t.init = d;
        g.local_init = T_init;
        g.init_hash = hash_transform(T_init);
    }

    g.scan_hash = hash_point_cloud(g.inputs.scan_mm);
    g.cad_hash = hash_point_cloud(g.inputs.cad_mm);
    out = std::move(g);
    return Status::ok();
}

}  // namespace scan_to_cad::validation
