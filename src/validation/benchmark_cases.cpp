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
        case BenchmarkSplit::Final: return "final";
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
        case ViewKind::CadAxis: return "CAD_AXIS_Z";
    }
    return "unknown";
}
const char* fixture_file_name(BenchmarkFixture f) {
    return f == BenchmarkFixture::LPrism ? "l_prism_40x25x10.stl" : "package_box_40x25x10.stl";
}

CaseSeeds derive_case_seeds(BenchmarkSplit split, std::uint32_t replicate) {
    const std::uint64_t base = split == BenchmarkSplit::Smoke         ? 90000
                               : split == BenchmarkSplit::Development ? 10000
                                                                      : 20000;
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

struct Condition {
    const char* id;
    std::size_t n;
    double sigma;
    double outliers;
    ViewKind view;
    const char* init;  // Protocol A level; ignored for B
};

struct InitLevel {
    const char* name;
    double rotation_deg;
    double translation_mm;
};
constexpr InitLevel kInitLevels[] = {
    {"small", 3.0, 2.0}, {"medium", 10.0, 6.0}, {"large", 20.0, 12.0}};

InitLevel init_level(const std::string& name) {
    for (const InitLevel& l : kInitLevels) {
        if (name == l.name) return l;
    }
    return kInitLevels[1];
}

std::vector<Condition> conditions(BenchmarkProtocol protocol) {
    std::vector<Condition> c = {
        {"base", 6000, 0.0, 0.0, ViewKind::Disabled, "medium"},
        {"noise_0p05", 6000, 0.05, 0.0, ViewKind::Disabled, "medium"},
        {"noise_0p2", 6000, 0.2, 0.0, ViewKind::Disabled, "medium"},
        {"noise_0p5", 6000, 0.5, 0.0, ViewKind::Disabled, "medium"},
        {"outl_0p05", 6000, 0.0, 0.05, ViewKind::Disabled, "medium"},
        {"outl_0p15", 6000, 0.0, 0.15, ViewKind::Disabled, "medium"},
        {"outl_0p30", 6000, 0.0, 0.30, ViewKind::Disabled, "medium"},
        {"view_oblique", 6000, 0.0, 0.0, ViewKind::CadOblique, "medium"},
        {"view_axis", 6000, 0.0, 0.0, ViewKind::CadAxis, "medium"},
        {"n_1500", 1500, 0.0, 0.0, ViewKind::Disabled, "medium"},
        {"n_24000", 24000, 0.0, 0.0, ViewKind::Disabled, "medium"},
        {"combined", 6000, 0.2, 0.05, ViewKind::CadOblique, "medium"}};
    if (protocol == BenchmarkProtocol::LocalOptimizer) {
        c.push_back({"init_small", 6000, 0.0, 0.0, ViewKind::Disabled, "small"});
        c.push_back({"init_large", 6000, 0.0, 0.0, ViewKind::Disabled, "large"});
    }
    return c;
}

std::size_t add_case(BenchmarkPlan& plan, BenchmarkProtocol protocol, BenchmarkSplit split,
                     BenchmarkFixture fixture, const Condition& c, std::uint32_t replicate) {
    CaseSpec s;
    s.protocol = protocol;
    s.split = split;
    s.fixture = fixture;
    s.condition_id = c.id;
    s.replicate = replicate;
    s.nominal_count = c.n;
    s.noise_sigma_mm = c.sigma;
    s.outlier_fraction = c.outliers;
    s.view = c.view;
    if (protocol == BenchmarkProtocol::LocalOptimizer) {
        const InitLevel l = init_level(c.init);
        s.init_level = l.name;
        s.init_rotation_rad = l.rotation_deg * kPi / 180.0;
        s.init_centroid_translation_mm = l.translation_mm;
    }
    s.seeds = derive_case_seeds(split, replicate);
    char buf[32];
    std::snprintf(buf, sizeof buf, "_r%02u", replicate);
    s.case_id = std::string(protocol == BenchmarkProtocol::LocalOptimizer ? "A" : "B") + "_" +
                split_name(split) + "_" + fixture_name(fixture) + "_" + c.id + buf;
    plan.cases.push_back(std::move(s));
    return plan.cases.size() - 1;
}

constexpr LocalRefinementMethod kMethods[] = {LocalRefinementMethod::EigenPointToPoint,
                                              LocalRefinementMethod::Open3dPointToPoint,
                                              LocalRefinementMethod::Open3dPointToPlane};

void add_runs_a(BenchmarkPlan& plan, std::size_t ci, const std::vector<MethodVariant>& variants) {
    for (const MethodVariant& v : variants) {
        for (LocalRefinementMethod m : kMethods) {
            if (v.point_to_plane_rmse_increase_tolerance_mm &&
                m != LocalRefinementMethod::Open3dPointToPlane) {
                continue;  // the override concerns point-to-plane only
            }
            RunSpec r;
            r.case_index = ci;
            r.coarse_config = '-';
            r.method = m;
            r.variant = v;
            plan.runs.push_back(r);
        }
    }
}

void add_runs_b(BenchmarkPlan& plan, std::size_t ci) {
    for (char cfg : {'A', 'B'}) {
        for (LocalRefinementMethod m : kMethods) {
            RunSpec r;
            r.case_index = ci;
            r.coarse_config = cfg;
            r.method = m;
            plan.runs.push_back(r);
        }
    }
}

}  // namespace

BenchmarkPlan make_benchmark_plan(BenchmarkSet set) {
    BenchmarkPlan plan;
    const std::vector<MethodVariant> baseline = {MethodVariant{}};
    if (set == BenchmarkSet::Smoke) {
        const auto ca = conditions(BenchmarkProtocol::LocalOptimizer);
        const auto cb = conditions(BenchmarkProtocol::AutomaticPipeline);
        const auto find = [](const std::vector<Condition>& v, const char* id) -> const Condition& {
            for (const Condition& c : v) {
                if (std::string(c.id) == id) return c;
            }
            return v.front();
        };
        for (const auto& fc : {std::make_pair(BenchmarkFixture::LPrism, "base"),
                               std::make_pair(BenchmarkFixture::LPrism, "combined"),
                               std::make_pair(BenchmarkFixture::Box, "base")}) {
            const std::size_t ci = add_case(plan, BenchmarkProtocol::LocalOptimizer,
                                            BenchmarkSplit::Smoke, fc.first, find(ca, fc.second), 0);
            add_runs_a(plan, ci, baseline);
        }
        for (std::uint32_t r = 0; r < 2; ++r) {
            const std::size_t ci = add_case(plan, BenchmarkProtocol::AutomaticPipeline,
                                            BenchmarkSplit::Smoke, BenchmarkFixture::LPrism,
                                            find(cb, "base"), r);
            add_runs_b(plan, ci);
        }
    } else if (set == BenchmarkSet::Development) {
        // Sensitivity study of the correspondence distance, the final RMSE
        // gate and the point-to-plane divergence tolerance; baseline values
        // are never changed (the variants exist only inside the benchmark).
        std::vector<MethodVariant> variants(1);
        const auto add = [&](const char* id, std::optional<double> cd, std::optional<double> gate,
                             std::optional<double> tol) {
            MethodVariant v;
            v.config_id = id;
            v.correspondence_distance_mm = cd;
            v.icp_max_inlier_rmse_mm = gate;
            v.point_to_plane_rmse_increase_tolerance_mm = tol;
            variants.push_back(v);
        };
        add("corr_6mm", 6.0, std::nullopt, std::nullopt);
        add("corr_24mm", 24.0, std::nullopt, std::nullopt);
        add("rmse_gate_1mm", std::nullopt, 1.0, std::nullopt);
        add("rmse_gate_4mm", std::nullopt, 4.0, std::nullopt);
        add("p2pl_tol_0p05mm", std::nullopt, std::nullopt, 0.05);
        add("p2pl_tol_0p45mm", std::nullopt, std::nullopt, 0.45);
        const auto ca = conditions(BenchmarkProtocol::LocalOptimizer);
        for (const char* id : {"base", "init_large", "noise_0p2", "outl_0p15", "combined"}) {
            for (const Condition& c : ca) {
                if (std::string(c.id) != id) continue;
                for (std::uint32_t r = 0; r < 5; ++r) {
                    const std::size_t ci =
                        add_case(plan, BenchmarkProtocol::LocalOptimizer,
                                 BenchmarkSplit::Development, BenchmarkFixture::LPrism, c, r);
                    add_runs_a(plan, ci, variants);
                }
            }
        }
    } else {
        for (BenchmarkFixture fx : {BenchmarkFixture::LPrism, BenchmarkFixture::Box}) {
            for (const Condition& c : conditions(BenchmarkProtocol::LocalOptimizer)) {
                for (std::uint32_t r = 0; r < 5; ++r) {
                    const std::size_t ci = add_case(plan, BenchmarkProtocol::LocalOptimizer,
                                                    BenchmarkSplit::Final, fx, c, r);
                    add_runs_a(plan, ci, baseline);
                }
            }
        }
        for (BenchmarkFixture fx : {BenchmarkFixture::LPrism, BenchmarkFixture::Box}) {
            for (const Condition& c : conditions(BenchmarkProtocol::AutomaticPipeline)) {
                for (std::uint32_t r = 0; r < 10; ++r) {
                    const std::size_t ci = add_case(plan, BenchmarkProtocol::AutomaticPipeline,
                                                    BenchmarkSplit::Final, fx, c, r);
                    add_runs_b(plan, ci);
                }
            }
        }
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
    }
    std::set<std::string> keys;
    for (const RunSpec& r : plan.runs) {
        if (r.case_index >= plan.cases.size()) return Status::error("run with invalid case index");
        const CaseSpec& c = plan.cases[r.case_index];
        const bool a = c.protocol == BenchmarkProtocol::LocalOptimizer;
        if (a && r.coarse_config != '-') return Status::error("Protocol A run with a coarse config");
        if (!a && r.coarse_config != 'A' && r.coarse_config != 'B') {
            return Status::error("Protocol B run without coarse config A or B");
        }
        if (a && r.variant.coarse_max_inlier_rmse_mm) {
            return Status::error("coarse override on a Protocol A run");
        }
        if (r.variant.point_to_plane_rmse_increase_tolerance_mm &&
            r.method != LocalRefinementMethod::Open3dPointToPlane) {
            return Status::error("point-to-plane override on another method");
        }
        if (!a && r.variant.config_id != "baseline" && !r.variant.coarse_max_inlier_rmse_mm) {
            return Status::error("Protocol B variant without an override");
        }
        const std::string key = c.case_id + "|" + std::string(1, r.coarse_config) + "|" +
                                registration::local_refinement_method_name(r.method) + "|" +
                                r.variant.config_id;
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
    tc.theta_max_rad = kPoseThetaMaxRad;
    tc.t_max_mm = kPoseTranslationMaxMm;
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
    if (spec.view != ViewKind::Disabled) {
        t.view_direction_cad = spec.view == ViewKind::CadOblique
                                   ? Vector3d(-0.5, -0.35, -1.0).normalized()
                                   : Vector3d(0.0, 0.0, -1.0);
        t.view_direction_scan = T_cad_to_scan.rotation() * t.view_direction_cad;
        imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
        imp.visibility.view_direction_scan = t.view_direction_scan;
        imp.visibility.grazing_tolerance = kGrazingTolerance;
    }
    SimulationConfig sc;
    sc.sample_count = spec.nominal_count;
    sc.seed = spec.seeds.scan;
    sc.T_scan_to_cad_true = t.T_scan_to_cad_true;
    ScannerSimulationGroundTruth sim;
    st = simulate_scan(fx.mesh, sc, imp, g.inputs.scan_mm, sim);
    if (!st.is_ok()) return st;
    t.realization = sim.realization;

    // Independent CAD target draw.
    SurfaceSamples cad;
    st = sample_surface(fx.mesh, spec.nominal_count, spec.seeds.cad, cad);
    if (!st.is_ok()) return st;
    g.inputs.cad_mm = cad.points;

    // Noise-free evaluation sets (scan frame).
    const PointCloud& nominal = sim.sample_truth.nominal_cad.points;
    t.eval_whole_part.reserve(nominal.size());
    for (std::size_t i = 0; i < nominal.size(); ++i) {
        t.eval_whole_part.push_back(T_cad_to_scan.apply(nominal.point_mm(i)));
    }
    std::vector<Vector3d> noise;
    for (const ScanPointTruth& p : sim.scan_points) {
        if (p.role != ScanPointRole::INLIER) continue;
        t.eval_visible.push_back(t.eval_whole_part[*p.source_sample_index]);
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
