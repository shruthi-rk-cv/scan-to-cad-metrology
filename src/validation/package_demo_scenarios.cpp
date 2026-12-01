// Harness of the package demonstration: nominal mesh, scenario generation
// with the simulator (ground truth stays here) and the ground-truth
// comparison. The operational inspection is package_demo_inspection.cpp.
// See include/validation/package_demo.hpp.

#include "validation/package_demo.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>

#include <Eigen/Geometry>

#include "cad/surface_sampling.hpp"
#include "io/atomic_file.hpp"
#include "io/ply_writer.hpp"
#include "report/inspection_publish.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation::package_demo {

namespace {

using Eigen::Vector3d;
namespace fs = std::filesystem;

constexpr double kGaussianRatio = 2.5;  // R / sigma, as in the existing experiments

std::string fmt(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.9g", v);
    return buf;
}
std::string fmt17(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", v);
    return buf;
}
std::string na() { return "NA"; }
std::string fmt_opt(const std::optional<double>& v) { return v ? fmt(*v) : na(); }

Status write_text(const std::string& path, const std::string& ext, const std::string& text) {
    return write_file_atomic(path, "text", ext, [&](std::string& chunk) {
        chunk = text;
        return false;
    });
}

// Top-face triangle (z = kHeightMm) containing the target in its interior.
Status find_top_placement(const TriangleMesh& mesh, const Vector3d& target, std::size_t& face,
                          Barycentric& bary, Vector3d& centre) {
    for (std::size_t f = 0; f < mesh.triangle_count(); ++f) {
        const auto& tri = mesh.triangle(f);
        const Vector3d v0 = mesh.vertex_mm(tri[0]), v1 = mesh.vertex_mm(tri[1]),
                       v2 = mesh.vertex_mm(tri[2]);
        if (std::fabs(v0.z() - kHeightMm) > 1e-9 || std::fabs(v1.z() - kHeightMm) > 1e-9 ||
            std::fabs(v2.z() - kHeightMm) > 1e-9) {
            continue;
        }
        Eigen::Matrix3d A;
        A.col(0) = v1 - v0;
        A.col(1) = v2 - v0;
        A.col(2) = Vector3d::UnitZ();
        if (std::fabs(A.determinant()) < 1e-12) continue;
        const Vector3d x = A.inverse() * (target - v0);
        const double u = x[0], v = x[1], w = 1.0 - u - v;
        if (u > 1e-6 && v > 1e-6 && w > 1e-6) {
            face = f;
            bary = Barycentric{u, v, w};
            Status s = point_from_barycentric(mesh, f, bary, centre);
            if (!s.is_ok()) return s;
            if ((centre - target).norm() > 1e-9) {
                return Status::error("package demo: defect centre does not reproduce the target");
            }
            return Status::ok();
        }
    }
    return Status::error("package demo: no top triangle contains the defect target");
}

std::string pose_description(const RigidTransform& T) {
    (void)T;
    return "rotation 70 deg about (1,2,2)/3, translation (6,-4,3) mm";
}

}  // namespace

// ---------------------------------------------------------------------------
// Geometry
// ---------------------------------------------------------------------------

Status build_package_mesh(TriangleMesh& out) {
    // Plan polygon (counter-clockwise seen from +z); vertices 0..4 at z = 0,
    // 5..9 at z = 4. The bevel cuts the vertical edge at (20, 14).
    const std::array<std::array<double, 2>, 5> plan = {{{0.0, 0.0},
                                                        {kLengthMm, 0.0},
                                                        {kLengthMm, kWidthMm - kBevelLegMm},
                                                        {kLengthMm - kBevelLegMm, kWidthMm},
                                                        {0.0, kWidthMm}}};
    std::vector<Vector3d> v;
    for (const auto& p : plan) v.emplace_back(p[0], p[1], 0.0);
    for (const auto& p : plan) v.emplace_back(p[0], p[1], kHeightMm);
    using Tri = TriangleMesh::Triangle;
    std::vector<Tri> t;
    // Top (+z): fan from vertex 5. Bottom (-z): reversed fan from vertex 0.
    for (int k = 1; k <= 3; ++k) t.push_back({5, 5 + k, 5 + k + 1});
    for (int k = 1; k <= 3; ++k) t.push_back({0, k + 1, k});
    // Sidewalls: quad (i, j, j+5, i+5) per plan edge, outward.
    for (int i = 0; i < 5; ++i) {
        const int j = (i + 1) % 5;
        t.push_back({i, j, j + 5});
        t.push_back({i, j + 5, i + 5});
    }
    return TriangleMesh::from_arrays(std::move(v), std::move(t), out);
}

Status serialize_package_stl(std::string& out) {
    TriangleMesh m;
    Status s = build_package_mesh(m);
    if (!s.is_ok()) return s;
    std::string text = "solid package_plcc_like_20x14x4_mm\n";
    for (std::size_t f = 0; f < m.triangle_count(); ++f) {
        const auto& tri = m.triangle(f);
        const Vector3d a = m.vertex_mm(tri[0]), b = m.vertex_mm(tri[1]), c = m.vertex_mm(tri[2]);
        const Vector3d n = (b - a).cross(c - a).normalized();
        text += "  facet normal " + fmt17(n.x()) + " " + fmt17(n.y()) + " " + fmt17(n.z()) + "\n";
        text += "    outer loop\n";
        for (const Vector3d* p : {&a, &b, &c}) {
            text += "      vertex " + fmt17(p->x()) + " " + fmt17(p->y()) + " " + fmt17(p->z()) + "\n";
        }
        text += "    endloop\n  endfacet\n";
    }
    text += "endsolid package_plcc_like_20x14x4_mm\n";
    out = std::move(text);
    return Status::ok();
}

Status make_true_alignment(RigidTransform& out) {
    const double angle = 70.0 * 3.14159265358979323846 / 180.0;
    const Vector3d axis = Vector3d(1.0, 2.0, 2.0) / 3.0;
    const Eigen::Matrix3d R = Eigen::AngleAxisd(angle, axis).toRotationMatrix();
    return RigidTransform::from_rotation_translation(R, Vector3d(6.0, -4.0, 3.0), 1e-12, out);
}

// ---------------------------------------------------------------------------
// Scenarios
// ---------------------------------------------------------------------------

std::vector<ScenarioSpec> package_scenarios() {
    const Vector3d dent(6.0, 6.0, kHeightMm);
    std::vector<ScenarioSpec> v;
    auto add = [&](char id, const char* name, const char* cond, DefectShape shape,
                   const Vector3d& target, double amp, double radius, bool partial, double outl,
                   const char* expect) {
        ScenarioSpec s;
        s.id = id;
        s.name = name;
        s.condition = cond;
        s.shape = shape;
        s.defect_target_cad_mm = target;
        s.amplitude_mm = amp;
        s.support_radius_mm = radius;
        s.partial_view = partial;
        s.outlier_fraction = outl;
        s.expectation = expect;
        v.push_back(std::move(s));
    };
    add('A', "A_defect_free", "defect-free, noise sigma 0.012 mm", DefectShape::None,
        Vector3d::Zero(), 0.0, 0.0, false, 0.0,
        "PASS if registration is accepted with a small pose error; a wrong-corner pose would "
        "instead produce a false FAIL");
    add('B', "B_shallow_dent", "Gaussian dent -0.04 mm (0.4 tol), R 2.0 mm at (6,6,4)",
        DefectShape::GaussianDent, dent, -0.04, 2.0, false, 0.0,
        "PASS (sub-tolerance dent not an exceedance); INCONCLUSIVE if an isolated noise or "
        "alignment exceedance occurs");
    add('C', "C_deep_dent", "Gaussian dent -0.20 mm (2 tol), R 2.0 mm at (6,6,4)",
        DefectShape::GaussianDent, dent, -0.20, 2.0, false, 0.0,
        "FAIL with one inward region near the defect centre of about 100 points");
    add('D', "D_raised_bump", "Gaussian bump +0.20 mm (2 tol), R 2.0 mm at (6,6,4)",
        DefectShape::GaussianBump, dent, 0.20, 2.0, false, 0.0,
        "FAIL with one outward region near the defect centre");
    add('E', "E_partial_coverage",
        "defect-free, directional visibility (-1,-1,-2)/sqrt(6) in the CAD frame, grazing 0.1",
        DefectShape::None, Vector3d::Zero(), 0.0, 0.0, true, 0.0,
        "INSUFFICIENT COVERAGE if registration is accepted (nominal facing fraction 0.494 of the "
        "surface, 0.763 of the ROI); an accepted partial-view pose may be inaccurate");
    add('F', "F_outliers", "defect-free, 2 percent uniform outliers", DefectShape::None,
        Vector3d::Zero(), 0.0, 0.0, false, 0.02,
        "not PASS, most likely INCONCLUSIVE from isolated exceedances; registration may be rejected");
    add('G', "G_face_wide_recess",
        "top-face sample population displaced by -0.20 mm (flat recess), R 13 mm at (10,7,4)",
        DefectShape::FlatRecess, Vector3d(10.0, 7.0, kHeightMm), -0.20, 13.0, false, 0.0,
        "FAIL on the recessed top face; the change of the deviation field between the automatic "
        "and the ground-truth alignment is measured, not predicted");
    return v;
}

Status generate_scenario_scan(const TriangleMesh& mesh, const ScenarioSpec& spec,
                              PointCloud& scan, ScenarioTruth& truth) {
    RigidTransform T;
    Status s = make_true_alignment(T);
    if (!s.is_ok()) return s;

    SimulationConfig cfg;
    cfg.sample_count = kSampleCount;
    cfg.seed = kSamplingSeed;
    cfg.T_scan_to_cad_true = T;
    ScenarioTruth t;
    t.T_scan_to_cad_true = T;
    if (spec.shape != DefectShape::None) {
        DefectSpec d;
        std::size_t face = 0;
        Barycentric bary;
        Vector3d centre;
        s = find_top_placement(mesh, spec.defect_target_cad_mm, face, bary, centre);
        if (!s.is_ok()) return s;
        d.id = std::string("defect_") + spec.id;
        d.centre_face = face;
        d.centre_barycentric = bary;
        d.amplitude_mm = spec.amplitude_mm;
        d.support_radius_mm = spec.support_radius_mm;
        d.coplanarity_angle_tolerance_rad = 1e-6;
        d.coplanarity_distance_tolerance_mm = 1e-9;
        if (spec.shape == DefectShape::FlatRecess) {
            d.profile = DefectProfile::FLAT_POCKET;
        } else {
            d.profile = DefectProfile::GAUSSIAN;
            d.sigma_mm = spec.support_radius_mm / kGaussianRatio;
        }
        cfg.defects.push_back(d);
        t.has_defect = true;
        t.defect_centre_cad_mm = centre;
        t.injected = std::string(spec.shape == DefectShape::FlatRecess ? "flat" : "gaussian") +
                     " amplitude " + fmt(spec.amplitude_mm) + " mm, support radius " +
                     fmt(spec.support_radius_mm) + " mm";
    }

    ScannerImperfections imp;
    imp.noise_sigma_mm = kNoiseSigmaMm;
    imp.noise_seed = kNoiseSeed;
    if (spec.partial_view) {
        // Directions point from the scanner towards the surface. The CAD-frame
        // direction is mapped into the scan frame with the true rotation.
        const Vector3d d_cad = Vector3d(-1.0, -1.0, -2.0).normalized();
        imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
        imp.visibility.view_direction_scan = T.inverse().rotation() * d_cad;
        imp.visibility.grazing_tolerance = 0.1;
    }
    if (spec.outlier_fraction > 0.0) {
        imp.outlier_fraction = spec.outlier_fraction;
        imp.outlier_seed = kOutlierSeed;
    }

    ScannerSimulationGroundTruth gt;
    s = simulate_scan(mesh, cfg, imp, scan, gt);
    if (!s.is_ok()) return s;
    t.sample_count = gt.realization.sample_count;
    t.visible_count = gt.realization.visible_count;
    t.outlier_count = gt.realization.outlier_count;
    t.nominal_facing_area_fraction = gt.realization.nominal_facing_area_fraction;
    truth = std::move(t);
    return Status::ok();
}

// ---------------------------------------------------------------------------
// One case
// ---------------------------------------------------------------------------

namespace {

Status publish_set(const std::string& dir, const InspectionReportModel& model) {
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec) return Status::error("package demo: cannot create " + dir + ": " + ec.message());
    PublicationResult pub;
    Status s = publish_inspection_artifacts(dir, model, pub);
    if (!s.is_ok()) return s;
    if (!pub.complete) return Status::error("package demo: incomplete publication in " + dir);
    return Status::ok();
}

struct ModelFacts {
    std::string verdict = "null", reasons = "NA", cov_status = "NA", direction = "NA";
    std::string input = "NA", roi_excl = "NA", nonfinite = "NA", evaluated = "NA", in_tol = "NA",
                out_tol = "NA", indet = "NA", qfail = "NA";
    std::string regions = "NA", isolated = "NA", region_points = "NA", region_peak = "NA",
                coverage = "NA", mode = "NA";
    std::string u_mean = "NA", u_rms = "NA", u_max = "NA", s_mean = "NA", s_rms = "NA",
                s_max = "NA";
    std::optional<Vector3d> region_centroid;
};

ModelFacts facts_of(const InspectionReportModel& m) {
    ModelFacts f;
    const VerdictDecision& d = m.result.decision;
    if (d.verdict) f.verdict = to_string(*d.verdict);
    std::string r;
    for (VerdictReason x : d.reasons) r += (r.empty() ? "" : ";") + std::string(to_string(x));
    f.reasons = r.empty() ? "NA" : r;
    if (!m.has_results) return f;
    const InspectionLedger& l = m.result.population.ledger;
    f.input = std::to_string(l.input_points);
    f.nonfinite = std::to_string(l.excluded_non_finite);
    f.roi_excl = std::to_string(l.excluded_outside_roi);
    f.evaluated = std::to_string(l.evaluated);
    f.in_tol = std::to_string(l.in_tolerance);
    f.out_tol = std::to_string(l.out_of_tolerance);
    f.indet = std::to_string(l.indeterminate);
    f.qfail = std::to_string(l.query_failed);
    f.mode = deviation_mode_name(m.mode_decision.mode);
    const DefectRegionAnalysis& a = m.result.defects;
    f.regions = std::to_string(a.regions.size());
    f.isolated = std::to_string(a.unsupported_points());
    if (!a.regions.empty()) {
        const DefectRegion& r0 = a.regions.front();
        f.region_points = std::to_string(r0.point_count);
        f.region_peak = fmt(r0.peak_abs_deviation_mm);
        f.direction = region_direction_name(r0.direction);
        f.region_centroid = r0.centroid_cad_mm;
    }
    f.cov_status = coverage_status_name(m.result.coverage.status);
    f.coverage = fmt_opt(m.result.coverage.coverage_fraction);
    const DeviationStatistics& u = m.statistics.unsigned_magnitude;
    f.u_mean = fmt_opt(u.mean_abs_mm);
    f.u_rms = fmt_opt(u.rms_mm);
    f.u_max = fmt_opt(u.max_abs_mm);
    if (m.statistics.signed_determined) {
        const DeviationStatistics& g = *m.statistics.signed_determined;
        f.s_mean = fmt_opt(g.mean_signed_mm);
        f.s_rms = fmt_opt(g.rms_mm);
        f.s_max = fmt_opt(g.max_abs_mm);
    }
    return f;
}

// Bevel corner of an estimated pose, from the ground truth (scoring only): the
// bevel midpoint (18,12,2) is mapped into the scan frame with the true
// alignment and back into the CAD frame with the estimate; the corner is correct
// when it is nearer to its true position than to the image under any of the
// three proper rotations of the bounding rectangle.
bool bevel_corner_correct(const RigidTransform& est, const RigidTransform& truth) {
    const Vector3d mid(18.0, 12.0, 2.0), centre(10.0, 7.0, 2.0);
    const Vector3d m = est.apply(truth.inverse().apply(mid));
    const double d0 = (m - mid).norm();
    const Vector3d signs[3] = {Vector3d(1, -1, -1), Vector3d(-1, 1, -1), Vector3d(-1, -1, 1)};
    for (const Vector3d& sg : signs) {
        const Vector3d image = sg.asDiagonal() * (mid - centre) + centre;
        if ((m - image).norm() < d0) return false;
    }
    return true;
}

}  // namespace

std::string classify_pose_error(double max_displacement_mm, bool correct_corner) {
    if (!correct_corner || max_displacement_mm > 5.0 * kToleranceMm) return "GROSS";
    if (max_displacement_mm > kToleranceMm) return "TOLERANCE_EXCEEDING";
    if (max_displacement_mm > 0.5 * kToleranceMm) return "DEGRADED";
    return "ACCURATE";
}

Status run_package_case(const ExperimentContext& cad, const std::string& cad_path,
                        const ScenarioSpec& spec, const std::string& out_root,
                        RegistrationPolicy policy, CaseSummary& out) {
    CaseSummary cs;
    cs.spec = spec;
    PointCloud scan;
    Status s = generate_scenario_scan(cad.mesh, spec, scan, cs.truth);
    if (!s.is_ok()) return s;

    const std::string case_dir = (fs::path(out_root) / spec.name).string();
    const std::string input_dir = (fs::path(case_dir) / "input").string();
    std::error_code ec;
    fs::create_directories(input_dir, ec);
    if (ec) return Status::error("package demo: cannot create " + input_dir);
    {
        std::ifstream in(cad_path, std::ios::binary);
        std::ostringstream ss;
        ss << in.rdbuf();
        s = write_text((fs::path(input_dir) / kFixtureName).string(), ".stl", ss.str());
        if (!s.is_ok()) return s;
    }
    s = write_ply_point_cloud((fs::path(input_dir) / "scan_original.ply").string(), scan);
    if (!s.is_ok()) return s;

    // Operational inspection: the scan and the CAD context only.
    OperationalConfig cfg;
    s = make_operational_config("synthetic_" + spec.name, cfg);
    if (!s.is_ok()) return s;
    cfg.policy = policy;
    s = run_operational_inspection(cad, scan, cfg, cs.op);
    if (!s.is_ok()) return s;
    s = publish_set((fs::path(case_dir) / "operational").string(), cs.op.model);
    if (!s.is_ok()) return s;

    // Scientific reference with the supplied ground-truth alignment (labelled
    // and physically separated; never an operational fallback).
    OperationalConfig ref_cfg;
    s = make_operational_config("synthetic_" + spec.name + "_ground_truth_aligned", ref_cfg);
    if (!s.is_ok()) return s;
    s = run_supplied_alignment_reference(cad, scan, cs.truth.T_scan_to_cad_true, ref_cfg,
                                         cs.reference);
    if (!s.is_ok()) return s;
    s = publish_set((fs::path(case_dir) / "ground_truth_aligned").string(), cs.reference);
    if (!s.is_ok()) return s;

    // Ground-truth comparison (validation only).
    const ModelFacts op = facts_of(cs.op.model), ref = facts_of(cs.reference);
    if (cs.op.registration_accepted) {
        SurfaceSamples nominal;
        s = sample_surface(cad.mesh, kSampleCount, kCadSeed, nominal);
        if (!s.is_ok()) return s;
        const RigidTransform T_cad_to_scan = cs.truth.T_scan_to_cad_true.inverse();
        std::vector<Vector3d> pts;
        pts.reserve(nominal.points.size());
        for (std::size_t i = 0; i < nominal.points.size(); ++i) {
            pts.push_back(T_cad_to_scan.apply(nominal.points.point_mm(i)));
        }
        const RigidTransform& est = cs.op.result->T_scan_to_cad_est;
        cs.rotation_error_rad = rotation_error_rad(est, cs.truth.T_scan_to_cad_true);
        const Displacement d = displacement(est, cs.truth.T_scan_to_cad_true, pts);
        cs.disp_rms_mm = d.rms_mm;
        cs.disp_max_mm = d.max_mm;
    }
    std::optional<bool> corner_ok;
    if (cs.op.registration_accepted) {
        corner_ok = bevel_corner_correct(cs.op.result->T_scan_to_cad_est,
                                         cs.truth.T_scan_to_cad_true);
    }
    if (cs.truth.has_defect) {
        if (op.region_centroid) {
            cs.loc_err_op_mm = (*op.region_centroid - cs.truth.defect_centre_cad_mm).norm();
        }
        if (ref.region_centroid) {
            cs.loc_err_ref_mm = (*ref.region_centroid - cs.truth.defect_centre_cad_mm).norm();
        }
    }

    auto& c = cs.columns;
    auto add = [&c](const std::string& k, const std::string& v) { c.emplace_back(k, v); };
    add("case", std::string(1, spec.id));
    add("name", spec.name);
    add("injected_condition", spec.condition);
    add("scan_points", std::to_string(scan.size()));
    add("visible_samples", std::to_string(cs.truth.visible_count));
    add("outliers", std::to_string(cs.truth.outlier_count));
    add("nominal_facing_area_fraction", fmt_opt(cs.truth.nominal_facing_area_fraction));
    add("policy", registration_policy_name(policy));
    add("registration_accepted", cs.op.registration_accepted ? "true" : "false");
    add("registration_outcome",
        registration::auto_registration_outcome_name(cs.op.outcome));
    add("failed_component",
        registration::failed_component_name(cs.op.diagnostics.failed_component));
    add("failure_message", cs.op.registration_accepted ? "NA" : cs.op.diagnostics.message);
    add("coordinate_scale_mm", fmt(cs.op.coordinate_scale_mm));
    // Diagnostics of the global stage (retained for every case, also on failure).
    const registration::AutoRegistrationDiagnostics& dg = cs.op.diagnostics;
    add("downsampled_scan_points",
        dg.scan_preprocessing_ran ? std::to_string(dg.scan_preprocessing.downsampled_point_count)
                                  : na());
    add("downsampled_cad_points",
        dg.cad_preprocessing_ran ? std::to_string(dg.cad_preprocessing.downsampled_point_count)
                                 : na());
    add("global_mutual_correspondences",
        dg.global_ran ? std::to_string(dg.global.mutual_count) : na());
    add("global_backend_fitness",
        dg.global_ran && dg.global.backend_ran ? fmt(dg.global.backend_fitness) : na());
    add("global_backend_inlier_rmse_mm",
        dg.global_ran && dg.global.backend_ran ? fmt(dg.global.backend_inlier_rmse_mm) : na());
    add("coarse_inlier_rmse_mm_recorded", fmt_opt(cs.op.coarse_rmse_mm));
    add("final_rmse_bound_mm",
        policy == RegistrationPolicy::SamplingAwareCandidate ? fmt(cs.op.final_rmse_bound_mm)
                                                             : std::string("0.8 (existing)"));
    add("final_fitness", cs.op.result ? fmt_opt(cs.op.result->final_evaluation.fitness) : na());
    add("final_inlier_rmse_mm",
        cs.op.result ? fmt_opt(cs.op.result->final_evaluation.inlier_rmse_mm) : na());
    add("gt_rotation_error_rad", fmt_opt(cs.rotation_error_rad));
    add("gt_displacement_rms_mm", fmt_opt(cs.disp_rms_mm));
    add("gt_displacement_max_mm", fmt_opt(cs.disp_max_mm));
    add("gt_displacement_max_over_tolerance",
        cs.disp_max_mm ? fmt(*cs.disp_max_mm / kToleranceMm) : na());
    add("gt_bevel_corner", corner_ok ? (*corner_ok ? "correct" : "WRONG") : na());
    add("gt_pose_class", cs.disp_max_mm ? classify_pose_error(*cs.disp_max_mm, *corner_ok) : na());
    add("gt_pose_exceeds_tolerance",
        cs.disp_max_mm ? (*cs.disp_max_mm > kToleranceMm ? "true" : "false") : na());
    add("deviation_mode", op.mode);
    add("input_points", op.input);
    add("excluded_non_finite", op.nonfinite);
    add("excluded_outside_roi", op.roi_excl);
    add("evaluated", op.evaluated);
    add("in_tolerance", op.in_tol);
    add("out_of_tolerance", op.out_tol);
    add("indeterminate", op.indet);
    add("query_failed", op.qfail);
    add("unsigned_mean_abs_mm_pre_roi", op.u_mean);
    add("unsigned_rms_mm_pre_roi", op.u_rms);
    add("unsigned_max_mm_pre_roi", op.u_max);
    add("signed_mean_mm_pre_roi", op.s_mean);
    add("signed_rms_mm_pre_roi", op.s_rms);
    add("signed_max_abs_mm_pre_roi", op.s_max);
    add("accepted_regions", op.regions);
    add("unsupported_exceedance_points", op.isolated);
    add("first_region_points", op.region_points);
    add("first_region_peak_abs_mm", op.region_peak);
    add("first_region_direction", op.direction);
    add("defect_localization_error_mm", fmt_opt(cs.loc_err_op_mm));
    add("coverage_fraction", op.coverage);
    add("coverage_status", op.cov_status);
    add("verdict", op.verdict);
    add("verdict_reasons", op.reasons);
    add("ref_verdict", ref.verdict);
    add("ref_verdict_reasons", ref.reasons);
    add("ref_accepted_regions", ref.regions);
    add("ref_first_region_points", ref.region_points);
    add("ref_first_region_peak_abs_mm", ref.region_peak);
    add("ref_first_region_direction", ref.direction);
    add("ref_defect_localization_error_mm", fmt_opt(cs.loc_err_ref_mm));
    add("ref_unsigned_max_mm_pre_roi", ref.u_max);
    add("ref_signed_rms_mm_pre_roi", ref.s_rms);
    add("ref_coverage_fraction", ref.coverage);
    add("ref_coverage_status", ref.cov_status);
    add("ref_evaluated", ref.evaluated);
    add("ref_out_of_tolerance", ref.out_tol);
    add("expectation", spec.expectation);
    out = std::move(cs);
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Serializations
// ---------------------------------------------------------------------------

namespace {
std::string csv_cell(const std::string& v) {
    if (v.find_first_of(",\"\n") == std::string::npos) return v;
    std::string q = "\"";
    for (char ch : v) {
        if (ch == '"') q += '"';
        q += ch;
    }
    return q + "\"";
}
const std::string& col(const CaseSummary& c, const std::string& key) {
    static const std::string missing = "NA";
    for (const auto& kv : c.columns) {
        if (kv.first == key) return kv.second;
    }
    return missing;
}
}  // namespace

Status serialize_summary_csv(const std::vector<CaseSummary>& cases, std::string& out) {
    if (cases.empty()) return Status::error("package demo: no cases to serialize");
    std::string t;
    const auto& first = cases.front().columns;
    for (std::size_t j = 0; j < first.size(); ++j) t += (j ? "," : "") + first[j].first;
    t += "\n";
    for (const CaseSummary& c : cases) {
        if (c.columns.size() != first.size()) {
            return Status::error("package demo: inconsistent summary schema");
        }
        for (std::size_t j = 0; j < c.columns.size(); ++j) {
            t += (j ? "," : "") + csv_cell(c.columns[j].second);
        }
        t += "\n";
    }
    out = std::move(t);
    return Status::ok();
}

std::string serialize_summary_markdown(const std::vector<CaseSummary>& cases) {
    std::string t =
        "| Case | Injected condition | Registration | GT pose error (rot mrad / max disp mm, class) | "
        "Max abs dev, pre-ROI (mm) | Regions (peak mm, direction) | Coverage | Verdict | "
        "Reference verdict | Failure reason |\n|---|---|---|---|---|---|---|---|---|---|\n";
    for (const CaseSummary& c : cases) {
        const bool ok = col(c, "registration_accepted") == "true";
        std::string rot = col(c, "gt_rotation_error_rad");
        if (rot != "NA") rot = fmt(std::stod(rot) * 1000.0);
        t += "| " + col(c, "case") + " | " + col(c, "injected_condition") + " | " +
             (ok ? "accepted" : "FAILED: " + col(c, "registration_outcome")) + " | " +
             (ok ? rot + " / " + col(c, "gt_displacement_max_mm") + ", " + col(c, "gt_pose_class")
                : std::string("NA")) + " | " +
             col(c, "unsigned_max_mm_pre_roi") + " | " + col(c, "accepted_regions") + " (" +
             col(c, "first_region_peak_abs_mm") + ", " + col(c, "first_region_direction") +
             ") | " + col(c, "coverage_fraction") + " " + col(c, "coverage_status") + " | " +
             col(c, "verdict") + " | " + col(c, "ref_verdict") + " | " +
             (ok ? "none" : col(c, "failed_component") + ": " + col(c, "failure_message")) +
             " |\n";
    }
    return t;
}

std::string serialize_package_config(const std::string& open3d_version,
                                     RegistrationPolicy policy) {
    std::ostringstream o;
    const auto frozen = make_frozen_auto_parameters(
        registration::LocalRefinementMethod::EigenTrimmedPointToPoint, kRansacSeed, 0.0);
    const auto p = make_package_registration_parameters(kRansacSeed, 0.0);
    RigidTransform T;
    (void)make_true_alignment(T);
    o << "{\n  \"open3d_version\": \"" << open3d_version << "\",\n";
    o << "  \"nominal_geometry\": {\"length_mm\": " << fmt(kLengthMm) << ", \"width_mm\": "
      << fmt(kWidthMm) << ", \"height_mm\": " << fmt(kHeightMm) << ", \"bevel_leg_mm\": "
      << fmt(kBevelLegMm) << ", \"vertices\": " << kVertexCount << ", \"triangles\": "
      << kTriangleCount << ", \"volume_mm3\": " << fmt(kExpectedVolumeMm3)
      << ", \"area_mm2\": " << fmt(kExpectedAreaMm2) << "},\n";
    o << "  \"inspection\": {\"tolerance_mm\": " << fmt(kToleranceMm) << ", \"noise_sigma_mm\": "
      << fmt(kNoiseSigmaMm) << ", \"sample_count\": " << kSampleCount
      << ", \"cluster_radius_mm\": " << fmt(kClusterRadiusMm) << ", \"min_region_points\": "
      << kMinRegionPoints << ", \"coverage\": {\"reference_samples\": " << kCoverageSamples
      << ", \"seed\": " << kCoverageSeed << ", \"radius_mm\": " << fmt(kCoverageRadiusMm)
      << ", \"min_support_points\": " << kCoverageMinSupport << ", \"min_fraction\": "
      << fmt(kCoverageMinFraction) << "}, \"heatmap_range_mm\": " << fmt(kHeatmapRangeMm)
      << ", \"roi_min_mm\": [" << fmt(kRoiMinX) << ", " << fmt(kRoiMinY) << ", " << fmt(kRoiMinZ)
      << "], \"roi_max_mm\": [" << fmt(kRoiMaxX) << ", " << fmt(kRoiMaxY) << ", "
      << fmt(kRoiMaxZ) << "], \"roi_membership\": \"closest CAD correspondence\"},\n";
    o << "  \"seeds\": {\"sampling\": " << kSamplingSeed << ", \"cad_reference\": " << kCadSeed
      << ", \"noise\": " << kNoiseSeed << ", \"outlier\": " << kOutlierSeed << ", \"ransac\": "
      << kRansacSeed << "},\n";
    o << "  \"true_alignment\": {\"description\": \"" << pose_description(T)
      << "\", \"matrix_row_major\": [";
    for (int r = 0; r < 3; ++r) {
        for (int k = 0; k < 3; ++k) o << fmt17(T.rotation()(r, k)) << ", ";
    }
    o << fmt17(T.translation_mm().x()) << ", " << fmt17(T.translation_mm().y()) << ", "
      << fmt17(T.translation_mm().z()) << "]},\n";
    o << "  \"registration\": {\"length_scale\": " << fmt(kLengthScale)
      << ", \"method\": \"EigenTrimmedPointToPoint\", \"parameters\": [\n";
    auto row = [&o](const char* name, double f, double v, bool scaled, bool last = false) {
        o << "    {\"name\": \"" << name << "\", \"frozen_box_value\": " << fmt(f)
          << ", \"package_value\": " << fmt(v) << ", \"scaled\": " << (scaled ? "true" : "false")
          << "}" << (last ? "\n" : ",\n");
    };
    row("voxel_size_mm", frozen.preprocessing.voxel_size_mm, p.preprocessing.voxel_size_mm, true);
    row("global.voxel_size_mm", frozen.global.voxel_size_mm, p.global.voxel_size_mm, true);
    row("normal_radius_mm (2.5 v)", frozen.preprocessing.normal_radius_factor * frozen.preprocessing.voxel_size_mm,
        p.preprocessing.normal_radius_factor * p.preprocessing.voxel_size_mm, true);
    row("fpfh_radius_mm (5 v)", frozen.preprocessing.fpfh_radius_factor * frozen.preprocessing.voxel_size_mm,
        p.preprocessing.fpfh_radius_factor * p.preprocessing.voxel_size_mm, true);
    row("ransac_distance_mm (1.5 v)", frozen.global.ransac_distance_factor * frozen.global.voxel_size_mm,
        p.global.ransac_distance_factor * p.global.voxel_size_mm, true);
    row("evaluation_distance_mm (1.0 v)", frozen.global.evaluation_distance_factor * frozen.global.voxel_size_mm,
        p.global.evaluation_distance_factor * p.global.voxel_size_mm, true);
    row("coarse_max_inlier_rmse_mm", frozen.global.max_inlier_rmse_mm, p.global.max_inlier_rmse_mm, true);
    row("icp_correspondence_distance_mm", frozen.icp.correspondence.max_distance_mm,
        p.icp.correspondence.max_distance_mm, true);
    row("icp_max_inlier_rmse_mm", frozen.icp.max_inlier_rmse_mm, p.icp.max_inlier_rmse_mm, true);
    row("trimmed_rmse_increase_tolerance_mm", frozen.icp.rmse_increase_tolerance_mm,
        p.icp.rmse_increase_tolerance_mm, true);
    row("icp_max_translation_from_initial_mm", frozen.icp.max_translation_from_initial_mm,
        p.icp.max_translation_from_initial_mm, true);
    row("icp_max_rotation_from_initial_rad", frozen.icp.max_rotation_from_initial_rad,
        p.icp.max_rotation_from_initial_rad, false);
    row("icp_translation_threshold_mm (numerical stop)", frozen.icp.translation_threshold_mm,
        p.icp.translation_threshold_mm, false);
    row("icp_rotation_threshold_rad (numerical stop)", frozen.icp.rotation_threshold_rad,
        p.icp.rotation_threshold_rad, false);
    row("global_min_fitness", frozen.global.min_fitness, p.global.min_fitness, false);
    row("icp_min_fitness", frozen.icp.min_fitness, p.icp.min_fitness, false);
    row("trimmed_retained_fraction", frozen.trimmed->retained_fraction, p.trimmed->retained_fraction, false);
    row("max_unsupported_exclusion_fraction", *frozen.preprocessing.max_unsupported_exclusion_fraction,
        *p.preprocessing.max_unsupported_exclusion_fraction, false);
    row("kabsch_tau_rel (global, icp)", frozen.global.kabsch.tau_rel, p.global.kabsch.tau_rel, false, false);
    row("kabsch_tau_abs (global)", frozen.global.kabsch.tau_abs, p.global.kabsch.tau_abs, false, false);
    row("kabsch_tau_abs (icp)", frozen.icp.kabsch.tau_abs, p.icp.kabsch.tau_abs, false, true);
    o << "  ], \"coordinate_scale\": \"largest coordinate magnitude of the scan and CAD reference "
         "clouds (SPEC 8.3), per case in summary.csv; the frozen global value was the constant "
         "100 mm\"},\n";
    {
        const double B = sampling_aware_final_rmse_bound_mm(
            static_cast<double>(kSampleCount), kExpectedAreaMm2, kNoiseSigmaMm, kToleranceMm);
        const auto c = make_candidate_registration_parameters(kRansacSeed, 0.0, B);
        o << "  \"policy\": {\"selected\": \"" << registration_policy_name(policy)
          << "\", \"candidate\": {\"note\": \"exploratory sampling-aware quality criterion, not a "
             "universal accuracy guarantee\", \"coarse_inlier_rmse_bound_mm\": "
          << fmt(c.global.max_inlier_rmse_mm) << ", \"coarse_bound_note\": \"equal to the coarse "
             "evaluation distance; the coarse RMSE is recorded, not used to reject\", "
             "\"icp_final_inlier_rmse_bound_mm\": " << fmt(B)
          << ", \"formula\": \"B^2 = 1/(pi rho_c) + sigma_n^2 + t^2, rho_c = N_c / A_cad\", "
             "\"reference_sample_count\": " << kSampleCount << ", \"cad_area_mm2\": "
          << fmt(kExpectedAreaMm2) << ", \"noise_sigma_mm\": " << fmt(kNoiseSigmaMm)
          << ", \"tolerance_mm\": " << fmt(kToleranceMm) << "}},\n";
    }
    o << "  \"scenarios\": [\n";
    const auto sc = package_scenarios();
    for (std::size_t i = 0; i < sc.size(); ++i) {
        const ScenarioSpec& s = sc[i];
        o << "    {\"id\": \"" << s.id << "\", \"name\": \"" << s.name << "\", \"condition\": \""
          << s.condition << "\", \"amplitude_mm\": " << fmt(s.amplitude_mm)
          << ", \"support_radius_mm\": " << fmt(s.support_radius_mm) << ", \"partial_view\": "
          << (s.partial_view ? "true" : "false") << ", \"outlier_fraction\": "
          << fmt(s.outlier_fraction) << ", \"expectation\": \"" << s.expectation << "\"}"
          << (i + 1 < sc.size() ? ",\n" : "\n");
    }
    o << "  ]\n}\n";
    return o.str();
}

}  // namespace scan_to_cad::validation::package_demo
