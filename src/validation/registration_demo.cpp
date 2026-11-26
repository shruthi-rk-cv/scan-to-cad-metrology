#include "validation/registration_demo.hpp"

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>

#include "cad/mesh_validation.hpp"
#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/rng.hpp"
#include "core/units.hpp"
#include "io/ply_writer.hpp"
#include "io/stl_loader.hpp"
#include "registration/icp_eigen.hpp"
#include "sim/scan_simulator.hpp"
#include "validation/icp_export.hpp"


namespace scan_to_cad::validation {

namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using registration::IcpDiagnostics;
using registration::IcpEvaluation;
using registration::IcpOutcome;
using registration::IcpParameters;
using registration::IcpResult;
using Points = std::vector<Vector3d>;

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kC = 100.0;  // SPEC §15.1 initial multiplier.
constexpr double kPi = 3.14159265358979323846;

// ---- Small helpers --------------------------------------------------------

Status make_cloud(const Points& pts, PointCloud& out) {
    return PointCloud::from_points(pts, out);
}

Status transformed_cloud(const Points& pts, const RigidTransform& T,
                         PointCloud& out) {
    Points moved;
    moved.reserve(pts.size());
    for (const Vector3d& p : pts) moved.push_back(T.apply(p));
    return PointCloud::from_points(std::move(moved), out);
}

Status make_transform(const Matrix3d& R, const Vector3d& t, double tol,
                      RigidTransform& out) {
    return RigidTransform::from_rotation_translation(R, t, tol, out);
}

// Geodesic angle of A^T B in [0, pi]; absolute error ~ eps at every angle.
double geodesic_rad(const Matrix3d& A, const Matrix3d& B) {
    const Matrix3d D = A.transpose() * B;
    const Vector3d v(D(2, 1) - D(1, 2), D(0, 2) - D(2, 0), D(1, 0) - D(0, 1));
    return std::atan2(0.5 * v.norm(), 0.5 * (D.trace() - 1.0));
}

struct BruteEval {
    std::vector<std::size_t> nn;
    std::vector<double> d2;
    std::size_t accepted = 0;
    double fitness = 0.0;
    std::optional<double> rmse;
};

// Independent exhaustive nearest-neighbour evaluation. Same acceptance rule
// as the production builder: squared distance <= max_distance^2 (inclusive),
// fitness = accepted / source count, RMSE = sqrt(sum d^2 / accepted).
BruteEval brute_eval(const Points& source, const Points& target,
                     const RigidTransform& T, double max_distance_mm) {
    BruteEval e;
    const double max2 = max_distance_mm * max_distance_mm;
    double sum = 0.0;
    for (const Vector3d& p : source) {
        const Vector3d q = T.apply(p);
        std::size_t best = 0;
        double best_d2 = (q - target[0]).squaredNorm();
        for (std::size_t j = 1; j < target.size(); ++j) {
            const double d2 = (q - target[j]).squaredNorm();
            if (d2 < best_d2) {
                best_d2 = d2;
                best = j;
            }
        }
        e.nn.push_back(best);
        e.d2.push_back(best_d2);
        if (best_d2 <= max2) {
            ++e.accepted;
            sum += best_d2;
        }
    }
    e.fitness = static_cast<double>(e.accepted) / static_cast<double>(source.size());
    if (e.accepted > 0) e.rmse = std::sqrt(sum / static_cast<double>(e.accepted));
    return e;
}

// True when every source point i is accepted and its own counterpart i is its
// UNIQUE nearest target (strictly closer than every other target point).
bool pairing_is_exact(const Points& source, const Points& target,
                      const RigidTransform& T, double max_distance_mm) {
    const double max2 = max_distance_mm * max_distance_mm;
    for (std::size_t i = 0; i < source.size(); ++i) {
        const Vector3d q = T.apply(source[i]);
        const double own = (q - target[i]).squaredNorm();
        if (!(own <= max2)) return false;
        for (std::size_t j = 0; j < target.size(); ++j) {
            if (j != i && !((q - target[j]).squaredNorm() > own)) return false;
        }
    }
    return true;
}

// SPEC §15.1-style analytic bound ingredients (see tests/registration/
// test_icp_eigen.cpp): k = m^2 / (lambda2 - lambda3) of the centred source
// covariance, B_angle = c eps (1 + k).
double angle_bound(const Points& pts, double m) {
    Vector3d c = Vector3d::Zero();
    for (const Vector3d& p : pts) c += p;
    c /= static_cast<double>(pts.size());
    Matrix3d C = Matrix3d::Zero();
    for (const Vector3d& p : pts) C += (p - c) * (p - c).transpose();
    C /= static_cast<double>(pts.size());
    Eigen::SelfAdjointEigenSolver<Matrix3d> solver(C);
    const Vector3d ev = solver.eigenvalues();  // ascending
    const double k = m * m / (ev(1) - ev(0));
    return kC * kEps * (1.0 + k);
}
double rot_bound(double b_angle, std::size_t u) {
    return static_cast<double>(u) * (b_angle + kC * kEps);
}
double trans_bound(double b_angle, double m, std::size_t u) {
    return static_cast<double>(u) * m * (3.0 * kC * kEps + 2.0 * b_angle);
}

double max_abs_component(const Points& pts) {
    double s = 0.0;
    for (const Vector3d& p : pts) s = std::max(s, p.cwiseAbs().maxCoeff());
    return s;
}
double max_norm(const Points& pts) {
    double m = 0.0;
    for (const Vector3d& p : pts) m = std::max(m, p.norm());
    return m;
}

struct Scales {
    double s = 0.0;  // max |component|
    double m = 0.0;  // max Euclidean norm
};
Scales fixture_scales(const Points& source, const Points& target,
                      const std::vector<RigidTransform>& transforms) {
    Scales sc;
    sc.s = std::max(max_abs_component(source), max_abs_component(target));
    sc.m = std::max(max_norm(source), max_norm(target));
    for (const RigidTransform& T : transforms) {
        for (const Vector3d& t : {T.translation_mm(), T.inverse().translation_mm()}) {
            sc.s = std::max(sc.s, t.cwiseAbs().maxCoeff());
            sc.m = std::max(sc.m, t.norm());
        }
    }
    return sc;
}

// ---- File output ------------------------------------------------------------

Status write_text_exclusive(const std::string& path, const std::string& text) {
    const int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0644);
    if (fd < 0) {
        return Status::error("cannot create '" + path + "' exclusively");
    }
    std::size_t off = 0;
    while (off < text.size()) {
        const ssize_t n = ::write(fd, text.data() + off, text.size() - off);
        if (n < 0) {
            if (errno == EINTR) continue;
            ::close(fd);
            ::unlink(path.c_str());
            return Status::error("write failed for '" + path + "'");
        }
        off += static_cast<std::size_t>(n);
    }
    if (::fsync(fd) != 0 || ::close(fd) != 0) {
        ::unlink(path.c_str());
        return Status::error("flush or close failed for '" + path + "'");
    }
    return Status::ok();
}

bool path_exists(const std::string& p) {
    std::error_code ec;
    const auto st = std::filesystem::symlink_status(p, ec);
    return std::filesystem::exists(st);
}

bool valid_name(const std::string& n) {
    if (n.empty()) return false;
    for (const char c : n) {
        if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_')) return false;
    }
    return true;
}

const char* kind_name(DemoCaseKind k) {
    switch (k) {
        case DemoCaseKind::ExactPairing: return "exact_pairing";
        case DemoCaseKind::ExactMulti: return "exact_multi";
        case DemoCaseKind::Independent: return "independent";
    }
    return "independent";
}

// ---- Evaluation record builder ------------------------------------------------

struct Builder {
    EvaluationRecord rec;
    void metric(const std::string& name, const std::string& unit,
                std::optional<double> v) {
        rec.metrics.push_back({name, unit, v});
    }
    // passed = value <= bound
    void crit_le(const std::string& name, const std::string& cat,
                 const std::string& unit, std::optional<double> v,
                 std::optional<double> bound) {
        EvaluationCriterion c{name, cat, unit, v, bound, std::nullopt};
        if (v && bound) c.passed = (*v <= *bound);
        rec.criteria.push_back(c);
    }
    // passed = value >= bound
    void crit_ge(const std::string& name, const std::string& cat,
                 const std::string& unit, std::optional<double> v,
                 std::optional<double> bound) {
        EvaluationCriterion c{name, cat, unit, v, bound, std::nullopt};
        if (v && bound) c.passed = (*v >= *bound);
        rec.criteria.push_back(c);
    }
    void crit_failed(const std::string& name, const std::string& cat,
                     const std::string& unit, std::optional<double> v) {
        rec.criteria.push_back({name, cat, unit, v, std::nullopt, false});
    }
};

std::optional<double> ratio(std::optional<double> bound, std::optional<double> value) {
    if (!bound || !value || *value <= 0.0) return std::nullopt;
    return *bound / *value;
}

}  // namespace

std::vector<DemoCaseConfig> default_demo_cases() {
    // Predeclared before any registration result was observed.
    // Common: T_true = Rot((1,-2,0.5), 0.5 rad), t = (30,-18,12) mm.
    // ICP: max correspondence distance 12 mm (larger than the largest initial
    // displacement of every case, so all points stay accepted), at most 1000
    // updates, tau_rot 1e-8 rad, tau_trans 1e-6 mm (each above ten times the
    // single-update exact-pairing bounds, asserted at run time), quality floor
    // fitness 0.5 and inlier RMSE 2 mm, cumulative limits 100 mm and 1 rad,
    // Kabsch tau_rel = tau_abs = 1e-3, rotation tolerance 1e-12.
    DemoCaseConfig base;
    base.true_rotation_axis = Vector3d(1.0, -2.0, 0.5);
    base.true_rotation_rad = 0.5;
    base.true_translation_mm = Vector3d(30.0, -18.0, 12.0);
    base.max_distance_mm = 12.0;
    base.max_iterations = 1000;
    base.rotation_threshold_rad = 1e-8;
    base.translation_threshold_mm = 1e-6;
    base.min_fitness = 0.5;
    base.max_inlier_rmse_mm = 2.0;
    base.max_translation_from_initial_mm = 100.0;
    base.max_rotation_from_initial_rad = 1.0;
    base.kabsch_tau_rel = 1e-3;
    base.kabsch_tau_abs = 1e-3;
    base.rotation_tolerance = 1e-12;
    base.practical_rmse_factor = 1.0;
    base.practical_translation_factor = 1.0;
    base.practical_rotation_factor = 1.0;

    // A: exact pairing at T_initial. 3000 simulator samples (seed 20240601)
    // thinned to a minimum separation of 0.6 mm; displacement budget 0.4 of
    // the minimum target separation (strictly below the 0.5 that guarantees
    // the own counterpart is the unique nearest sample).
    DemoCaseConfig a = base;
    a.name = "exact_pairing";
    a.kind = DemoCaseKind::ExactPairing;
    a.scan_sample_count = 3000;
    a.scan_seed = 20240601;
    a.min_separation_mm = 0.6;
    a.perturbation_axis = Vector3d(0.3, -1.0, 0.5);
    a.perturbation_translation_direction = Vector3d(-0.6, 0.5, 0.62);
    a.pairing_displacement_fraction = 0.4;

    // B: same fixture, initial perturbation 5 degrees and 5 mm (about the
    // target centroid), intended to make the initial pairing inexact and to
    // require several updates (both asserted, not assumed).
    DemoCaseConfig b = base;
    b.name = "exact_multi";
    b.kind = DemoCaseKind::ExactMulti;
    b.scan_sample_count = 3000;
    b.scan_seed = 20240601;
    b.min_separation_mm = 0.6;
    b.perturbation_axis = Vector3d(-0.4, 0.7, 1.0);
    b.perturbation_rotation_rad = 5.0 * kPi / 180.0;
    b.perturbation_translation_direction = Vector3d(0.7, -0.5, 0.5);
    b.perturbation_translation_mm = 5.0;

    // C: independently sampled target (4000 samples, seed 20240602), scan of
    // 2000 samples (seed 20240601), initial perturbation 3 degrees and 3 mm.
    DemoCaseConfig c = base;
    c.name = "independent";
    c.kind = DemoCaseKind::Independent;
    c.scan_sample_count = 2000;
    c.scan_seed = 20240601;
    c.target_sample_count = 4000;
    c.target_seed = 20240602;
    c.perturbation_axis = Vector3d(0.5, 0.3, -1.0);
    c.perturbation_rotation_rad = 3.0 * kPi / 180.0;
    c.perturbation_translation_direction = Vector3d(-0.5, 0.8, 0.3);
    c.perturbation_translation_mm = 3.0;

    return {a, b, c};
}

Status run_registration_demo_case(const std::string& cad_path,
                                  const std::string& out_root,
                                  const DemoCaseConfig& cfg,
                                  DemoCaseResult& result) {
    // ---- configuration checks ------------------------------------------------
    if (!valid_name(cfg.name)) return Status::error("invalid case name");
    if (cfg.scan_sample_count == 0) return Status::error("scan sample count is zero");
    const bool exact_kind = cfg.kind != DemoCaseKind::Independent;
    if (exact_kind && !(cfg.min_separation_mm > 0.0)) {
        return Status::error("minimum separation must be positive");
    }
    if (!exact_kind && cfg.target_sample_count == 0) {
        return Status::error("target sample count is zero");
    }
    if (cfg.kind == DemoCaseKind::ExactPairing &&
        !(cfg.pairing_displacement_fraction > 0.0 &&
          cfg.pairing_displacement_fraction < 0.5)) {
        return Status::error("pairing displacement fraction must be in (0, 0.5)");
    }
    if (cfg.true_rotation_axis.norm() == 0.0 || cfg.perturbation_axis.norm() == 0.0 ||
        cfg.perturbation_translation_direction.norm() == 0.0) {
        return Status::error("axis or direction vector is zero");
    }
    std::error_code ec;
    if (!std::filesystem::is_directory(out_root, ec)) {
        return Status::error("output root does not exist: " + out_root);
    }
    const std::string case_dir = (std::filesystem::path(out_root) / cfg.name).string();
    if (path_exists(case_dir)) {
        return Status::error("case directory already exists: " + case_dir);
    }

    // ---- CAD ------------------------------------------------------------------
    TriangleMesh mesh;
    Status st = load_stl(cad_path, LengthUnit::Millimetre, mesh);
    if (!st.is_ok()) return st;
    MeshValidationReport vr;
    st = validate_mesh(mesh, vr);
    if (!st.is_ok()) return st;
    if (!vr.topology_prerequisites_met) {
        return Status::error("CAD mesh failed validation prerequisites");
    }
    const double L_mm = vr.bounds.extent_mm.norm();

    // ---- ground truth and scan (simulator) -----------------------------------
    RigidTransform T_true;
    st = make_transform(Eigen::AngleAxisd(cfg.true_rotation_rad,
                                          cfg.true_rotation_axis.normalized())
                            .toRotationMatrix(),
                        cfg.true_translation_mm, cfg.rotation_tolerance, T_true);
    if (!st.is_ok()) return st;
    SimulationConfig sc;
    sc.sample_count = cfg.scan_sample_count;
    sc.seed = cfg.scan_seed;
    sc.T_scan_to_cad_true = T_true;
    PointCloud scan_full;
    SimulationGroundTruth truth;
    st = simulate_ideal_scan(mesh, sc, scan_full, truth);
    if (!st.is_ok()) return st;

    // ---- source and target clouds given to the estimator ----------------------
    Points source_pts, target_pts;
    double area_mm2 = vr.total_area_mm2;
    std::string target_source;
    std::size_t removed_by_thinning = 0;
    if (exact_kind) {
        const PointCloud& nominal = truth.nominal_cad.points;
        std::vector<std::size_t> kept;
        const double sep2 = cfg.min_separation_mm * cfg.min_separation_mm;
        for (std::size_t i = 0; i < nominal.size(); ++i) {
            bool ok = true;
            for (const std::size_t k : kept) {
                if ((nominal.point_mm(i) - nominal.point_mm(k)).squaredNorm() < sep2) {
                    ok = false;
                    break;
                }
            }
            if (ok) kept.push_back(i);
        }
        removed_by_thinning = nominal.size() - kept.size();
        for (const std::size_t i : kept) {
            source_pts.push_back(scan_full.point_mm(i));
            target_pts.push_back(nominal.point_mm(i));
        }
        target_source =
            "simulator nominal CAD samples (exact counterparts), thinned to a "
            "minimum separation; removed " + std::to_string(removed_by_thinning) +
            " of " + std::to_string(nominal.size());
    } else {
        SurfaceSamples target_samples;
        st = sample_surface(mesh, cfg.target_sample_count, cfg.target_seed,
                            target_samples);
        if (!st.is_ok()) return st;
        for (std::size_t i = 0; i < scan_full.size(); ++i) {
            source_pts.push_back(scan_full.point_mm(i));
        }
        for (std::size_t j = 0; j < target_samples.points.size(); ++j) {
            target_pts.push_back(target_samples.points.point_mm(j));
        }
        area_mm2 = target_samples.total_area_mm2;
        target_source = "independent sample_surface draw (no exact counterparts)";
    }
    PointCloud source, target;
    st = make_cloud(source_pts, source);
    if (!st.is_ok()) return st;
    st = make_cloud(target_pts, target);
    if (!st.is_ok()) return st;

    // ---- controlled initial pose T_initial = D_initial . T_true ----------------
    Vector3d centroid = Vector3d::Zero();
    for (const Vector3d& q : target_pts) centroid += q;
    centroid /= static_cast<double>(target_pts.size());

    double d_min = std::numeric_limits<double>::quiet_NaN();
    double pert_rot = cfg.perturbation_rotation_rad;
    double pert_trans = cfg.perturbation_translation_mm;
    if (exact_kind) {
        double m2 = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < target_pts.size(); ++i) {
            for (std::size_t j = i + 1; j < target_pts.size(); ++j) {
                m2 = std::min(m2, (target_pts[i] - target_pts[j]).squaredNorm());
            }
        }
        d_min = std::sqrt(m2);
        if (!(d_min > 0.0)) return Status::error("duplicate target coordinates remain");
    }
    if (cfg.kind == DemoCaseKind::ExactPairing) {
        double r_max = 0.0;
        for (const Vector3d& q : target_pts) r_max = std::max(r_max, (q - centroid).norm());
        const double budget = cfg.pairing_displacement_fraction * d_min;
        pert_rot = 2.0 * std::asin(budget / (4.0 * r_max));
        pert_trans = 0.5 * budget;
    }
    const Matrix3d R_d =
        Eigen::AngleAxisd(pert_rot, cfg.perturbation_axis.normalized()).toRotationMatrix();
    const Vector3d t_dir = cfg.perturbation_translation_direction.normalized();
    RigidTransform D_initial;
    st = make_transform(R_d, centroid - R_d * centroid + pert_trans * t_dir,
                        cfg.rotation_tolerance, D_initial);
    if (!st.is_ok()) return st;
    const RigidTransform T_initial = D_initial.compose(T_true);

    // ---- ICP configuration ---------------------------------------------------------
    const Scales pre = fixture_scales(source_pts, target_pts, {T_true, T_initial});
    IcpParameters params{};
    params.correspondence.max_distance_mm = cfg.max_distance_mm;
    params.correspondence.min_correspondences = 3;
    params.kabsch.tau_rel = cfg.kabsch_tau_rel;
    params.kabsch.tau_abs = cfg.kabsch_tau_abs;
    params.kabsch.coordinate_scale_mm = pre.s;
    params.kabsch.rotation_tolerance = cfg.rotation_tolerance;
    params.max_iterations = cfg.max_iterations;
    params.rotation_threshold_rad = cfg.rotation_threshold_rad;
    params.translation_threshold_mm = cfg.translation_threshold_mm;
    params.min_fitness = cfg.min_fitness;
    params.max_inlier_rmse_mm = cfg.max_inlier_rmse_mm;
    params.rmse_increase_tolerance_mm = kC * kEps * pre.s;
    params.max_translation_from_initial_mm = cfg.max_translation_from_initial_mm;
    params.max_rotation_from_initial_rad = cfg.max_rotation_from_initial_rad;

    // ---- estimator: source, target, T_initial and configuration only ---------------
    IcpResult icp_result;
    IcpDiagnostics diag;
    const Status icp_status = registration::run_icp_point_to_point(
        source, target, T_initial, params, icp_result, diag);
    const bool success = diag.outcome == IcpOutcome::Success;
    if (success != icp_status.is_ok()) {
        return Status::error("ICP status and diagnostics outcome disagree");
    }
    const std::size_t n = success ? icp_result.iteration_count : diag.iterations.size();

    // ---- independent evaluation ----------------------------------------------------
    std::vector<RigidTransform> scale_tf = {T_true, T_initial};
    if (success) scale_tf.push_back(icp_result.T_scan_to_cad_est);
    const Scales sc_final = fixture_scales(source_pts, target_pts, scale_tf);
    const double s = sc_final.s;
    const double m = sc_final.m;

    Builder B;
    B.rec.T_scan_to_cad_true = T_true.homogeneous();
    B.rec.claim_level = exact_kind ? "exact_numerical" : "practical";
    const char* practical_cat = exact_kind ? "practical_fallback" : "practical";

    const double h_mm = std::sqrt(area_mm2 / static_cast<double>(target_pts.size()));

    // Setup metrics (available regardless of the registration outcome).
    double init_pt_disp_max = 0.0;
    for (const Vector3d& p : source_pts) {
        init_pt_disp_max = std::max(init_pt_disp_max,
                                    (T_initial.apply(p) - T_true.apply(p)).norm());
    }
    B.metric("initial_rotation_error_rad", "rad",
             geodesic_rad(T_true.rotation(), T_initial.rotation()));
    B.metric("initial_translation_error_mm", "mm",
             (T_initial.translation_mm() - T_true.translation_mm()).norm());
    B.metric("initial_max_point_displacement_mm", "mm", init_pt_disp_max);
    B.metric("min_target_separation_mm", "mm",
             exact_kind ? std::optional<double>(d_min) : std::nullopt);
    B.metric("characteristic_length_h_mm", "mm", h_mm);
    B.metric("cad_bounding_box_diagonal_mm", "mm", L_mm);

    // Initial pairing precondition (fixture property; independent of the run).
    if (cfg.kind == DemoCaseKind::ExactPairing) {
        const bool exact0 = pairing_is_exact(source_pts, target_pts, T_initial,
                                             cfg.max_distance_mm);
        B.crit_ge("initial_pairing_exact", "numerical", "1", exact0 ? 1.0 : 0.0, 1.0);
        B.crit_le("initial_max_point_displacement_below_half_min_separation",
                  "numerical", "mm", init_pt_disp_max, 0.5 * d_min);
    } else if (cfg.kind == DemoCaseKind::ExactMulti) {
        const bool exact0 = pairing_is_exact(source_pts, target_pts, T_initial,
                                             cfg.max_distance_mm);
        B.crit_ge("initial_pairing_not_exact", "numerical", "1", exact0 ? 0.0 : 1.0, 1.0);
    }

    // Result-dependent evaluation.
    std::optional<double> v_rot, v_trans, v_rms, v_max, v_orth, v_det, v_inv_r,
        v_inv_t, v_cnt_diff, v_fit_diff, v_rmse_diff, v_final_fit, v_final_rmse,
        v_bf_fit, v_bf_rmse, v_bf_cnt, v_final_cnt, v_u;
    std::optional<double> v_rmse_incr, v_exact_final, v_tau_ratio;
    std::optional<double> b_rot_v, b_t_v, b_fit_v, b_disp_v;
    bool all_accepted = false;
    bool exact_final = false;
    std::vector<std::string> notes;

    if (success) {
        const RigidTransform& T_est = icp_result.T_scan_to_cad_est;
        const Matrix3d& R = T_est.rotation();
        v_orth = (R.transpose() * R - Matrix3d::Identity()).cwiseAbs().maxCoeff();
        v_det = std::abs(R.determinant() - 1.0);
        const Eigen::Matrix4d prod = T_est.homogeneous() * T_est.inverse().homogeneous();
        v_inv_r = (prod.topLeftCorner<3, 3>() - Matrix3d::Identity()).cwiseAbs().maxCoeff();
        v_inv_t = prod.topRightCorner<3, 1>().cwiseAbs().maxCoeff();

        v_rot = geodesic_rad(T_true.rotation(), R);
        v_trans = (T_est.translation_mm() - T_true.translation_mm()).norm();
        double sum2 = 0.0, mx = 0.0;
        for (const Vector3d& p : source_pts) {
            const double d = (T_est.apply(p) - T_true.apply(p)).norm();
            sum2 += d * d;
            mx = std::max(mx, d);
        }
        v_rms = std::sqrt(sum2 / static_cast<double>(source_pts.size()));
        v_max = mx;

        const IcpEvaluation& fe = icp_result.final_evaluation;
        const BruteEval bf = brute_eval(source_pts, target_pts, T_est, cfg.max_distance_mm);
        v_final_cnt = static_cast<double>(fe.accepted_count);
        v_bf_cnt = static_cast<double>(bf.accepted);
        v_final_fit = fe.fitness;
        v_final_rmse = fe.inlier_rmse_mm;
        v_bf_fit = bf.fitness;
        v_bf_rmse = bf.rmse;
        v_cnt_diff = std::abs(static_cast<double>(fe.accepted_count) -
                              static_cast<double>(bf.accepted));
        v_fit_diff = fe.fitness ? std::optional<double>(std::abs(*fe.fitness - bf.fitness))
                                : std::nullopt;
        if (fe.inlier_rmse_mm && bf.rmse) {
            v_rmse_diff = std::abs(*fe.inlier_rmse_mm - *bf.rmse);
        }

        // RMSE series and the all-accepted condition.
        all_accepted = diag.initial_evaluation &&
                       diag.initial_evaluation->accepted_count == source_pts.size();
        double max_incr = -std::numeric_limits<double>::infinity();
        if (diag.initial_evaluation && diag.initial_evaluation->inlier_rmse_mm) {
            double prev = *diag.initial_evaluation->inlier_rmse_mm;
            for (const auto& rec : diag.iterations) {
                if (!rec.post_update || !rec.post_update->inlier_rmse_mm ||
                    rec.post_update->accepted_count != source_pts.size()) {
                    all_accepted = false;
                    break;
                }
                max_incr = std::max(max_incr, *rec.post_update->inlier_rmse_mm - prev);
                prev = *rec.post_update->inlier_rmse_mm;
            }
        } else {
            all_accepted = false;
        }
        if (all_accepted && n > 0) v_rmse_incr = max_incr;
        if (!all_accepted) {
            notes.push_back(
                "RMSE non-increase is not asserted: not every source point was "
                "accepted throughout the evaluated sequence");
        }

        // Exact-pairing numerical recovery (conditional on verified pairing).
        if (exact_kind) {
            const double b_angle = angle_bound(source_pts, m);
            exact_final = false;
            std::size_t u = n;
            // Transform after j completed updates, reproduced by a rerun.
            auto transform_after = [&](std::size_t j, RigidTransform& out) -> bool {
                if (j == 0) {
                    out = T_initial;
                    return true;
                }
                IcpParameters p2 = params;
                p2.max_iterations = j;
                IcpResult r2;
                IcpDiagnostics d2;
                (void)registration::run_icp_point_to_point(source, target, T_initial,
                                                           p2, r2, d2);
                if (d2.outcome != IcpOutcome::NotConverged ||
                    !d2.has_last_evaluated_transform) {
                    return false;
                }
                out = d2.last_evaluated_transform;
                return true;
            };
            auto exact_at = [&](std::size_t j, bool& ok) -> bool {
                RigidTransform Tj;
                ok = transform_after(j, Tj);
                return ok && pairing_is_exact(source_pts, target_pts, Tj,
                                              cfg.max_distance_mm);
            };
            bool rerun_ok = n >= 1;
            std::size_t j0 = 0;
            if (rerun_ok) {
                bool ok = true;
                const bool at_last = exact_at(n - 1, ok);
                rerun_ok = ok;
                exact_final = rerun_ok && at_last;
                if (exact_final) {
                    const bool at_0 = exact_at(0, ok);
                    if (at_0) {
                        j0 = 0;
                    } else {
                        // Smallest j with exact pairing, by bisection (pairing
                        // exactness is assumed monotone once reached; the
                        // endpoints are verified).
                        std::size_t lo = 0, hi = n - 1;
                        while (hi - lo > 1) {
                            const std::size_t mid = lo + (hi - lo) / 2;
                            bool ok2 = true;
                            if (exact_at(mid, ok2)) hi = mid; else lo = mid;
                            if (!ok2) {
                                rerun_ok = false;
                                break;
                            }
                        }
                        j0 = hi;
                    }
                }
            }
            if (!rerun_ok) {
                return Status::error("failed to reproduce intermediate transforms");
            }
            v_exact_final = exact_final ? 1.0 : 0.0;
            if (exact_final) {
                u = n - j0;
                v_u = static_cast<double>(u);
                b_rot_v = rot_bound(b_angle, u);
                b_t_v = trans_bound(b_angle, m, u);
                b_fit_v = b_angle * max_norm(source_pts) + *b_t_v;
                b_disp_v = *b_rot_v * max_norm(source_pts) + *b_t_v;
                v_tau_ratio = std::min(cfg.rotation_threshold_rad / rot_bound(b_angle, 1),
                                       cfg.translation_threshold_mm /
                                           trans_bound(b_angle, m, 1));
            } else {
                notes.push_back(
                    "exact numerical recovery claim withheld: the pairing at the "
                    "transform before the final update is not the exact pairing");
            }
        }
    }

    // Result metrics (unavailable on failure).
    B.rec.pose_errors_available = success;
    B.metric("iteration_count", "count", success ? std::optional<double>(static_cast<double>(n)) : std::nullopt);
    B.metric("rotation_error_rad", "rad", v_rot);
    B.metric("rotation_error_deg", "deg",
             v_rot ? std::optional<double>(*v_rot * 180.0 / kPi) : std::nullopt);
    B.metric("translation_error_mm", "mm", v_trans);
    B.metric("rms_point_displacement_mm", "mm", v_rms);
    B.metric("max_point_displacement_mm", "mm", v_max);
    B.metric("final_accepted_count", "count", v_final_cnt);
    B.metric("final_fitness", "1", v_final_fit);
    B.metric("final_inlier_rmse_mm", "mm", v_final_rmse);
    B.metric("brute_force_accepted_count", "count", v_bf_cnt);
    B.metric("brute_force_fitness", "1", v_bf_fit);
    B.metric("brute_force_inlier_rmse_mm", "mm", v_bf_rmse);
    B.metric("exact_update_count_u", "count", v_u);
    B.metric("safety_factor_rotation", "1", ratio(b_rot_v, v_rot));
    B.metric("safety_factor_translation", "1", ratio(b_t_v, v_trans));
    B.metric("safety_factor_final_rmse", "1", ratio(b_fit_v, v_final_rmse));

    // Criteria. Numerical validity and final-metric agreement (all kinds).
    B.crit_le("rotation_orthonormality_residual", "numerical", "1", v_orth, kC * kEps);
    B.crit_le("rotation_determinant_residual", "numerical", "1", v_det, kC * kEps);
    B.crit_le("inverse_composition_rotation_residual", "numerical", "1", v_inv_r, kC * kEps);
    B.crit_le("inverse_composition_translation_residual_mm", "numerical", "mm", v_inv_t,
              kC * kEps * s);
    B.crit_le("final_correspondence_count_difference", "numerical", "count", v_cnt_diff, 0.0);
    B.crit_le("final_fitness_difference", "numerical", "1", v_fit_diff, 0.0);
    B.crit_le("final_rmse_difference_mm", "numerical", "mm", v_rmse_diff, kC * kEps * m);
    if (success && all_accepted) {
        B.crit_le("rmse_non_increasing_max_increase_mm", "numerical", "mm", v_rmse_incr,
                  kC * kEps * s);
    }
    if (exact_kind) {
        if (cfg.kind == DemoCaseKind::ExactMulti) {
            B.crit_ge("updates_at_least_three", "numerical", "count",
                      success ? std::optional<double>(static_cast<double>(n)) : std::nullopt,
                      3.0);
        }
        B.crit_ge("final_update_pairing_exact", "numerical", "1", v_exact_final, 1.0);
        if (!success || v_exact_final == 1.0) {
            B.crit_ge("stopping_thresholds_over_10x_single_update_bound", "numerical", "1",
                      v_tau_ratio, 10.0);
            B.crit_le("rotation_error_rad", "numerical", "rad", v_rot, b_rot_v);
            B.crit_le("translation_error_mm", "numerical", "mm", v_trans, b_t_v);
            B.crit_le("max_point_displacement_mm", "numerical", "mm", v_max, b_disp_v);
            B.crit_le("final_inlier_rmse_mm", "numerical", "mm", v_final_rmse, b_fit_v);
            B.crit_ge("final_fitness", "numerical", "1", v_final_fit, 1.0);
        } else {
            for (const char* nm : {"stopping_thresholds_over_10x_single_update_bound",
                                   "rotation_error_rad", "translation_error_mm",
                                   "max_point_displacement_mm", "final_inlier_rmse_mm",
                                   "final_fitness"}) {
                B.crit_failed(nm, "numerical", "", std::nullopt);
            }
        }
    }
    if (cfg.kind != DemoCaseKind::ExactPairing) {
        B.crit_le("practical_final_inlier_rmse_mm", practical_cat, "mm", v_final_rmse,
                  cfg.practical_rmse_factor * h_mm);
        B.crit_le("practical_translation_error_mm", practical_cat, "mm", v_trans,
                  cfg.practical_translation_factor * h_mm);
        B.crit_le("practical_rotation_error_rad", practical_cat, "rad", v_rot,
                  cfg.practical_rotation_factor * h_mm / L_mm);
    }

    // Overall classification.
    bool declared_ok = success;
    std::optional<bool> practical_ok = success ? std::optional<bool>(true) : std::nullopt;
    for (const EvaluationCriterion& c : B.rec.criteria) {
        const bool fallback = c.category == "practical_fallback";
        if (fallback) {
            if (!c.passed.value_or(false) && practical_ok) practical_ok = false;
            continue;
        }
        if (c.category == "practical" && practical_ok && !c.passed.value_or(false)) {
            practical_ok = false;
        }
        if (!c.passed.value_or(false)) declared_ok = false;
    }
    if (!success) practical_ok = std::nullopt;
    if (cfg.kind == DemoCaseKind::ExactPairing) practical_ok = std::nullopt;
    B.rec.demonstration_passed = declared_ok;
    B.rec.practical_criteria_passed = practical_ok;
    notes.push_back("controlled local-registration experiment: T_initial = D_initial . "
                    "T_true is constructed by the harness from ground truth; the "
                    "estimator receives only source, target, T_initial and configuration");
    if (cfg.kind == DemoCaseKind::Independent) {
        notes.push_back("h = sqrt(surface_area / target_count) is a sampling-scale "
                        "estimate, not a guaranteed nearest-neighbour distance; "
                        "practical criteria are fixture-specific regression criteria, "
                        "not manufacturing tolerances");
    }
    if (!success) {
        notes.push_back("registration failed: no estimated transform is exported");
    }
    B.rec.notes = notes;

    // ---- serialization ----------------------------------------------------------------
    RegistrationSummaryInput in;
    in.description.case_name = cfg.name;
    in.description.case_kind = kind_name(cfg.kind);
    in.description.cad_file_name = std::filesystem::path(cad_path).filename().string();
    in.description.target_source = target_source;
    in.description.scan_point_count = source_pts.size();
    in.description.target_point_count = target_pts.size();
    in.description.scan_seed = cfg.scan_seed;
    if (!exact_kind) in.description.target_seed = cfg.target_seed;
    in.description.rng_engine = SeededRng::engine_id();
    in.description.fixture_scale_mm = s;
    in.description.norm_scale_mm = m;
    in.description.perturbation_axis = cfg.perturbation_axis.normalized();
    in.description.perturbation_rotation_rad = pert_rot;
    in.description.perturbation_center_mm = centroid;
    in.description.perturbation_translation_mm = pert_trans * t_dir;
    in.icp = params;
    in.outcome = diag.outcome;
    in.iteration_count = n;
    in.failure_iteration = diag.failure_iteration;
    in.T_initial = T_initial;
    in.initial_evaluation = diag.initial_evaluation;
    if (success) {
        in.T_scan_to_cad_est = icp_result.T_scan_to_cad_est;
        in.final_evaluation = icp_result.final_evaluation;
    }
    in.evaluation = B.rec;

    std::string summary_json, convergence_csv;
    st = serialize_registration_summary(in, summary_json);
    if (!st.is_ok()) return st;
    st = serialize_convergence_csv(diag, convergence_csv);
    if (!st.is_ok()) return st;

    // ---- publication (summary last) -----------------------------------------------------
    if (!std::filesystem::create_directory(case_dir, ec) || ec) {
        return Status::error("cannot create case directory: " + case_dir);
    }
    DemoCaseResult res;
    res.name = cfg.name;
    res.case_dir = case_dir;
    auto fail = [&](const Status& e) {
        std::error_code ec2;
        std::filesystem::remove_all(case_dir, ec2);
        return e;
    };
    auto ply = [&](const std::string& file, const Points& pts,
                   const RigidTransform* T) -> Status {
        PointCloud c;
        Status s2 = T ? transformed_cloud(pts, *T, c) : make_cloud(pts, c);
        if (!s2.is_ok()) return s2;
        const std::string p = (std::filesystem::path(case_dir) / file).string();
        if (path_exists(p)) return Status::error("artifact exists: " + p);
        s2 = write_ply_point_cloud(p, c);
        if (s2.is_ok()) res.artifact_paths.push_back(p);
        return s2;
    };
    if (!(st = ply("cad_reference.ply", target_pts, nullptr)).is_ok()) return fail(st);
    if (!(st = ply("scan_original.ply", source_pts, nullptr)).is_ok()) return fail(st);
    if (!(st = ply("scan_initial_in_cad.ply", source_pts, &T_initial)).is_ok()) return fail(st);
    if (success) {
        if (!(st = ply("scan_final_in_cad.ply", source_pts, &icp_result.T_scan_to_cad_est))
                 .is_ok()) {
            return fail(st);
        }
    }
    const std::string csv_path = (std::filesystem::path(case_dir) / "convergence.csv").string();
    if (!(st = write_text_exclusive(csv_path, convergence_csv)).is_ok()) return fail(st);
    res.artifact_paths.push_back(csv_path);
    const std::string sum_path =
        (std::filesystem::path(case_dir) / "registration_summary.json").string();
    if (!(st = write_text_exclusive(sum_path, summary_json)).is_ok()) return fail(st);
    res.artifact_paths.push_back(sum_path);

    res.icp_outcome = diag.outcome;
    res.icp_success = success;
    res.demonstration_passed = B.rec.demonstration_passed;
    res.iteration_count = n;
    res.summary_json = std::move(summary_json);
    res.convergence_csv = std::move(convergence_csv);
    result = std::move(res);
    return Status::ok();
}

Status run_registration_demo(const std::string& cad_path, const std::string& out_root,
                             const std::vector<DemoCaseConfig>& cases,
                             std::vector<DemoCaseResult>& results) {
    if (path_exists(out_root)) {
        return Status::error("output root already exists: " + out_root);
    }
    std::error_code ec;
    std::filesystem::create_directories(out_root, ec);
    if (ec) return Status::error("cannot create output root: " + out_root);
    std::vector<DemoCaseResult> out;
    for (const DemoCaseConfig& c : cases) {
        DemoCaseResult r;
        const Status st = run_registration_demo_case(cad_path, out_root, c, r);
        if (!st.is_ok()) return st;
        out.push_back(std::move(r));
    }
    results = std::move(out);
    return Status::ok();
}

}  // namespace scan_to_cad::validation
