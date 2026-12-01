#include "validation/scan_quality_experiments.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <ctime>
#include <limits>
#include <sstream>

#include "cad/mesh_validation.hpp"
#include "core/rng.hpp"
#include "core/units.hpp"
#include "inspection/inspection_verdict.hpp"
#include "io/stl_loader.hpp"
#include "report/inspection_report.hpp"
#include "report/json_writer.hpp"
#include "sim/scan_simulator.hpp"
#include "validation/scan_quality_metrics.hpp"

namespace scan_to_cad::validation {

namespace {

constexpr double kC = 100.0;  // SPEC §15.1 multiplier
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kTopFaceAreaMm2 = 1000.0;
constexpr double kBoxAreaMm2 = 3300.0;
constexpr double kGaussianRatio = 2.5;  // R / sigma of the existing fixture
const Eigen::Vector3d kDefectCentre(10.0, 12.5, 10.0);
constexpr std::size_t kMaxDiscrepanciesPerRun = 25;

// Same transform as scripts/run_simulate_demo.sh (deviation_validation.cpp).
constexpr double kDemoTransform[16] = {
    0.8660254037844387, -0.49240387650610395, 0.08682408883346515, 12.5,
    0.49999999999999994, 0.8528685319524433, -0.1503837331804353, -7.25,
    0.0, 0.17364817766693033, 0.984807753012208, 30.0,
    0.0, 0.0, 0.0, 1.0};
constexpr double kRotationTolerance = 2.2e-14;

std::string num(double v) {
    char buf[64];
    const auto r = std::to_chars(buf, buf + sizeof buf, v);
    return std::string(buf, r.ptr);
}

// Ordered (name, value) columns; header and values come from the same code.
class Cols {
public:
    void s(const std::string& k, const std::string& v) { c_.emplace_back(k, v); }
    void u(const std::string& k, std::size_t v) { c_.emplace_back(k, std::to_string(v)); }
    void b(const std::string& k, bool v) { c_.emplace_back(k, v ? "1" : "0"); }
    void d(const std::string& k, double v) {
        if (!std::isfinite(v)) bad_ = true;
        c_.emplace_back(k, num(v));
    }
    void od(const std::string& k, const std::optional<double>& v) {
        if (v) d(k, *v); else c_.emplace_back(k, "NA");
    }
    void summary(const std::string& p, const ErrorSummary& e) {
        u(p + "_n", e.n);
        od(p + "_bias", e.bias);
        od(p + "_mae", e.mae);
        od(p + "_rmse", e.rmse);
        od(p + "_p50abs", e.p50_abs);
        od(p + "_p95abs", e.p95_abs);
        od(p + "_p99abs", e.p99_abs);
        od(p + "_maxabs", e.max_abs);
        od(p + "_min", e.min_signed);
        od(p + "_max", e.max_signed);
        d(p + "_sum", e.sum);
        d(p + "_sumsq", e.sum_sq);
        d(p + "_sumabs", e.sum_abs);
    }
    void confusion(const std::string& p, const ConfusionCounts& c, bool with_boundary_split = true) {
        static const char* ref[3] = {"pos", "neg", "bnd"};
        static const char* out[3] = {"out", "in", "unres"};
        for (int r = 0; r < 3; ++r) {
            for (int o = 0; o < 3; ++o) u(p + "_" + ref[r] + "_" + out[o], c.n[r][o]);
        }
        (void)with_boundary_split;
        u(p + "_unres_indeterminate", c.unresolved_indeterminate);
        u(p + "_unres_query_failed", c.unresolved_query_failed);
        u(p + "_unres_non_finite", c.unresolved_non_finite);
        u(p + "_total", c.total());
        od(p + "_precision_resolved", c.precision_resolved());
        od(p + "_recall_resolved", c.recall_resolved());
        od(p + "_recall_conservative", c.recall_conservative());
        od(p + "_fpr_resolved", c.fpr_resolved());
        od(p + "_unres_rate_pos", c.unresolved_rate_positive());
        od(p + "_unres_rate_neg", c.unresolved_rate_negative());
    }
    std::vector<std::pair<std::string, std::string>> c_;
    bool bad_ = false;
};

// Sign-state accounting of one population; the seven classes sum to n.
struct SignStates {
    std::size_t query_failed = 0, non_finite = 0, not_attempted = 0, ambiguous = 0;
    std::size_t det_zero = 0, det_nonzero = 0, unexpected = 0;
    [[nodiscard]] std::size_t total() const {
        return query_failed + non_finite + not_attempted + ambiguous + det_zero + det_nonzero +
               unexpected;
    }
    void add_to(Cols& c, const std::string& p) const {
        c.u(p + "_sign_query_failed", query_failed);
        c.u(p + "_sign_non_finite", non_finite);
        c.u(p + "_sign_not_attempted", not_attempted);
        c.u(p + "_sign_ambiguous", ambiguous);
        c.u(p + "_sign_det_zero", det_zero);
        c.u(p + "_sign_det_nonzero", det_nonzero);
        c.u(p + "_sign_unexpected", unexpected);
        c.u(p + "_sign_total", total());
    }
};

double rho_top(std::size_t n) {
    return static_cast<double>(n) * (kTopFaceAreaMm2 / kBoxAreaMm2) / kTopFaceAreaMm2;
}

const char* profile_name(DefectKind k) {
    switch (k) {
        case DefectKind::None: return "none";
        case DefectKind::Bump: return "gaussian";
        case DefectKind::Pocket: return "pocket";
    }
    return "none";
}

CellSpec cell(const std::string& group, const std::string& id, DefectKind kind, double amp,
              double radius, std::size_t n, double noise, double outliers) {
    CellSpec c;
    c.group = group;
    c.id = id;
    c.profile = kind;
    c.amplitude_mm = amp;
    c.support_radius_mm = radius;
    c.sample_count = n;
    c.noise_sigma_mm = noise;
    c.outlier_fraction = outliers;
    return c;
}

Prediction prediction_of(const PointToleranceClassification& p) {
    switch (p.state) {
        case ToleranceState::InTolerance: return Prediction::InTolerance;
        case ToleranceState::OutOfTolerance: return Prediction::OutOfTolerance;
        case ToleranceState::Indeterminate: return Prediction::Indeterminate;
        case ToleranceState::Unavailable:
            return p.reason == ToleranceReason::ExcludedNonFinite ? Prediction::NonFinite
                                                                  : Prediction::QueryFailed;
    }
    return Prediction::QueryFailed;
}

const char* prediction_name(Prediction p) {
    switch (p) {
        case Prediction::OutOfTolerance: return "OUT";
        case Prediction::InTolerance: return "IN";
        case Prediction::Indeterminate: return "INDETERMINATE";
        case Prediction::QueryFailed: return "QUERY_FAILED";
        case Prediction::NonFinite: return "NON_FINITE";
    }
    return "?";
}
const char* label_name(RefLabel l) {
    return l == RefLabel::Positive ? "POSITIVE" : (l == RefLabel::Negative ? "NEGATIVE" : "BOUNDARY");
}

}  // namespace

SeedSet seeds_for(int k) {
    const std::uint64_t kk = static_cast<std::uint64_t>(k);
    return SeedSet{1000 + kk, 2000 + kk, 3000 + kk};
}

int seeds_of(const CellSpec&) { return kSeedsPerCell; }

std::vector<CellSpec> experiment_cells() {
    std::vector<CellSpec> v;
    // E: extent x amplitude, Gaussian, noiseless, N = 20000.
    for (const double a : {0.225, 0.275, 0.35, 0.50}) {
        for (const double r : {2.0, 3.5, 5.0}) {
            v.push_back(cell("E", "E_A" + num(a) + "_R" + num(r), DefectKind::Bump, a, r, 20000,
                             0.0, 0.0));
        }
    }
    // P: extent x density, flat pocket -0.5, noiseless.
    for (const double r : {1.0, 1.5, 2.5}) {
        for (const std::size_t n : {5000u, 10000u, 20000u, 40000u}) {
            v.push_back(cell("P", "P_R" + num(r) + "_N" + std::to_string(n), DefectKind::Pocket,
                             -0.5, r, n, 0.0, 0.0));
        }
    }
    // N: amplitude x noise, pocket R = 2.5, N = 20000.
    for (const double a : {-0.125, -0.225, -0.275, -0.50}) {
        for (const double s : {0.0, 0.05, 0.10}) {
            v.push_back(cell("N", "N_A" + num(a) + "_s" + num(s), DefectKind::Pocket, a, 2.5,
                             20000, s, 0.0));
        }
    }
    // Z: defect-free noise x density.
    for (const double s : {0.05, 0.075, 0.10, 0.125}) {
        for (const std::size_t n : {20000u, 80000u}) {
            v.push_back(cell("Z", "Z_s" + num(s) + "_N" + std::to_string(n), DefectKind::None, 0.0,
                             0.0, n, s, 0.0));
        }
    }
    // O: outliers, with and without a defect.
    for (const bool bump : {false, true}) {
        for (const double f : {0.0, 0.001, 0.01, 0.05}) {
            v.push_back(cell("O", std::string("O_") + (bump ? "bump" : "none") + "_f" + num(f),
                             bump ? DefectKind::Bump : DefectKind::None, bump ? 0.5 : 0.0,
                             bump ? 5.0 : 0.0, 20000, 0.0, f));
        }
    }
    // A: measurement accuracy with the known non-trivial transform.
    for (const bool bump : {true, false}) {
        for (const double s : {0.02, 0.05, 0.10}) {
            CellSpec c = cell("A", std::string("A_") + (bump ? "bump" : "pocket") + "_s" + num(s),
                              bump ? DefectKind::Bump : DefectKind::Pocket, bump ? 0.5 : -0.5, 5.0,
                              20000, s, 0.0);
            c.demo_transform = true;
            v.push_back(c);
        }
    }
    {
        CellSpec c = cell("A", "A_bump_s0.05_f0.01", DefectKind::Bump, 0.5, 5.0, 20000, 0.05, 0.01);
        c.demo_transform = true;
        v.push_back(c);
    }
    // C1: density and coverage, full visibility, defect-free.
    for (const std::size_t n : {1000u, 2500u, 5000u, 10000u}) {
        v.push_back(cell("C1", "C1_N" + std::to_string(n), DefectKind::None, 0.0, 0.0, n, 0.0, 0.0));
    }
    // C2: partial observation, bump 0.5 / R 5.
    for (int view = 1; view <= 3; ++view) {
        CellSpec c = cell("C2", "C2_V" + std::to_string(view), DefectKind::Bump, 0.5, 5.0, 20000,
                          0.0, 0.0);
        c.view = view;
        v.push_back(c);
    }
    return v;
}

std::optional<double> expected_exceedance_count(const CellSpec& c) {
    if (c.profile == DefectKind::None) return std::nullopt;
    const double t = kExpToleranceMm;
    const double a = std::fabs(c.amplitude_mm);
    if (a <= t) return 0.0;
    const double rho = rho_top(c.sample_count);
    const double pi = std::acos(-1.0);
    if (c.profile == DefectKind::Pocket) {
        return rho * pi * c.support_radius_mm * c.support_radius_mm;
    }
    const double sigma = c.support_radius_mm / kGaussianRatio;
    const double eb = std::exp(-c.support_radius_mm * c.support_radius_mm / (2.0 * sigma * sigma));
    const double ea = (t / a) * (1.0 - eb) + eb;
    const double r2 = -2.0 * sigma * sigma * std::log(ea);
    return rho * pi * r2;
}

std::vector<std::string> pilot_run_ids() {
    return {"E_A0.225_R5:1", "E_A0.35_R3.5:1", "P_R1_N5000:1",       "N_A-0.225_s0.05:1",
            "Z_s0.1_N20000:1", "O_bump_f0.01:1", "A_bump_s0.05:1",   "A_bump_s0.05_f0.01:1",
            "C1_N2500:1",      "C2_V2:1"};
}

Status ExperimentContext::build(const std::string& cad_path) {
    Status s = load_stl(cad_path, LengthUnit::Millimetre, mesh);
    if (!s.is_ok()) return s;
    MeshValidationReport report;
    s = validate_mesh(mesh, report);
    if (!s.is_ok()) return s;
    MeshDistanceOutcome mo = MeshDistanceOutcome::InvalidInput;
    s = MeshDistanceIndex::build(mesh, 1, index, mo);
    if (!s.is_ok()) return s;
    s = MeshPseudonormals::build(mesh, report, pseudonormals);
    if (!s.is_ok()) return s;
    s = select_deviation_mode(report, mesh, index, pseudonormals, decision);
    if (!s.is_ok()) return s;
    if (decision.mode != DeviationMode::Signed) {
        return Status::error("scan-quality experiments: the CAD fixture is not SIGNED eligible");
    }
    return Status::ok();
}

Status run_experiment(const ExperimentContext& ctx, const CellSpec& cell_spec, int k,
                      RunRecord& out) {
    const std::clock_t c0 = std::clock();
    RunRecord rec;
    rec.run_id = cell_spec.id + ":" + std::to_string(k);
    const SeedSet seeds = seeds_for(k);
    const TriangleMesh& mesh = ctx.mesh;
    const double t = kExpToleranceMm;

    // ---- Simulation (ground truth stays in this function) -----------------
    SimulationConfig cfg;
    cfg.sample_count = cell_spec.sample_count;
    cfg.seed = seeds.sampling;
    if (cell_spec.demo_transform) {
        Eigen::Matrix4d M;
        for (int i = 0; i < 16; ++i) M(i / 4, i % 4) = kDemoTransform[i];
        Status s = RigidTransform::from_homogeneous(M, kRotationTolerance, cfg.T_scan_to_cad_true);
        if (!s.is_ok()) return s;
    }
    const RigidTransform T = cfg.T_scan_to_cad_true;
    if (cell_spec.profile != DefectKind::None) {
        DefectSpec d;
        d.centre_face = 3;
        d.centre_barycentric = Barycentric{0.25, 0.25, 0.5};
        d.support_radius_mm = cell_spec.support_radius_mm;
        d.coplanarity_angle_tolerance_rad = 1e-6;
        d.coplanarity_distance_tolerance_mm = 1e-9;
        d.amplitude_mm = cell_spec.amplitude_mm;
        if (cell_spec.profile == DefectKind::Bump) {
            d.id = "bump1";
            d.profile = DefectProfile::GAUSSIAN;
            d.sigma_mm = cell_spec.support_radius_mm / kGaussianRatio;
        } else {
            d.id = "pocket1";
            d.profile = DefectProfile::FLAT_POCKET;
        }
        cfg.defects.push_back(d);
    }
    ScannerImperfections imp;
    imp.noise_sigma_mm = cell_spec.noise_sigma_mm;
    imp.noise_seed = seeds.noise;
    imp.outlier_fraction = cell_spec.outlier_fraction;
    imp.outlier_seed = seeds.outlier;
    if (cell_spec.view != 0) {
        imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
        imp.visibility.grazing_tolerance = 0.1;
        imp.visibility.view_direction_scan =
            cell_spec.view == 1   ? Eigen::Vector3d(0.0, 0.0, -1.0)
            : cell_spec.view == 2 ? Eigen::Vector3d(0.0, -0.3, -1.0)
                                  : Eigen::Vector3d(-0.3, -0.3, -1.0);
    }
    PointCloud scan;
    ScannerSimulationGroundTruth truth;
    Status s = simulate_scan(mesh, cfg, imp, scan, truth);
    if (!s.is_ok()) return s;
    const std::size_t n_total = scan.size();
    const std::size_t n_in = truth.realization.visible_count;
    const std::size_t n_out = truth.realization.outlier_count;
    if (n_in + n_out != n_total || truth.scan_points.size() != n_total) {
        return Status::error(rec.run_id + ": scan size does not match the simulator record");
    }
    for (std::size_t i = 0; i < n_total; ++i) {
        const bool inlier = truth.scan_points[i].role == ScanPointRole::INLIER;
        if (inlier != (i < n_in)) {
            return Status::error(rec.run_id + ": inliers do not precede outliers");
        }
    }

    // ---- Production chain (receives no ground truth) ----------------------
    DeviationOutcome uo = DeviationOutcome::InvalidInput;
    UnsignedDeviationResult u;
    s = compute_unsigned_deviation(scan, T, mesh, ctx.index, u, uo);
    if (!s.is_ok()) return s;
    SignedOutcome so = SignedOutcome::InvalidInput;
    SignedDeviationResult g;
    s = compute_signed_deviation(u, mesh, ctx.pseudonormals, ctx.decision, g, so);
    if (!s.is_ok()) return s;
    ToleranceBand band;
    s = ToleranceBand::create_symmetric(t, band);
    if (!s.is_ok()) return s;
    ToleranceClassificationResult cls;
    s = classify_tolerance(u, g, mesh, ctx.decision, band, cls);
    if (!s.is_ok()) return s;
    const DefectGroupingParameters grouping{kExpClusterRadiusMm, kExpMinRegionPoints};
    const CoverageParameters coverage{kExpCoverageSamples, kExpCoverageSeed, kExpCoverageRadiusMm,
                                      kExpCoverageMinSupport, kExpCoverageMinFraction};
    const InspectionInputs inputs{mesh, u, g, ctx.decision, band, cls, std::nullopt, grouping, coverage};
    InspectionResult result;
    s = run_inspection(RegistrationGate::Succeeded, &inputs, result);
    if (!s.is_ok()) return s;

    // ---- Numerical bound and guard (SPEC §15.1 convention) ----------------
    double scale = mesh_coordinate_scale_mm(mesh);
    std::vector<Eigen::Vector3d> q_obs(n_total);  // noisy observed point, CAD frame
    for (std::size_t i = 0; i < n_total; ++i) {
        q_obs[i] = T.apply(scan.point_mm(i));
        scale = std::max(scale, scan.point_mm(i).cwiseAbs().maxCoeff());
        scale = std::max(scale, q_obs[i].cwiseAbs().maxCoeff());
    }
    const double B = kC * kEps * scale;
    const double guard = 2.0 * B;

    // ---- Per-point comparison --------------------------------------------
    const std::vector<std::string>& defect_id = truth.sample_truth.defected.defect_id;
    const std::vector<double>& delta_all = truth.sample_truth.defected.displacement_mm;
    const std::vector<Eigen::Vector3d>& q_def_all = truth.sample_truth.defected.defected_cad_mm;

    std::vector<double> alg_s, noise_s, total_s, alg_m, noise_m, total_m, total_s_D, total_m_D,
        inj_s, inj_m;
    ConfusionCounts m1_in, m1_out, m2_in, geo_ref;
    SignStates sign_in, sign_out;
    std::vector<char> geo(n_total, 0);
    std::vector<RefLabel> lab_def(n_total, RefLabel::Negative);
    std::vector<double> abs_obs(n_total, 0.0);  // |d_obs| (inliers and outliers)
    std::size_t injected = 0, justified = 0, geo_count = 0, geo_valid = 0, n_def_pos = 0,
                n_def_bnd = 0, n_obs_pos_in = 0;
    std::size_t n_disc_mag = 0, n_disc_signed = 0, n_disc_m1 = 0, n_disc_unres = 0;
    double peak_sampled = 0.0, peak_sampled_delta = 0.0, peak_obs = 0.0, peak_est = 0.0;
    Fnv64 h_nominal, h_noise, h_inlier_scan;
    bool acct_ok = true;

    const auto add_disc = [&](const std::string& kind, std::size_t i, bool inlier,
                              const std::string& detail) {
        if (rec.discrepancies.size() >= kMaxDiscrepanciesPerRun) return;
        Discrepancy d;
        d.run_id = rec.run_id;
        d.kind = kind;
        d.scan_index = i;
        d.role = inlier ? "INLIER" : "OUTLIER";
        d.observed_cad_mm = q_obs[i];
        d.analytic_signed_distance_mm = analytic_box_signed_distance(q_obs[i]);
        const PointDeviation& pd = u.points[i];
        if (pd.is_valid()) {
            d.estimated_unsigned_mm = pd.measurement->distance_mm;
            d.face = pd.measurement->face;
        }
        if (g.points[i].signed_measurement) {
            d.estimated_signed_mm = g.points[i].signed_measurement->signed_distance_mm;
        }
        d.detail = detail;
        rec.discrepancies.push_back(std::move(d));
    };

    for (std::size_t i = 0; i < n_total; ++i) {
        const bool inlier = i < n_in;
        const double d_obs = analytic_box_signed_distance(q_obs[i]);
        abs_obs[i] = std::fabs(d_obs);
        const RefLabel l_obs = reference_label(d_obs, t, t, guard);
        const PointDeviation& pd = u.points[i];
        const PointSignedDeviation& ps = g.points[i];
        const Prediction pred = prediction_of(cls.points[i]);
        // Sign state.
        SignStates& st = inlier ? sign_in : sign_out;
        if (!pd.is_valid()) {
            if (pd.validity == DeviationValidity::NonFinitePoint) ++st.non_finite;
            else ++st.query_failed;
        } else if (ps.sign_state == SignState::NotAttempted) {
            ++st.not_attempted;
        } else if (ps.sign_state == SignState::Ambiguous) {
            ++st.ambiguous;
        } else if (ps.sign_state == SignState::Determined && ps.signed_measurement) {
            if (ps.signed_measurement->side == SideOfSurface::OnSurface) ++st.det_zero;
            else ++st.det_nonzero;
        } else {
            ++st.unexpected;
        }
        (inlier ? m1_in : m1_out).add(l_obs, pred);
        // Unexpected pipeline behaviour is recorded, never dropped.
        if (l_obs != RefLabel::Boundary &&
            ((l_obs == RefLabel::Positive && pred == Prediction::InTolerance) ||
             (l_obs == RefLabel::Negative && pred == Prediction::OutOfTolerance))) {
            ++n_disc_m1;
            add_disc("m1_misclassification", i, inlier,
                     std::string("reference=") + label_name(l_obs) + " pipeline=" + prediction_name(pred));
        }
        if (l_obs != RefLabel::Boundary && pred != Prediction::InTolerance &&
            pred != Prediction::OutOfTolerance) {
            ++n_disc_unres;
            add_disc("unresolved_classification", i, inlier,
                     std::string("reference=") + label_name(l_obs) + " pipeline=" + prediction_name(pred));
        }
        if (!inlier) {
            if (pd.is_valid() && std::fabs(pd.measurement->distance_mm - abs_obs[i]) > B) {
                ++n_disc_mag;
                add_disc("magnitude_exceeds_B", i, false, "outlier");
            }
            continue;
        }

        // Inlier quantities.
        const std::size_t sidx = *truth.scan_points[i].source_sample_index;
        const Eigen::Vector3d& q_def = q_def_all[sidx];
        const double delta = delta_all[sidx];
        const double d_def = analytic_box_signed_distance(q_def);
        const RefLabel l_def = reference_label(d_def, t, t, guard);
        lab_def[i] = l_def;
        const bool is_geo = !defect_id[sidx].empty();
        geo[i] = is_geo ? 1 : 0;
        m2_in.add(l_def, pred);
        geo_ref.add(is_geo ? RefLabel::Positive : RefLabel::Negative, pred);
        if (l_def == RefLabel::Positive) ++n_def_pos;
        if (l_def == RefLabel::Boundary) ++n_def_bnd;
        if (l_obs == RefLabel::Positive) ++n_obs_pos_in;
        bool is_justified = false;
        if (delta != 0.0) {
            ++injected;
            is_justified = std::fabs(std::fabs(d_def) - std::fabs(delta)) <= B &&
                           ((d_def > 0.0) == (delta > 0.0));
            if (is_justified) ++justified;
        }
        h_nominal.add_u64(sidx);
        const Eigen::Vector3d nominal = truth.sample_truth.nominal_cad.points.point_mm(sidx);
        for (int a = 0; a < 3; ++a) h_nominal.add_double(nominal[a]);
        for (int a = 0; a < 3; ++a) h_inlier_scan.add_double(scan.point_mm(i)[a]);
        if (cell_spec.noise_sigma_mm > 0.0 && truth.scan_points[i].realized_noise_mm) {
            for (int a = 0; a < 3; ++a) {
                const double z = (*truth.scan_points[i].realized_noise_mm)[a] / cell_spec.noise_sigma_mm;
                h_noise.add_u64(static_cast<std::uint64_t>(std::llround(z * 1000.0)));
            }
        }
        if (is_geo) ++geo_count;

        if (pd.is_valid()) {
            const double a = pd.measurement->distance_mm;
            alg_m.push_back(a - abs_obs[i]);
            noise_m.push_back(abs_obs[i] - std::fabs(d_def));
            total_m.push_back(a - std::fabs(d_def));
            if (is_geo) {
                total_m_D.push_back(a - std::fabs(d_def));
                if (geo_valid == 0) {
                    peak_sampled = std::fabs(d_def);
                    peak_sampled_delta = std::fabs(delta);
                    peak_obs = abs_obs[i];
                    peak_est = a;
                } else {
                    peak_sampled = std::max(peak_sampled, std::fabs(d_def));
                    peak_sampled_delta = std::max(peak_sampled_delta, std::fabs(delta));
                    peak_obs = std::max(peak_obs, abs_obs[i]);
                    peak_est = std::max(peak_est, a);
                }
                ++geo_valid;
            }
            if (is_justified) inj_m.push_back(a - std::fabs(delta));
            if (std::fabs(a - abs_obs[i]) > B) {
                ++n_disc_mag;
                add_disc("magnitude_exceeds_B", i, true, "unsigned magnitude vs analytic");
            }
        }
        if (ps.signed_measurement) {
            const double ds = ps.signed_measurement->signed_distance_mm;
            alg_s.push_back(ds - d_obs);
            noise_s.push_back(d_obs - d_def);
            total_s.push_back(ds - d_def);
            if (is_geo) total_s_D.push_back(ds - d_def);
            if (is_justified) inj_s.push_back(ds - delta);
            if (std::fabs(ds - d_obs) > B) {
                ++n_disc_signed;
                add_disc("signed_exceeds_B", i, true, "signed deviation vs analytic");
            }
        }
    }

    // ---- Defect regions ---------------------------------------------------
    const DefectRegionAnalysis& dr = result.defects;
    std::size_t n_matched = 0, n_viol = 0, n_noise_ind = 0, n_spurious = 0, region_outlier_pts = 0;
    std::size_t best_pts = 0;
    double best_centroid_err = 0.0, best_geo_frac = 0.0, best_def_frac = 0.0;
    std::size_t best_viol_pts = 0;
    std::optional<double> region_peak_matched, region_peak_obs_matched;
    for (const DefectRegion& reg : dr.regions) {
        std::size_t ng = 0, nd = 0;
        double max_obs_members = 0.0;
        for (const std::size_t idx : reg.point_indices) {
            if (idx >= n_in) {
                ++region_outlier_pts;
                continue;
            }
            if (geo[idx]) ++ng;
            if (lab_def[idx] == RefLabel::Positive) ++nd;
            max_obs_members = std::max(max_obs_members, abs_obs[idx]);
        }
        const double n = static_cast<double>(reg.point_count);
        const double gf = static_cast<double>(ng) / n;
        const double df = static_cast<double>(nd) / n;
        if (gf < kExpMatchFraction) {
            ++n_spurious;
            continue;
        }
        ++n_matched;
        region_peak_matched = std::max(region_peak_matched.value_or(0.0), reg.peak_abs_deviation_mm);
        // Members of matched regions: observed peak over the same population.
        double mo = 0.0;
        for (const std::size_t idx : reg.point_indices) mo = std::max(mo, abs_obs[idx]);
        region_peak_obs_matched = std::max(region_peak_obs_matched.value_or(0.0), mo);
        if (df >= kExpMatchFraction) {
            ++n_viol;
            best_viol_pts = std::max(best_viol_pts, reg.point_count);
        } else {
            ++n_noise_ind;
        }
        if (reg.point_count > best_pts) {
            best_pts = reg.point_count;
            best_centroid_err = (reg.centroid_cad_mm - kDefectCentre).norm();
            best_geo_frac = gf;
            best_def_frac = df;
        }
        (void)max_obs_members;
    }
    std::size_t out_isolated = 0, out_undersupported = 0;
    for (const std::size_t idx : dr.isolated_point_indices) out_isolated += idx >= n_in ? 1 : 0;
    for (const std::size_t idx : dr.undersupported_point_indices) out_undersupported += idx >= n_in ? 1 : 0;
    std::size_t out_flagged = 0;
    for (std::size_t i = n_in; i < n_total; ++i) {
        out_flagged += cls.points[i].state == ToleranceState::OutOfTolerance ? 1 : 0;
    }

    // ---- Accounting identities -------------------------------------------
    const ToleranceLedger& L = cls.ledger;
    acct_ok = acct_ok && sign_in.total() == n_in && sign_out.total() == n_out &&
              m1_in.total() == n_in && m1_out.total() == n_out && m2_in.total() == n_in &&
              geo_ref.total() == n_in && m1_in.consistent() && m1_out.consistent() &&
              m2_in.consistent() && geo_ref.consistent() &&
              L.input_points == n_total &&
              L.excluded_non_finite + L.query_failed + L.measured == n_total &&
              L.in_tolerance + L.out_of_tolerance == L.classified &&
              L.classified + L.indeterminate == L.measured &&
              result.population.ledger.input_points == n_total &&
              result.population.ledger.input_points ==
                  result.population.ledger.excluded_non_finite +
                      result.population.ledger.excluded_outside_roi +
                      result.population.ledger.evaluated &&
              dr.points_in_regions + dr.unsupported_points() == L.out_of_tolerance;

    // ---- Columns ----------------------------------------------------------
    Cols c;
    c.s("run_id", rec.run_id);
    c.s("group", cell_spec.group);
    c.s("cell", cell_spec.id);
    c.u("k", static_cast<std::size_t>(k));
    c.u("sampling_seed", seeds.sampling);
    c.u("noise_seed", seeds.noise);
    c.u("outlier_seed", seeds.outlier);
    c.u("n_samples", cell_spec.sample_count);
    c.s("profile", profile_name(cell_spec.profile));
    c.d("amplitude_mm", cell_spec.amplitude_mm);
    c.d("support_radius_mm", cell_spec.support_radius_mm);
    c.d("noise_sigma_mm", cell_spec.noise_sigma_mm);
    c.d("outlier_fraction_requested", cell_spec.outlier_fraction);
    c.u("view", static_cast<std::size_t>(cell_spec.view));
    c.b("demo_transform", cell_spec.demo_transform);
    c.d("rho_top_per_mm2", rho_top(cell_spec.sample_count));
    c.od("lambda_expected", expected_exceedance_count(cell_spec));
    c.s("deviation_mode", ctx.decision.mode == DeviationMode::Signed ? "SIGNED" : "UNSIGNED_FALLBACK");
    c.d("coordinate_scale_mm", scale);
    c.d("bound_B_mm", B);
    c.d("guard_g_mm", guard);
    c.u("scan_points", n_total);
    c.u("inliers", n_in);
    c.u("outliers", n_out);
    c.u("removed_by_visibility", truth.realization.removed_by_visibility);
    c.od("nominal_facing_area_fraction", truth.realization.nominal_facing_area_fraction);
    c.s("h_nominal", std::to_string(h_nominal.value()));
    c.s("h_noise_z", cell_spec.noise_sigma_mm > 0.0 ? std::to_string(h_noise.value()) : "NA");
    c.s("h_inlier_scan", std::to_string(h_inlier_scan.value()));
    sign_in.add_to(c, "inl");
    sign_out.add_to(c, "out");
    c.u("tol_in", L.in_tolerance);
    c.u("tol_out", L.out_of_tolerance);
    c.u("tol_indeterminate", L.indeterminate);
    c.u("tol_query_failed", L.query_failed);
    c.u("tol_excluded_non_finite", L.excluded_non_finite);
    c.od("tol_out_fraction", cls.out_of_tolerance_fraction);
    c.b("acct_ok", acct_ok);
    // Geometry / simulator assumptions.
    c.u("injected_samples", injected);
    c.u("injected_justified", justified);
    c.u("geo_members_inliers", geo_count);
    c.u("geo_members_valid", geo_valid);
    c.u("def_positive_inliers", n_def_pos);
    c.u("def_boundary_inliers", n_def_bnd);
    c.u("obs_positive_inliers", n_obs_pos_in);
    // Error series (inliers). Signed populations: determined sign; magnitude: valid.
    c.summary("e_alg_signed", summarize_errors(alg_s));
    c.summary("e_noise_signed", summarize_errors(noise_s));
    c.summary("e_total_signed", summarize_errors(total_s));
    c.summary("e_alg_mag", summarize_errors(alg_m));
    c.summary("e_noise_mag", summarize_errors(noise_m));
    c.summary("e_total_mag", summarize_errors(total_m));
    c.summary("e_total_signed_defect", summarize_errors(total_s_D));
    c.summary("e_total_mag_defect", summarize_errors(total_m_D));
    c.summary("e_inj_signed", summarize_errors(inj_s));
    c.summary("e_inj_mag", summarize_errors(inj_m));
    c.u("n_disc_magnitude", n_disc_mag);
    c.u("n_disc_signed", n_disc_signed);
    c.u("n_disc_m1", n_disc_m1);
    c.u("n_disc_unresolved", n_disc_unres);
    // Peak quantities over geometric-defect inliers with a valid measurement.
    const bool have_d = geo_valid > 0;
    const double amp = std::fabs(cell_spec.amplitude_mm);
    c.od("peak_continuum", have_d ? std::optional<double>(amp) : std::nullopt);
    c.od("peak_sampled", have_d ? std::optional<double>(peak_sampled) : std::nullopt);
    c.od("peak_sampled_delta", have_d ? std::optional<double>(peak_sampled_delta) : std::nullopt);
    c.od("peak_observed", have_d ? std::optional<double>(peak_obs) : std::nullopt);
    c.od("peak_estimated", have_d ? std::optional<double>(peak_est) : std::nullopt);
    c.od("peak_eff_sampling", have_d ? std::optional<double>(amp - peak_sampled) : std::nullopt);
    c.od("peak_eff_noise", have_d ? std::optional<double>(peak_obs - peak_sampled) : std::nullopt);
    c.od("peak_eff_numeric", have_d ? std::optional<double>(peak_est - peak_obs) : std::nullopt);
    c.od("region_peak_matched", region_peak_matched);
    c.od("region_peak_eff_numeric",
         region_peak_matched ? std::optional<double>(*region_peak_matched - *region_peak_obs_matched)
                             : std::nullopt);
    // Point-level confusion.
    c.confusion("m1_inl", m1_in);
    c.confusion("m1_out", m1_out);
    c.confusion("m2_inl", m2_in);
    c.confusion("geo_inl", geo_ref);
    // Regions.
    c.u("regions", dr.regions.size());
    c.u("regions_localizing", n_matched);
    c.u("regions_violation_detecting", n_viol);
    c.u("regions_noise_induced", n_noise_ind);
    c.u("regions_spurious", n_spurious);
    c.u("region_points", dr.points_in_regions);
    c.u("region_outlier_points", region_outlier_pts);
    c.u("isolated_points", dr.isolated_point_indices.size());
    c.u("undersupported_points", dr.undersupported_point_indices.size());
    c.u("candidate_components", dr.candidate_components);
    c.u("outlier_flagged", out_flagged);
    c.u("outlier_isolated", out_isolated);
    c.u("outlier_undersupported", out_undersupported);
    c.u("largest_localizing_region_points", best_pts);
    c.od("largest_localizing_centroid_error_mm",
         n_matched ? std::optional<double>(best_centroid_err) : std::nullopt);
    c.od("largest_localizing_geo_fraction", n_matched ? std::optional<double>(best_geo_frac) : std::nullopt);
    c.od("largest_localizing_def_fraction", n_matched ? std::optional<double>(best_def_frac) : std::nullopt);
    c.od("violation_region_size_minus_exceedance",
         n_viol ? std::optional<double>(static_cast<double>(best_viol_pts) -
                                        static_cast<double>(n_def_pos))
                : std::nullopt);
    // Part level.
    c.b("s_sample", n_def_pos > 0);
    c.b("s_surface", cell_spec.profile != DefectKind::None && amp > t);
    c.s("verdict", result.decision.verdict ? to_string(*result.decision.verdict) : "NONE");
    std::string reasons;
    for (const VerdictReason r : result.decision.reasons) {
        reasons += (reasons.empty() ? "" : "|") + std::string(to_string(r));
    }
    c.s("verdict_reasons", reasons);
    c.od("coverage_fraction", result.coverage.coverage_fraction);
    c.s("coverage_status", coverage_status_name(result.coverage.status));
    c.u("coverage_unobserved", result.coverage.unobserved.size());
    c.u("coverage_supported_samples", result.coverage.supported_samples);
    if (c.bad_) return Status::error(rec.run_id + ": a result value is not finite");
    rec.columns = std::move(c.c_);
    rec.cpu_seconds = static_cast<double>(std::clock() - c0) / CLOCKS_PER_SEC;
    out = std::move(rec);
    return Status::ok();
}

Status serialize_runs_csv(const std::vector<RunRecord>& runs, std::string& out) {
    std::ostringstream os;
    if (runs.empty()) return Status::error("no runs to serialize");
    const auto& first = runs.front().columns;
    for (std::size_t j = 0; j < first.size(); ++j) os << (j ? "," : "") << first[j].first;
    os << "\n";
    for (const RunRecord& r : runs) {
        if (r.columns.size() != first.size()) return Status::error("runs have different columns");
        for (std::size_t j = 0; j < first.size(); ++j) {
            if (r.columns[j].first != first[j].first) return Status::error("runs have different columns");
            os << (j ? "," : "") << r.columns[j].second;
        }
        os << "\n";
    }
    out = os.str();
    return Status::ok();
}

std::string serialize_discrepancies_csv(const std::vector<RunRecord>& runs) {
    std::ostringstream os;
    os << "run_id,kind,scan_index,role,x_obs_cad,y_obs_cad,z_obs_cad,analytic_signed_mm,"
          "estimated_unsigned_mm,estimated_signed_mm,cad_face,detail\n";
    for (const RunRecord& r : runs) {
        for (const Discrepancy& d : r.discrepancies) {
            os << d.run_id << "," << d.kind << "," << d.scan_index << "," << d.role << ","
               << num(d.observed_cad_mm.x()) << "," << num(d.observed_cad_mm.y()) << ","
               << num(d.observed_cad_mm.z()) << "," << num(d.analytic_signed_distance_mm) << ","
               << (d.estimated_unsigned_mm ? num(*d.estimated_unsigned_mm) : "NA") << ","
               << (d.estimated_signed_mm ? num(*d.estimated_signed_mm) : "NA") << ","
               << (d.face ? std::to_string(*d.face) : "NA") << "," << d.detail << "\n";
        }
    }
    return os.str();
}

std::string serialize_timing_csv(const std::vector<RunRecord>& runs) {
    std::ostringstream os;
    os << "run_id,cpu_seconds\n";
    for (const RunRecord& r : runs) os << r.run_id << "," << num(r.cpu_seconds) << "\n";
    return os.str();
}

Status serialize_experiment_config(const std::vector<CellSpec>& cells,
                                   const std::string& open3d_version,
                                   const std::vector<std::string>& selected_runs,
                                   std::string& out) {
    JsonWriter w;
    w.begin_object();
    w.field_string("document", "scan-quality experiment configuration");
    w.field_u64("schema_version", 1);
    w.field_string("fixture", "data/fixtures/package_box_40x25x10.stl");
    w.field_string("alignment", "supplied ground-truth transform (identity, or the demo transform in group A)");
    w.field_string("open3d_version", open3d_version);
    w.field_string("rng_engine", SeededRng::engine_id());
    w.field_string("deviation_mode_required", "SIGNED");
    w.begin_object("inspection_configuration");
    w.field_double("tolerance_symmetric_mm", kExpToleranceMm);
    w.field_double("cluster_radius_mm", kExpClusterRadiusMm);
    w.field_u64("min_region_points", kExpMinRegionPoints);
    w.field_u64("coverage_reference_samples", kExpCoverageSamples);
    w.field_u64("coverage_seed", kExpCoverageSeed);
    w.field_double("coverage_support_radius_mm", kExpCoverageRadiusMm);
    w.field_u64("coverage_min_support_points", kExpCoverageMinSupport);
    w.field_double("coverage_min_fraction", kExpCoverageMinFraction);
    w.end_object();
    w.begin_object("analysis_conventions");
    w.field_double("region_localization_geo_fraction", kExpMatchFraction);
    w.field_string("bound_B", "100 * eps * s numerical consistency convention (SPEC 15.1); not a proven Float32 nearest-surface bound");
    w.field_string("guard_g", "2 B");
    w.field_string("percentile", "type 7 linear interpolation of per-run absolute errors");
    w.field_double("defect_centre_x_mm", 10.0);
    w.field_double("defect_centre_y_mm", 12.5);
    w.field_double("defect_centre_z_mm", 10.0);
    w.end_object();
    w.begin_array("seeds");
    for (int k = 1; k <= kSeedsPerCell; ++k) {
        const SeedSet s = seeds_for(k);
        w.begin_object();
        w.field_u64("k", static_cast<std::uint64_t>(k));
        w.field_u64("sampling_seed", s.sampling);
        w.field_u64("noise_seed", s.noise);
        w.field_u64("outlier_seed", s.outlier);
        w.end_object();
    }
    w.end_array();
    w.field_u64("cell_count", cells.size());
    w.field_u64("seeds_per_cell", kSeedsPerCell);
    w.field_u64("full_run_count", cells.size() * kSeedsPerCell);
    w.field_string_array("selected_runs", selected_runs);
    w.begin_array("cells");
    for (const CellSpec& c : cells) {
        w.begin_object();
        w.field_string("group", c.group);
        w.field_string("id", c.id);
        w.field_string("profile", profile_name(c.profile));
        w.field_double("amplitude_mm", c.amplitude_mm);
        w.field_double("support_radius_mm", c.support_radius_mm);
        w.field_u64("sample_count", c.sample_count);
        w.field_double("top_face_density_per_mm2", rho_top(c.sample_count));
        w.field_double("noise_sigma_mm", c.noise_sigma_mm);
        w.field_double("outlier_fraction", c.outlier_fraction);
        w.field_u64("view", static_cast<std::uint64_t>(c.view));
        w.field_bool("demo_transform", c.demo_transform);
        w.field_optional_double("expected_exceedance_count_prediction", expected_exceedance_count(c));
        w.end_object();
    }
    w.end_array();
    w.end_object();
    if (!w.ok()) return Status::error("configuration JSON: " + w.error());
    out = w.finish();
    return Status::ok();
}

}  // namespace scan_to_cad::validation
