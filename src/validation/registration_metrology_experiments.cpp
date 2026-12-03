#include "validation/registration_metrology_experiments.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>

#include <Eigen/Geometry>

#include "cad/surface_sampling.hpp"
#include "core/units.hpp"
#include "inspection/inspection_verdict.hpp"
#include "registration/auto_registration.hpp"
#include "registration/icp_eigen.hpp"
#include "registration/icp_trimmed.hpp"
#include "report/inspection_report.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"
#include "validation/benchmark_metrics.hpp"
#include "validation/scan_quality_metrics.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation {

namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;

constexpr double kPi = 3.14159265358979323846;
constexpr double kC = 100.0;  // SPEC §15.1 multiplier
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kGaussianRatio = 2.5;  // R / sigma, as in the scan-quality experiments
const Vector3d kBoxLo(0.0, 0.0, 0.0), kBoxHi(40.0, 25.0, 10.0);
const Vector3d kBoxCentre(20.0, 12.5, 5.0);
const Vector3d kBoxDefectCentre(10.0, 12.5, 10.0);



// Row builder. A non-finite value is recorded and turned into an error by
// finish(); it is never written (SPEC §17).
class RowBuilder {
public:
    void s(const std::string& k, const std::string& v) { row_.emplace_back(k, v); }
    void u(const std::string& k, std::size_t v) { row_.emplace_back(k, std::to_string(v)); }
    void b(const std::string& k, bool v) { row_.emplace_back(k, v ? "1" : "0"); }
    void d(const std::string& k, double v) {
        if (!std::isfinite(v)) bad_ = k;
        row_.emplace_back(k, format_shortest(v));
    }
    void od(const std::string& k, const std::optional<double>& v) {
        if (v) d(k, *v); else row_.emplace_back(k, "NA");
    }
    [[nodiscard]] std::size_t size() const { return row_.size(); }
    Row& row() { return row_; }
    [[nodiscard]] Status finish(Row& out) {
        if (!bad_.empty()) return Status::error("non-finite value in column " + bad_);
        out = std::move(row_);
        return Status::ok();
    }

private:
    Row row_;
    std::string bad_;
};

struct Acc {
    std::size_t n = 0;
    double sum = 0.0, sum_sq = 0.0, max_abs = 0.0;
    void add(double v) {
        ++n;
        sum += v;
        sum_sq += v * v;
        max_abs = std::max(max_abs, std::fabs(v));
    }
    [[nodiscard]] std::optional<double> rms() const {
        if (n == 0) return std::nullopt;
        return std::sqrt(sum_sq / static_cast<double>(n));
    }
    [[nodiscard]] std::optional<double> max() const {
        if (n == 0) return std::nullopt;
        return max_abs;
    }
    [[nodiscard]] std::optional<double> mean() const {
        if (n == 0) return std::nullopt;
        return sum / static_cast<double>(n);
    }
};

void put_acc(RowBuilder& r, const std::string& p, const Acc& a) {
    r.u(p + "_n", a.n);
    r.od(p + "_rms", a.rms());
    r.od(p + "_max", a.max());
}

RigidTransform demo_transform() {
    Eigen::Matrix4d M;
    for (int i = 0; i < 16; ++i) M(i / 4, i % 4) = kDemoTransform[i];
    RigidTransform T;
    (void)RigidTransform::from_homogeneous(M, kRotationTolerance, T);
    return T;
}

const char* verdict_name(const VerdictDecision& d) {
    return d.verdict ? to_string(*d.verdict) : "NONE";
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

// ---------------------------------------------------------------------------
// Analytic box geometry (harness reference only)
// ---------------------------------------------------------------------------

// Closest-feature class of a point to the axis-aligned box. A Face point has a
// unique nearest face whose foot lies strictly inside it; every other point is
// an edge or corner feature or an ambiguous (equidistant) one, and no unique
// face normal is assigned to it.
struct BoxFeature {
    enum class Kind { Face, EdgeOrCorner, Ambiguous } kind = Kind::Ambiguous;
    int axis = -1;
    int side = 0;  // -1 low face, +1 high face
};

BoxFeature box_feature(const Vector3d& p) {
    // Positional allowance (mm) for classifying a point against the box planes;
    // the magnitude is a chosen allowance, not derived (not a manufacturing tolerance).
    constexpr double tol = 1e-9;
    int outside = 0, out_axis = -1, out_side = 0;
    for (int a = 0; a < 3; ++a) {
        if (p[a] < kBoxLo[a] - tol) { ++outside; out_axis = a; out_side = -1; }
        else if (p[a] > kBoxHi[a] + tol) { ++outside; out_axis = a; out_side = +1; }
    }
    BoxFeature f;
    auto others_strictly_inside = [&](int a) {
        for (int b = 0; b < 3; ++b) {
            if (b == a) continue;
            if (!(p[b] > kBoxLo[b] + tol && p[b] < kBoxHi[b] - tol)) return false;
        }
        return true;
    };
    if (outside >= 2) { f.kind = BoxFeature::Kind::EdgeOrCorner; return f; }
    if (outside == 1) {
        f.axis = out_axis;
        f.side = out_side;
        f.kind = others_strictly_inside(out_axis) ? BoxFeature::Kind::Face
                                                  : BoxFeature::Kind::EdgeOrCorner;
        return f;
    }
    // Inside or on the box: nearest of the six planes.
    double best = std::numeric_limits<double>::infinity(), second = best;
    int best_axis = -1, best_side = 0;
    for (int a = 0; a < 3; ++a) {
        for (const int sd : {-1, +1}) {
            const double d = sd < 0 ? p[a] - kBoxLo[a] : kBoxHi[a] - p[a];
            if (d < best) {
                second = best;
                best = d;
                best_axis = a;
                best_side = sd;
            } else if (d < second) {
                second = d;
            }
        }
    }
    if (second - best <= tol) { f.kind = BoxFeature::Kind::Ambiguous; return f; }
    f.axis = best_axis;
    f.side = best_side;
    f.kind = others_strictly_inside(best_axis) ? BoxFeature::Kind::Face
                                               : BoxFeature::Kind::EdgeOrCorner;
    return f;
}

// ---------------------------------------------------------------------------
// Scans and truth
// ---------------------------------------------------------------------------

struct DefectPlacement {
    std::size_t face = 0;
    Barycentric bary;
    Vector3d centre = Vector3d::Zero();
};

// Per-scan-point ground truth used only by the harness comparison.
struct ScanTruth {
    std::vector<char> geo;        // geometric defect membership
    std::vector<Vector3d> q_def;  // noiseless defected point, CAD frame
    std::vector<RefLabel> ldef;   // underlying exceedance label (box analytic SDF), else Boundary
    bool has_ldef = false;
    double dir = 0.0;             // sign of the injected amplitude (0 without defect)
    Vector3d centre = Vector3d::Zero();
    bool has_defect = false;
};

struct GeneratedScan {
    PointCloud scan;
    ScannerSimulationGroundTruth truth;
    ScanTruth t;
};

Status box_placement(const TriangleMesh& mesh, DefectPlacement& out) {
    out.face = 3;
    out.bary = Barycentric{0.25, 0.25, 0.5};
    Status s = point_from_barycentric(mesh, out.face, out.bary, out.centre);
    if (!s.is_ok()) return s;
    // Reproduction check (mm) that the placement yields the declared defect centre.
    if ((out.centre - kBoxDefectCentre).norm() > 1e-9) {
        return Status::error("box defect centre is not (10, 12.5, 10) mm");
    }
    return Status::ok();
}

// Defect centre on the L-prism top (z = 10): the target is located on a
// triangle of the mesh with strictly positive barycentric weights.
Status lprism_placement(const TriangleMesh& mesh, DefectPlacement& out) {
    const Vector3d target(10.0, 9.0, 10.0);
    for (std::size_t f = 0; f < mesh.triangle_count(); ++f) {
        const auto& tri = mesh.triangle(f);
        const Vector3d v0 = mesh.vertex_mm(tri[0]), v1 = mesh.vertex_mm(tri[1]),
                       v2 = mesh.vertex_mm(tri[2]);
        // Top-face test (mm): all three vertices lie on the plane z = 10.
        if (std::fabs(v0.z() - 10.0) > 1e-9 || std::fabs(v1.z() - 10.0) > 1e-9 ||
            std::fabs(v2.z() - 10.0) > 1e-9) {
            continue;
        }
        Matrix3d A;
        A.col(0) = v1 - v0;
        A.col(1) = v2 - v0;
        A.col(2) = Vector3d::UnitZ();
        // Skips a near-singular system (triangle plane containing the z direction).
        if (std::fabs(A.determinant()) < 1e-12) continue;
        const Vector3d x = A.inverse() * (target - v0);
        const double u = x[0], v = x[1], w = 1.0 - u - v;
        // Dimensionless margin: the defect centre must lie strictly inside the triangle.
        if (u > 1e-6 && v > 1e-6 && w > 1e-6) {
            out.face = f;
            out.bary = Barycentric{u, v, w};
            Status s = point_from_barycentric(mesh, f, out.bary, out.centre);
            if (!s.is_ok()) return s;
            // Reproduction check (mm) that the barycentric placement returns the target.
            if ((out.centre - target).norm() > 1e-9) {
                return Status::error("L-prism defect centre does not reproduce the target");
            }
            return Status::ok();
        }
    }
    return Status::error("no L-prism top triangle contains the defect target in its interior");
}

DefectSpec make_spec(const DefectCondition& c, const DefectPlacement& pl) {
    DefectSpec d;
    d.centre_face = pl.face;
    d.centre_barycentric = pl.bary;
    d.support_radius_mm = c.support_radius_mm;
    // Experimental setting: patch-membership criteria for the defect patch (see
    // include/sim/defect_injection.hpp); not a manufacturing tolerance (SPEC §12).
    d.coplanarity_angle_tolerance_rad = 1e-6;
    d.coplanarity_distance_tolerance_mm = 1e-9;
    d.amplitude_mm = c.amplitude_mm;
    if (c.profile == DefectKind::Bump) {
        d.id = "bump1";
        d.profile = DefectProfile::GAUSSIAN;
        d.sigma_mm = c.support_radius_mm / kGaussianRatio;
    } else {
        d.id = "pocket1";
        d.profile = DefectProfile::FLAT_POCKET;
    }
    return d;
}

// Simulates one scan with the given true alignment. `box_sdf` selects the
// analytic box underlying-exceedance labels.
Status make_scan(const TriangleMesh& mesh, const DefectCondition* cond, const DefectPlacement* pl,
                 std::size_t n, std::uint64_t sampling_seed, double sigma, std::uint64_t noise_seed,
                 const RigidTransform& T_true, bool box_sdf, GeneratedScan& out) {
    SimulationConfig cfg;
    cfg.sample_count = n;
    cfg.seed = sampling_seed;
    cfg.T_scan_to_cad_true = T_true;
    if (cond && cond->profile != DefectKind::None) cfg.defects.push_back(make_spec(*cond, *pl));
    ScannerImperfections imp;
    imp.noise_sigma_mm = sigma;
    imp.noise_seed = noise_seed;
    GeneratedScan g;
    Status s = simulate_scan(mesh, cfg, imp, g.scan, g.truth);
    if (!s.is_ok()) return s;
    const std::size_t m = g.scan.size();
    const auto& defected = g.truth.sample_truth.defected;
    g.t.geo.assign(m, 0);
    g.t.q_def.resize(m);
    g.t.ldef.assign(m, RefLabel::Boundary);
    g.t.has_ldef = box_sdf;
    double scale = 40.0;
    for (std::size_t i = 0; i < m; ++i) {
        const ScanPointTruth& pt = g.truth.scan_points[i];
        if (pt.role != ScanPointRole::INLIER || !pt.source_sample_index) {
            return Status::error("unexpected outlier in a metrology experiment scan");
        }
        const std::size_t si = *pt.source_sample_index;
        g.t.geo[i] = defected.defect_id[si].empty() ? 0 : 1;
        g.t.q_def[i] = defected.defected_cad_mm[si];
        scale = std::max(scale, g.t.q_def[i].cwiseAbs().maxCoeff());
    }
    if (box_sdf) {
        const double guard = 2.0 * kC * kEps * scale;
        for (std::size_t i = 0; i < m; ++i) {
            g.t.ldef[i] = reference_label(analytic_box_signed_distance(g.t.q_def[i]),
                                          kExpToleranceMm, kExpToleranceMm, guard);
        }
    }
    if (cond && cond->profile != DefectKind::None) {
        g.t.dir = cond->amplitude_mm > 0 ? 1.0 : -1.0;
        g.t.centre = pl->centre;
        g.t.has_defect = true;
    }
    out = std::move(g);
    return Status::ok();
}

// ---------------------------------------------------------------------------
// One inspection arm: the production chain for one alignment
// ---------------------------------------------------------------------------

struct Arm {
    UnsignedDeviationResult u;
    SignedDeviationResult g;
    ToleranceClassificationResult cls;
    InspectionResult res;
    RigidTransform T;
};

Status inspect_arm(const ExperimentContext& ctx, const PointCloud& scan, const RigidTransform& T,
                   Arm& arm) {
    arm.T = T;
    DeviationOutcome uo = DeviationOutcome::InvalidInput;
    Status s = compute_unsigned_deviation(scan, T, ctx.mesh, ctx.index, arm.u, uo);
    if (!s.is_ok()) return s;
    SignedOutcome so = SignedOutcome::InvalidInput;
    s = compute_signed_deviation(arm.u, ctx.mesh, ctx.pseudonormals, ctx.decision, arm.g, so);
    if (!s.is_ok()) return s;
    ToleranceBand band;
    s = ToleranceBand::create_symmetric(kExpToleranceMm, band);
    if (!s.is_ok()) return s;
    s = classify_tolerance(arm.u, arm.g, ctx.mesh, ctx.decision, band, arm.cls);
    if (!s.is_ok()) return s;
    const DefectGroupingParameters grouping{kExpClusterRadiusMm, kExpMinRegionPoints};
    const CoverageParameters coverage{kExpCoverageSamples, kExpCoverageSeed, kExpCoverageRadiusMm,
                                      kExpCoverageMinSupport, kExpCoverageMinFraction};
    const InspectionInputs in{ctx.mesh, arm.u, arm.g, ctx.decision, band, arm.cls,
                              std::nullopt, grouping, coverage};
    return run_inspection(RegistrationGate::Succeeded, &in, arm.res);
}

bool determined(const Arm& a, std::size_t i, double& d) {
    const PointSignedDeviation& p = a.g.points[i];
    if (p.sign_state != SignState::Determined || !p.signed_measurement) return false;
    d = p.signed_measurement->signed_distance_mm;
    return true;
}

std::size_t unresolved_count(const Arm& a) {
    const ToleranceLedger& l = a.cls.ledger;
    return l.indeterminate + l.query_failed + l.excluded_non_finite;
}

}  // namespace

// ---------------------------------------------------------------------------
// Transformation helpers (public)
// ---------------------------------------------------------------------------

Status perturbation_transform(const Perturbation& p, RigidTransform& out) {
    if (!p.axis.allFinite() || !p.centre_mm.allFinite() || !p.translation_mm.allFinite() ||
        !std::isfinite(p.angle_rad)) {
        return Status::error("perturbation contains non-finite values");
    }
    Matrix3d R = Matrix3d::Identity();
    if (p.angle_rad != 0.0) {
        // Floating-point safeguard: unit-norm check of the supplied rotation axis.
        if (std::fabs(p.axis.norm() - 1.0) > 1e-12) return Status::error("axis is not a unit vector");
        R = Eigen::AngleAxisd(p.angle_rad, p.axis).toRotationMatrix();
    }
    // R (p - c) + c + dt = R p + (c - R c + dt)
    const Vector3d t = p.centre_mm - R * p.centre_mm + p.translation_mm;
    return RigidTransform::from_rotation_translation(R, t, kRotationTolerance, out);
}

Vector3d equivalent_translation(const Matrix3d& R, const Vector3d& dt_mm, const Vector3d& c_mm,
                                const Vector3d& c_prime_mm) {
    return dt_mm + (R - Matrix3d::Identity()) * (c_prime_mm - c_mm);
}

RigidTransform estimated_alignment(const RigidTransform& delta, const RigidTransform& T_true) {
    return delta.compose(T_true);  // T_est = DeltaT . T_true (left perturbation)
}

Vector3d first_order_displacement(const Perturbation& p, const Vector3d& p_mm) {
    const Vector3d omega = p.angle_rad * p.axis;
    return p.translation_mm + omega.cross(p_mm - p.centre_mm);
}

std::vector<Perturbation> alignment_perturbations() {
    std::vector<Perturbation> v;
    auto trans = [&](const std::string& id, const std::string& d, const Vector3d& t) {
        Perturbation p;
        p.id = id;
        p.description = d;
        p.translation_mm = t;
        v.push_back(p);
    };
    auto rot = [&](const std::string& id, const std::string& d, const Vector3d& axis, double deg,
                   const Vector3d& c) {
        Perturbation p;
        p.id = id;
        p.description = d;
        p.axis = axis;
        p.angle_rad = deg * kPi / 180.0;
        p.centre_mm = c;
        v.push_back(p);
    };
    trans("P01", "translation +z 0.05 mm", Vector3d(0, 0, 0.05));
    trans("P02", "translation +z 0.15 mm", Vector3d(0, 0, 0.15));
    trans("P03", "translation +z 0.30 mm", Vector3d(0, 0, 0.30));
    trans("P04", "translation -z 0.15 mm", Vector3d(0, 0, -0.15));
    trans("P05", "translation -z 0.30 mm", Vector3d(0, 0, -0.30));
    trans("P06", "translation +x 0.30 mm", Vector3d(0.30, 0, 0));
    rot("P07", "rotation x 1 deg about bbox centre", Vector3d::UnitX(), 1.0, kBoxCentre);
    rot("P08", "rotation y 1 deg about bbox centre", Vector3d::UnitY(), 1.0, kBoxCentre);
    rot("P09", "rotation z 1 deg about bbox centre", Vector3d::UnitZ(), 1.0, kBoxCentre);
    rot("P10", "rotation y 1 deg about CAD origin", Vector3d::UnitY(), 1.0, Vector3d::Zero());
    rot("P11", "rotation y 0.25 deg about bbox centre", Vector3d::UnitY(), 0.25, kBoxCentre);
    rot("P12", "rotation y 0.5 deg about bbox centre", Vector3d::UnitY(), 0.5, kBoxCentre);
    return v;
}

std::vector<std::string> defect_perturbation_ids() {
    return {"P02", "P03", "P04", "P05", "P08", "P10"};
}

std::vector<DefectCondition> alignment_conditions() {
    return {{"D0", DefectKind::None, 0.0, 0.0},
            {"D1", DefectKind::Pocket, -0.5, 2.5},
            {"D2", DefectKind::Bump, 0.35, 5.0}};
}

std::vector<DefectCondition> absorption_conditions() {
    // Every condition is placed at the box defect centre (10, 12.5, 10) mm.
    return {{"C0", DefectKind::None, 0.0, 0.0},    {"Lp", DefectKind::Pocket, -0.5, 2.5},
            {"Lb", DefectKind::Bump, 0.5, 2.5},    {"Wd", DefectKind::Bump, -0.5, 9.0},
            {"Wb", DefectKind::Bump, 0.5, 9.0},    {"F", DefectKind::Pocket, -0.5, 35.0}};
}

Status serialize_rows_csv(const std::vector<Row>& rows, std::string& out) {
    if (rows.empty()) {
        out.clear();
        return Status::ok();
    }
    std::string text;
    for (std::size_t j = 0; j < rows[0].size(); ++j) {
        if (j) text += ',';
        text += rows[0][j].first;
    }
    text += '\n';
    for (const Row& r : rows) {
        if (r.size() != rows[0].size()) return Status::error("rows have different schemas");
        for (std::size_t j = 0; j < r.size(); ++j) {
            if (r[j].first != rows[0][j].first) return Status::error("rows have different schemas");
            if (r[j].second.find_first_of(",\"\n") != std::string::npos) {
                return Status::error("a field contains a delimiter: " + r[j].first);
            }
            if (j) text += ',';
            text += r[j].second;
        }
        text += '\n';
    }
    out = std::move(text);
    return Status::ok();
}



namespace {

struct RegionStats {
    std::size_t n = 0, loc = 0, viol = 0, pts_in = 0, ldef_pos_in = 0;
    std::optional<Vector3d> best_centroid;
};

// Region descriptors against the reference labels. A region is localizing
// when at least 50 % of its members are geometric defect members (descriptive
// association rule) and violation-detecting when at least 50 % of its members
// exceed the tolerance on the underlying noiseless surface (box analytic
// reference). A region that is not violation-detecting is reported as
// artificial (no majority of underlying exceedances).
RegionStats region_stats(const Arm& a, const ScanTruth& t) {
    RegionStats r;
    std::vector<char> in_region(a.u.points.size(), 0);
    std::size_t best_geo = 0;
    for (const DefectRegion& reg : a.res.defects.regions) {
        std::size_t geo = 0, pos = 0;
        for (const std::size_t i : reg.point_indices) {
            in_region[i] = 1;
            if (t.geo[i]) ++geo;
            if (t.has_ldef && t.ldef[i] == RefLabel::Positive) ++pos;
        }
        ++r.n;
        r.pts_in += reg.point_count;
        if (2 * geo >= reg.point_count) ++r.loc;
        if (t.has_ldef && 2 * pos >= reg.point_count) ++r.viol;
        if (geo > best_geo) {
            best_geo = geo;
            r.best_centroid = reg.centroid_cad_mm;
        }
    }
    if (t.has_ldef) {
        for (std::size_t i = 0; i < in_region.size(); ++i) {
            if (in_region[i] && t.ldef[i] == RefLabel::Positive) ++r.ldef_pos_in;
        }
    }
    return r;
}

struct PairedExtra {
    std::optional<Vector3d> est_region_centroid;
};

bool resolved(const PointToleranceClassification& c) {
    return c.state == ToleranceState::InTolerance || c.state == ToleranceState::OutOfTolerance;
}

// Paired comparison of one alignment ("est") against the true-alignment
// reference ("ref") of the same scan and inspection parameters. Columns that
// start with "ref_" describe the reference alone; all others are paired and
// are "NA" when `est_in` is null (no alignment available).
//
// Populations. All: points with a valid measurement in both arms. G (geo):
// geometric defect members. U (unaffected): points that are not members.
// Signed statistics use points whose sign is determined in both arms; the
// eligible population E of the attenuation is G with a determined sign in
// both arms. Rigid displacement dp = p_est - p_ref is exact; the normal
// displacement dn = dp . n is evaluated only on face-interior points (box
// analytic closest feature, same face in both arms, foot strictly inside);
// edge, corner, ambiguous and feature-changed points are counted separately
// and no normal is assigned to them.
Status paired_columns(const ExperimentContext& ctx, const ScanTruth& t, const Arm& ref,
                      const Arm* est_in, const Perturbation* pert, bool box_sdf, RowBuilder& r,
                      PairedExtra* extra) {
    const bool have = est_in != nullptr;
    const Arm& est = have ? *est_in : ref;
    const std::size_t n = ref.u.points.size();
    if (est.u.points.size() != n || t.geo.size() != n || est.cls.points.size() != n) {
        return Status::error("paired comparison: population sizes differ");
    }
    double scale = mesh_coordinate_scale_mm(ctx.mesh);
    for (std::size_t i = 0; i < n; ++i) {
        for (const Arm* a : {&ref, &est}) {
            if (a->u.points[i].is_valid()) {
                scale = std::max(scale, a->u.points[i].measurement->point_cad_mm.cwiseAbs().maxCoeff());
            }
        }
    }
    const double guard = 2.0 * kC * kEps * scale;

    Acc dp, fo, dpF, dnF, ddF, residF, residF_pipe, ddN, dd_pipe, ea_G, ea_U, ds_G, ds_U, u_est,
        alg_est_s, alg_est_u, alg_ref_s, alg_ref_u;
    std::size_t both = 0, nF = 0, nEdge = 0, nAmb = 0, nChg = 0, nE = 0, geo_n = 0;
    std::size_t cls[3][2][2] = {};
    std::size_t cls_unres[3] = {};
    std::size_t geo_out_ref = 0, geo_out_est = 0, u_out_ref = 0, u_out_est = 0, m1_err = 0;
    double fo_norm_max = 0.0, sum_ref = 0.0, sum_est = 0.0;
    double pk_ref = -std::numeric_limits<double>::infinity(), pk_est = pk_ref;
    ConfusionCounts m2;

    for (std::size_t i = 0; i < n; ++i) {
        const PointDeviation& pr = ref.u.points[i];
        const PointDeviation& pe = est.u.points[i];
        const bool geo = t.geo[i] != 0;
        const int grp = geo ? 1 : 2;
        if (geo) ++geo_n;
        const PointToleranceClassification& cr = ref.cls.points[i];
        const PointToleranceClassification& ce = est.cls.points[i];
        if (resolved(cr) && resolved(ce)) {
            const int a = cr.state == ToleranceState::OutOfTolerance ? 1 : 0;
            const int b = ce.state == ToleranceState::OutOfTolerance ? 1 : 0;
            ++cls[0][a][b];
            ++cls[grp][a][b];
        } else {
            ++cls_unres[0];
            ++cls_unres[grp];
        }
        if (cr.state == ToleranceState::OutOfTolerance) (geo ? geo_out_ref : u_out_ref)++;
        if (ce.state == ToleranceState::OutOfTolerance) (geo ? geo_out_est : u_out_est)++;
        if (box_sdf) {
            m2.add(t.ldef[i], prediction_of(ce));
            if (pe.is_valid()) {
                const RefLabel lo = reference_label(
                    analytic_box_signed_distance(pe.measurement->point_cad_mm), kExpToleranceMm,
                    kExpToleranceMm, guard);
                if ((lo == RefLabel::Positive && ce.state == ToleranceState::InTolerance) ||
                    (lo == RefLabel::Negative && ce.state == ToleranceState::OutOfTolerance)) {
                    ++m1_err;
                }
            }
        }
        if (!pr.is_valid() || !pe.is_valid()) continue;
        ++both;
        const Vector3d xr = pr.measurement->point_cad_mm, xe = pe.measurement->point_cad_mm;
        const Vector3d d = xe - xr;
        dp.add(d.norm());
        if (pert) {
            const Vector3d d1 = first_order_displacement(*pert, xr);
            fo.add((d - d1).norm());
            fo_norm_max = std::max(fo_norm_max, d1.norm());
        }
        (geo ? ea_G : ea_U).add(pe.measurement->distance_mm - pr.measurement->distance_mm);
        double dr = 0.0, de = 0.0;
        const bool sr = determined(ref, i, dr), se = determined(est, i, de);
        if (sr && se) {
            (geo ? ds_G : ds_U).add(de - dr);
            if (geo) {
                ++nE;
                if (t.dir != 0.0) {
                    pk_ref = std::max(pk_ref, t.dir * dr);
                    pk_est = std::max(pk_est, t.dir * de);
                    sum_ref += t.dir * dr;
                    sum_est += t.dir * de;
                }
            }
        }
        if (!geo && se) u_est.add(de);
        if (!box_sdf) continue;
        const double sdr = analytic_box_signed_distance(xr), sde = analytic_box_signed_distance(xe);
        const double ddan = sde - sdr;
        if (se) {
            alg_est_s.add(de - sde);
            alg_est_u.add(pe.measurement->distance_mm - std::fabs(sde));
        }
        if (sr) {
            alg_ref_s.add(dr - sdr);
            alg_ref_u.add(pr.measurement->distance_mm - std::fabs(sdr));
        }
        const BoxFeature fr = box_feature(xr), fe = box_feature(xe);
        if (fr.kind == BoxFeature::Kind::Face && fe.kind == BoxFeature::Kind::Face &&
            fr.axis == fe.axis && fr.side == fe.side) {
            ++nF;
            Vector3d nrm = Vector3d::Zero();
            nrm[fr.axis] = static_cast<double>(fr.side);
            const double dn = d.dot(nrm);
            dpF.add(d.norm());
            dnF.add(dn);
            ddF.add(ddan);
            residF.add(ddan - dn);
            if (sr && se) residF_pipe.add((de - dr) - dn);
        } else {
            if (fr.kind == BoxFeature::Kind::EdgeOrCorner || fe.kind == BoxFeature::Kind::EdgeOrCorner) ++nEdge;
            else if (fr.kind == BoxFeature::Kind::Ambiguous || fe.kind == BoxFeature::Kind::Ambiguous) ++nAmb;
            else ++nChg;
            ddN.add(ddan);
        }
        if (sr && se) dd_pipe.add((de - dr) - ddan);
    }
    if (box_sdf && nF + nEdge + nAmb + nChg != both) {
        return Status::error("paired comparison: feature populations do not sum to the pairs");
    }

    const RegionStats rs_ref = region_stats(ref, t), rs_est = region_stats(est, t);
    auto loc_err = [&](const RegionStats& rs) -> std::optional<double> {
        if (!rs.best_centroid || !t.has_defect) return std::nullopt;
        return (*rs.best_centroid - t.centre).norm();
    };
    std::optional<double> att_peak, att_mean, pkr, pke, mnr, mne;
    if (t.dir != 0.0 && nE > 0) {
        pkr = pk_ref;
        pke = pk_est;
        mnr = sum_ref / static_cast<double>(nE);
        mne = sum_est / static_cast<double>(nE);
        if (*pkr > 0.0) att_peak = 1.0 - *pke / *pkr;
        if (*mnr > 0.0) att_mean = 1.0 - *mne / *mnr;
    }
    auto cov = [](const Arm& a) { return a.res.coverage.coverage_fraction; };

    // ---- reference-only columns ----
    r.s("ref_verdict", verdict_name(ref.res.decision));
    r.od("ref_coverage", cov(ref));
    r.b("ref_coverage_ok", ref.res.coverage.sufficient());
    r.u("ref_out_of_tolerance", ref.cls.ledger.out_of_tolerance);
    r.u("ref_unresolved", unresolved_count(ref));
    r.u("ref_sign_ambiguous", ref.g.counts.ambiguous);
    r.u("ref_regions", rs_ref.n);
    r.u("ref_regions_viol", rs_ref.viol);
    r.od("ref_loc_err_mm", loc_err(rs_ref));
    if (box_sdf) {
        r.od("ref_alg_signed_max", alg_ref_s.max());
        r.od("ref_alg_unsigned_max", alg_ref_u.max());
    } else {
        r.s("ref_alg_signed_max", "NA");
        r.s("ref_alg_unsigned_max", "NA");
    }
    const std::size_t first_paired = r.size();

    // ---- paired columns ----
    r.u("n_points", n);
    r.u("n_pairs_valid", both);
    put_acc(r, "disp_exact", dp);                      // |p_est - p_ref|
    if (pert) {
        put_acc(r, "disp_first_order_resid", fo);      // |dp - dp_first_order|
        r.d("disp_first_order_max", fo_norm_max);
    } else {
        r.u("disp_first_order_resid_n", 0);
        r.s("disp_first_order_resid_rms", "NA");
        r.s("disp_first_order_resid_max", "NA");
        r.s("disp_first_order_max", "NA");
    }
    r.u("feat_face_interior", nF);
    r.u("feat_edge_corner", nEdge);
    r.u("feat_ambiguous", nAmb);
    r.u("feat_face_changed", nChg);
    r.b("box_reference", box_sdf);  // analytic box columns are empty (n = 0) without it
    {
        put_acc(r, "face_disp", dpF);                  // |dp| on face interiors
        put_acc(r, "face_normal_disp", dnF);           // dp . n
        put_acc(r, "face_sd_change", ddF);             // analytic sd(p_est) - sd(p_ref)
        put_acc(r, "face_sd_minus_normal", residF);    // sd change - dn (analytic)
        put_acc(r, "face_pipeline_minus_normal", residF_pipe);  // (d_est - d_ref) - dn
        put_acc(r, "nonface_sd_change", ddN);          // analytic, no normal assigned
        put_acc(r, "pipeline_minus_analytic_change", dd_pipe);
        put_acc(r, "alg_signed_err", alg_est_s);       // d_est - sd(p_est)
        put_acc(r, "alg_unsigned_err", alg_est_u);     // a_est - |sd(p_est)|
        r.u("m1_misclassified", m1_err);
        r.u("m2_tp", m2.tp());
        r.u("m2_fp", m2.fp());
        r.u("m2_tn", m2.tn());
        r.u("m2_fn", m2.fn());
        r.u("m2_boundary", m2.boundary_total());
        r.u("m2_unresolved", m2.unresolved_total());
    }
    static const char* gname[3] = {"all", "geo", "unaff"};
    for (int g = 0; g < 3; ++g) {
        const std::string p = std::string("cls_") + gname[g] + "_";
        r.u(p + "in_in", cls[g][0][0]);
        r.u(p + "in_out", cls[g][0][1]);
        r.u(p + "out_in", cls[g][1][0]);
        r.u(p + "out_out", cls[g][1][1]);
        r.u(p + "unresolved", cls_unres[g]);
    }
    r.u("geo_points", geo_n);
    r.u("geo_out_ref", geo_out_ref);
    r.u("geo_out_est", geo_out_est);
    r.u("unaff_out_ref", u_out_ref);
    r.u("unaff_out_est", u_out_est);
    r.u("elig_signed_pairs", nE);                      // population E of the attenuation
    r.od("peak_true", pkr);                            // max over E of dir * d_ref
    r.od("peak_est", pke);
    r.od("mean_true", mnr);
    r.od("mean_est", mne);
    r.od("atten_peak", att_peak);                      // 1 - peak_est / peak_true, not clipped
    r.od("atten_mean", att_mean);
    put_acc(r, "err_signed_E", ds_G);                  // d_est - d_ref on E
    put_acc(r, "err_signed_U", ds_U);
    put_acc(r, "err_unsigned_G", ea_G);                // a_est - a_ref on G (valid pairs)
    put_acc(r, "err_unsigned_U", ea_U);
    put_acc(r, "unaff_dev", u_est);                    // d_est on U (signed)
    r.s("verdict", verdict_name(est.res.decision));
    r.b("verdict_changed", std::string(verdict_name(est.res.decision)) !=
                               std::string(verdict_name(ref.res.decision)));
    r.od("coverage", cov(est));
    r.b("coverage_ok", est.res.coverage.sufficient());
    r.u("out_of_tolerance", est.cls.ledger.out_of_tolerance);
    r.u("unresolved", unresolved_count(est));
    r.u("sign_ambiguous", est.g.counts.ambiguous);
    r.u("regions", rs_est.n);
    r.u("regions_localizing", rs_est.loc);
    if (box_sdf) {
        r.u("regions_viol", rs_est.viol);
        r.u("regions_artificial", rs_est.n - rs_est.viol);
        r.u("ldef_positive", [&] { std::size_t c = 0; for (const RefLabel l : t.ldef) c += l == RefLabel::Positive; return c; }());
        r.u("ldef_positive_in_regions", rs_est.ldef_pos_in);
    } else {
        for (const char* k : {"regions_viol", "regions_artificial", "ldef_positive", "ldef_positive_in_regions"}) r.s(k, "NA");
    }
    r.u("points_in_regions", rs_est.pts_in);
    r.u("unsupported_exceedances", est.res.defects.unsupported_points());
    r.od("loc_err_mm", loc_err(rs_est));
    if (extra) extra->est_region_centroid = rs_est.best_centroid;

    if (!have) {
        for (std::size_t j = first_paired; j < r.size(); ++j) r.row()[j].second = "NA";
    }
    return Status::ok();
}

Status run_id_columns(RowBuilder& r, const std::string& exp, const std::string& cond,
                      const std::string& variant, int k) {
    r.s("experiment", exp);
    r.s("condition", cond);
    r.s("variant", variant);
    r.u("seed", static_cast<std::size_t>(k));
    return Status::ok();
}

}  // namespace

// ---------------------------------------------------------------------------
// Experiment A
// ---------------------------------------------------------------------------

Status run_alignment_scan(const ExperimentContext& box, const DefectCondition& cond, int k,
                          std::vector<Row>& rows) {
    const SeedSet seeds = seeds_for(k);
    const RigidTransform T_true = demo_transform();
    DefectPlacement pl;
    Status s = box_placement(box.mesh, pl);
    if (!s.is_ok()) return s;
    GeneratedScan g;
    s = make_scan(box.mesh, &cond, &pl, kAlignmentSampleCount, seeds.sampling, 0.0, seeds.noise,
                  T_true, true, g);
    if (!s.is_ok()) return s;
    Arm ref;
    s = inspect_arm(box, g.scan, T_true, ref);
    if (!s.is_ok()) return s;

    std::vector<Perturbation> list;
    Perturbation identity;
    identity.id = "P00";
    identity.description = "true alignment (reference)";
    list.push_back(identity);
    const std::vector<std::string> keep = defect_perturbation_ids();
    for (const Perturbation& p : alignment_perturbations()) {
        if (cond.profile == DefectKind::None ||
            std::find(keep.begin(), keep.end(), p.id) != keep.end()) {
            list.push_back(p);
        }
    }
    for (const Perturbation& p : list) {
        RigidTransform delta;
        s = perturbation_transform(p, delta);
        if (!s.is_ok()) return s;
        const RigidTransform T_est = estimated_alignment(delta, T_true);
        Arm est;
        const bool is_identity = p.id == "P00";
        if (!is_identity) {
            s = inspect_arm(box, g.scan, T_est, est);
            if (!s.is_ok()) return s;
        }
        RowBuilder r;
        (void)run_id_columns(r, "A", cond.id, p.id, k);
        r.s("description", p.description);
        r.d("angle_deg", p.angle_rad * 180.0 / kPi);
        r.d("translation_param_norm_mm", delta.translation_mm().norm());
        s = paired_columns(box, g.t, ref, is_identity ? &ref : &est, &p, true, r, nullptr);
        if (!s.is_ok()) return s;
        Row row;
        s = r.finish(row);
        if (!s.is_ok()) return s;
        rows.push_back(std::move(row));
    }
    return Status::ok();
}


// ---------------------------------------------------------------------------
// Experiment B
// ---------------------------------------------------------------------------

namespace {

using Clock = std::chrono::steady_clock;
double seconds_since(const Clock::time_point& t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

const char* icp_outcome_name(registration::IcpOutcome o) {
    using registration::IcpOutcome;
    switch (o) {
        case IcpOutcome::Success: return "Success";
        case IcpOutcome::InvalidInput: return "InvalidInput";
        case IcpOutcome::NonFinite: return "NonFinite";
        case IcpOutcome::InsufficientCorrespondences: return "InsufficientCorrespondences";
        case IcpOutcome::EstimatorDegenerate: return "EstimatorDegenerate";
        case IcpOutcome::NotConverged: return "NotConverged";
        case IcpOutcome::QualityFailed: return "QualityFailed";
        case IcpOutcome::Diverged: return "Diverged";
        case IcpOutcome::InternalFailure: return "InternalFailure";
    }
    return "Unknown";
}

struct IcpRun {
    bool accepted = false;
    std::string outcome;
    std::size_t iterations = 0;
    std::optional<double> fitness, rmse;
    RigidTransform T;
    double seconds = 0.0;
};

// variant 0: selected trimmed point-to-point ICP; 1: custom Eigen point-to-point
// (non-robust comparator). Frozen configuration of make_frozen_auto_parameters
// (6 mm correspondence distance; trimmed: retained fraction 0.90, minimum 20
// retained correspondences, RMSE-increase tolerance 0.15 mm).
Status run_icp_variant(int variant, const PointCloud& scan, const PointCloud& cad,
                       const RigidTransform& T_init, double scale_mm, IcpRun& out) {
    using registration::LocalRefinementMethod;
    IcpRun r;
    registration::IcpResult res;
    registration::IcpOutcome oc = registration::IcpOutcome::InvalidInput;
    const Clock::time_point t0 = Clock::now();
    Status st;
    if (variant == 0) {
        const auto p = make_frozen_auto_parameters(LocalRefinementMethod::EigenTrimmedPointToPoint, 0, scale_mm);
        registration::TrimmedIcpParameters tp{};
        tp.icp = p.icp;
        tp.retained_fraction = p.trimmed->retained_fraction;
        tp.min_retained_correspondences = p.trimmed->min_retained_correspondences;
        registration::TrimmedIcpDiagnostics d;
        st = registration::run_icp_trimmed_point_to_point(scan, cad, T_init, tp, res, d);
        oc = d.icp.outcome;
    } else {
        const auto p = make_frozen_auto_parameters(LocalRefinementMethod::EigenPointToPoint, 0, scale_mm);
        registration::IcpDiagnostics d;
        st = registration::run_icp_point_to_point(scan, cad, T_init, p.icp, res, d);
        oc = d.outcome;
    }
    r.seconds = seconds_since(t0);
    r.outcome = icp_outcome_name(oc);
    r.accepted = st.is_ok() && oc == registration::IcpOutcome::Success;
    if (r.accepted) {
        r.T = res.T_scan_to_cad_est;
        r.iterations = res.iteration_count;
        r.fitness = res.final_evaluation.fitness;
        r.rmse = res.final_evaluation.inlier_rmse_mm;
    }
    out = std::move(r);
    return Status::ok();  // a rejected ICP is an observation, not a harness error
}

std::vector<Vector3d> cloud_points(const PointCloud& c) {
    std::vector<Vector3d> v;
    v.reserve(c.size());
    for (std::size_t i = 0; i < c.size(); ++i) v.push_back(c.point_mm(i));
    return v;
}

// Pose of `est` relative to `ref`, both T_scan_to_cad, expressed in the CAD
// frame as DeltaT = T_est . T_ref^-1 (identity for equal alignments). It is
// reported through: the geodesic angle of its rotation (not a difference of
// angles), the displacement of the CAD points c0 and cd, and the displacement
// of the scan points (origin independent).
void pose_columns(RowBuilder& r, const std::string& p, const std::optional<RigidTransform>& est,
                  const std::optional<RigidTransform>& ref, const std::vector<Vector3d>& scan_pts,
                  const Vector3d& c0, const Vector3d& cd) {
    if (!est || !ref) {
        for (const char* k : {"rot_rad", "centre_mm", "defect_dx_mm", "defect_dy_mm", "defect_dz_mm",
                              "defect_mm", "disp_rms_mm", "disp_max_mm"}) {
            r.s(p + "_" + k, "NA");
        }
        return;
    }
    const RigidTransform delta = est->compose(ref->inverse());
    const Vector3d dd = delta.apply(cd) - cd;
    const Displacement ds = displacement(*est, *ref, scan_pts);
    r.d(p + "_rot_rad", rotation_error_rad(*est, *ref));
    r.d(p + "_centre_mm", (delta.apply(c0) - c0).norm());
    r.d(p + "_defect_dx_mm", dd.x());
    r.d(p + "_defect_dy_mm", dd.y());
    r.d(p + "_defect_dz_mm", dd.z());
    r.d(p + "_defect_mm", dd.norm());
    r.d(p + "_disp_rms_mm", ds.rms_mm);
    r.d(p + "_disp_max_mm", ds.max_mm);
}

}  // namespace

Status run_absorption_scan(const ExperimentContext& box, const DefectCondition& cond, int k,
                           AbsorptionControl& control, std::vector<Row>& rows,
                           std::vector<Row>& timing) {
    const SeedSet seeds = seeds_for(k);
    const RigidTransform T_true = demo_transform();
    DefectPlacement pl;
    Status s = box_placement(box.mesh, pl);
    if (!s.is_ok()) return s;
    GeneratedScan g;
    s = make_scan(box.mesh, &cond, &pl, kAbsorptionSampleCount, seeds.sampling, 0.0, seeds.noise,
                  T_true, true, g);
    if (!s.is_ok()) return s;
    PointCloud cad;
    {
        SurfaceSamples samples;
        s = sample_surface(box.mesh, kAbsorptionCadSampleCount, kAbsorptionCadSeed, samples);
        if (!s.is_ok()) return s;
        cad = samples.points;
    }
    const double scale = max_abs_coordinate_mm(g.scan, cad);
    const std::vector<Vector3d> scan_pts = cloud_points(g.scan);
    Arm ref;
    s = inspect_arm(box, g.scan, T_true, ref);
    if (!s.is_ok()) return s;

    for (int v = 0; v < 2; ++v) {
        IcpRun icp;
        // Experimental initialisation: the true alignment, not an operational
        // registration procedure.
        s = run_icp_variant(v, g.scan, cad, T_true, scale, icp);
        if (!s.is_ok()) return s;
        if (cond.id == "C0") {
            control.T_est[v] = icp.accepted ? std::optional<RigidTransform>(icp.T) : std::nullopt;
        }
        Arm est;
        if (icp.accepted) {
            s = inspect_arm(box, g.scan, icp.T, est);
            if (!s.is_ok()) return s;
        }
        RowBuilder r;
        (void)run_id_columns(r, "B", cond.id, v == 0 ? "M1_trimmed" : "M2_eigen", k);
        r.b("icp_accepted", icp.accepted);
        r.s("icp_outcome", icp.outcome);
        r.u("icp_iterations", icp.iterations);
        r.od("icp_fitness", icp.fitness);
        r.od("icp_rmse_mm", icp.rmse);
        const std::optional<RigidTransform> t_est =
            icp.accepted ? std::optional<RigidTransform>(icp.T) : std::nullopt;
        pose_columns(r, "truth", t_est, T_true, scan_pts, kBoxCentre, kBoxDefectCentre);
        pose_columns(r, "ctrl", cond.id == "C0" ? std::nullopt : t_est,
                     cond.id == "C0" ? std::nullopt : control.T_est[v], scan_pts, kBoxCentre,
                     kBoxDefectCentre);
        s = paired_columns(box, g.t, ref, icp.accepted ? &est : nullptr, nullptr, true, r, nullptr);
        if (!s.is_ok()) return s;
        Row row;
        s = r.finish(row);
        if (!s.is_ok()) return s;
        rows.push_back(std::move(row));
        RowBuilder tr;
        (void)run_id_columns(tr, "B", cond.id, v == 0 ? "M1_trimmed" : "M2_eigen", k);
        tr.d("icp_seconds", icp.seconds);
        Row trow;
        s = tr.finish(trow);
        if (!s.is_ok()) return s;
        timing.push_back(std::move(trow));
    }
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Experiment C
// ---------------------------------------------------------------------------

Status AutoContexts::build(const std::string& fixture_dir) {
    Status s = lprism.build(fixture_dir + "/l_prism_40x25x10.stl");
    if (!s.is_ok()) return s;
    s = box.build(fixture_dir + "/package_box_40x25x10.stl");
    if (!s.is_ok()) return s;
    return load_fixtures(fixture_dir, fixtures);
}

std::string auto_condition_name(int fixture, int condition) {
    static const char* c[3] = {"clean_defect_free", "clean_pocket", "noise0.03_pocket"};
    return std::string(fixture == 0 ? "lprism_" : "box_") + c[condition];
}

Status run_auto_attempt(const AutoContexts& ctxs, int fixture, int condition, int k, Row& row_out,
                        Row& timing_out) {
    if (fixture < 0 || fixture > 1 || condition < 0 || condition > 2) {
        return Status::error("invalid experiment C cell");
    }
    const ExperimentContext& cx = fixture == 0 ? ctxs.lprism : ctxs.box;
    const FixtureGeometry& fg = fixture == 0 ? ctxs.fixtures.lprism : ctxs.fixtures.box;
    const std::uint64_t base = kAutoSeedBase + 1000ull * static_cast<std::uint64_t>(k);
    const std::uint64_t seed_cad = base + 1, seed_scan = base + 2, seed_noise = base + 3,
                        seed_pose = base + 5, seed_ransac = base + 7;
    // True alignment: the intended pose range of the registration benchmark.
    TransformSamplingConfig tc;
    tc.seed = seed_pose;
    tc.theta_max_rad = kIntendedPoseThetaMaxRad;
    tc.t_max_mm = kIntendedPoseTranslationMaxMm;
    tc.max_rotation_attempts = 1000;
    // Numerical integrity bound of the accepted transform (SPEC §16.4).
    tc.rotation_tolerance = 1e-12;
    SampledTransform pose;
    Status s = sample_rigid_transform(tc, pose);
    if (!s.is_ok()) return s;
    const RigidTransform T_true = pose.T_scan_to_cad_true;

    DefectPlacement pl;
    s = fixture == 0 ? lprism_placement(cx.mesh, pl) : box_placement(cx.mesh, pl);
    if (!s.is_ok()) return s;
    DefectCondition cond{"C" + std::to_string(condition), DefectKind::None, 0.0, 0.0};
    if (condition >= 1) cond = {"C" + std::to_string(condition), DefectKind::Pocket, -0.5, 2.5};
    const double sigma = condition == 2 ? kAutoNoiseSigmaMm : 0.0;
    GeneratedScan g;
    s = make_scan(cx.mesh, &cond, &pl, kAutoSampleCount, seed_scan, sigma, seed_noise, T_true,
                  fixture == 1, g);
    if (!s.is_ok()) return s;
    PointCloud cad;
    {
        SurfaceSamples samples;
        s = sample_surface(cx.mesh, kAutoSampleCount, seed_cad, samples);
        if (!s.is_ok()) return s;
        cad = samples.points;
    }

    // Registration receives only the two clouds and the frozen configuration.
    const registration::AutoRegistrationParameters params = make_frozen_auto_parameters(
        registration::LocalRefinementMethod::EigenTrimmedPointToPoint,
        static_cast<std::uint32_t>(seed_ransac), max_abs_coordinate_mm(g.scan, cad));
    registration::AutoRegistrationResult result;
    registration::AutoRegistrationDiagnostics diag;
    const Status rs = registration::run_auto_registration(g.scan, cad, params, result, diag);
    const bool accepted =
        rs.is_ok() && diag.outcome == registration::AutoRegistrationOutcome::Success;

    // Scientific true-alignment reference (never an operational fallback).
    Arm ref;
    s = inspect_arm(cx, g.scan, T_true, ref);
    if (!s.is_ok()) return s;
    Arm est;
    PairedExtra extra;
    PoseAssessment pa;
    if (accepted) {
        s = inspect_arm(cx, g.scan, result.T_scan_to_cad_est, est);
        if (!s.is_ok()) return s;
        const RigidTransform T_cad_to_scan = T_true.inverse();
        std::vector<Vector3d> whole;
        const PointCloud& nominal = g.truth.sample_truth.nominal_cad.points;
        for (std::size_t i = 0; i < nominal.size(); ++i) whole.push_back(T_cad_to_scan.apply(nominal.point_mm(i)));
        AccuracyScales sc;
        sc.h_fixed_ref_mm = std::sqrt(fg.surface_area_mm2 / static_cast<double>(kReferenceSampleCount));
        sc.h_sampling_relative_mm = std::sqrt(fg.surface_area_mm2 / static_cast<double>(kAutoSampleCount));
        sc.bbox_diagonal_mm = fg.bbox_diagonal_mm;
        pa = assess_pose(result.T_scan_to_cad_est, T_true, fg.symmetry.poses, whole, whole, sc);
    }

    RowBuilder r;
    (void)run_id_columns(r, "C", auto_condition_name(fixture, condition), "auto_trimmed", k);
    r.u("attempted", 1);
    r.b("accepted", accepted);
    r.s("outcome", registration::auto_registration_outcome_name(diag.outcome));
    r.s("failed_component", registration::failed_component_name(diag.failed_component));
    r.s("component_outcome", auto_component_outcome_name(diag));
    if (accepted) {
        r.s("pose_label", pose_label_name(pa.label_fixed_ref));
        r.s("result_class", result_class_name(classify_result(true, pa.label_fixed_ref)));
        r.d("raw_rot_rad", pa.raw_whole.rotation_error_rad);
        r.d("raw_disp_max_mm", pa.raw_whole.disp_max_mm);
        r.d("adjusted_disp_max_mm", pa.adjusted_whole.disp_max_mm);
        r.s("symmetry_applied", pa.best_symmetry_index == 0
                                    ? "identity"
                                    : fg.symmetry.names[pa.best_symmetry_index]);
        r.od("final_fitness", result.final_evaluation.fitness);
        r.od("final_rmse_mm", result.final_evaluation.inlier_rmse_mm);
    } else {
        for (const char* c : {"pose_label", "result_class", "raw_rot_rad", "raw_disp_max_mm",
                              "adjusted_disp_max_mm", "symmetry_applied", "final_fitness",
                              "final_rmse_mm"}) {
            r.s(c, "NA");
        }
    }
    s = paired_columns(cx, g.t, ref, accepted ? &est : nullptr, nullptr, fixture == 1, r, &extra);
    if (!s.is_ok()) return s;
    // Localization against the true CAD frame (above: loc_err_mm) and, labelled
    // separately, against the true defect centre mapped by the applied symmetry.
    if (accepted && extra.est_region_centroid && g.t.has_defect) {
        const Vector3d target = fg.symmetry.poses[pa.best_symmetry_index].apply(g.t.centre);
        r.d("loc_err_sym_adjusted_mm", (*extra.est_region_centroid - target).norm());
    } else {
        r.s("loc_err_sym_adjusted_mm", "NA");
    }
    s = r.finish(row_out);
    if (!s.is_ok()) return s;

    RowBuilder tr;
    (void)run_id_columns(tr, "C", auto_condition_name(fixture, condition), "auto_trimmed", k);
    const registration::AutoRegistrationTimes& tm = diag.times;
    tr.d("scan_preprocessing_s", tm.scan_preprocessing_s);
    tr.d("cad_preprocessing_s", tm.cad_preprocessing_s);
    tr.d("global_registration_s", tm.global_registration_s);
    tr.d("local_refinement_s", tm.local_refinement_s);
    tr.d("final_assessment_s", tm.final_assessment_s);
    tr.d("total_s", tm.total_s);
    return tr.finish(timing_out);
}

// ---------------------------------------------------------------------------
// Experiment D
// ---------------------------------------------------------------------------

Status run_runtime_cell(const ExperimentContext& box, std::size_t n, int condition,
                        std::vector<Row>& results, std::vector<Row>& timing) {
    const RigidTransform T = demo_transform();
    const SeedSet seeds = seeds_for(1);
    const double sigma = condition == 1 ? kRuntimeNoiseSigmaMm : 0.0;
    GeneratedScan g;
    Status s = make_scan(box.mesh, nullptr, nullptr, n, seeds.sampling, sigma, seeds.noise, T,
                         false, g);
    if (!s.is_ok()) return s;
    ToleranceBand band;
    s = ToleranceBand::create_symmetric(kExpToleranceMm, band);
    if (!s.is_ok()) return s;
    const DefectGroupingParameters grouping{kExpClusterRadiusMm, kExpMinRegionPoints};
    const CoverageParameters coverage{kExpCoverageSamples, kExpCoverageSeed, kExpCoverageRadiusMm,
                                      kExpCoverageMinSupport, kExpCoverageMinFraction};
    const std::string cname = condition == 1 ? "noise0.125" : "noise_free";

    for (int pass = 0; pass < kRuntimeWarmups + kRuntimeRepetitions; ++pass) {
        const bool warm = pass < kRuntimeWarmups;
        double t_index, t_unsigned, t_signed, t_classify, t_population, t_group, t_coverage,
            t_verdict, t_run, t_model, t_json, t_html;

        Clock::time_point t0 = Clock::now();
        MeshDistanceIndex index;
        MeshDistanceOutcome mo = MeshDistanceOutcome::InvalidInput;
        s = MeshDistanceIndex::build(box.mesh, 1, index, mo);
        t_index = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        UnsignedDeviationResult u;
        DeviationOutcome uo = DeviationOutcome::InvalidInput;
        s = compute_unsigned_deviation(g.scan, T, box.mesh, index, u, uo);
        t_unsigned = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        SignedDeviationResult sg;
        SignedOutcome so = SignedOutcome::InvalidInput;
        s = compute_signed_deviation(u, box.mesh, box.pseudonormals, box.decision, sg, so);
        t_signed = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        ToleranceClassificationResult cls;
        s = classify_tolerance(u, sg, box.mesh, box.decision, band, cls);
        t_classify = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        InspectionPopulation pop;
        s = classify_inspection_population(u, cls, std::nullopt, pop);
        t_population = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        DefectRegionAnalysis defects;
        s = group_defect_regions(u, sg, cls, pop, grouping, defects);
        t_group = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        CoverageResult cov;
        s = estimate_surface_coverage(box.mesh, u, pop, std::nullopt, coverage, cov);
        t_coverage = seconds_since(t0);
        if (!s.is_ok()) return s;

        t0 = Clock::now();
        VerdictDecision decision;
        s = decide_verdict(pop, defects, cov, decision);
        t_verdict = seconds_since(t0);
        if (!s.is_ok()) return s;

        // The orchestration repeats the verification, population, grouping,
        // coverage and verdict work above; its time overlaps those components.
        t0 = Clock::now();
        const InspectionInputs in{box.mesh, u, sg, box.decision, band, cls, std::nullopt,
                                  grouping, coverage};
        InspectionResult res;
        s = run_inspection(RegistrationGate::Succeeded, &in, res);
        t_run = seconds_since(t0);
        if (!s.is_ok()) return s;

        InspectionReportInput rin;
        rin.id = {"package_box_40x25x10", "synthetic_runtime", "package_box_40x25x10.stl"};
        rin.band = band;
        rin.grouping = grouping;
        rin.coverage = coverage;
        rin.heatmap = HeatmapConfig{kHeatmapRangeMm};
        rin.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};
        const DeviationExportInput ex{g.scan, T, box.mesh, u, sg, box.decision, PointSource::Synthetic};
        rin.registration.succeeded = true;
        rin.registration.source = RegistrationSource::SuppliedAlignment;
        rin.registration.component_outcome = "SUPPLIED_ALIGNMENT";
        rin.registration.T_scan_to_cad_est = T;
        rin.export_input = &ex;
        rin.classification = &cls;
        rin.result = &res;
        t0 = Clock::now();
        InspectionReportModel model;
        s = build_inspection_report_model(rin, model);
        t_model = seconds_since(t0);
        if (!s.is_ok()) return s;
        std::string json, html;
        t0 = Clock::now();
        s = serialize_inspection_json(model, json);
        t_json = seconds_since(t0);
        if (!s.is_ok()) return s;
        t0 = Clock::now();
        s = serialize_inspection_html(model, html);
        t_html = seconds_since(t0);
        if (!s.is_ok()) return s;

        RowBuilder tr;
        tr.s("experiment", "D");
        tr.u("scan_points", g.scan.size());
        tr.s("condition", cname);
        tr.u("pass", static_cast<std::size_t>(pass));
        tr.b("warmup", warm);
        tr.d("index_build_s", t_index);
        tr.d("unsigned_deviation_s", t_unsigned);
        tr.d("signed_deviation_s", t_signed);
        tr.d("tolerance_classification_s", t_classify);
        tr.d("population_s", t_population);
        tr.d("defect_grouping_s", t_group);
        tr.d("coverage_s", t_coverage);
        tr.d("verdict_s", t_verdict);
        tr.d("run_inspection_overlapping_s", t_run);
        tr.d("report_model_s", t_model);
        tr.d("report_json_s", t_json);
        tr.d("report_html_s", t_html);
        Row trow;
        s = tr.finish(trow);
        if (!s.is_ok()) return s;
        timing.push_back(std::move(trow));

        if (pass == 0) {
            RowBuilder r;
            r.s("experiment", "D");
            r.u("scan_points", g.scan.size());
            r.s("condition", cname);
            r.u("evaluated", pop.ledger.evaluated);
            r.u("out_of_tolerance", cls.ledger.out_of_tolerance);
            r.u("accepted_regions", res.defects.regions.size());
            r.u("unsupported_exceedances", res.defects.unsupported_points());
            r.s("verdict", verdict_name(res.decision));
            r.od("coverage", res.coverage.coverage_fraction);
            r.u("result_json_bytes", json.size());
            r.u("report_html_bytes", html.size());
            r.b("orchestration_matches_stages", std::string(verdict_name(res.decision)) ==
                                                    std::string(verdict_name(decision)));
            Row row;
            s = r.finish(row);
            if (!s.is_ok()) return s;
            results.push_back(std::move(row));
        }
    }
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

std::string serialize_metrology_config(const std::string& open3d_version) {
    std::ostringstream o;
    o << "{\n";
    o << "  \"open3d_version\": \"" << open3d_version << "\",\n";
#ifdef __OPTIMIZE__
    o << "  \"compiler_optimization\": \"enabled\",\n";
#else
    o << "  \"compiler_optimization\": \"none (no -O flags; absolute runtimes are not representative of an optimized build)\",\n";
#endif
    o << "  \"inspection\": {\"tolerance_mm\": " << format_shortest(kExpToleranceMm)
      << ", \"cluster_radius_mm\": " << format_shortest(kExpClusterRadiusMm)
      << ", \"min_region_points\": " << kExpMinRegionPoints
      << ", \"coverage_samples\": " << kExpCoverageSamples
      << ", \"coverage_seed\": " << kExpCoverageSeed
      << ", \"coverage_radius_mm\": " << format_shortest(kExpCoverageRadiusMm)
      << ", \"coverage_min_support\": " << kExpCoverageMinSupport
      << ", \"coverage_min_fraction\": " << format_shortest(kExpCoverageMinFraction) << "},\n";
    o << "  \"seeds\": {\"sampling\": \"1000+k\", \"noise\": \"2000+k\", \"k\": \"1..5\""
      << ", \"auto_base\": " << kAutoSeedBase << ", \"auto_streams\": \"cad +1, scan +2, noise +3, pose +5, ransac +7 (+1000 k)\"},\n";
    o << "  \"true_alignment_A_B_D\": \"demo transform of the scan-quality group A\",\n";
    o << "  \"alignment\": {\"scan_points\": " << kAlignmentSampleCount << ", \"conditions\": [";
    bool first = true;
    for (const DefectCondition& c : alignment_conditions()) {
        o << (first ? "" : ", ") << "{\"id\": \"" << c.id << "\", \"amplitude_mm\": "
          << format_shortest(c.amplitude_mm) << ", \"radius_mm\": " << format_shortest(c.support_radius_mm) << "}";
        first = false;
    }
    o << "], \"perturbations\": [";
    first = true;
    for (const Perturbation& p : alignment_perturbations()) {
        o << (first ? "" : ", ") << "{\"id\": \"" << p.id << "\", \"description\": \""
          << p.description << "\", \"angle_rad\": " << format_shortest(p.angle_rad) << ", \"axis\": ["
          << format_shortest(p.axis.x()) << ", " << format_shortest(p.axis.y()) << ", " << format_shortest(p.axis.z())
          << "], \"centre_mm\": [" << format_shortest(p.centre_mm.x()) << ", " << format_shortest(p.centre_mm.y()) << ", "
          << format_shortest(p.centre_mm.z()) << "], \"translation_mm\": [" << format_shortest(p.translation_mm.x()) << ", "
          << format_shortest(p.translation_mm.y()) << ", " << format_shortest(p.translation_mm.z()) << "]}";
        first = false;
    }
    o << "], \"defect_condition_perturbations\": [";
    first = true;
    for (const std::string& id : defect_perturbation_ids()) {
        o << (first ? "\"" : ", \"") << id << "\"";
        first = false;
    }
    o << "], \"composition\": \"T_est = DeltaT . T_true; DeltaT(p) = R (p - c) + c + dt (CAD frame)\"},\n";
    o << "  \"absorption\": {\"scan_points\": " << kAbsorptionSampleCount
      << ", \"cad_reference_points\": " << kAbsorptionCadSampleCount
      << ", \"cad_reference_seed\": " << kAbsorptionCadSeed
      << ", \"initialisation\": \"true alignment (experimental, not operational)\""
      << ", \"icp\": {\"correspondence_distance_mm\": 6.0, \"trimmed_retained_fraction\": 0.90"
      << ", \"trimmed_min_retained\": 20, \"trimmed_rmse_increase_tolerance_mm\": 0.15},"
      << " \"conditions\": [";
    first = true;
    for (const DefectCondition& c : absorption_conditions()) {
        o << (first ? "" : ", ") << "{\"id\": \"" << c.id << "\", \"profile\": \""
          << (c.profile == DefectKind::Bump ? "gaussian" : (c.profile == DefectKind::Pocket ? "flat" : "none"))
          << "\", \"amplitude_mm\": " << format_shortest(c.amplitude_mm) << ", \"radius_mm\": "
          << format_shortest(c.support_radius_mm) << "}";
        first = false;
    }
    o << "]},\n";
    o << "  \"automatic\": {\"scan_points\": " << kAutoSampleCount << ", \"noise_sigma_mm\": "
      << format_shortest(kAutoNoiseSigmaMm) << ", \"configuration\": \"make_frozen_auto_parameters, trimmed ICP\"},\n";
    o << "  \"runtime\": {\"sizes\": [5000, 20000, 80000, 320000], \"noise_sigma_mm\": "
      << format_shortest(kRuntimeNoiseSigmaMm) << ", \"warmups\": " << kRuntimeWarmups
      << ", \"repetitions\": " << kRuntimeRepetitions << "}\n";
    o << "}\n";
    return o.str();
}

}  // namespace scan_to_cad::validation
