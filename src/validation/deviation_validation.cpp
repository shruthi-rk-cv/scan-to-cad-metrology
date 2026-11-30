#include "validation/deviation_validation.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <limits>
#include <sstream>
#include <utility>

#include "adapters/mesh_distance_query.hpp"
#include "cad/mesh_pseudonormals.hpp"
#include "cad/mesh_validation.hpp"
#include "core/units.hpp"
#include "io/stl_loader.hpp"
#include "report/deviation_csv.hpp"
#include "sim/scan_simulator.hpp"

namespace scan_to_cad::validation {

namespace {

constexpr std::size_t kSampleCount = 20000;
constexpr std::uint64_t kSamplingSeed = 20240601;
constexpr double kC = 100.0;  // SPEC §15.1 default multiplier
constexpr double kEps = std::numeric_limits<double>::epsilon();

// Fixture geometry: data/fixtures/package_box_40x25x10.stl.
const Eigen::Vector3d kBoxCentre(20.0, 12.5, 5.0);
const Eigen::Vector3d kBoxHalf(20.0, 12.5, 5.0);

// T_scan_to_cad of scripts/run_simulate_demo.sh (30 deg about z composed with
// 10 deg about x, translation (12.5, -7.25, 30) mm), row-major.
constexpr double kDemoTransform[16] = {
    0.8660254037844387, -0.49240387650610395, 0.08682408883346515, 12.5,
    0.49999999999999994, 0.8528685319524433, -0.1503837331804353, -7.25,
    0.0, 0.17364817766693033, 0.984807753012208, 30.0,
    0.0, 0.0, 0.0, 1.0};
constexpr double kRotationTolerance = 2.2e-14;

// Analytic signed distance to the axis-aligned box (positive outside).
double box_signed_distance(const Eigen::Vector3d& p) {
    const Eigen::Vector3d q = (p - kBoxCentre).cwiseAbs() - kBoxHalf;
    return q.cwiseMax(0.0).norm() + std::min(q.maxCoeff(), 0.0);
}

std::string num(double v) {
    char buf[64];
    const auto r = std::to_chars(buf, buf + sizeof buf, v);
    return std::string(buf, r.ptr);
}
std::string num(const std::optional<double>& v) { return v ? num(*v) : "NA"; }

struct ErrorAccumulator {
    std::size_t n = 0;
    double sum = 0.0, abs_sum = 0.0, sq_sum = 0.0, max_abs = 0.0;
    void add(double e) {
        ++n;
        sum += e;
        abs_sum += std::fabs(e);
        sq_sum += e * e;
        max_abs = std::max(max_abs, std::fabs(e));
    }
    ErrorMetrics metrics() const {
        ErrorMetrics m;
        m.count = n;
        if (n > 0) {
            const double d = static_cast<double>(n);
            m.bias = sum / d;
            m.mae = abs_sum / d;
            m.rmse = std::sqrt(sq_sum / d);
            m.max_abs = max_abs;
        }
        return m;
    }
};

ObservedState observed_state(const PointDeviation& u, const PointSignedDeviation& g) {
    if (!u.is_valid()) {
        return kNoMeasurement;
    }
    if (g.sign_state == SignState::Determined) {
        return g.signed_measurement->side == SideOfSurface::OnSurface
                   ? kOnSurface
                   : kDeterminedNonzero;
    }
    return g.ambiguity == SignAmbiguity::WithinFloat32Band ? kAmbiguousBand
                                                           : kAmbiguousOther;
}

std::vector<DefectSpec> make_defects(DefectKind kind) {
    std::vector<DefectSpec> d;
    if (kind == DefectKind::None) {
        return d;
    }
    DefectSpec s;
    s.centre_face = 3;
    s.centre_barycentric = Barycentric{0.25, 0.25, 0.5};
    s.support_radius_mm = 5.0;
    s.coplanarity_angle_tolerance_rad = 1e-6;
    s.coplanarity_distance_tolerance_mm = 1e-9;
    if (kind == DefectKind::Bump) {
        s.id = "bump1";
        s.profile = DefectProfile::GAUSSIAN;
        s.amplitude_mm = 0.5;
        s.sigma_mm = 2.0;
    } else {
        s.id = "pocket1";
        s.profile = DefectProfile::FLAT_POCKET;
        s.amplitude_mm = -0.5;
    }
    d.push_back(s);
    return d;
}

}  // namespace

std::vector<DeviationCaseSpec> deviation_validation_cases() {
    return {
        {"ideal", false, DefectKind::None, false},
        {"outward", false, DefectKind::Bump, false},
        {"inward", false, DefectKind::Pocket, false},
        {"transformed", true, DefectKind::Bump, false},
        {"accounting", true, DefectKind::Bump, true},
    };
}

Status run_deviation_case(const DeviationCaseSpec& spec, const std::string& cad_path,
                          DeviationCaseRun& out) {
    DeviationCaseRun run;
    DeviationCaseResult& r = run.result;
    r.name = spec.name;
    r.sampling_seed = kSamplingSeed;
    r.sample_count = kSampleCount;
    r.heatmap_range_mm = kHeatmapRangeMm;

    // CAD mesh and production measurement chain.
    Status s = load_stl(cad_path, LengthUnit::Millimetre, run.mesh);
    if (!s.is_ok()) {
        return s;
    }
    const TriangleMesh& mesh = run.mesh;
    Eigen::Vector3d lo = mesh.vertex_mm(0), hi = mesh.vertex_mm(0);
    for (std::size_t v = 0; v < mesh.vertex_count(); ++v) {
        lo = lo.cwiseMin(mesh.vertex_mm(v));
        hi = hi.cwiseMax(mesh.vertex_mm(v));
    }
    if (lo != Eigen::Vector3d::Zero() || hi != 2.0 * kBoxHalf) {
        return Status::error("deviation validation: CAD fixture is not the 40x25x10 mm box");
    }
    MeshValidationReport report;
    s = validate_mesh(mesh, report);
    if (!s.is_ok()) {
        return s;
    }
    MeshDistanceIndex index;
    MeshDistanceOutcome mo = MeshDistanceOutcome::InvalidInput;
    s = MeshDistanceIndex::build(mesh, 1, index, mo);
    if (!s.is_ok()) {
        return s;
    }
    MeshPseudonormals pn;
    s = MeshPseudonormals::build(mesh, report, pn);
    if (!s.is_ok()) {
        return s;
    }
    s = select_deviation_mode(report, mesh, index, pn, run.decision);
    if (!s.is_ok()) {
        return s;
    }

    // Simulation with the known true transform.
    SimulationConfig cfg;
    cfg.sample_count = kSampleCount;
    cfg.seed = kSamplingSeed;
    cfg.defects = make_defects(spec.defect);
    if (spec.nontrivial_transform) {
        Eigen::Matrix4d M;
        for (int i = 0; i < 16; ++i) {
            M(i / 4, i % 4) = kDemoTransform[i];
        }
        s = RigidTransform::from_homogeneous(M, kRotationTolerance, cfg.T_scan_to_cad_true);
        if (!s.is_ok()) {
            return s;
        }
        r.transform_description =
            "rotation 30 deg about z composed with 10 deg about x, translation (12.5, -7.25, 30) mm";
    } else {
        r.transform_description = "identity";
    }
    run.T_scan_to_cad_true = cfg.T_scan_to_cad_true;
    ScannerImperfections imp;
    if (spec.partial_observation_and_outliers) {
        imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
        imp.visibility.view_direction_scan = Eigen::Vector3d(0, 0, -1);
        imp.visibility.grazing_tolerance = 0.1;
        imp.outlier_fraction = 0.02;
        imp.outlier_seed = 99;
        r.imperfections_description =
            "view direction (0,0,-1), grazing tolerance 0.1, outlier fraction 0.02 (seed 99), noise sigma 0";
    } else {
        r.imperfections_description = "none (visibility off, noise sigma 0, outlier fraction 0)";
    }
    r.defect_description = "none";
    if (spec.defect == DefectKind::Bump) {
        r.defect_description =
            "gaussian bump1 face 3 bary (0.25,0.25,0.5) amplitude +0.5 mm support radius 5 mm sigma 2 mm";
    } else if (spec.defect == DefectKind::Pocket) {
        r.defect_description =
            "flat_pocket pocket1 face 3 bary (0.25,0.25,0.5) amplitude -0.5 mm support radius 5 mm";
    }
    ScannerSimulationGroundTruth truth;
    s = simulate_scan(mesh, cfg, imp, run.scan, truth);
    if (!s.is_ok()) {
        return s;
    }
    const PointCloud& scan = run.scan;

    // Production measurement (receives no ground truth).
    DeviationOutcome uo = DeviationOutcome::InvalidInput;
    s = compute_unsigned_deviation(scan, run.T_scan_to_cad_true, mesh, index,
                                   run.unsigned_result, uo);
    if (!s.is_ok()) {
        return s;
    }
    SignedOutcome so = SignedOutcome::InvalidInput;
    s = compute_signed_deviation(run.unsigned_result, mesh, pn, run.decision,
                                 run.signed_result, so);
    if (!s.is_ok()) {
        return s;
    }

    // Production statistics and exports.
    s = summarize_deviation_statistics(run.unsigned_result, run.signed_result, mesh,
                                       run.decision, r.statistics);
    if (!s.is_ok()) {
        return s;
    }
    r.ledger = r.statistics.ledger;
    r.observed_mode = run.decision.mode;
    r.mode_reasons = run.decision.reasons;
    const DeviationExportInput input{scan, run.T_scan_to_cad_true, mesh,
                                     run.unsigned_result, run.signed_result,
                                     run.decision, PointSource::Synthetic};
    std::string csv;
    s = serialize_deviation_csv(input, csv);
    if (!s.is_ok()) {
        return s;
    }
    r.csv_rows = static_cast<std::size_t>(std::count(csv.begin(), csv.end(), '\n')) - 1;
    PointCloud verts;
    std::vector<Rgb8> colors;
    s = build_deviation_heatmap(input, HeatmapConfig{kHeatmapRangeMm}, verts, colors,
                                r.heatmap);
    if (!s.is_ok()) {
        return s;
    }

    // Scale, bound and guard (SPEC §15.1).
    double scale = mesh_coordinate_scale_mm(mesh);
    for (std::size_t i = 0; i < scan.size(); ++i) {
        scale = std::max(scale, scan.point_mm(i).cwiseAbs().maxCoeff());
        scale = std::max(scale, run.T_scan_to_cad_true.apply(scan.point_mm(i)).cwiseAbs().maxCoeff());
    }
    const double mesh_scale = mesh_coordinate_scale_mm(mesh);
    r.coordinate_scale_mm = scale;
    r.bound_mm = kC * kEps * scale;
    r.guard_mm = 2.0 * r.bound_mm;

    // Accounting against the simulator realization.
    const ScannerRealization& re = truth.realization;
    r.scan_points = scan.size();
    r.outlier_points = re.outlier_count;
    r.inlier_points = re.visible_count;
    r.removed_by_visibility = re.removed_by_visibility;
    r.nominal_facing_area_fraction = re.nominal_facing_area_fraction;
    r.expected_valid = scan.size();
    r.observed_valid = r.ledger.measured;
    if (truth.scan_points.size() != scan.size() ||
        r.inlier_points + r.outlier_points != r.scan_points ||
        r.removed_by_visibility != kSampleCount - re.visible_count) {
        ++r.fail_accounting;
    }
    if (r.ledger.excluded_non_finite != 0 || r.csv_rows != r.scan_points ||
        r.heatmap.vertices != r.scan_points) {
        ++r.fail_accounting;
    }
    if (r.observed_mode != DeviationMode::Signed) {
        ++r.fail_mode;
    }

    // Per-point comparison against the analytic reference.
    ErrorAccumulator mag, sgn, inj_mag, inj_sgn;
    bool first_band = true;
    for (std::size_t k = 0; k < scan.size(); ++k) {
        const ScanPointTruth& t = truth.scan_points[k];
        const PointDeviation& u = run.unsigned_result.points[k];
        const PointSignedDeviation& g = run.signed_result.points[k];
        const ObservedState obs = observed_state(u, g);
        if (obs == kNoMeasurement) {
            ++r.fail_query;
        }
        if (t.role == ScanPointRole::OUTLIER) {
            ++r.outlier_states[obs];
            continue;
        }
        const std::size_t sample = *t.source_sample_index;
        const Eigen::Vector3d p_true = truth.sample_truth.defected.defected_cad_mm[sample];
        const double delta = truth.sample_truth.defected.displacement_mm[sample];
        const double sd = box_signed_distance(p_true);
        const double band = backend_consistency_tolerance_mm(mesh_scale, p_true);
        if (first_band) {
            r.float32_band_min_mm = r.float32_band_max_mm = band;
            first_band = false;
        }
        r.float32_band_min_mm = std::min(r.float32_band_min_mm, band);
        r.float32_band_max_mm = std::max(r.float32_band_max_mm, band);

        ExpectedClass cls;
        const double a = std::fabs(sd);
        if (a <= r.guard_mm) {
            cls = kZero;
        } else if (a < band - r.guard_mm) {
            cls = kAmbiguous;
        } else if (a <= band + r.guard_mm) {
            cls = kBoundary;
        } else {
            cls = kDetermined;
        }
        ++r.expected_class_counts[cls];
        ++r.class_by_state[cls][obs];
        if (cls == kDetermined) {
            ++r.sign_denominator;
        }
        if (obs == kNoMeasurement) {
            continue;  // already a query failure; no value to compare
        }
        const double d = u.measurement->distance_mm;
        mag.add(d - a);
        if (std::fabs(d - a) > r.bound_mm) {
            ++r.fail_magnitude;
        }
        const bool state_ok =
            (cls == kZero && (obs == kOnSurface || obs == kAmbiguousBand)) ||
            (cls == kAmbiguous && obs == kAmbiguousBand) ||
            (cls == kDetermined && obs == kDeterminedNonzero) || cls == kBoundary;
        if (!state_ok) {
            ++r.fail_state;
        }
        if (obs == kOnSurface || obs == kDeterminedNonzero) {
            const double sv = g.signed_measurement->signed_distance_mm;
            sgn.add(sv - sd);
            if (std::fabs(sv - sd) > r.bound_mm) {
                ++r.fail_signed;
            }
            const bool sign_match = (sv > 0.0) == (sd > 0.0);
            if (obs == kDeterminedNonzero && a > r.guard_mm && !sign_match) {
                ++r.fail_sign;
            } else if (cls == kDetermined && obs == kDeterminedNonzero && sign_match) {
                ++r.sign_agree;
            }
        }
        if (delta != 0.0) {
            ++r.injected_samples;
            if (std::fabs(a - std::fabs(delta)) <= r.bound_mm && sd * delta > 0.0) {
                ++r.injected_justified;
                inj_mag.add(d - std::fabs(delta));
                if (obs == kDeterminedNonzero) {
                    inj_sgn.add(g.signed_measurement->signed_distance_mm - delta);
                }
            }
        }
    }
    r.magnitude_vs_analytic = mag.metrics();
    r.signed_vs_analytic = sgn.metrics();
    r.injected_magnitude = inj_mag.metrics();
    r.injected_signed = inj_sgn.metrics();
    // Every inlier expected Determined must also agree in sign.
    if (r.sign_agree != r.sign_denominator) {
        // The disagreement is already counted as fail_state or fail_sign.
        if (r.fail_state + r.fail_sign + r.fail_query == 0) {
            ++r.fail_sign;
        }
    }
    out = std::move(run);
    return Status::ok();
}

namespace {

const char* kStateNames[5] = {"on_surface", "ambiguous_band", "ambiguous_other",
                              "determined_nonzero", "no_measurement"};
const char* kClassNames[4] = {"zero", "ambiguous", "determined", "boundary"};

void metrics_columns(std::ostringstream& o, const ErrorMetrics& m) {
    o << ',' << m.count << ',' << num(m.bias) << ',' << num(m.mae) << ','
      << num(m.rmse) << ',' << num(m.max_abs);
}

}  // namespace

std::string serialize_case_metrics_csv(const std::vector<DeviationCaseResult>& results) {
    std::ostringstream o;
    o << "case,passed,mode,scan_points,inlier_points,outlier_points,removed_by_visibility,"
         "expected_valid,observed_valid,bound_mm,guard_mm,sign_denominator,sign_agree";
    for (const char* c : kClassNames) {
        o << ",expected_" << c;
    }
    for (const char* p : {"magnitude", "signed", "injected_magnitude", "injected_signed"}) {
        o << ',' << p << "_count," << p << "_bias_mm," << p << "_mae_mm," << p
          << "_rmse_mm," << p << "_max_abs_mm";
    }
    o << ",injected_samples,injected_justified,fail_mode,fail_query,fail_state,"
         "fail_sign,fail_magnitude,fail_signed,fail_accounting\n";
    for (const DeviationCaseResult& r : results) {
        o << r.name << ',' << (r.passed() ? "PASS" : "FAIL") << ','
          << (r.observed_mode == DeviationMode::Signed ? "SIGNED" : "UNSIGNED_FALLBACK")
          << ',' << r.scan_points << ',' << r.inlier_points << ',' << r.outlier_points
          << ',' << r.removed_by_visibility << ',' << r.expected_valid << ','
          << r.observed_valid << ',' << num(r.bound_mm) << ',' << num(r.guard_mm) << ','
          << r.sign_denominator << ',' << r.sign_agree;
        for (std::size_t c : r.expected_class_counts) {
            o << ',' << c;
        }
        metrics_columns(o, r.magnitude_vs_analytic);
        metrics_columns(o, r.signed_vs_analytic);
        metrics_columns(o, r.injected_magnitude);
        metrics_columns(o, r.injected_signed);
        o << ',' << r.injected_samples << ',' << r.injected_justified << ','
          << r.fail_mode << ',' << r.fail_query << ',' << r.fail_state << ','
          << r.fail_sign << ',' << r.fail_magnitude << ',' << r.fail_signed << ','
          << r.fail_accounting << '\n';
    }
    return o.str();
}

namespace {

void stats_lines(std::ostringstream& o, const char* label, const DeviationStatistics& s) {
    o << "  " << label << ": N=" << s.count << " mean_signed=" << num(s.mean_signed_mm)
      << " mean_abs=" << num(s.mean_abs_mm) << " std=" << num(s.std_dev_mm)
      << " rms=" << num(s.rms_mm) << " max_abs=" << num(s.max_abs_mm)
      << " p95_abs=" << num(s.p95_abs_mm) << "\n";
}

void metric_line(std::ostringstream& o, const char* label, const ErrorMetrics& m) {
    o << "  " << label << ": N=" << m.count << " bias=" << num(m.bias)
      << " mae=" << num(m.mae) << " rmse=" << num(m.rmse)
      << " max_abs=" << num(m.max_abs) << " (mm)\n";
}

}  // namespace

std::string serialize_validation_summary(const std::vector<DeviationCaseResult>& results,
                                         const std::string& open3d_version) {
    std::ostringstream o;
    o << "Deviation measurement validation (SPEC sections 9.1, 10.4, 11, 15.1, 18)\n"
         "Fixture: data/fixtures/package_box_40x25x10.stl (axis-aligned box, mm)\n"
         "Measurement uses the known true scan-to-CAD transform; registration is not part of this validation.\n"
         "Open3D: " << open3d_version << "\n"
         "Statistics: population standard deviation (divisor N); nearest-rank p95 k=ceil(0.95N); "
         "sorted compensated summation.\n"
         "Heatmap: DIVERGING_RDBU_3STOP (signed), SEQUENTIAL_VIRIDIS_3STOP (unsigned fallback), "
         "range " << num(kHeatmapRangeMm) << " mm (visualization only, not a tolerance).\n"
         "Bound B = 100 * eps * s (SPEC 15.1), guard g = 2B, ambiguity band = SPEC 6.10 Float32 allowance.\n\n";
    for (const DeviationCaseResult& r : results) {
        o << "== case " << r.name << ": " << (r.passed() ? "PASS" : "FAIL") << " ==\n"
          << "  sampling seed " << r.sampling_seed << ", samples " << r.sample_count << "\n"
          << "  transform: " << r.transform_description << "\n"
          << "  defect: " << r.defect_description << "\n"
          << "  imperfections: " << r.imperfections_description << "\n"
          << "  deviation mode: "
          << (r.observed_mode == DeviationMode::Signed ? "SIGNED" : "UNSIGNED_FALLBACK");
        for (const std::string& why : r.mode_reasons) {
            o << " [" << why << "]";
        }
        o << "\n  s=" << num(r.coordinate_scale_mm) << " B=" << num(r.bound_mm)
          << " g=" << num(r.guard_mm) << " Float32 band over inliers ["
          << num(r.float32_band_min_mm) << ", " << num(r.float32_band_max_mm) << "] mm\n"
          << "  scan points " << r.scan_points << " = inliers " << r.inlier_points
          << " + outliers " << r.outlier_points << "; removed by visibility "
          << r.removed_by_visibility << " (observed scan-point accounting";
        if (r.nominal_facing_area_fraction) {
            o << "; simulator nominal facing area fraction "
              << num(*r.nominal_facing_area_fraction) << ", not CAD surface coverage";
        }
        o << ")\n  ledger: input " << r.ledger.input_points << " = non_finite "
          << r.ledger.excluded_non_finite << " + query_failed " << r.ledger.query_failed
          << " + measured " << r.ledger.measured << "; determined " << r.ledger.determined
          << ", ambiguous " << r.ledger.ambiguous << "\n"
          << "  csv rows " << r.csv_rows << "; heatmap vertices " << r.heatmap.vertices
          << " (valid " << r.heatmap.colored_valid << ", sign undetermined "
          << r.heatmap.sign_undetermined << ", no measurement " << r.heatmap.no_measurement
          << "; clipped " << r.heatmap.clipped_low << "/" << r.heatmap.clipped_high
          << ", at endpoints " << r.heatmap.at_low_endpoint << "/" << r.heatmap.at_high_endpoint
          << ", inside " << r.heatmap.strictly_inside << ")\n"
          << "  measurement availability: expected valid " << r.expected_valid
          << ", observed valid " << r.observed_valid << "\n"
          << "  inlier expected class (rows) by observed state:\n";
        for (int c = 0; c < 4; ++c) {
            o << "    " << kClassNames[c] << " (expected " << r.expected_class_counts[c] << "):";
            for (int s = 0; s < 5; ++s) {
                o << ' ' << kStateNames[s] << '=' << r.class_by_state[c][s];
            }
            o << "\n";
        }
        if (r.outlier_points > 0) {
            o << "    outliers (no expectation):";
            for (int s = 0; s < 5; ++s) {
                o << ' ' << kStateNames[s] << '=' << r.outlier_states[s];
            }
            o << "\n";
        }
        o << "  sign agreement: " << r.sign_agree << " / " << r.sign_denominator
          << " (denominator: every inlier expected Determined)\n";
        metric_line(o, "unsigned magnitude vs analytic |sd|", r.magnitude_vs_analytic);
        metric_line(o, "determined signed vs analytic sd", r.signed_vs_analytic);
        o << "  injected displacement: " << r.injected_samples << " displaced samples, "
          << r.injected_justified << " geometrically justified\n";
        metric_line(o, "unsigned magnitude vs |injected delta|", r.injected_magnitude);
        metric_line(o, "determined signed vs injected delta", r.injected_signed);
        o << "  failures: mode " << r.fail_mode << ", query " << r.fail_query << ", state "
          << r.fail_state << ", sign " << r.fail_sign << ", magnitude " << r.fail_magnitude
          << ", signed " << r.fail_signed << ", accounting " << r.fail_accounting << "\n"
          << "  statistics (mm):\n";
        stats_lines(o, "unsigned magnitude", r.statistics.unsigned_magnitude);
        if (r.statistics.signed_determined) {
            stats_lines(o, "signed determined", *r.statistics.signed_determined);
        }
        stats_lines(o, "normal-projected magnitude (approximate)",
                    r.statistics.normal_projected_magnitude);
        stats_lines(o, "normal-projected directional (approximate)",
                    r.statistics.normal_projected_directional);
        o << "  normal-projected membership: present " << r.statistics.np_present
          << " = directional " << r.statistics.np_directional << " + excluded ambiguous "
          << r.statistics.np_excluded_ambiguous << " + excluded mode "
          << r.statistics.np_excluded_mode_not_signed << "; absent " << r.statistics.np_absent
          << "\n\n";
    }
    o << "Limitations\n"
         "- Controlled, noise-free fixtures on a convex axis-aligned box; the bound is a numerical-consistency "
         "bound of these fixtures, not a global accuracy guarantee of the Float32 candidate selection.\n"
         "- The injected displacement is along the original CAD normal; it is not a global signed-distance oracle "
         "and is compared only on geometrically justified samples.\n"
         "- Outliers have no injected-displacement or class expectation; only accounting is checked.\n"
         "- Nominal CAD surface coverage is not estimated.\n"
         "- Normal-projected statistics are approximate; Determined is a conservative eligibility criterion.\n"
         "- No manufacturing tolerance is evaluated; in_tolerance is unavailable.\n";
    return o.str();
}

}  // namespace scan_to_cad::validation
