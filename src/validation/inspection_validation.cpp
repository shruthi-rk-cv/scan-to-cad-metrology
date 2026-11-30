#include "validation/inspection_validation.hpp"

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
#include "inspection/inspection_verdict.hpp"
#include "io/stl_loader.hpp"
#include "sim/scan_simulator.hpp"

namespace scan_to_cad::validation {

namespace {

constexpr double kC = 100.0;  // SPEC §15.1 multiplier
constexpr double kEps = std::numeric_limits<double>::epsilon();
const Eigen::Vector3d kBoxCentre(20.0, 12.5, 5.0);
const Eigen::Vector3d kBoxHalf(20.0, 12.5, 5.0);

// Independent analytic signed distance to the box (positive outside).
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

// Unsupported exceedances added to the scan (CAD frame, identity alignment).
const Eigen::Vector3d kIsolatedPoint(30.0, 6.0, 10.6);
const Eigen::Vector3d kGroupPoints[3] = {Eigen::Vector3d(8.0, 10.0, 0.6),
                                         Eigen::Vector3d(8.6, 10.0, 0.6),
                                         Eigen::Vector3d(8.0, 10.6, 0.6)};

void fail(InspectionCaseResult& r, const std::string& what) { r.failures.push_back(what); }

}  // namespace

std::vector<InspectionCaseSpec> inspection_validation_cases() {
    std::vector<InspectionCaseSpec> c;
    {
        InspectionCaseSpec s;
        s.name = "pass";
        s.expected_verdict = Verdict::Pass;
        c.push_back(s);
    }
    {
        InspectionCaseSpec s;
        s.name = "fail_outward";
        s.defect = DefectKind::Bump;
        s.expected_verdict = Verdict::Fail;
        s.expected_regions = 1;
        s.expected_direction = RegionDirection::Positive;
        s.expect_defect_reason = true;
        c.push_back(s);
    }
    {
        InspectionCaseSpec s;
        s.name = "fail_inward";
        s.defect = DefectKind::Pocket;
        s.expected_verdict = Verdict::Fail;
        s.expected_regions = 1;
        s.expected_direction = RegionDirection::Negative;
        s.expect_defect_reason = true;
        c.push_back(s);
    }
    {
        InspectionCaseSpec s;
        s.name = "insufficient_coverage";
        s.defect = DefectKind::Bump;
        s.partial_observation = true;
        s.expected_verdict = Verdict::InsufficientCoverage;
        s.expected_regions = 1;
        s.expected_direction = RegionDirection::Positive;
        s.expect_coverage_sufficient = false;
        s.expect_defect_reason = true;
        c.push_back(s);
    }
    {
        InspectionCaseSpec s;
        s.name = "inconclusive";
        s.add_unsupported_points = true;
        s.expected_verdict = Verdict::Inconclusive;
        s.expected_isolated = 1;
        s.expected_undersupported = 3;
        c.push_back(s);
    }
    {
        InspectionCaseSpec s;
        s.name = "registration_failure";
        s.registration_failed = true;
        s.expect_coverage_sufficient = false;
        c.push_back(s);
    }
    return c;
}

Status run_inspection_case(const InspectionCaseSpec& spec, const std::string& cad_path,
                           InspectionCaseRun& out) {
    InspectionCaseRun run;
    InspectionCaseResult& r = run.result;
    r.name = spec.name;
    r.expected_verdict = spec.expected_verdict ? to_string(*spec.expected_verdict) : "NONE";

    // CAD mesh and the production measurement chain.
    TriangleMesh mesh;
    Status s = load_stl(cad_path, LengthUnit::Millimetre, mesh);
    if (!s.is_ok()) return s;
    Eigen::Vector3d lo = mesh.vertex_mm(0), hi = mesh.vertex_mm(0);
    for (std::size_t v = 0; v < mesh.vertex_count(); ++v) {
        lo = lo.cwiseMin(mesh.vertex_mm(v));
        hi = hi.cwiseMax(mesh.vertex_mm(v));
    }
    if (lo != Eigen::Vector3d::Zero() || hi != 2.0 * kBoxHalf) {
        return Status::error("inspection validation: CAD fixture is not the 40x25x10 mm box");
    }

    ToleranceBand band;
    s = ToleranceBand::create_symmetric(kToleranceMm, band);
    if (!s.is_ok()) return s;

    InspectionReportInput in;
    in.id = {"package_box_40x25x10", "synthetic_" + spec.name, "package_box_40x25x10.stl"};
    in.band = band;
    in.grouping = DefectGroupingParameters{kClusterRadiusMm, kMinRegionPoints};
    in.coverage = CoverageParameters{kCoverageSamples, kCoverageSeed, kCoverageRadiusMm,
                                     kCoverageMinSupport, kCoverageMinFraction};
    in.heatmap = HeatmapConfig{kHeatmapRangeMm};
    in.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};

    if (spec.registration_failed) {
        // Harness-supplied failed gate: no registration algorithm is executed.
        in.registration.succeeded = false;
        in.registration.source = RegistrationSource::Automatic;
        in.registration.component_outcome = "HARNESS_SUPPLIED_FAILED_GATE";
        in.registration.failed_component = "HARNESS";
        in.registration.message =
            "harness-supplied failed gate for controlled validation; no registration "
            "algorithm was executed";
        r.registration_source = "AUTOMATIC";
    } else {
        MeshValidationReport report;
        s = validate_mesh(mesh, report);
        if (!s.is_ok()) return s;
        MeshDistanceIndex index;
        MeshDistanceOutcome mo = MeshDistanceOutcome::InvalidInput;
        s = MeshDistanceIndex::build(mesh, 1, index, mo);
        if (!s.is_ok()) return s;
        MeshPseudonormals pn;
        s = MeshPseudonormals::build(mesh, report, pn);
        if (!s.is_ok()) return s;
        DeviationModeDecision decision;
        s = select_deviation_mode(report, mesh, index, pn, decision);
        if (!s.is_ok()) return s;

        // Simulation with the known (identity) alignment.
        SimulationConfig cfg;
        cfg.sample_count = kSampleCount;
        cfg.seed = kSamplingSeed;
        cfg.defects = make_defects(spec.defect);
        ScannerImperfections imp;
        if (spec.partial_observation) {
            imp.visibility.mode = VisibilityMode::VIEW_DIRECTION;
            imp.visibility.view_direction_scan = Eigen::Vector3d(0, 0, -1);
            imp.visibility.grazing_tolerance = 0.1;
        }
        PointCloud simulated;
        ScannerSimulationGroundTruth truth;
        s = simulate_scan(mesh, cfg, imp, simulated, truth);
        if (!s.is_ok()) return s;
        r.nominal_facing_area_fraction = truth.realization.nominal_facing_area_fraction;

        // Scan = simulated inliers, then the added unsupported points.
        std::vector<Eigen::Vector3d> pts;
        std::vector<Eigen::Vector3d> true_cad;  // harness-only, index-aligned
        for (std::size_t k = 0; k < simulated.size(); ++k) {
            pts.push_back(simulated.point_mm(k));
            const ScanPointTruth& t = truth.scan_points[k];
            if (t.role != ScanPointRole::INLIER) {
                return Status::error("inspection validation: unexpected outlier in the scan");
            }
            true_cad.push_back(truth.sample_truth.defected.defected_cad_mm[*t.source_sample_index]);
        }
        const std::size_t n_simulated = pts.size();
        std::size_t isolated_index = 0;
        std::vector<std::size_t> group_indices;
        if (spec.add_unsupported_points) {
            isolated_index = pts.size();
            pts.push_back(kIsolatedPoint);
            true_cad.push_back(kIsolatedPoint);
            for (const Eigen::Vector3d& p : kGroupPoints) {
                group_indices.push_back(pts.size());
                pts.push_back(p);
                true_cad.push_back(p);
            }
        }
        PointCloud scan;
        s = PointCloud::from_points(std::move(pts), scan);
        if (!s.is_ok()) return s;
        const RigidTransform T_supplied;  // identity, supplied
        r.scan_points = scan.size();

        DeviationOutcome uo = DeviationOutcome::InvalidInput;
        UnsignedDeviationResult u;
        s = compute_unsigned_deviation(scan, T_supplied, mesh, index, u, uo);
        if (!s.is_ok()) return s;
        SignedOutcome so = SignedOutcome::InvalidInput;
        SignedDeviationResult g;
        s = compute_signed_deviation(u, mesh, pn, decision, g, so);
        if (!s.is_ok()) return s;
        ToleranceClassificationResult cls;
        s = classify_tolerance(u, g, mesh, decision, band, cls);
        if (!s.is_ok()) return s;

        const InspectionInputs inputs{mesh, u, g, decision, band, cls, std::nullopt,
                                      in.grouping, in.coverage};
        InspectionResult result;
        s = run_inspection(RegistrationGate::Succeeded, &inputs, result);
        if (!s.is_ok()) return s;

        const DeviationExportInput export_in{scan, T_supplied, mesh, u, g, decision,
                                             PointSource::Synthetic};
        in.registration.succeeded = true;
        in.registration.source = RegistrationSource::SuppliedAlignment;
        in.registration.component_outcome = "SUPPLIED_IDENTITY_ALIGNMENT";
        in.registration.T_scan_to_cad_est = T_supplied;
        in.export_input = &export_in;
        in.classification = &cls;
        in.result = &result;
        r.registration_source = "SUPPLIED_ALIGNMENT";

        s = build_inspection_report_model(in, run.model);
        if (!s.is_ok()) return s;

        // Numerical bound and guard (SPEC §15.1).
        double scale = mesh_coordinate_scale_mm(mesh);
        for (std::size_t k = 0; k < scan.size(); ++k) {
            scale = std::max(scale, scan.point_mm(k).cwiseAbs().maxCoeff());
        }
        r.bound_mm = kC * kEps * scale;
        r.guard_mm = 2.0 * r.bound_mm;
        const double t = kToleranceMm;

        // CSV rows, parsed back from the actual text.
        std::vector<std::string> csv_tol(scan.size());
        {
            std::istringstream is(run.model.csv_text);
            std::string line;
            std::getline(is, line);  // header
            std::size_t k = 0;
            while (std::getline(is, line)) {
                const std::vector<std::string> f = split(line);
                if (f.size() != 23 || f[0] != std::to_string(k) || k >= scan.size()) {
                    fail(r, "CSV row " + std::to_string(k) + " is malformed");
                    break;
                }
                csv_tol[k] = f[11];
                if (f[11] == "true") ++r.csv_true;
                else if (f[11] == "false") ++r.csv_false;
                else ++r.csv_empty;
                if (f[13] == "EVALUATED") ++r.csv_evaluated;
                else if (f[13] == "EXCLUDED_OUTSIDE_ROI") ++r.csv_outside_roi;
                else if (f[13] == "EXCLUDED_NON_FINITE") ++r.csv_non_finite;
                ++k;
            }
            r.csv_rows = k;
        }

        // Analytic expectation per scan point, from the independent reference.
        std::vector<std::size_t> members;
        for (const DefectRegion& reg : run.model.result.defects.regions) {
            members.insert(members.end(), reg.point_indices.begin(), reg.point_indices.end());
        }
        std::sort(members.begin(), members.end());
        const auto is_member = [&members](std::size_t k) {
            return std::binary_search(members.begin(), members.end(), k);
        };
        std::size_t misclassified = 0;
        for (std::size_t k = 0; k < scan.size(); ++k) {
            const double a = std::fabs(box_signed_distance(true_cad[k]));
            if (a > t + r.guard_mm) {
                ++r.analytic_exceeding;
                if (csv_tol[k] != "false") ++misclassified;
                if (!spec.add_unsupported_points && !is_member(k) &&
                    run.model.result.defects.regions.size() > 0) {
                    ++r.members_missing_from_regions;
                }
                r.analytic_peak_mm = std::max(r.analytic_peak_mm.value_or(0.0), a);
            } else if (a < t - r.guard_mm) {
                if (csv_tol[k] != "true") ++misclassified;
                if (is_member(k)) ++r.members_below_limit;
            } else {
                ++r.analytic_boundary;
            }
        }
        if (misclassified != 0) {
            fail(r, std::to_string(misclassified) +
                        " points disagree with the analytic classification in the CSV");
        }
        if (spec.add_unsupported_points) {
            const DefectRegionAnalysis& d = run.model.result.defects;
            if (d.isolated_point_indices != std::vector<std::size_t>{isolated_index}) {
                fail(r, "isolated point indices differ from the added isolated point");
            }
            if (d.undersupported_point_indices != group_indices) {
                fail(r, "undersupported point indices differ from the added group");
            }
        }
        if (spec.defect != DefectKind::None && r.analytic_exceeding == 0) {
            fail(r, "the analytic reference expects no exceedance for a defect case");
        }
        (void)n_simulated;

        // Mode and ledger expectations.
        if (decision.mode != DeviationMode::Signed) fail(r, "deviation mode is not SIGNED");
        const InspectionLedger& L = run.model.result.population.ledger;
        if (L.query_failed != 0 || L.indeterminate != 0 || L.excluded_non_finite != 0 ||
            L.excluded_outside_roi != 0 || L.evaluated != scan.size()) {
            fail(r, "unexpected ledger: query failures, indeterminate or excluded points");
        }
        // Sample-region peak and direction against the analytic reference.
        const DefectRegionAnalysis& d = run.model.result.defects;
        if (!d.regions.empty()) {
            double peak = 0.0, analytic_peak = 0.0;
            for (const DefectRegion& reg : d.regions) {
                peak = std::max(peak, reg.peak_abs_deviation_mm);
                if (reg.point_count < r.analytic_exceeding ||
                    reg.point_count > r.analytic_exceeding + r.analytic_boundary) {
                    fail(r, "region point count lies outside the analytic exceedance range");
                }
                for (const std::size_t k : reg.point_indices) {
                    analytic_peak = std::max(analytic_peak,
                                             std::fabs(box_signed_distance(true_cad[k])));
                }
                if (spec.expected_direction == RegionDirection::Positive && reg.n_negative != 0) {
                    fail(r, "outward region has a negative member");
                }
                if (spec.expected_direction == RegionDirection::Negative && reg.n_positive != 0) {
                    fail(r, "inward region has a positive member");
                }
            }
            if (std::fabs(peak - analytic_peak) > r.bound_mm) {
                fail(r, "region peak deviation differs from the analytic peak by more than B");
            }
        }
        if (r.members_missing_from_regions != 0) {
            fail(r, std::to_string(r.members_missing_from_regions) +
                        " analytically exceeding samples are not region members");
        }
        if (r.members_below_limit != 0) {
            fail(r, std::to_string(r.members_below_limit) +
                        " region members are analytically within the limit");
        }
        if (r.csv_rows != scan.size() || r.csv_rows != L.input_points ||
            r.csv_true != run.model.tolerance_ledger.in_tolerance ||
            r.csv_false != run.model.tolerance_ledger.out_of_tolerance ||
            r.csv_evaluated != L.evaluated) {
            fail(r, "CSV counts disagree with the ledger");
        }
        r.heatmap_vertices = run.model.heatmap.vertices;
        if (r.heatmap_vertices != L.evaluated) {
            fail(r, "heatmap vertex count differs from the evaluated count");
        }
    }

    // Common extraction from the model.
    if (spec.registration_failed) {
        s = build_inspection_report_model(in, run.model);
        if (!s.is_ok()) return s;
    }
    const InspectionReportModel& m = run.model;
    r.deviation_mode = m.has_results ? deviation_mode_name(m.mode_decision.mode) : "UNAVAILABLE";
    r.observed_verdict = m.result.decision.verdict ? to_string(*m.result.decision.verdict) : "NONE";
    for (const VerdictReason x : m.result.decision.reasons) {
        r.reasons.emplace_back(to_string(x));
    }
    if (m.has_results) {
        const InspectionLedger& L = m.result.population.ledger;
        r.in_tolerance = m.tolerance_ledger.in_tolerance;
        r.out_of_tolerance = m.tolerance_ledger.out_of_tolerance;
        r.indeterminate = m.tolerance_ledger.indeterminate;
        r.query_failed = m.tolerance_ledger.query_failed;
        r.evaluated = L.evaluated;
        r.excluded_non_finite = L.excluded_non_finite;
        r.excluded_outside_roi = L.excluded_outside_roi;
        const DefectRegionAnalysis& d = m.result.defects;
        r.regions = d.regions.size();
        r.isolated = d.isolated_point_indices.size();
        r.undersupported = d.undersupported_point_indices.size();
        for (const DefectRegion& reg : d.regions) {
            r.region_point_counts.push_back(reg.point_count);
            r.peak_abs_deviation_mm =
                std::max(r.peak_abs_deviation_mm.value_or(0.0), reg.peak_abs_deviation_mm);
        }
        if (!d.regions.empty()) {
            r.direction = region_direction_name(d.regions.front().direction);
        }
        r.coverage_fraction = m.result.coverage.coverage_fraction;
        r.coverage_status = coverage_status_name(m.result.coverage.status);
        r.unobserved = m.result.coverage.unobserved.size();
    }

    // Verdict-level expectations.
    if (r.observed_verdict != r.expected_verdict) {
        fail(r, "verdict " + r.observed_verdict + " differs from the expected " + r.expected_verdict);
    }
    if (r.regions != spec.expected_regions) fail(r, "accepted region count differs");
    if (spec.expected_direction && m.has_results &&
        r.direction != region_direction_name(*spec.expected_direction)) {
        fail(r, "region direction differs");
    }
    if (m.has_results) {
        if (r.isolated != spec.expected_isolated) fail(r, "isolated count differs");
        if (r.undersupported != spec.expected_undersupported) fail(r, "undersupported count differs");
        const bool sufficient = m.result.coverage.sufficient();
        if (sufficient != spec.expect_coverage_sufficient) fail(r, "coverage sufficiency differs");
        const bool has_defect_reason = m.result.decision.has_reason(VerdictReason::ConfirmedDefectRegion);
        if (has_defect_reason != spec.expect_defect_reason) fail(r, "defect reason differs");
        if (spec.partial_observation) {
            const double facing = r.nominal_facing_area_fraction.value_or(0.0);
            const double c = r.coverage_fraction.value_or(0.0);
            if (!(c < kCoverageMinFraction) || c < 0.9 * facing || c > facing + 0.10) {
                fail(r, "partial-observation coverage lies outside the analytic expectation");
            }
            if (!m.result.decision.has_reason(VerdictReason::CoverageBelowMinimum)) {
                fail(r, "coverage reason missing");
            }
        } else if (m.result.coverage.coverage_fraction.value_or(0.0) < kCoverageMinFraction) {
            fail(r, "coverage below the minimum in a full-observation case");
        }
    } else {
        if (!m.csv_text.empty() || !m.artifacts.csv.empty()) fail(r, "CSV exists after a failure");
        if (m.heatmap.vertices != 0) fail(r, "heatmap exists after a failure");
        if (m.registration.T_scan_to_cad_est) fail(r, "transform exists after a failure");
    }

    // JSON and HTML agree with the model (verdict, ledger).
    std::string json, html;
    s = serialize_inspection_json(m, json);
    if (!s.is_ok()) return s;
    s = serialize_inspection_html(m, html);
    if (!s.is_ok()) return s;
    const std::string json_verdict =
        m.result.decision.verdict ? "\"verdict\": \"" + r.observed_verdict + "\"" : "\"verdict\": null";
    if (json.find(json_verdict) == std::string::npos) fail(r, "JSON verdict differs");
    if (html.find("id=\"verdict\">" + r.observed_verdict + "<") == std::string::npos) {
        fail(r, "HTML verdict differs");
    }
    if (m.has_results &&
        html.find("id=\"ledger-evaluated\">" + std::to_string(r.evaluated) + "<") ==
            std::string::npos) {
        fail(r, "HTML evaluated count differs");
    }
    out = std::move(run);
    return Status::ok();
}

std::string serialize_inspection_cases_csv(const std::vector<InspectionCaseResult>& results) {
    std::ostringstream o;
    o << "case,passed,registration_source,deviation_mode,expected_verdict,observed_verdict,"
         "scan_points,in_tolerance,out_of_tolerance,indeterminate,query_failed,regions,"
         "isolated,undersupported,region_points,peak_abs_deviation_mm,direction,"
         "coverage_fraction,coverage_status,unobserved_samples,analytic_exceeding,"
         "analytic_boundary,analytic_peak_mm,csv_rows,csv_true,csv_false,csv_empty,"
         "heatmap_vertices,bound_mm,reasons\n";
    for (const InspectionCaseResult& r : results) {
        std::string pts;
        for (std::size_t i = 0; i < r.region_point_counts.size(); ++i) {
            pts += (i ? ";" : "") + std::to_string(r.region_point_counts[i]);
        }
        std::string reasons;
        for (std::size_t i = 0; i < r.reasons.size(); ++i) {
            reasons += (i ? ";" : "") + r.reasons[i];
        }
        o << r.name << ',' << (r.passed() ? "PASS" : "FAIL") << ',' << r.registration_source
          << ',' << r.deviation_mode << ',' << r.expected_verdict << ',' << r.observed_verdict
          << ',' << r.scan_points << ',' << r.in_tolerance << ',' << r.out_of_tolerance << ','
          << r.indeterminate << ',' << r.query_failed << ',' << r.regions << ',' << r.isolated
          << ',' << r.undersupported << ',' << pts << ',' << num(r.peak_abs_deviation_mm) << ','
          << r.direction << ',' << num(r.coverage_fraction) << ',' << r.coverage_status << ','
          << r.unobserved << ',' << r.analytic_exceeding << ',' << r.analytic_boundary << ','
          << num(r.analytic_peak_mm) << ',' << r.csv_rows << ',' << r.csv_true << ','
          << r.csv_false << ',' << r.csv_empty << ',' << r.heatmap_vertices << ','
          << num(r.bound_mm) << ',' << reasons << '\n';
    }
    return o.str();
}

std::string serialize_inspection_validation_summary(
    const std::vector<InspectionCaseResult>& results, const std::string& open3d_version) {
    std::ostringstream o;
    o << "Controlled inspection validation (supplied identity alignment; not registration "
         "validation)\n";
    o << "Open3D " << open3d_version << "\n";
    o << "tolerance " << num(kToleranceMm) << " mm symmetric; cluster radius "
      << num(kClusterRadiusMm) << " mm; min region points " << kMinRegionPoints
      << "; coverage samples " << kCoverageSamples << " seed " << kCoverageSeed << " radius "
      << num(kCoverageRadiusMm) << " mm min support " << kCoverageMinSupport
      << " min fraction " << num(kCoverageMinFraction) << "\n\n";
    bool all = true;
    for (const InspectionCaseResult& r : results) {
        all = all && r.passed();
        o << r.name << ": " << (r.passed() ? "PASS" : "FAIL") << " (expected " << r.expected_verdict
          << ", observed " << r.observed_verdict << ")\n";
        for (const std::string& f : r.failures) {
            o << "  failed check: " << f << "\n";
        }
    }
    o << "\nall cases passed: " << (all ? "yes" : "no") << "\n";
    return o.str();
}

}  // namespace scan_to_cad::validation
