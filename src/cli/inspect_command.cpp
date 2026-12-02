#include "cli/inspect_command.hpp"

#include <filesystem>
#include <iostream>
#include <set>
#include <system_error>

#include "cad/surface_sampling.hpp"
#include "cli/exit_codes.hpp"
#include "cli/inspection_config.hpp"
#include "io/scan_reader.hpp"
#include "report/inspection_publish.hpp"

namespace scan_to_cad {

std::string inspect_usage_text() {
    return
        "usage: scan-to-cad-metrology inspect --cad <file.stl> --scan <file.ply|file.pcd>\n"
        "                                     --config <file.json> --out-dir <directory>\n"
        "       scan-to-cad-metrology inspect --help\n"
        "\n"
        "Registers the scan to the CAD reference, measures the deviation, evaluates the\n"
        "tolerance, defects and coverage and publishes deviations.csv, heatmap.ply,\n"
        "report.html and result.json in the output directory.\n"
        "\n"
        "  --cad       STL reference (binary or ASCII); its unit is declared in the config\n"
        "  --scan      point cloud, PLY or PCD (supported variants: docs/inspection_command.md)\n"
        "  --config    inspection configuration, schema_version 1 (docs/inspection_command.md)\n"
        "  --out-dir   existing directory; no artifact name may already exist in it\n"
        "\n"
        "No scientific value has a default; every one is read from the configuration.\n"
        "\n"
        "exit codes: 0 PASS, 2 input or configuration error, 3 FAIL, 4 INSUFFICIENT\n"
        "COVERAGE, 5 registration failure (no verdict), 6 internal or output error,\n"
        "7 INCONCLUSIVE\n"
        "\n"
        "Not produced yet (pending, SPEC §22): manifest.json and input hashes, outlier\n"
        "diagnostics, the complete registration-status mapping.\n";
}

Status parse_inspect_args(const std::vector<std::string>& args, InspectArgs& out) {
    InspectArgs a;
    bool cad = false, scan = false, config = false, dir = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& flag = args[i];
        if (flag != "--cad" && flag != "--scan" && flag != "--config" && flag != "--out-dir") {
            return Status::error("unknown argument '" + flag + "'");
        }
        if (i + 1 >= args.size()) return Status::error("missing value for " + flag);
        const std::string& value = args[++i];
        if (value.empty()) return Status::error("empty value for " + flag);
        bool* seen = flag == "--cad" ? &cad : flag == "--scan" ? &scan : flag == "--config" ? &config : &dir;
        if (*seen) return Status::error("repeated argument " + flag);
        *seen = true;
        (flag == "--cad" ? a.cad_path : flag == "--scan" ? a.scan_path : flag == "--config" ? a.config_path : a.out_dir) = value;
    }
    if (!cad) return Status::error("missing required argument --cad");
    if (!scan) return Status::error("missing required argument --scan");
    if (!config) return Status::error("missing required argument --config");
    if (!dir) return Status::error("missing required argument --out-dir");
    out = std::move(a);
    return Status::ok();
}

int inspect_exit_code(const InspectionReportModel& model) {
    const auto& v = model.result.decision.verdict;
    if (!v) return cli_exit::kRegistrationFailure;
    switch (*v) {
        case Verdict::Pass: return cli_exit::kPass;
        case Verdict::Fail: return cli_exit::kFail;
        case Verdict::InsufficientCoverage: return cli_exit::kInsufficientCoverage;
        case Verdict::Inconclusive: return cli_exit::kInconclusive;
    }
    return cli_exit::kInternalError;
}

int registration_outcome_exit_code(registration::AutoRegistrationOutcome outcome) {
    using O = registration::AutoRegistrationOutcome;
    if (outcome == O::InvalidParameters) return cli_exit::kInputOrConfigError;
    if (outcome == O::InternalFailure) return cli_exit::kInternalError;
    return cli_exit::kRegistrationFailure;
}

namespace {

int input_error(const std::string& message) {
    std::cerr << "error: " << message << "\n";
    return cli_exit::kInputOrConfigError;
}

std::string file_name_of(const std::string& path) {
    return std::filesystem::path(path).filename().string();
}

}  // namespace

int run_inspect_command(int argc, char** argv) {
    std::vector<std::string> args;
    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--help" || a == "-h") {
            std::cout << inspect_usage_text();
            return cli_exit::kPass;
        }
        args.push_back(a);
    }
    InspectArgs ia;
    Status s = parse_inspect_args(args, ia);
    if (!s.is_ok()) {
        std::cerr << "error: " << s.message() << "\nrun 'inspect --help' for usage\n";
        return cli_exit::kInputOrConfigError;
    }

    // Output directory and artifact names: checked before any work is done.
    const ArtifactNames names{"deviations.csv", "heatmap.ply", "report.html", "result.json"};
    {
        std::error_code ec;
        if (!std::filesystem::is_directory(ia.out_dir, ec)) {
            return input_error("output directory does not exist: " + ia.out_dir);
        }
        for (const std::string& n : {names.csv, names.ply, names.html, names.json}) {
            const std::filesystem::path p = std::filesystem::path(ia.out_dir) / n;
            const std::filesystem::file_status st = std::filesystem::symlink_status(p, ec);
            if (std::filesystem::status_known(st) && std::filesystem::exists(st)) {
                return input_error("output target already exists and is never overwritten: " +
                                   p.string());
            }
        }
    }

    InspectionConfig cfg;
    s = load_inspection_config(ia.config_path, cfg);
    if (!s.is_ok()) return input_error(s.message());

    CadReference cad;
    s = load_cad_reference(ia.cad_path, cfg.cad_unit, cad);
    if (!s.is_ok()) return input_error(s.message());

    // SPEC §9.2, §17: only a symmetric band is accepted in UNSIGNED_FALLBACK mode.
    if (cad.decision.mode != DeviationMode::Signed && !cfg.band.is_symmetric()) {
        return input_error(
            "configuration error: an asymmetric tolerance band is not accepted in "
            "UNSIGNED_FALLBACK mode (SPEC §9.2); the CAD reference is not eligible for SIGNED "
            "mode");
    }

    PointCloud scan;
    s = load_scan(ia.scan_path, cfg.scan_unit, scan);
    if (!s.is_ok()) return input_error(s.message());

    SurfaceSamples samples;
    s = sample_surface(cad.mesh, cfg.cad_sample_count, cfg.cad_sample_seed, samples);
    if (!s.is_ok()) return input_error("CAD reference sampling failed: " + s.message());

    InspectionSettings settings;
    settings.id = {cfg.component_id, file_name_of(ia.scan_path), file_name_of(ia.cad_path)};
    settings.point_source = cfg.scan_source;
    settings.band = cfg.band;
    settings.region = cfg.region;
    settings.grouping = cfg.grouping;
    settings.coverage = cfg.coverage;
    settings.heatmap = HeatmapConfig{cfg.heatmap_range_mm, /*allow_empty=*/true};  // SPEC §18.3
    settings.artifacts = names;

    WorkflowOutcome w;
    s = run_inspection_workflow(view_of(cad), scan, samples.points, cfg.registration, settings, w);
    if (!s.is_ok()) {
        if (w.outcome == registration::AutoRegistrationOutcome::InvalidParameters) {
            return input_error("configuration error: " + s.message());
        }
        std::cerr << "error: " << s.message() << "\n";
        return cli_exit::kInternalError;
    }

    PublicationResult pub;
    s = publish_inspection_artifacts(ia.out_dir, w.model, pub);
    if (!s.is_ok()) {
        std::cerr << "error: publication failed: " << s.message() << "\n";
        for (const ArtifactOutcome& a : pub.artifacts) {
            std::cerr << "  " << a.kind << " " << a.path << ": " << artifact_state_name(a.state)
                      << (a.message.empty() ? "" : " (" + a.message + ")") << "\n";
        }
        return cli_exit::kInternalError;  // output write failure (SPEC §17), not a verdict
    }

    const auto& L = w.model.result.population.ledger;
    std::cout << "deviation_mode: " << deviation_mode_name(cad.decision.mode) << "\n"
              << "registration: " << (w.registration_accepted ? "SUCCESS" : "FAILED") << " ("
              << registration::auto_registration_outcome_name(w.outcome) << ")\n"
              << "scan_points: " << w.scan_point_count << "\n"
              << "registration_points: " << w.registration_point_count << "\n"
              << "registration_excluded_non_finite: " << w.registration_excluded_non_finite << "\n";
    if (w.model.has_results) {
        std::cout << "ledger: input_points=" << L.input_points
                  << " excluded_non_finite=" << L.excluded_non_finite
                  << " excluded_outside_roi=" << L.excluded_outside_roi
                  << " evaluated=" << L.evaluated << "\n";
    }
    const auto& v = w.model.result.decision.verdict;
    std::cout << "verdict: " << (v ? to_string(*v) : "null (registration failure; no verdict)")
              << "\n";
    for (const ArtifactOutcome& a : pub.artifacts) {
        std::cout << "artifact: " << a.path << "\n";
    }
    std::cout << "not produced (pending, SPEC §22): manifest.json, input hashes, outlier "
                 "diagnostics\n";
    return inspect_exit_code(w.model);
}

}  // namespace scan_to_cad
