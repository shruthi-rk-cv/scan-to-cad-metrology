#include "cli/inspect_command.hpp"

#include <filesystem>
#include <iostream>
#include <set>
#include <system_error>
#include <utility>

#include "cad/surface_sampling.hpp"
#include "cli/exit_codes.hpp"
#include "cli/inspection_config.hpp"
#include "cli/inspection_provenance.hpp"
#include "io/file_hash.hpp"
#include "report/inspection_manifest.hpp"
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
        "report.html, manifest.json and result.json in the output directory.\n"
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
        "7 INCONCLUSIVE\n";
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

int registration_classification_exit_code(const registration::RegistrationClassification& c) {
    using registration::FailureCategory;
    switch (c.category) {
        case FailureCategory::Success: return cli_exit::kPass;  // the verdict decides
        case FailureCategory::SpecStatus:
        case FailureCategory::UnmappedFailure: return cli_exit::kRegistrationFailure;
        case FailureCategory::ConfigError: return cli_exit::kInputOrConfigError;
        case FailureCategory::InternalError: return cli_exit::kInternalError;
    }
    return cli_exit::kInternalError;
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
    const ArtifactNames names{"deviations.csv", "heatmap.ply", "report.html", "result.json",
                              "manifest.json"};
    {
        std::error_code ec;
        if (!std::filesystem::is_directory(ia.out_dir, ec)) {
            return input_error("output directory does not exist: " + ia.out_dir);
        }
        for (const std::string& n : {names.csv, names.ply, names.html, names.json, names.manifest}) {
            const std::filesystem::path p = std::filesystem::path(ia.out_dir) / n;
            const std::filesystem::file_status st = std::filesystem::symlink_status(p, ec);
            if (std::filesystem::status_known(st) && std::filesystem::exists(st)) {
                return input_error("output target already exists and is never overwritten: " +
                                   p.string());
            }
        }
    }

    // Inputs are hashed immediately before they are loaded (SPEC §18.5) and
    // hashed again before publication to detect a change during the run. This
    // detects modification; it is not an immutable snapshot.
    InputProvenance prov;
    const auto hash_input = [](const std::string& path, InputFileRecord& rec) {
        return hash_input_file(path, rec);
    };

    InspectionConfig cfg;
    s = hash_input(ia.config_path, prov.config);
    if (!s.is_ok()) return input_error(s.message());
    s = load_inspection_config(ia.config_path, cfg);
    if (!s.is_ok()) return input_error(s.message());

    CadReference cad;
    s = hash_input(ia.cad_path, prov.cad);
    if (!s.is_ok()) return input_error(s.message());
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
    s = hash_input(ia.scan_path, prov.scan);
    if (!s.is_ok()) return input_error(s.message());
    s = load_scan(ia.scan_path, cfg.scan_unit, scan);
    if (!s.is_ok()) return input_error(s.message());

    // Unit plausibility check (SPEC §17): a warning by default, an input error
    // only when the configuration says ABORT.
    const UnitCheckReport unit_check = evaluate_unit_check(
        cad.validation.bounds, scan, cfg.cad_unit, cfg.scan_unit, cfg.unit_mismatch_action);
    std::vector<std::string> early_warnings;
    if (unit_check.suspected_mismatch) {
        const std::string msg =
            "Suspected unit mismatch: declared CAD unit " + unit_check.declared_cad_unit +
            ", declared scan unit " + unit_check.declared_scan_unit + "; the scan to CAD "
            "bounding-box diagonal ratio " + std::to_string(*unit_check.extent_ratio) +
            " exceeds the geometric upper bound sqrt(3) (scan diagonal " +
            std::to_string(*unit_check.scan_bbox_diagonal_mm) + " mm, CAD diagonal " +
            std::to_string(*unit_check.cad_bbox_diagonal_mm) + " mm). This is a suspicion, not a "
            "confirmed input error; nothing was rescaled.";
        if (cfg.unit_mismatch_action == UnitMismatchAction::Abort) {
            return input_error(msg + " Aborted as configured (units.on_suspected_mismatch).");
        }
        std::cerr << "warning: " << msg << "\n";
        early_warnings.push_back(msg);
    }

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
    settings.inputs = prov;
    settings.versions = current_versions();
    settings.parameters = effective_parameters(cfg);
    settings.unit_check = unit_check;
    settings.outlier_radius_mm = cfg.outlier_radius_mm;
    settings.warnings = early_warnings;

    WorkflowOutcome w;
    s = run_inspection_workflow(view_of(cad), scan, samples.points, cfg.registration, settings, w);
    if (!s.is_ok()) {
        // A configuration error (exit 2) and an internal error (exit 6) are not
        // registration failures: no failure report is published for either.
        if (w.classification.category == registration::FailureCategory::ConfigError) {
            return input_error("configuration error: " + s.message());
        }
        std::cerr << "error: " << s.message() << "\n";
        return cli_exit::kInternalError;
    }
    if (w.model.parameters) {
        w.model.parameters->push_back({"derived.coordinate_scale_mm", w.coordinate_scale_mm});
    }

    // Re-hash the inputs: a change during the run is an input error and nothing
    // is published (detects modification; not an immutable snapshot).
    for (const auto& item : {std::make_pair(&ia.cad_path, &prov.cad),
                             std::make_pair(&ia.scan_path, &prov.scan),
                             std::make_pair(&ia.config_path, &prov.config)}) {
        s = verify_input_unchanged(*item.first, *item.second);
        if (!s.is_ok()) return input_error(s.message() + "; nothing was published");
    }

    InspectionManifestInput mi;
    mi.inputs = prov;
    mi.command_line = normalize_command_line(args);
    mi.scan_source_declared = cfg.scan_source == PointSource::Real ? "REAL" : "SYNTHETIC";
    mi.seeds = {{"registration.ransac_seed", cfg.registration.global.seed},
                {"cad_sampling.seed", cfg.cad_sample_seed},
                {"coverage.sampling_seed", cfg.coverage.sampling_seed}};
    mi.deviation_mode = cad.decision;
    mi.software = current_software();
    mi.omp_num_threads_env = omp_num_threads_environment();
    mi.inputs_rechecked_before_publication = true;
    std::string manifest;
    s = serialize_inspection_manifest(mi, manifest);
    if (!s.is_ok()) {
        std::cerr << "error: " << s.message() << "\n";
        return cli_exit::kInternalError;
    }
    w.model.manifest_text = std::move(manifest);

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
              << "registration_category: "
              << registration::failure_category_name(w.classification.category) << "\n"
              << "registration_spec_status: "
              << (w.classification.status ? registration::registration_status_name(*w.classification.status)
                                          : "null")
              << "\n"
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
    return inspect_exit_code(w.model);
}

}  // namespace scan_to_cad
