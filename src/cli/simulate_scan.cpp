#include "cli/simulate_scan.hpp"

#include <fcntl.h>
#include <sys/types.h>
#include <unistd.h>

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "cad/mesh_validation.hpp"
#include "cad/triangle_mesh.hpp"
#include "cli/simulation_records.hpp"
#include "io/ply_writer.hpp"
#include "io/stl_loader.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#error "SCAN_TO_CAD_OPEN3D_VERSION must be defined by the build (SPEC §14)"
#endif

namespace scan_to_cad {

namespace {

namespace fs = std::filesystem;

constexpr const char* kScanFileName = "scan.ply";
constexpr const char* kSimulationDirName = "simulation";
constexpr const char* kGroundTruthFileName = "ground_truth.csv";
constexpr const char* kManifestFileName = "simulation_manifest.json";

// Entries created by this invocation, in creation order.
struct Created {
    std::vector<fs::path> files;
    std::vector<fs::path> directories;
};

Status input_error(SimulateScanResult& result, std::string message) {
    result.error_kind = SimulateErrorKind::INPUT_OR_CONFIG;
    return Status::error(std::move(message));
}

Status internal_error(SimulateScanResult& result, std::string message) {
    result.error_kind = SimulateErrorKind::INTERNAL;
    return Status::error(std::move(message));
}

bool refers_to_same_file(const fs::path& a, const fs::path& b) {
    std::error_code ec;
    if (fs::exists(a, ec) && fs::exists(b, ec)) {
        const bool same = fs::equivalent(a, b, ec);
        if (!ec && same) {
            return true;
        }
    }
    std::error_code ec_a, ec_b;
    const fs::path ca = fs::weakly_canonical(a, ec_a);
    const fs::path cb = fs::weakly_canonical(b, ec_b);
    return !ec_a && !ec_b && ca == cb;
}

// True when any entry (including a dangling symbolic link) is at `p`.
// A query failure other than "not found" is reported through `ec`.
bool entry_exists(const fs::path& p, std::error_code& ec) {
    const fs::file_status st = fs::symlink_status(p, ec);
    if (st.type() == fs::file_type::not_found) {
        ec.clear();
        return false;
    }
    return !ec;
}

Status check_unit_label(const SimulateScanConfig& cfg) {
    struct Entry { const char* label; LengthUnit unit; };
    static const Entry kUnits[] = {{"mm", LengthUnit::Millimetre},
                                   {"cm", LengthUnit::Centimetre},
                                   {"m", LengthUnit::Metre},
                                   {"um", LengthUnit::Micrometre},
                                   {"in", LengthUnit::Inch}};
    for (const Entry& e : kUnits) {
        if (cfg.cad_unit_label == e.label) {
            if (cfg.cad_unit != e.unit) {
                return Status::error(
                    "cad_unit_label does not match the declared CAD unit");
            }
            return Status::ok();
        }
    }
    return Status::error("cad_unit_label must be one of mm, cm, m, um, in");
}

Status validate_config(const SimulateScanConfig& cfg) {
    if (cfg.cad_path.empty()) {
        return Status::error("CAD path is empty");
    }
    if (cfg.out_dir.empty()) {
        return Status::error("output directory is empty");
    }
    if (cfg.sample_count == 0) {
        return Status::error("sample count must be positive");
    }
    if (!std::isfinite(cfg.rotation_tolerance) || cfg.rotation_tolerance < 0.0) {
        return Status::error("rotation tolerance must be finite and non-negative");
    }
    return check_unit_label(cfg);
}

struct OutputPaths {
    fs::path out_dir;
    fs::path simulation_dir;
    fs::path scan;
    fs::path ground_truth;
    fs::path manifest;
};

Status check_output_paths(const SimulateScanConfig& cfg, OutputPaths& paths) {
    fs::path out(cfg.out_dir);
    if (!out.has_filename()) {
        out = out.parent_path();  // drop a trailing separator
    }
    if (out.empty()) {
        return Status::error("output directory is empty");
    }
    std::error_code ec;
    if (entry_exists(out, ec)) {
        if (!fs::is_directory(out, ec)) {
            return Status::error("output path exists and is not a directory: " +
                                 out.string());
        }
    } else if (ec) {
        return Status::error("cannot inspect output directory " + out.string() +
                             ": " + ec.message());
    }

    OutputPaths p;
    p.out_dir = out;
    p.simulation_dir = out / kSimulationDirName;
    p.scan = out / kScanFileName;
    p.ground_truth = p.simulation_dir / kGroundTruthFileName;
    p.manifest = p.simulation_dir / kManifestFileName;

    if (entry_exists(p.simulation_dir, ec)) {
        const fs::file_status st = fs::symlink_status(p.simulation_dir, ec);
        if (ec || st.type() != fs::file_type::directory) {
            return Status::error(
                "simulation path exists and is not a real directory: " +
                p.simulation_dir.string());
        }
    } else if (ec) {
        return Status::error("cannot inspect " + p.simulation_dir.string() +
                             ": " + ec.message());
    }

    const fs::path cad(cfg.cad_path);
    for (const fs::path* a : {&p.scan, &p.ground_truth, &p.manifest}) {
        if (refers_to_same_file(cad, *a)) {
            return Status::error("output path refers to the input CAD file: " +
                                 a->string());
        }
        if (entry_exists(*a, ec)) {
            return Status::error("output file already exists: " + a->string());
        }
        if (ec) {
            return Status::error("cannot inspect " + a->string() + ": " +
                                 ec.message());
        }
    }
    paths = std::move(p);
    return Status::ok();
}

// Creates `dir` and any missing ancestors, recording each created directory.
Status create_directory_chain(const fs::path& dir, Created& created) {
    std::vector<fs::path> missing;
    std::error_code ec;
    for (fs::path p = dir; !p.empty(); p = p.parent_path()) {
        if (entry_exists(p, ec)) {
            break;
        }
        if (ec) {
            return Status::error("cannot inspect " + p.string() + ": " +
                                 ec.message());
        }
        missing.push_back(p);
        if (p == p.parent_path()) {
            break;
        }
    }
    for (auto it = missing.rbegin(); it != missing.rend(); ++it) {
        if (!fs::create_directory(*it, ec) || ec) {
            return Status::error("cannot create directory " + it->string() +
                                 (ec ? ": " + ec.message() : std::string()));
        }
        created.directories.push_back(*it);
    }
    return Status::ok();
}

std::string errno_text() { return std::strerror(errno); }

// Publishes the staged file `tmp` as `target` with link(), which never
// replaces an existing entry (a symbolic link, dangling or not, included).
// A published target is recorded in `created` immediately, because link()
// succeeded only for an entry that did not exist and is therefore owned by
// this invocation. `tmp` is always unlinked afterwards; a staged file that
// cannot be removed is appended to `leftovers`.
Status link_no_replace(const fs::path& tmp, const fs::path& target,
                       Created& created, std::vector<std::string>& leftovers) {
    if (::link(tmp.c_str(), target.c_str()) != 0) {
        return Status::error("cannot publish " + target.string() + ": " +
                             errno_text());
    }
    created.files.push_back(target);
    if (::unlink(tmp.c_str()) != 0 && errno != ENOENT) {
        leftovers.push_back(tmp.string());
        return Status::error("cannot remove temporary file " + tmp.string() +
                             ": " + errno_text());
    }
    return Status::ok();
}

// Writes `content` to an exclusive temporary file next to `target`, then
// publishes it without replacement.
Status publish_text_file(const fs::path& target, const std::string& content,
                         Created& created, std::vector<std::string>& leftovers) {
    const fs::path tmp = target.parent_path() /
                         ("." + target.filename().string() + ".tmp." +
                          std::to_string(static_cast<long long>(::getpid())));
    const int fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC,
                          0644);
    if (fd < 0) {
        return Status::error("cannot create temporary file " + tmp.string() +
                             ": " + errno_text());
    }
    auto remove_tmp = [&]() {
        if (::unlink(tmp.c_str()) != 0 && errno != ENOENT) {
            leftovers.push_back(tmp.string());
        }
    };

    std::size_t written = 0;
    while (written < content.size()) {
        const ssize_t n =
            ::write(fd, content.data() + written, content.size() - written);
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            const std::string msg = errno_text();
            ::close(fd);
            remove_tmp();
            return Status::error("cannot write " + target.string() + ": " + msg);
        }
        written += static_cast<std::size_t>(n);
    }
    if (::fsync(fd) != 0) {
        const std::string msg = errno_text();
        ::close(fd);
        remove_tmp();
        return Status::error("cannot flush " + target.string() + ": " + msg);
    }
    if (::close(fd) != 0) {
        const std::string msg = errno_text();
        remove_tmp();
        return Status::error("cannot close " + target.string() + ": " + msg);
    }
    const std::size_t published_before = created.files.size();
    Status s = link_no_replace(tmp, target, created, leftovers);
    if (!s.is_ok() && created.files.size() == published_before) {
        remove_tmp();  // the link was not made; the staged file is still ours
    }
    return s;
}

// Serialises `cloud` with the existing PLY writer into a private staging
// directory created by mkdtemp (exclusive, so it is owned by this
// invocation), then publishes the staged file as `target` without
// replacement. The writer's own replace-by-rename therefore only ever
// targets a path inside the staging directory. Only the staged file and the
// staging directory are removed afterwards; `target` is never touched unless
// link() created it.
Status publish_ply(const fs::path& target, const PointCloud& cloud,
                   Created& created, std::vector<std::string>& leftovers) {
    std::string pattern =
        (target.parent_path() / ".scan_stage.XXXXXX").string();
    std::vector<char> buf(pattern.begin(), pattern.end());
    buf.push_back('\0');
    if (::mkdtemp(buf.data()) == nullptr) {
        return Status::error("cannot create staging directory in " +
                             target.parent_path().string() + ": " + errno_text());
    }
    const fs::path stage(buf.data());
    const fs::path staged = stage / kScanFileName;

    Status s = write_ply_point_cloud(staged.string(), cloud);
    const std::size_t published_before = created.files.size();
    if (s.is_ok()) {
        s = link_no_replace(staged, target, created, leftovers);
    }
    if (created.files.size() == published_before) {
        // The link was not made (or the write failed): the staged file, if it
        // exists, was created by this call and is removed here. After a made
        // link, link_no_replace has already unlinked it.
        if (::unlink(staged.c_str()) != 0 && errno != ENOENT) {
            leftovers.push_back(staged.string());
        }
    }
    if (::rmdir(stage.c_str()) != 0) {
        leftovers.push_back(stage.string());
    }
    return s;
}

void remove_created(Created& created, std::vector<std::string>& incomplete) {
    std::error_code ec;
    for (auto it = created.files.rbegin(); it != created.files.rend(); ++it) {
        ec.clear();
        fs::remove(*it, ec);
        if (ec) {
            incomplete.push_back(it->string());
        }
    }
    for (auto it = created.directories.rbegin(); it != created.directories.rend();
         ++it) {
        ec.clear();
        fs::remove(*it, ec);
        if (ec) {
            incomplete.push_back(it->string());
        }
    }
}

LibraryVersions library_versions() {
    LibraryVersions v;
    v.open3d = SCAN_TO_CAD_OPEN3D_VERSION;
    v.eigen = std::to_string(EIGEN_WORLD_VERSION) + "." +
              std::to_string(EIGEN_MAJOR_VERSION) + "." +
              std::to_string(EIGEN_MINOR_VERSION);
    return v;
}

Status run_impl(const SimulateScanConfig& cfg, SimulateScanResult& result,
                Created& created, std::vector<std::string>& leftovers) {
    // (1) Configuration and output paths, before any generation.
    Status s = validate_config(cfg);
    if (!s.is_ok()) {
        return input_error(result, s.message());
    }
    OutputPaths paths;
    s = check_output_paths(cfg, paths);
    if (!s.is_ok()) {
        return input_error(result, s.message());
    }

    // (2) CAD reference.
    TriangleMesh mesh;
    s = load_stl(cfg.cad_path, cfg.cad_unit, mesh);
    if (!s.is_ok()) {
        return input_error(result, s.message());
    }
    MeshValidationReport report;
    s = validate_mesh(mesh, report);
    if (!s.is_ok()) {
        return input_error(result, s.message());
    }
    std::error_code ec;
    const std::uintmax_t cad_size = fs::file_size(cfg.cad_path, ec);
    if (ec) {
        return input_error(result,
                           "cannot determine CAD file size: " + ec.message());
    }

    // (3) Transform and scan generation.
    RigidTransform T;
    std::size_t rotation_attempts = 0;
    TransformSamplingConfig sampling = cfg.sampling;
    sampling.rotation_tolerance = cfg.rotation_tolerance;
    if (cfg.transform_mode == TransformMode::SAMPLED) {
        SampledTransform sampled;
        s = sample_rigid_transform(sampling, sampled);
        if (!s.is_ok()) {
            return input_error(result, s.message());
        }
        T = sampled.T_scan_to_cad_true;
        rotation_attempts = sampled.rotation_attempts;
    } else {
        T = cfg.explicit_T_scan_to_cad;
    }

    SimulationConfig sim;
    sim.sample_count = cfg.sample_count;
    sim.seed = cfg.seed;
    sim.T_scan_to_cad_true = T;
    sim.defects = cfg.defects;
    PointCloud scan;
    ScannerSimulationGroundTruth truth;
    s = simulate_scan(mesh, sim, cfg.imperfections, scan, truth);
    if (!s.is_ok()) {
        return input_error(result, s.message());
    }

    // (4) Serialization; nothing is published yet.
    std::string csv;
    s = serialize_ground_truth_csv(truth, scan.size(), csv);
    if (!s.is_ok()) {
        return internal_error(result, s.message());
    }
    SimulationManifestInput mi;
    mi.cad.file_name = fs::path(cfg.cad_path).filename().string();
    mi.cad.file_size_bytes = static_cast<std::uint64_t>(cad_size);
    mi.cad.declared_unit = cfg.cad_unit_label;
    mi.cad.vertex_count = mesh.vertex_count();
    mi.cad.triangle_count = mesh.triangle_count();
    mi.transform.mode = cfg.transform_mode;
    mi.transform.rotation_tolerance = cfg.rotation_tolerance;
    mi.transform.sampling = sampling;
    mi.transform.rotation_attempts = rotation_attempts;
    mi.versions = library_versions();
    mi.scan_file_name = kScanFileName;
    mi.scan_point_count = scan.size();
    mi.truth = &truth;
    std::string manifest;
    s = serialize_simulation_manifest(mi, manifest);
    if (!s.is_ok()) {
        return internal_error(result, s.message());
    }

    // (5) Publication: scan, ground truth, manifest last.
    s = create_directory_chain(paths.out_dir, created);
    if (s.is_ok()) {
        s = create_directory_chain(paths.simulation_dir, created);
    }
    if (!s.is_ok()) {
        return internal_error(result, s.message());
    }
    s = publish_ply(paths.scan, scan, created, leftovers);
    if (!s.is_ok()) {
        return internal_error(result, s.message());
    }
    s = publish_text_file(paths.ground_truth, csv, created, leftovers);
    if (s.is_ok()) {
        s = publish_text_file(paths.manifest, manifest, created, leftovers);
    }
    if (!s.is_ok()) {
        return internal_error(result, s.message());
    }

    result.validation = std::move(report);
    result.T_scan_to_cad_true = T;
    result.rotation_attempts = rotation_attempts;
    result.scan_point_count = scan.size();
    result.realization = truth.realization;
    result.scan_path = paths.scan.string();
    result.ground_truth_path = paths.ground_truth.string();
    result.manifest_path = paths.manifest.string();
    return Status::ok();
}

}  // namespace

Status publish_ply_no_replace(const std::string& target, const PointCloud& cloud,
                              std::vector<std::string>& leftovers) {
    Created created;  // only the target can be recorded; it is not removed here
    return publish_ply(fs::path(target), cloud, created, leftovers);
}

Status run_simulate_scan(const SimulateScanConfig& config,
                         SimulateScanResult& result) {
    result = SimulateScanResult();
    Created created;
    std::vector<std::string> leftovers;
    Status s = Status::ok();
    try {
        s = run_impl(config, result, created, leftovers);
    } catch (const std::exception& e) {
        result.error_kind = SimulateErrorKind::INTERNAL;
        s = Status::error(std::string("unexpected failure: ") + e.what());
    } catch (...) {
        result.error_kind = SimulateErrorKind::INTERNAL;
        s = Status::error("unexpected failure");
    }
    if (s.is_ok()) {
        return s;
    }

    std::vector<std::string> incomplete = std::move(leftovers);
    try {
        remove_created(created, incomplete);
    } catch (...) {
        incomplete.push_back("(cleanup interrupted)");
    }
    std::string message = s.message();
    if (!incomplete.empty()) {
        message += "; could not remove:";
        for (const std::string& p : incomplete) {
            message += " " + p;
        }
    }
    const SimulateErrorKind kind = result.error_kind == SimulateErrorKind::NONE
                                       ? SimulateErrorKind::INTERNAL
                                       : result.error_kind;
    result = SimulateScanResult();
    result.error_kind = kind;
    result.incomplete_paths = std::move(incomplete);
    return Status::error(std::move(message));
}

}  // namespace scan_to_cad
