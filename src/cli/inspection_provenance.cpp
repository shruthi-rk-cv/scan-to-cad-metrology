#include "cli/inspection_provenance.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>

#include <Eigen/Core>

#include "io/file_hash.hpp"

#ifndef SCAN_TO_CAD_OPEN3D_VERSION
#define SCAN_TO_CAD_OPEN3D_VERSION "unknown"
#endif
#ifndef SCAN_TO_CAD_BUILD_TYPE
#define SCAN_TO_CAD_BUILD_TYPE ""
#endif

namespace scan_to_cad {

namespace {

struct Params {
    std::vector<ParameterEntry>& v;
    void d(const std::string& n, double x) { v.push_back({n, x}); }
    void u(const std::string& n, std::uint64_t x) { v.push_back({n, x}); }
    void b(const std::string& n, bool x) { v.push_back({n, x}); }
    void s(const std::string& n, const std::string& x) { v.push_back({n, x}); }
    void od(const std::string& n, const std::optional<double>& x) {
        if (x) d(n, *x);
    }
    void kabsch(const std::string& p, const registration::KabschParameters& k) {
        d(p + ".tau_rel", k.tau_rel);
        d(p + ".tau_abs", k.tau_abs);
        d(p + ".rotation_tolerance", k.rotation_tolerance);
    }
};

}  // namespace

const char* length_unit_label(LengthUnit u) {
    switch (u) {
        case LengthUnit::Millimetre: return "mm";
        case LengthUnit::Centimetre: return "cm";
        case LengthUnit::Metre: return "m";
        case LengthUnit::Micrometre: return "um";
        case LengthUnit::Inch: return "in";
    }
    return "";
}

std::vector<ParameterEntry> effective_parameters(const InspectionConfig& c) {
    std::vector<ParameterEntry> v;
    Params p{v};
    p.s("component_id", c.component_id);
    p.s("units.cad", length_unit_label(c.cad_unit));
    p.s("units.scan", length_unit_label(c.scan_unit));
    p.s("units.on_suspected_mismatch",
        c.unit_mismatch_action == UnitMismatchAction::Abort ? "ABORT" : "WARN");
    p.s("scan_source", c.scan_source == PointSource::Real ? "REAL" : "SYNTHETIC");
    p.d("tolerance.t_minus_mm", c.band.t_minus_mm());
    p.d("tolerance.t_plus_mm", c.band.t_plus_mm());
    p.b("roi.enabled", c.region.has_value());
    if (c.region) {
        p.d("roi.min_mm.x", c.region->min_mm().x());
        p.d("roi.min_mm.y", c.region->min_mm().y());
        p.d("roi.min_mm.z", c.region->min_mm().z());
        p.d("roi.max_mm.x", c.region->max_mm().x());
        p.d("roi.max_mm.y", c.region->max_mm().y());
        p.d("roi.max_mm.z", c.region->max_mm().z());
    }
    p.d("defects.cluster_radius_mm", c.grouping.cluster_radius_mm);
    p.u("defects.min_region_points", c.grouping.min_region_points);
    p.u("coverage.reference_sample_count", c.coverage.reference_sample_count);
    p.u("coverage.sampling_seed", c.coverage.sampling_seed);
    p.d("coverage.support_radius_mm", c.coverage.support_radius_mm);
    p.u("coverage.min_support_points", c.coverage.min_support_points);
    p.d("coverage.min_coverage_fraction", c.coverage.min_coverage_fraction);
    p.u("cad_sampling.sample_count", c.cad_sample_count);
    p.u("cad_sampling.seed", c.cad_sample_seed);
    p.d("output.heatmap_range_mm", c.heatmap_range_mm);
    p.b("outlier_diagnostics.enabled", c.outlier_radius_mm.has_value());
    p.od("outlier_diagnostics.radius_mm", c.outlier_radius_mm);

    const registration::AutoRegistrationParameters& r = c.registration;
    p.s("registration.method", registration::local_refinement_method_name(r.method));
    p.d("registration.voxel_size_mm", r.preprocessing.voxel_size_mm);
    p.u("registration.ransac_seed", r.global.seed);
    const auto& q = r.preprocessing;
    p.d("registration.preprocessing.normal_radius_factor", q.normal_radius_factor);
    p.u("registration.preprocessing.normal_max_nn", q.normal_max_nn);
    p.d("registration.preprocessing.fpfh_radius_factor", q.fpfh_radius_factor);
    p.u("registration.preprocessing.fpfh_max_nn", q.fpfh_max_nn);
    p.od("registration.preprocessing.normal_radius_override_mm", q.normal_radius_override_mm);
    p.od("registration.preprocessing.fpfh_radius_override_mm", q.fpfh_radius_override_mm);
    p.u("registration.preprocessing.min_downsampled_points", q.min_downsampled_points);
    p.d("registration.preprocessing.rank_relative_tolerance", q.rank_relative_tolerance);
    p.d("registration.preprocessing.rank_absolute_tolerance", q.rank_absolute_tolerance);
    p.d("registration.preprocessing.orientation_ambiguity_abs_cos",
        q.orientation_ambiguity_abs_cos);
    p.b("registration.preprocessing.support_exclusion_enabled",
        q.max_unsupported_exclusion_fraction.has_value());
    p.od("registration.preprocessing.max_unsupported_exclusion_fraction",
         q.max_unsupported_exclusion_fraction);
    const auto& g = r.global;
    p.d("registration.global.ransac_distance_factor", g.ransac_distance_factor);
    p.d("registration.global.evaluation_distance_factor", g.evaluation_distance_factor);
    p.od("registration.global.ransac_distance_override_mm", g.ransac_distance_override_mm);
    p.od("registration.global.evaluation_distance_override_mm", g.evaluation_distance_override_mm);
    p.d("registration.global.edge_length_similarity", g.edge_length_similarity);
    p.u("registration.global.sample_size", g.sample_size);
    p.u("registration.global.max_iterations", g.max_iterations);
    p.d("registration.global.confidence", g.confidence);
    p.u("registration.global.min_mutual_correspondences", g.min_mutual_correspondences);
    p.u("registration.global.min_geometric_correspondences", g.min_geometric_correspondences);
    p.d("registration.global.min_fitness", g.min_fitness);
    p.d("registration.global.max_inlier_rmse_mm", g.max_inlier_rmse_mm);
    p.kabsch("registration.global.kabsch", g.kabsch);
    const auto& i = r.icp;
    p.d("registration.icp.correspondence.max_distance_mm", i.correspondence.max_distance_mm);
    p.u("registration.icp.correspondence.min_correspondences", i.correspondence.min_correspondences);
    p.kabsch("registration.icp.kabsch", i.kabsch);
    p.u("registration.icp.max_iterations", i.max_iterations);
    p.d("registration.icp.rotation_threshold_rad", i.rotation_threshold_rad);
    p.d("registration.icp.translation_threshold_mm", i.translation_threshold_mm);
    p.d("registration.icp.min_fitness", i.min_fitness);
    p.d("registration.icp.max_inlier_rmse_mm", i.max_inlier_rmse_mm);
    p.d("registration.icp.rmse_increase_tolerance_mm", i.rmse_increase_tolerance_mm);
    p.d("registration.icp.max_translation_from_initial_mm", i.max_translation_from_initial_mm);
    p.d("registration.icp.max_rotation_from_initial_rad", i.max_rotation_from_initial_rad);
    if (r.trimmed) {  // active only for the trimmed method
        p.d("registration.trimmed.retained_fraction", r.trimmed->retained_fraction);
        p.u("registration.trimmed.min_retained_correspondences",
            r.trimmed->min_retained_correspondences);
    }
    if (r.point_to_plane) {  // active only for the point-to-plane method
        const auto& n = r.point_to_plane->target_normals;
        p.d("registration.point_to_plane.target_normals.radius_mm", n.radius_mm);
        p.u("registration.point_to_plane.target_normals.max_nn", n.max_nn);
        p.d("registration.point_to_plane.target_normals.rank_relative_tolerance",
            n.rank_relative_tolerance);
        p.d("registration.point_to_plane.target_normals.rank_absolute_tolerance",
            n.rank_absolute_tolerance);
        p.d("registration.point_to_plane.observability.tau_rel",
            r.point_to_plane->observability.tau_rel);
        p.d("registration.point_to_plane.observability.tau_abs",
            r.point_to_plane->observability.tau_abs);
    }
    return v;
}

UnitCheckReport evaluate_unit_check(const MeshBounds& cad_bounds, const PointCloud& scan,
                                    LengthUnit cad_unit, LengthUnit scan_unit,
                                    UnitMismatchAction action) {
    UnitCheckReport u;
    u.declared_cad_unit = length_unit_label(cad_unit);
    u.declared_scan_unit = length_unit_label(scan_unit);
    u.upper_bound = std::sqrt(3.0);
    u.action = action == UnitMismatchAction::Abort ? "ABORT" : "WARN";
    u.status = "NOT_AVAILABLE";
    u.note =
        "One-sided geometric plausibility diagnostic, not a reliable unit-mismatch detector: the "
        "ratio of the scan to CAD bounding-box diagonals is at most sqrt(3) for a noise-free "
        "scan that is a subset of the reference geometry. A larger ratio is a suspected "
        "mismatch only (noise, clutter, outliers or genuine geometric changes can cause it); a "
        "small ratio is not evidence of a mismatch. Nothing is rescaled and the check cannot "
        "tell which declared unit is wrong.";

    const double cad_diag = cad_bounds.extent_mm.norm();
    bool any = false;
    Eigen::Vector3d lo = Eigen::Vector3d::Zero(), hi = Eigen::Vector3d::Zero();
    for (std::size_t i = 0; i < scan.size(); ++i) {
        if (!scan.is_finite(i)) continue;
        const Eigen::Vector3d p = scan.point_mm(i);
        if (!any) {
            lo = hi = p;
            any = true;
        } else {
            lo = lo.cwiseMin(p);
            hi = hi.cwiseMax(p);
        }
    }
    if (!any) {
        u.note += " Not evaluated: the scan has no finite point.";
        return u;
    }
    const double scan_diag = (hi - lo).norm();
    if (!std::isfinite(cad_diag) || !std::isfinite(scan_diag)) {
        u.note += " Not evaluated: a bounding-box diagonal is not finite.";
        return u;
    }
    u.cad_bbox_diagonal_mm = cad_diag;
    u.scan_bbox_diagonal_mm = scan_diag;
    if (!(cad_diag > 0.0)) {
        u.note += " Not evaluated: the CAD bounding box is degenerate (zero diagonal).";
        return u;
    }
    const double ratio = scan_diag / cad_diag;
    if (!std::isfinite(ratio)) {
        u.note += " Not evaluated: the ratio is not finite.";
        return u;
    }
    u.extent_ratio = ratio;
    u.status = "EVALUATED";
    u.suspected_mismatch = ratio > u.upper_bound;
    return u;
}

VersionInfo current_versions() {
    VersionInfo v;
    v.project = "scan-to-cad-metrology";
    v.open3d = SCAN_TO_CAD_OPEN3D_VERSION;
    v.eigen = std::to_string(EIGEN_WORLD_VERSION) + "." + std::to_string(EIGEN_MAJOR_VERSION) + "." +
              std::to_string(EIGEN_MINOR_VERSION);
    return v;
}

ManifestSoftware current_software() {
    const VersionInfo v = current_versions();
    ManifestSoftware s;
    s.project = v.project;
    s.open3d = v.open3d;
    s.eigen = v.eigen;
#ifdef __VERSION__
    s.compiler = __VERSION__;
#else
    s.compiler = "unknown";
#endif
    s.build_type = SCAN_TO_CAD_BUILD_TYPE;
    s.cxx_standard = std::to_string(static_cast<long>(__cplusplus));
    return s;
}

Status hash_input_file(const std::string& path, InputFileRecord& out) {
    FileIdentity id;
    const Status s = hash_file(path, id);
    if (!s.is_ok()) return s;
    out.file_name = id.file_name;
    out.size_bytes = id.size_bytes;
    out.sha256 = id.sha256;
    return Status::ok();
}

Status verify_input_unchanged(const std::string& path, const InputFileRecord& before) {
    InputFileRecord now;
    const Status s = hash_input_file(path, now);
    if (!s.is_ok()) return Status::error("input unreadable before publication: " + s.message());
    if (now.sha256 != before.sha256 || now.size_bytes != before.size_bytes) {
        return Status::error("input file changed during the run (size or SHA-256 differs): " + path);
    }
    return Status::ok();
}

std::optional<std::string> omp_num_threads_environment() {
    const char* e = std::getenv("OMP_NUM_THREADS");
    if (e == nullptr) return std::nullopt;
    return std::string(e);
}

std::vector<std::string> normalize_command_line(const std::vector<std::string>& args) {
    std::vector<std::string> out;
    out.push_back("inspect");
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        out.push_back(a);
        const bool path_flag = a == "--cad" || a == "--scan" || a == "--config" || a == "--out-dir";
        if (path_flag && i + 1 < args.size()) {
            ++i;
            std::string base = std::filesystem::path(args[i]).filename().string();
            if (base.empty()) base = std::filesystem::path(args[i]).parent_path().filename().string();
            out.push_back(base);
        }
    }
    return out;
}

}  // namespace scan_to_cad
