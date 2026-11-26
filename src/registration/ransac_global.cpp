// FPFH-based RANSAC global registration (SPEC §8.1 step 4, §8.5, §13).
// Algorithm, outcomes and diagnostics follow the contract in
// registration/ransac_global.hpp. Feature matching and RANSAC are reached only
// through the adapter header; the independent evaluation reuses the
// correspondence module and the nearest-neighbour adapter.

#include "registration/ransac_global.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include "adapters/global_registration.hpp"
#include "adapters/nearest_neighbor_index.hpp"
#include "registration/correspondences.hpp"

namespace scan_to_cad::registration {

namespace {

// Sets the typed outcome and returns an error Status. Messages are
// descriptive only; callers classify by diagnostics.outcome.
Status fail(GlobalRegistrationDiagnostics& diagnostics,
            GlobalRegistrationOutcome outcome, const std::string& message) {
    diagnostics.outcome = outcome;
    return Status::error("ransac_global: " + message);
}

bool finite_positive_with_square(double d) {
    if (!std::isfinite(d) || !(d > 0.0)) return false;
    const double sq = d * d;
    return std::isfinite(sq) && sq > 0.0;
}

bool finite_positive(double v) { return std::isfinite(v) && v > 0.0; }

// Resolves one distance: override if set, else factor * voxel. Returns an
// empty string on success, otherwise the first violation.
std::string resolve_distance(const char* name, double factor,
                             const std::optional<double>& override_mm,
                             double voxel_mm, double& resolved_mm) {
    if (!finite_positive(factor)) {
        return std::string(name) + "_distance_factor must be finite and > 0";
    }
    if (override_mm.has_value() && !finite_positive(*override_mm)) {
        return std::string(name) + "_distance_override_mm must be finite and > 0";
    }
    resolved_mm = override_mm.has_value() ? *override_mm : factor * voxel_mm;
    if (!finite_positive_with_square(resolved_mm)) {
        return std::string(name) +
               " distance must be finite and > 0 with a finite, > 0 square";
    }
    return std::string();
}

// Validates the Kabsch-style parameters with the rules of kabsch.cpp
// (SPEC §8.3). Returns an empty string when valid.
std::string validate_kabsch(const KabschParameters& k) {
    if (!std::isfinite(k.tau_rel) || k.tau_rel < 0.0 || !(k.tau_rel < 1.0)) {
        return "kabsch.tau_rel must be finite and in [0, 1)";
    }
    if (!std::isfinite(k.tau_abs) || k.tau_abs < 0.0) {
        return "kabsch.tau_abs must be finite and >= 0";
    }
    if (!finite_positive(k.coordinate_scale_mm)) {
        return "kabsch.coordinate_scale_mm must be finite and > 0";
    }
    if (!std::isfinite(k.tau_abs * k.coordinate_scale_mm * k.coordinate_scale_mm)) {
        return "kabsch.tau_abs * coordinate_scale_mm^2 must be finite";
    }
    if (!std::isfinite(k.rotation_tolerance) || k.rotation_tolerance < 0.0) {
        return "kabsch.rotation_tolerance must be finite and >= 0";
    }
    return std::string();
}

// Validates the parameters and resolves both distances into the diagnostics
// (SPEC §8.5: no defaults). Returns an empty string when valid.
std::string validate_parameters(const GlobalRegistrationParameters& p,
                                GlobalRegistrationDiagnostics& d) {
    constexpr std::size_t kIntMax = static_cast<std::size_t>(INT_MAX);

    if (!finite_positive(p.voxel_size_mm)) {
        return "voxel_size_mm must be finite and > 0";
    }
    double ransac_mm = 0.0;
    double eval_mm = 0.0;
    std::string err = resolve_distance("ransac", p.ransac_distance_factor,
                                       p.ransac_distance_override_mm,
                                       p.voxel_size_mm, ransac_mm);
    if (!err.empty()) return err;
    err = resolve_distance("evaluation", p.evaluation_distance_factor,
                           p.evaluation_distance_override_mm, p.voxel_size_mm,
                           eval_mm);
    if (!err.empty()) return err;

    if (!std::isfinite(p.edge_length_similarity) ||
        !(p.edge_length_similarity > 0.0) || p.edge_length_similarity > 1.0) {
        return "edge_length_similarity must be finite and in (0, 1]";
    }
    if (p.sample_size < 3 || p.sample_size > kIntMax) {
        return "sample_size must be in [3, INT_MAX]";
    }
    if (p.max_iterations < 1 || p.max_iterations > kIntMax) {
        return "max_iterations must be in [1, INT_MAX]";
    }
    if (!std::isfinite(p.confidence) || !(p.confidence > 0.0) ||
        p.confidence > 1.0) {
        return "confidence must be finite and in (0, 1]";
    }
    if (static_cast<std::size_t>(p.seed) > kIntMax) {
        return "seed must be <= INT_MAX";
    }
    if (p.min_mutual_correspondences < p.sample_size) {
        return "min_mutual_correspondences must be >= sample_size";
    }
    err = validate_kabsch(p.kabsch);
    if (!err.empty()) return err;
    if (p.min_geometric_correspondences < 3) {
        return "min_geometric_correspondences must be at least 3";
    }
    if (!std::isfinite(p.min_fitness) || p.min_fitness < 0.0 ||
        p.min_fitness > 1.0) {
        return "min_fitness must be finite and in [0, 1]";
    }
    if (!std::isfinite(p.max_inlier_rmse_mm) || p.max_inlier_rmse_mm < 0.0) {
        return "max_inlier_rmse_mm must be finite and >= 0";
    }
    // Resolved values are recorded only once every parameter has validated.
    d.ransac_distance_mm = ransac_mm;
    d.evaluation_distance_mm = eval_mm;
    d.seed = p.seed;
    return std::string();
}

// Validates one prepared cloud: non-empty, count match, finite points, valid
// descriptors. No point is removed or repaired. Returns true when valid;
// otherwise the outcome, failure_index and message are set via `fail`.
bool validate_cloud(const RegistrationCloud& c, const char* name,
                    GlobalRegistrationDiagnostics& d, Status& status) {
    const std::string label(name);
    if (c.points_mm.size() == 0) {
        status = fail(d, GlobalRegistrationOutcome::InvalidInput,
                      label + " cloud is empty");
        return false;
    }
    if (c.fpfh.cols() < 0 ||
        static_cast<std::size_t>(c.fpfh.cols()) != c.points_mm.size()) {
        status = fail(d, GlobalRegistrationOutcome::InvalidInput,
                      label + " point count differs from descriptor count");
        return false;
    }
    for (std::size_t i = 0; i < c.points_mm.size(); ++i) {
        if (!c.points_mm.is_finite(i)) {
            d.failure_index = i;
            status = fail(d, GlobalRegistrationOutcome::NonFinite,
                          label + " point " + std::to_string(i) +
                              " is not finite");
            return false;
        }
    }
    GlobalBackendOutcome bo = GlobalBackendOutcome::InvalidInput;
    std::size_t bad_column = 0;
    const Status vs = validate_descriptors(c.fpfh, bo, &bad_column);
    if (!vs.is_ok() || bo != GlobalBackendOutcome::Success) {
        if (bo != GlobalBackendOutcome::Success) d.failure_index = bad_column;
        status = fail(d,
                      bo == GlobalBackendOutcome::NonFinite
                          ? GlobalRegistrationOutcome::NonFinite
                          : GlobalRegistrationOutcome::InvalidInput,
                      label + " descriptors invalid: " + vs.message());
        return false;
    }
    return true;
}

// Geometry of the distinct matched points of one cloud (SPEC §8.3 convention,
// as in kabsch.cpp): scatter eigenvalues, coincident and collinear tests.
enum class SubsetResult { Ok, Degenerate, NonFinite, SolverFailure };

SubsetResult check_subset(const PointCloud& cloud,
                          std::vector<std::size_t> indices,
                          const KabschParameters& k, std::size_t& distinct,
                          Eigen::Vector3d& eigenvalues) {
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
    distinct = indices.size();
    if (distinct < 3) return SubsetResult::Degenerate;

    const double n = static_cast<double>(distinct);
    Eigen::Vector3d centroid = Eigen::Vector3d::Zero();
    for (std::size_t i : indices) centroid += cloud.point_mm(i);
    centroid /= n;
    Eigen::Matrix3d scatter = Eigen::Matrix3d::Zero();
    for (std::size_t i : indices) {
        const Eigen::Vector3d q = cloud.point_mm(i) - centroid;
        scatter += q * q.transpose();
    }
    scatter /= n;
    if (!centroid.allFinite() || !scatter.allFinite()) {
        return SubsetResult::NonFinite;
    }

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(scatter);
    if (solver.info() != Eigen::Success) return SubsetResult::SolverFailure;
    Eigen::Vector3d ev = solver.eigenvalues();  // ascending
    if (!ev.allFinite()) return SubsetResult::NonFinite;
    for (int i = 0; i < 3; ++i) ev(i) = std::max(ev(i), 0.0);
    eigenvalues << ev(2), ev(1), ev(0);  // descending

    const double s = k.coordinate_scale_mm;
    if (eigenvalues(0) <= k.tau_abs * s * s) return SubsetResult::Degenerate;
    if (eigenvalues(1) <= k.tau_rel * eigenvalues(0)) {
        return SubsetResult::Degenerate;
    }
    return SubsetResult::Ok;
}

}  // namespace

Status run_ransac_global(const RegistrationCloud& scan,
                         const RegistrationCloud& cad,
                         const GlobalRegistrationParameters& params,
                         GlobalRegistrationResult& out,
                         GlobalRegistrationDiagnostics& diagnostics) {
    diagnostics = GlobalRegistrationDiagnostics{};
    diagnostics.outcome = GlobalRegistrationOutcome::InvalidParameters;

    // 1. Parameters (SPEC §8.5).
    const std::string param_error = validate_parameters(params, diagnostics);
    if (!param_error.empty()) {
        return fail(diagnostics, GlobalRegistrationOutcome::InvalidParameters,
                    param_error);
    }

    // 2. Clouds. Counts are recorded as soon as known.
    diagnostics.source_point_count = scan.points_mm.size();
    diagnostics.target_point_count = cad.points_mm.size();
    Status cloud_status;
    if (!validate_cloud(scan, "scan", diagnostics, cloud_status)) {
        return cloud_status;
    }
    if (!validate_cloud(cad, "cad", diagnostics, cloud_status)) {
        return cloud_status;
    }

    // 3. Mutual feature matching (no one-way fall-back).
    std::vector<FeatureCorrespondence> mutual;
    FeatureMatchingReport match_report;
    GlobalBackendOutcome bo = GlobalBackendOutcome::InvalidInput;
    const Status match_status =
        match_features_mutual(scan.fpfh, cad.fpfh, mutual, match_report, bo);
    diagnostics.one_way_count = match_report.one_way_count;
    diagnostics.mutual_count = match_report.mutual_count;
    if (!match_status.is_ok() || bo != GlobalBackendOutcome::Success) {
        GlobalRegistrationOutcome o = GlobalRegistrationOutcome::BackendFailure;
        if (bo == GlobalBackendOutcome::InvalidInput) {
            o = GlobalRegistrationOutcome::InvalidInput;
        } else if (bo == GlobalBackendOutcome::NonFinite) {
            o = GlobalRegistrationOutcome::NonFinite;
        }
        return fail(diagnostics, o,
                    "feature matching failed: " + match_status.message());
    }
    if (mutual.size() < params.min_mutual_correspondences) {
        return fail(diagnostics,
                    GlobalRegistrationOutcome::InsufficientFeatureCorrespondences,
                    "mutual correspondences below the configured minimum");
    }

    // 4. Geometry of the matched subsets.
    {
        std::vector<std::size_t> src_idx;
        std::vector<std::size_t> tgt_idx;
        src_idx.reserve(mutual.size());
        tgt_idx.reserve(mutual.size());
        for (const FeatureCorrespondence& c : mutual) {
            if (c.source_index >= scan.points_mm.size() ||
                c.target_index >= cad.points_mm.size()) {
                return fail(diagnostics, GlobalRegistrationOutcome::BackendFailure,
                            "feature matching returned an out-of-range index");
            }
            src_idx.push_back(c.source_index);
            tgt_idx.push_back(c.target_index);
        }
        const SubsetResult sr = check_subset(
            scan.points_mm, std::move(src_idx), params.kabsch,
            diagnostics.source_subset_distinct_points,
            diagnostics.source_subset_eigenvalues_mm2);
        const SubsetResult tr = check_subset(
            cad.points_mm, std::move(tgt_idx), params.kabsch,
            diagnostics.target_subset_distinct_points,
            diagnostics.target_subset_eigenvalues_mm2);
        diagnostics.geometry_checked = true;
        for (const SubsetResult r : {sr, tr}) {
            if (r == SubsetResult::NonFinite) {
                return fail(diagnostics, GlobalRegistrationOutcome::NonFinite,
                            "non-finite value in matched-subset geometry");
            }
            if (r == SubsetResult::SolverFailure) {
                return fail(diagnostics, GlobalRegistrationOutcome::BackendFailure,
                            "eigenvalue solver failed on matched subset");
            }
        }
        if (sr == SubsetResult::Degenerate || tr == SubsetResult::Degenerate) {
            return fail(diagnostics, GlobalRegistrationOutcome::DegenerateGeometry,
                        "matched subset is coincident or collinear");
        }
    }

    // 5. RANSAC over the mutual correspondences.
    std::vector<Eigen::Vector3d> src_pts;
    std::vector<Eigen::Vector3d> tgt_pts;
    src_pts.reserve(scan.points_mm.size());
    tgt_pts.reserve(cad.points_mm.size());
    for (std::size_t i = 0; i < scan.points_mm.size(); ++i) {
        src_pts.push_back(scan.points_mm.point_mm(i));
    }
    for (std::size_t i = 0; i < cad.points_mm.size(); ++i) {
        tgt_pts.push_back(cad.points_mm.point_mm(i));
    }
    RansacBackendParameters bp;
    bp.max_correspondence_distance_mm = diagnostics.ransac_distance_mm;
    bp.edge_length_similarity = params.edge_length_similarity;
    bp.sample_size = params.sample_size;
    bp.max_iterations = params.max_iterations;
    bp.confidence = params.confidence;
    bp.seed = params.seed;

    diagnostics.mutual_enforced = true;
    RansacBackendReport report;
    GlobalBackendOutcome ro = GlobalBackendOutcome::BackendFailure;
    const Status ransac_status =
        run_ransac_on_correspondences(src_pts, tgt_pts, mutual, bp, report, ro);
    diagnostics.backend_ran = report.backend_ran;
    diagnostics.backend_transformation = report.backend_transformation;
    diagnostics.backend_fitness = report.backend_fitness;
    diagnostics.backend_inlier_rmse_mm = report.backend_inlier_rmse_mm;
    diagnostics.backend_inlier_count = report.backend_inlier_count;
    diagnostics.backend_configured_max_threads = report.configured_max_threads;
    diagnostics.rng_state_restored = report.rng_state_restored;
    if (!ransac_status.is_ok() || ro != GlobalBackendOutcome::Success) {
        GlobalRegistrationOutcome o = GlobalRegistrationOutcome::BackendFailure;
        switch (ro) {
            case GlobalBackendOutcome::NoConsensus:
                o = GlobalRegistrationOutcome::NoConsensus;
                break;
            case GlobalBackendOutcome::NonFinite:
                o = GlobalRegistrationOutcome::NonFinite;
                break;
            case GlobalBackendOutcome::InvalidInput:
                o = GlobalRegistrationOutcome::InvalidInput;
                break;
            default:
                break;
        }
        return fail(diagnostics, o, "RANSAC failed: " + ransac_status.message());
    }

    // 6. Backend transformation: validated, never repaired (SPEC §13).
    if (!report.backend_transformation.allFinite()) {
        return fail(diagnostics, GlobalRegistrationOutcome::NonFinite,
                    "backend transformation is not finite");
    }
    RigidTransform T;
    const Status ts = RigidTransform::from_homogeneous(
        report.backend_transformation, params.kabsch.rotation_tolerance, T);
    if (!ts.is_ok()) {
        return fail(diagnostics, GlobalRegistrationOutcome::InvalidTransformation,
                    "backend transformation is not a valid rigid transform: " +
                        ts.message());
    }
    diagnostics.transformation_valid = true;

    // 7. Independent geometric evaluation (SPEC §8.2).
    std::vector<Eigen::Vector3d> moved;
    moved.reserve(scan.points_mm.size());
    for (std::size_t i = 0; i < scan.points_mm.size(); ++i) {
        const Eigen::Vector3d q = T.apply(scan.points_mm.point_mm(i));
        if (!q.allFinite()) {
            diagnostics.failure_index = i;
            return fail(diagnostics, GlobalRegistrationOutcome::NonFinite,
                        "transformed scan point is not finite");
        }
        moved.push_back(q);
    }
    PointCloud moved_cloud;
    if (!PointCloud::from_points(std::move(moved), moved_cloud).is_ok()) {
        return fail(diagnostics, GlobalRegistrationOutcome::BackendFailure,
                    "could not build the transformed scan cloud");
    }
    NearestNeighborIndex index;
    NearestNeighborOutcome no = NearestNeighborOutcome::InvalidInput;
    const Status ns = NearestNeighborIndex::build(cad.points_mm, index, no);
    if (!ns.is_ok() || no != NearestNeighborOutcome::Success) {
        return fail(diagnostics,
                    no == NearestNeighborOutcome::NonFinite
                        ? GlobalRegistrationOutcome::NonFinite
                        : GlobalRegistrationOutcome::BackendFailure,
                    "nearest-neighbour index build failed: " + ns.message());
    }

    CorrespondenceParameters cp;
    cp.max_distance_mm = diagnostics.evaluation_distance_mm;
    cp.min_correspondences = params.min_geometric_correspondences;
    CorrespondenceSet set;
    CorrespondenceDiagnostics cd;
    const Status cs = build_correspondences(moved_cloud, index, cp, set, cd);

    switch (cd.outcome) {
        case CorrespondenceOutcome::Success:
        case CorrespondenceOutcome::NoCorrespondences:
        case CorrespondenceOutcome::InsufficientCorrespondences:
            break;
        case CorrespondenceOutcome::NonFinite:
            return fail(diagnostics, GlobalRegistrationOutcome::NonFinite,
                        "non-finite value during evaluation: " + cs.message());
        case CorrespondenceOutcome::InvalidInput:
        case CorrespondenceOutcome::QueryFailure:
        default:
            return fail(diagnostics, GlobalRegistrationOutcome::BackendFailure,
                        "evaluation search failed: " + cs.message());
    }
    if (!cd.search_completed || cd.source_count == 0) {
        return fail(diagnostics, GlobalRegistrationOutcome::BackendFailure,
                    "evaluation search did not complete");
    }

    GlobalGeometricEvaluation ev;
    ev.distance_mm = diagnostics.evaluation_distance_mm;
    ev.source_count = cd.source_count;
    ev.accepted_count = cd.accepted_count;
    ev.fitness = static_cast<double>(cd.accepted_count) /
                 static_cast<double>(cd.source_count);
    // accepted_count is authoritative; RMSE is 0 when nothing was accepted.
    ev.inlier_rmse_mm =
        cd.accepted_count == 0 ? 0.0 : cd.rmse_mm().value_or(0.0);
    if (!std::isfinite(ev.fitness) || !std::isfinite(ev.inlier_rmse_mm)) {
        return fail(diagnostics, GlobalRegistrationOutcome::NonFinite,
                    "non-finite evaluation metric");
    }
    diagnostics.evaluation = ev;

    // Quality checks, inclusive bounds (SPEC §8.5).
    if (ev.accepted_count == 0 ||
        ev.accepted_count < params.min_geometric_correspondences) {
        return fail(diagnostics,
                    GlobalRegistrationOutcome::InsufficientGeometricCorrespondences,
                    "too few geometric correspondences within the evaluation "
                    "distance");
    }
    if (ev.fitness < params.min_fitness) {
        return fail(diagnostics, GlobalRegistrationOutcome::FitnessBelowFloor,
                    "geometric fitness is below the configured floor");
    }
    if (ev.inlier_rmse_mm > params.max_inlier_rmse_mm) {
        return fail(diagnostics, GlobalRegistrationOutcome::RmseAboveBound,
                    "geometric inlier RMSE exceeds the configured bound");
    }

    out.T_scan_to_cad_coarse = T;
    out.evaluation = ev;
    diagnostics.outcome = GlobalRegistrationOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad::registration
