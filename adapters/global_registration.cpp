// Open3D-backed feature matching and RANSAC on explicit correspondences
// (SPEC §6.10, §8.1 step 4). This is the only translation unit of the global
// registration adapter that includes Open3D headers (SPEC §3.2).

#include "adapters/global_registration.hpp"

#include <climits>
#include <cmath>
#include <exception>
#include <functional>
#include <mutex>
#include <random>
#include <string>
#include <vector>

#include <open3d/geometry/KDTreeFlann.h>
#include <open3d/geometry/PointCloud.h>
#include <open3d/pipelines/registration/CorrespondenceChecker.h>
#include <open3d/pipelines/registration/Feature.h>
#include <open3d/pipelines/registration/Registration.h>
#include <open3d/pipelines/registration/TransformationEstimation.h>
#include <open3d/utility/Parallel.h>
#include <open3d/utility/Random.h>

namespace scan_to_cad {

namespace {

Status fail(GlobalBackendOutcome& outcome, GlobalBackendOutcome value,
            const std::string& message) {
    outcome = value;
    return Status::error(message);
}

// True when v is finite, > 0 and its square is finite and > 0 (the backend
// works with squared distances).
bool valid_positive_scalar_with_square(double v) {
    if (!std::isfinite(v) || !(v > 0.0)) return false;
    const double sq = v * v;
    return std::isfinite(sq) && sq > 0.0;
}

// Point-set checks: non-empty, within the backend index range, finite.
bool check_points(const std::vector<Eigen::Vector3d>& points,
                  const char* context, GlobalBackendOutcome& outcome,
                  Status& error) {
    if (points.empty()) {
        error = fail(outcome, GlobalBackendOutcome::InvalidInput,
                     std::string(context) + ": point set is empty");
        return false;
    }
    if (points.size() > static_cast<std::size_t>(INT_MAX)) {
        error = fail(outcome, GlobalBackendOutcome::InvalidInput,
                     std::string(context) +
                         ": point set exceeds the backend index range");
        return false;
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!points[i].allFinite()) {
            error = fail(outcome, GlobalBackendOutcome::NonFinite,
                         std::string(context) +
                             ": non-finite coordinate at index " +
                             std::to_string(i));
            return false;
        }
    }
    return true;
}

// Serialises calls through this adapter that touch the process-global
// Open3D random engine. It cannot exclude unrelated Open3D users.
std::mutex& adapter_rng_mutex() {
    static std::mutex m;
    return m;
}

// Restores the saved global engine under Open3D's own RNG mutex. Runs on
// every exit path, including a throwing backend. The Open3D mutex is not
// recursive, so this guard must never be alive while that mutex is held.
class EngineRestoreGuard {
public:
    EngineRestoreGuard(const std::mt19937& saved, bool& restored_flag)
        : saved_(saved), restored_flag_(restored_flag) {}
    EngineRestoreGuard(const EngineRestoreGuard&) = delete;
    EngineRestoreGuard& operator=(const EngineRestoreGuard&) = delete;
    ~EngineRestoreGuard() {
        try {
            std::lock_guard<std::mutex> lock(
                *open3d::utility::random::GetMutex());
            *open3d::utility::random::GetEngine() = saved_;
            restored_flag_ = true;
        } catch (...) {
            // Restoration failed; the flag stays false.
        }
    }

private:
    std::mt19937 saved_;
    bool& restored_flag_;
};

// Nearest column of `tree` to column `col` of `query`. Returns the column
// index, or -1 when the backend result is inconsistent. A dynamic-size
// Eigen::VectorXd query is used because it is the query type instantiated in
// the prebuilt backend library.
int nearest_column(const open3d::geometry::KDTreeFlann& tree,
                   const FpfhMatrix& query, std::size_t col,
                   std::size_t tree_columns) {
    const Eigen::VectorXd q = query.col(static_cast<Eigen::Index>(col));
    std::vector<int> indices;
    std::vector<double> distance2;
    const int found = tree.SearchKNN(q, 1, indices, distance2);
    if (found != 1 || indices.size() != 1 || distance2.size() != 1) return -1;
    if (indices[0] < 0 || static_cast<std::size_t>(indices[0]) >= tree_columns) {
        return -1;
    }
    return indices[0];
}

}  // namespace

Status validate_descriptors(const FpfhMatrix& fpfh,
                            GlobalBackendOutcome& outcome,
                            std::size_t* first_bad_column) {
    if (fpfh.cols() < 1) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "descriptors: matrix has no columns");
    }
    if (static_cast<std::size_t>(fpfh.cols()) >
        static_cast<std::size_t>(INT_MAX)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "descriptors: column count exceeds the backend index range");
    }
    for (Eigen::Index c = 0; c < fpfh.cols(); ++c) {
        bool any_nonzero = false;
        for (Eigen::Index r = 0; r < fpfh.rows(); ++r) {
            const double v = fpfh(r, c);
            if (!std::isfinite(v)) {
                if (first_bad_column) *first_bad_column = static_cast<std::size_t>(c);
                return fail(outcome, GlobalBackendOutcome::NonFinite,
                            "descriptors: non-finite value in column " +
                                std::to_string(c));
            }
            if (v < 0.0) {
                if (first_bad_column) *first_bad_column = static_cast<std::size_t>(c);
                return fail(outcome, GlobalBackendOutcome::InvalidInput,
                            "descriptors: negative value in column " +
                                std::to_string(c));
            }
            if (v > 0.0) any_nonzero = true;
        }
        if (!any_nonzero) {
            if (first_bad_column) *first_bad_column = static_cast<std::size_t>(c);
            return fail(outcome, GlobalBackendOutcome::InvalidInput,
                        "descriptors: all-zero column " + std::to_string(c));
        }
    }
    outcome = GlobalBackendOutcome::Success;
    return Status::ok();
}

Status match_features_mutual(const FpfhMatrix& source_fpfh,
                             const FpfhMatrix& target_fpfh,
                             std::vector<FeatureCorrespondence>& mutual_out,
                             FeatureMatchingReport& report,
                             GlobalBackendOutcome& outcome) {
    report = FeatureMatchingReport();

    Status st = validate_descriptors(source_fpfh, outcome, nullptr);
    if (!st.is_ok()) return Status::error("source " + st.message());
    report.source_count = static_cast<std::size_t>(source_fpfh.cols());
    st = validate_descriptors(target_fpfh, outcome, nullptr);
    if (!st.is_ok()) return Status::error("target " + st.message());
    report.target_count = static_cast<std::size_t>(target_fpfh.cols());

    const std::size_t ns = report.source_count;
    const std::size_t nt = report.target_count;

    try {
        open3d::geometry::KDTreeFlann target_tree;
        open3d::geometry::KDTreeFlann source_tree;
        if (!target_tree.SetMatrixData(Eigen::MatrixXd(target_fpfh)) ||
            !source_tree.SetMatrixData(Eigen::MatrixXd(source_fpfh))) {
            return fail(outcome, GlobalBackendOutcome::BackendFailure,
                        "feature matching: backend failed to build the "
                        "descriptor search tree");
        }

        // Forward search: nearest target column of every source column.
        std::vector<int> forward(ns, -1);
        for (std::size_t i = 0; i < ns; ++i) {
            const int j = nearest_column(target_tree, source_fpfh, i, nt);
            if (j < 0) {
                return fail(outcome, GlobalBackendOutcome::BackendFailure,
                            "feature matching: inconsistent forward search "
                            "result at source column " +
                                std::to_string(i));
            }
            forward[i] = j;
            ++report.one_way_count;
        }

        // Reverse search, evaluated once per target column that is needed.
        std::vector<int> reverse(nt, -1);
        std::vector<FeatureCorrespondence> mutual;
        for (std::size_t i = 0; i < ns; ++i) {
            const std::size_t j = static_cast<std::size_t>(forward[i]);
            if (reverse[j] < 0) {
                const int back = nearest_column(source_tree, target_fpfh, j, ns);
                if (back < 0) {
                    return fail(outcome, GlobalBackendOutcome::BackendFailure,
                                "feature matching: inconsistent reverse search "
                                "result at target column " +
                                    std::to_string(j));
                }
                reverse[j] = back;
            }
            if (static_cast<std::size_t>(reverse[j]) == i) {
                FeatureCorrespondence c;
                c.source_index = i;
                c.target_index = j;
                mutual.push_back(c);
            }
        }
        report.mutual_count = mutual.size();
        mutual_out = std::move(mutual);
    } catch (const std::exception& e) {
        return fail(outcome, GlobalBackendOutcome::BackendFailure,
                    std::string("feature matching: backend exception: ") +
                        e.what());
    } catch (...) {
        return fail(outcome, GlobalBackendOutcome::BackendFailure,
                    "feature matching: unknown backend exception");
    }

    outcome = GlobalBackendOutcome::Success;
    return Status::ok();
}

Status run_ransac_on_correspondences(
    const std::vector<Eigen::Vector3d>& source_points_mm,
    const std::vector<Eigen::Vector3d>& target_points_mm,
    const std::vector<FeatureCorrespondence>& correspondences,
    const RansacBackendParameters& params, RansacBackendReport& report,
    GlobalBackendOutcome& outcome) {
    report = RansacBackendReport();

    // All validation precedes any backend call; nothing is clamped or
    // truncated (SPEC §13).
    Status error;
    if (!check_points(source_points_mm, "RANSAC source", outcome, error)) {
        return error;
    }
    if (!check_points(target_points_mm, "RANSAC target", outcome, error)) {
        return error;
    }
    if (!valid_positive_scalar_with_square(params.max_correspondence_distance_mm)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: correspondence distance must be finite and > 0 "
                    "with a finite, > 0 square");
    }
    if (!std::isfinite(params.edge_length_similarity) ||
        !(params.edge_length_similarity > 0.0) ||
        !(params.edge_length_similarity <= 1.0)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: edge-length similarity must be in (0, 1]");
    }
    if (params.sample_size < 3 ||
        params.sample_size > static_cast<std::size_t>(INT_MAX)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: sample size must be in [3, INT_MAX]");
    }
    if (params.max_iterations < 1 ||
        params.max_iterations > static_cast<std::size_t>(INT_MAX)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: maximum iterations must be in [1, INT_MAX]");
    }
    if (!std::isfinite(params.confidence) || !(params.confidence > 0.0) ||
        !(params.confidence <= 1.0)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: confidence must be finite and in (0, 1]");
    }
    if (params.seed > static_cast<std::uint32_t>(INT_MAX)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: seed exceeds INT_MAX");
    }
    if (correspondences.size() < params.sample_size) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: fewer correspondences than the sample size");
    }
    if (correspondences.size() > static_cast<std::size_t>(INT_MAX)) {
        return fail(outcome, GlobalBackendOutcome::InvalidInput,
                    "RANSAC: correspondence count exceeds the backend index "
                    "range");
    }
    // Out-of-range indices crash the backend (observed), so this check is
    // mandatory.
    for (std::size_t k = 0; k < correspondences.size(); ++k) {
        if (correspondences[k].source_index >= source_points_mm.size() ||
            correspondences[k].target_index >= target_points_mm.size()) {
            return fail(outcome, GlobalBackendOutcome::InvalidInput,
                        "RANSAC: correspondence index out of range at "
                        "position " +
                            std::to_string(k));
        }
    }

    namespace reg = open3d::pipelines::registration;
    std::lock_guard<std::mutex> adapter_lock(adapter_rng_mutex());

    try {
        open3d::geometry::PointCloud source;
        open3d::geometry::PointCloud target;
        source.points_ = source_points_mm;
        target.points_ = target_points_mm;

        reg::CorrespondenceSet corres;
        corres.reserve(correspondences.size());
        for (const FeatureCorrespondence& c : correspondences) {
            corres.emplace_back(static_cast<int>(c.source_index),
                                static_cast<int>(c.target_index));
        }

        const reg::CorrespondenceCheckerBasedOnEdgeLength edge_checker(
            params.edge_length_similarity);
        const reg::CorrespondenceCheckerBasedOnDistance distance_checker(
            params.max_correspondence_distance_mm);
        const std::vector<std::reference_wrapper<const reg::CorrespondenceChecker>>
            checkers = {edge_checker, distance_checker};

        // Copy the global engine in a short scope, then release the Open3D
        // mutex: Seed() acquires it itself and the mutex is not recursive.
        std::mt19937 saved_engine;
        {
            std::lock_guard<std::mutex> lock(
                *open3d::utility::random::GetMutex());
            saved_engine = *open3d::utility::random::GetEngine();
        }
        // From here the engine is restored on every exit path.
        const EngineRestoreGuard restore_guard(saved_engine,
                                               report.rng_state_restored);
        open3d::utility::random::Seed(static_cast<int>(params.seed));

        const reg::RegistrationResult result =
            reg::RegistrationRANSACBasedOnCorrespondence(
                source, target, corres, params.max_correspondence_distance_mm,
                reg::TransformationEstimationPointToPoint(false),
                static_cast<int>(params.sample_size), checkers,
                reg::RANSACConvergenceCriteria(
                    static_cast<int>(params.max_iterations),
                    params.confidence));

        report.backend_ran = true;
        report.backend_transformation = result.transformation_;
        report.backend_fitness = result.fitness_;
        report.backend_inlier_rmse_mm = result.inlier_rmse_;
        report.backend_inlier_count = result.correspondence_set_.size();
        report.backend_distance_mm = params.max_correspondence_distance_mm;
        report.configured_max_threads = open3d::utility::EstimateMaxThreads();

        if (!report.backend_transformation.allFinite() ||
            !std::isfinite(report.backend_fitness) ||
            !std::isfinite(report.backend_inlier_rmse_mm)) {
            return fail(outcome, GlobalBackendOutcome::NonFinite,
                        "RANSAC: backend returned a non-finite result");
        }
        // The backend returns the identity with fitness 0 when no sample
        // passes the checkers; that must never be reported as Success.
        if (!(report.backend_fitness > 0.0) || report.backend_inlier_count == 0) {
            return fail(outcome, GlobalBackendOutcome::NoConsensus,
                        "RANSAC: no consensus (zero fitness or zero inliers)");
        }
    } catch (const std::exception& e) {
        return fail(outcome, GlobalBackendOutcome::BackendFailure,
                    std::string("RANSAC: backend exception: ") + e.what());
    } catch (...) {
        return fail(outcome, GlobalBackendOutcome::BackendFailure,
                    "RANSAC: unknown backend exception");
    }

    outcome = GlobalBackendOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad
