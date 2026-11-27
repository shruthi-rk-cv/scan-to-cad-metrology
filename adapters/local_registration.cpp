// Open3D-backed single ICP update (SPEC §6.10, §8.1 step 5, §8.4). This is the
// only translation unit of the local registration adapter that includes Open3D
// headers (SPEC §3.2). The contract is documented in
// adapters/local_registration.hpp.

#include "adapters/local_registration.hpp"

#include <climits>
#include <cmath>
#include <exception>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <open3d/geometry/PointCloud.h>
#include <open3d/pipelines/registration/Registration.h>
#include <open3d/pipelines/registration/RobustKernel.h>
#include <open3d/pipelines/registration/TransformationEstimation.h>
#include <open3d/utility/Parallel.h>

namespace scan_to_cad {

namespace {

Status fail(LocalBackendOutcome& outcome, LocalBackendOutcome value,
            const std::string& message) {
    outcome = value;
    return Status::error("local registration: " + message);
}

bool check_points(const std::vector<Eigen::Vector3d>& points,
                  const char* context, LocalBackendOutcome& outcome,
                  Status& error) {
    if (points.empty()) {
        error = fail(outcome, LocalBackendOutcome::InvalidInput,
                     std::string(context) + " point set is empty");
        return false;
    }
    if (points.size() > static_cast<std::size_t>(INT_MAX)) {
        error = fail(outcome, LocalBackendOutcome::InvalidInput,
                     std::string(context) +
                         " point set exceeds the backend index range");
        return false;
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!points[i].allFinite()) {
            error = fail(outcome, LocalBackendOutcome::NonFinite,
                         std::string(context) +
                             " has a non-finite coordinate at index " +
                             std::to_string(i));
            return false;
        }
    }
    return true;
}

}  // namespace

int configured_backend_max_threads() { return open3d::utility::EstimateMaxThreads(); }

Status run_icp_single_step(
    const std::vector<Eigen::Vector3d>& source_in_target_frame_mm,
    const std::vector<Eigen::Vector3d>& target_mm,
    const std::vector<Eigen::Vector3d>& target_normals,
    LocalEstimationKind kind, double max_correspondence_distance_mm,
    Eigen::Matrix4d& delta_out, LocalStepReport& report,
    LocalBackendOutcome& outcome) {
    report = LocalStepReport{};
    outcome = LocalBackendOutcome::InvalidInput;

    Status error;
    if (!check_points(source_in_target_frame_mm, "source", outcome, error)) {
        return error;
    }
    if (!check_points(target_mm, "target", outcome, error)) return error;

    const double d = max_correspondence_distance_mm;
    if (!std::isfinite(d) || !(d > 0.0) || !std::isfinite(d * d) ||
        !(d * d > 0.0)) {
        return fail(outcome, LocalBackendOutcome::InvalidInput,
                    "maximum correspondence distance must be finite and > 0 "
                    "with a finite, > 0 square");
    }

    if (kind == LocalEstimationKind::PointToPoint) {
        if (!target_normals.empty()) {
            return fail(outcome, LocalBackendOutcome::InvalidInput,
                        "target normals are not accepted for point-to-point");
        }
    } else {
        if (target_normals.size() != target_mm.size()) {
            return fail(outcome, LocalBackendOutcome::InvalidInput,
                        "point-to-plane requires one normal per target point");
        }
        for (std::size_t i = 0; i < target_normals.size(); ++i) {
            if (!target_normals[i].allFinite()) {
                return fail(outcome, LocalBackendOutcome::NonFinite,
                            "non-finite target normal at index " +
                                std::to_string(i));
            }
        }
    }

    namespace reg = open3d::pipelines::registration;
    try {
        open3d::geometry::PointCloud source;
        open3d::geometry::PointCloud target;
        source.points_ = source_in_target_frame_mm;
        target.points_ = target_mm;
        if (kind == LocalEstimationKind::PointToPlane) {
            target.normals_ = target_normals;
        }

        // One update, identity initialization, relative criteria disabled.
        const reg::ICPConvergenceCriteria criteria(0.0, 0.0, 1);
        reg::RegistrationResult result;
        if (kind == LocalEstimationKind::PointToPoint) {
            result = reg::RegistrationICP(
                source, target, d, Eigen::Matrix4d::Identity(),
                reg::TransformationEstimationPointToPoint(false), criteria);
        } else {
            result = reg::RegistrationICP(
                source, target, d, Eigen::Matrix4d::Identity(),
                reg::TransformationEstimationPointToPlane(), criteria);
        }

        report.backend_ran = true;
        report.backend_correspondence_count = result.correspondence_set_.size();
        report.backend_fitness = result.fitness_;
        report.backend_inlier_rmse_mm = result.inlier_rmse_;
        report.configured_max_threads = open3d::utility::EstimateMaxThreads();

        const Eigen::Matrix4d delta = result.transformation_;
        if (!delta.allFinite() || !std::isfinite(report.backend_fitness) ||
            !std::isfinite(report.backend_inlier_rmse_mm)) {
            return fail(outcome, LocalBackendOutcome::NonFinite,
                        "backend returned a non-finite result");
        }
        delta_out = delta;
    } catch (const std::exception& e) {
        return fail(outcome, LocalBackendOutcome::BackendFailure,
                    std::string("backend exception: ") + e.what());
    } catch (...) {
        return fail(outcome, LocalBackendOutcome::BackendFailure,
                    "unknown backend exception");
    }

    outcome = LocalBackendOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad
