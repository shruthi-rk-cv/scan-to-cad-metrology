#include "sim/transform_sampling.hpp"

#include <cmath>
#include <string>

#include <Eigen/Core>

#include "core/rng.hpp"

namespace scan_to_cad {

namespace {

constexpr double kPi = 3.14159265358979323846;

Eigen::Matrix3d rotation_from_unit_quaternion(double w, double x, double y,
                                              double z) {
    Eigen::Matrix3d R;
    R << 1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w),
        2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w),
        2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y);
    return R;
}

}  // namespace

Status sample_rigid_transform(const TransformSamplingConfig& config,
                              SampledTransform& out) {
    if (!std::isfinite(config.theta_max_rad) || config.theta_max_rad < 0.0 ||
        config.theta_max_rad > kPi) {
        return Status::error("theta_max_rad must be finite and in [0, pi]");
    }
    if (!std::isfinite(config.t_max_mm) || config.t_max_mm < 0.0) {
        return Status::error("t_max_mm must be finite and non-negative");
    }
    if (config.max_rotation_attempts == 0) {
        return Status::error("max_rotation_attempts must be positive");
    }

    SeededRng rng(config.seed);
    Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    std::size_t attempts = 0;

    if (config.theta_max_rad > 0.0) {
        bool accepted = false;
        while (attempts < config.max_rotation_attempts) {
            ++attempts;
            double q[4] = {0.0, 0.0, 0.0, 0.0};
            for (double& c : q) {
                const Status s = rng.normal(0.0, 1.0, c);
                if (!s.is_ok()) {
                    return s;
                }
            }
            const double norm =
                std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
            if (!std::isfinite(norm) || norm == 0.0) {
                continue;
            }
            const double w = q[0] / norm;
            const double x = q[1] / norm;
            const double y = q[2] / norm;
            const double z = q[3] / norm;
            const double vec_norm = std::sqrt(x * x + y * y + z * z);
            const double theta = 2.0 * std::atan2(vec_norm, std::abs(w));
            if (!std::isfinite(theta) || theta > config.theta_max_rad) {
                continue;
            }
            R = rotation_from_unit_quaternion(w, x, y, z);
            accepted = true;
            break;
        }
        if (!accepted) {
            return Status::error("rotation sampling exhausted " +
                                 std::to_string(config.max_rotation_attempts) +
                                 " attempts without an admissible rotation");
        }
    }

    Eigen::Vector3d t = Eigen::Vector3d::Zero();
    if (config.t_max_mm > 0.0) {
        for (int i = 0; i < 3; ++i) {
            double v = 0.0;
            const Status s = rng.uniform(-config.t_max_mm, config.t_max_mm, v);
            if (!s.is_ok()) {
                return s;
            }
            t[i] = v + 0.0;  // normalises a negative zero
        }
    }

    RigidTransform T;
    const Status s = RigidTransform::from_rotation_translation(
        R, t, config.rotation_tolerance, T);
    if (!s.is_ok()) {
        return s;
    }
    out.T_scan_to_cad_true = T;
    out.rotation_attempts = attempts;
    return Status::ok();
}

}  // namespace scan_to_cad
