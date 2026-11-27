// Registration point-cloud preprocessing (SPEC §8.1 steps 1-3, §13, §14, §17).
// Contracts are documented in registration/preprocessing.hpp. This file has
// no Open3D dependency; backend access goes through the adapter header
// (SPEC §3.2) and no simulator data is used (SPEC §10.4).

#include "registration/preprocessing.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <exception>
#include <string>
#include <utility>

namespace scan_to_cad::registration {

namespace {

bool finite_positive(double v) { return std::isfinite(v) && v > 0.0; }

bool finite_positive_with_square(double v) {
    if (!finite_positive(v)) return false;
    const double sq = v * v;
    return std::isfinite(sq) && sq > 0.0;
}

bool max_nn_in_range(std::size_t v) {
    return v >= 3 && v <= static_cast<std::size_t>(INT_MAX);
}

// Maps an adapter outcome to a preprocessing outcome. An adapter InvalidInput
// after this module's own validation indicates a rejected configuration
// value; a voxel index range violation is a geometric-support failure.
PreprocessingOutcome map_adapter_outcome(FeatureBackendOutcome o) {
    switch (o) {
        case FeatureBackendOutcome::Success:
            return PreprocessingOutcome::Success;
        case FeatureBackendOutcome::InvalidInput:
            return PreprocessingOutcome::InvalidParameters;
        case FeatureBackendOutcome::NonFinite:
            return PreprocessingOutcome::NonFinite;
        case FeatureBackendOutcome::VoxelIndexRange:
            return PreprocessingOutcome::InsufficientGeometry;
        case FeatureBackendOutcome::BackendFailure:
            return PreprocessingOutcome::BackendFailure;
    }
    return PreprocessingOutcome::BackendFailure;
}

Status fail(PreprocessingDiagnostics& diagnostics, PreprocessingOutcome outcome,
            const std::string& message) {
    diagnostics.outcome = outcome;
    return Status::error("registration preprocessing: " + message);
}

bool lexicographic_less(const Eigen::Vector3d& a, const Eigen::Vector3d& b) {
    if (a.x() != b.x()) return a.x() < b.x();
    if (a.y() != b.y()) return a.y() < b.y();
    return a.z() < b.z();
}

// Scaled Euclidean norm helper: returns m = max |v_i| and the unit-scaled
// vector v / m (norm in [1, sqrt(3)]) so that neither overflow nor underflow
// affects direction computations. m == 0 for a zero vector.
double scale_by_max_abs(const Eigen::Vector3d& v, Eigen::Vector3d& scaled) {
    const double m = v.cwiseAbs().maxCoeff();
    if (m > 0.0) {
        scaled = v / m;
    } else {
        scaled = Eigen::Vector3d::Zero();
    }
    return m;
}

// Shared per-point checks (support and normal validity). Used by the
// registration preprocessing and by estimate_cloud_normals so both apply the
// identical criteria and messages. Nothing is repaired.
struct PointCheck {
    PreprocessingOutcome outcome = PreprocessingOutcome::Success;
    std::string message;
    std::optional<std::size_t> failure_index;
    std::size_t min_neighbor_count = 0;
    std::size_t max_neighbor_count = 0;
};

PointCheck point_fail(PreprocessingOutcome outcome, std::size_t index,
                      const std::string& message) {
    PointCheck c;
    c.outcome = outcome;
    c.failure_index = index;
    c.message = message + std::to_string(index);
    return c;
}

// Support criteria of SPEC §8.3 applied to one neighbourhood covariance
// (documented in preprocessing.hpp).
enum class SupportClass { Supported, NonFinite, TooFewNeighbours, Coincident, Collinear };

SupportClass classify_support(const NormalNeighborhood& s,
                              double rank_relative_tolerance,
                              double rank_absolute_tolerance,
                              double normal_radius) {
    if (!s.covariance_eigenvalues_mm2.allFinite()) return SupportClass::NonFinite;
    if (s.neighbor_count < 3) return SupportClass::TooFewNeighbours;
    const double sigma2 =
        std::sqrt(std::max(0.0, s.covariance_eigenvalues_mm2[1]));
    const double sigma3 =
        std::sqrt(std::max(0.0, s.covariance_eigenvalues_mm2[2]));
    if (sigma3 <= rank_absolute_tolerance * normal_radius) {
        return SupportClass::Coincident;
    }
    if (sigma2 <= rank_relative_tolerance * sigma3) return SupportClass::Collinear;
    return SupportClass::Supported;
}

// support must be non-empty.
PointCheck check_support(const std::vector<NormalNeighborhood>& support,
                         double rank_relative_tolerance,
                         double rank_absolute_tolerance, double normal_radius) {
    PointCheck result;
    result.min_neighbor_count = support[0].neighbor_count;
    result.max_neighbor_count = support[0].neighbor_count;
    for (const NormalNeighborhood& s : support) {
        result.min_neighbor_count =
            std::min(result.min_neighbor_count, s.neighbor_count);
        result.max_neighbor_count =
            std::max(result.max_neighbor_count, s.neighbor_count);
    }
    for (std::size_t i = 0; i < support.size(); ++i) {
        PointCheck bad;
        switch (classify_support(support[i], rank_relative_tolerance,
                                 rank_absolute_tolerance, normal_radius)) {
            case SupportClass::Supported:
                break;
            case SupportClass::NonFinite:
                bad = point_fail(PreprocessingOutcome::NonFinite, i,
                                 "non-finite neighbourhood eigenvalue at point ");
                break;
            case SupportClass::TooFewNeighbours:
                bad = point_fail(PreprocessingOutcome::InsufficientGeometry, i,
                                 "fewer than 3 neighbours at point ");
                break;
            case SupportClass::Coincident:
                bad = point_fail(PreprocessingOutcome::InsufficientGeometry, i,
                                 "coincident neighbourhood at point ");
                break;
            case SupportClass::Collinear:
                bad = point_fail(PreprocessingOutcome::InsufficientGeometry, i,
                                 "collinear neighbourhood at point ");
                break;
        }
        if (bad.outcome != PreprocessingOutcome::Success) {
            bad.min_neighbor_count = result.min_neighbor_count;
            bad.max_neighbor_count = result.max_neighbor_count;
            return bad;
        }
    }
    return result;
}

// Finite, non-zero, unit-norm check; normalises in place (scaled to avoid
// overflow and underflow). On failure `normals` is partially normalised and
// must be discarded by the caller.
PointCheck normalise_normals(std::vector<Eigen::Vector3d>& normals) {
    for (std::size_t i = 0; i < normals.size(); ++i) {
        Eigen::Vector3d scaled;
        if (!normals[i].allFinite()) {
            return point_fail(PreprocessingOutcome::InvalidNormals, i,
                              "non-finite normal at point ");
        }
        const double m = scale_by_max_abs(normals[i], scaled);
        if (!(m > 0.0)) {
            return point_fail(PreprocessingOutcome::InvalidNormals, i,
                              "zero-norm normal at point ");
        }
        const Eigen::Vector3d unit = scaled / scaled.norm();
        if (!unit.allFinite() ||
            std::abs(unit.norm() - 1.0) > kUnitNormTolerance) {
            return point_fail(PreprocessingOutcome::InvalidNormals, i,
                              "normal fails the unit-norm check at point ");
        }
        normals[i] = unit;
    }
    return PointCheck{};
}

Status run(const PointCloud& input_mm, const PreprocessingParameters& params,
           RegistrationCloud& out, PreprocessingDiagnostics& diagnostics) {
    diagnostics.input_point_count = input_mm.size();

    // 1. Parameters.
    if (!finite_positive_with_square(params.voxel_size_mm)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "voxel size must be finite and > 0 with a finite, > 0 square");
    }
    if (!finite_positive(params.normal_radius_factor) ||
        !finite_positive(params.fpfh_radius_factor)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "radius factors must be finite and > 0");
    }
    if (!max_nn_in_range(params.normal_max_nn) ||
        !max_nn_in_range(params.fpfh_max_nn)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "max_nn values must be in [3, INT_MAX]");
    }
    if ((params.normal_radius_override_mm &&
         !finite_positive(*params.normal_radius_override_mm)) ||
        (params.fpfh_radius_override_mm &&
         !finite_positive(*params.fpfh_radius_override_mm))) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "radius overrides must be finite and > 0");
    }
    if (params.min_downsampled_points < 3) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "min_downsampled_points must be at least 3");
    }
    if (params.max_unsupported_exclusion_fraction &&
        (!std::isfinite(*params.max_unsupported_exclusion_fraction) ||
         *params.max_unsupported_exclusion_fraction < 0.0 ||
         *params.max_unsupported_exclusion_fraction >= 1.0)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "max_unsupported_exclusion_fraction must be finite and in "
                    "[0, 1)");
    }
    if (!std::isfinite(params.rank_relative_tolerance) ||
        params.rank_relative_tolerance < 0.0 ||
        params.rank_relative_tolerance >= 1.0) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "rank_relative_tolerance must be finite and in [0, 1)");
    }
    if (!std::isfinite(params.rank_absolute_tolerance) ||
        params.rank_absolute_tolerance < 0.0) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "rank_absolute_tolerance must be finite and >= 0");
    }
    if (!std::isfinite(params.orientation_ambiguity_abs_cos) ||
        params.orientation_ambiguity_abs_cos < 0.0 ||
        params.orientation_ambiguity_abs_cos >= 1.0) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "orientation_ambiguity_abs_cos must be finite and in [0, 1)");
    }
    diagnostics.voxel_size_mm = params.voxel_size_mm;

    // Input.
    const std::size_t n_in = input_mm.size();
    if (n_in == 0) {
        return fail(diagnostics, PreprocessingOutcome::InvalidInput,
                    "input cloud is empty");
    }
    if (n_in > static_cast<std::size_t>(INT_MAX)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidInput,
                    "input cloud exceeds the backend index range");
    }
    std::vector<Eigen::Vector3d> points;
    points.reserve(n_in);
    for (std::size_t i = 0; i < n_in; ++i) {
        if (!input_mm.is_finite(i)) {
            return fail(diagnostics, PreprocessingOutcome::NonFinite,
                        "non-finite input coordinate at index " +
                            std::to_string(i));
        }
        points.push_back(input_mm.point_mm(i));
    }

    // 2. Radii.
    const double normal_radius =
        params.normal_radius_override_mm
            ? *params.normal_radius_override_mm
            : params.normal_radius_factor * params.voxel_size_mm;
    const double fpfh_radius =
        params.fpfh_radius_override_mm
            ? *params.fpfh_radius_override_mm
            : params.fpfh_radius_factor * params.voxel_size_mm;
    if (!finite_positive_with_square(normal_radius) ||
        !finite_positive_with_square(fpfh_radius)) {
        return fail(diagnostics, PreprocessingOutcome::InvalidParameters,
                    "resolved radii must be finite and > 0 with finite, > 0 "
                    "squares");
    }
    diagnostics.normal_radius_mm = normal_radius;
    diagnostics.fpfh_radius_mm = fpfh_radius;
    diagnostics.fpfh_radius_smaller_than_normal_radius =
        fpfh_radius < normal_radius;

    // 3. Voxel downsampling and deterministic ordering.
    FeatureBackendOutcome backend = FeatureBackendOutcome::BackendFailure;
    std::vector<Eigen::Vector3d> down;
    Status st = voxel_downsample(points, params.voxel_size_mm, down, backend);
    if (!st.is_ok()) {
        return fail(diagnostics, map_adapter_outcome(backend), st.message());
    }
    std::sort(down.begin(), down.end(), lexicographic_less);
    std::size_t n = down.size();  // becomes the working-cloud size after step 3b
    diagnostics.downsampled_point_count = n;
    if (n < params.min_downsampled_points) {
        return fail(diagnostics, PreprocessingOutcome::InsufficientGeometry,
                    "too few downsampled points");
    }

    // 3b. Optional registration-only exclusion of unsupported points
    //     (preprocessing.hpp, "Unsupported-point exclusion"). Each pass
    //     evaluates every point against the same retained cloud and removes
    //     all unsupported points simultaneously, so the result does not depend
    //     on evaluation order. Every non-terminal pass removes at least one
    //     point, so the loop is bounded by the downsampled count.
    diagnostics.retained_point_count = n;
    if (params.max_unsupported_exclusion_fraction) {
        const double cap = *params.max_unsupported_exclusion_fraction;
        const std::size_t original = n;
        const double rn = normal_radius;
        for (;;) {
            std::vector<Eigen::Vector3d> pass_normals;
            std::vector<NormalNeighborhood> pass_support;
            st = estimate_normals_with_support(
                down, rn, static_cast<int>(params.normal_max_nn), pass_normals,
                pass_support, backend);
            if (!st.is_ok()) {
                return fail(diagnostics, map_adapter_outcome(backend), st.message());
            }
            if (pass_support.size() != down.size()) {
                return fail(diagnostics, PreprocessingOutcome::BackendFailure,
                            "backend returned a wrong support count");
            }
            std::vector<bool> drop(down.size(), false);
            std::size_t n_drop = 0;
            for (std::size_t i = 0; i < pass_support.size(); ++i) {
                const SupportClass c = classify_support(
                    pass_support[i], params.rank_relative_tolerance,
                    params.rank_absolute_tolerance, rn);
                if (c == SupportClass::TooFewNeighbours ||
                    c == SupportClass::Coincident || c == SupportClass::Collinear) {
                    drop[i] = true;
                    ++n_drop;
                }
            }
            if (n_drop == 0) break;  // the strict check below verifies the rest
            const std::size_t excluded = diagnostics.excluded_unsupported_count + n_drop;
            diagnostics.excluded_unsupported_count = excluded;
            diagnostics.unsupported_exclusion_fraction =
                static_cast<double>(excluded) / static_cast<double>(original);
            ++diagnostics.exclusion_passes;
            diagnostics.retained_point_count = original - excluded;
            // Boundary: a fraction equal to the cap is permitted.
            if (diagnostics.unsupported_exclusion_fraction > cap) {
                return fail(diagnostics, PreprocessingOutcome::InsufficientGeometry,
                            "unsupported-point exclusion exceeds the configured cap");
            }
            if (diagnostics.retained_point_count < params.min_downsampled_points) {
                return fail(diagnostics, PreprocessingOutcome::InsufficientGeometry,
                            "too few points remain after unsupported-point exclusion");
            }
            std::vector<Eigen::Vector3d> kept;
            kept.reserve(diagnostics.retained_point_count);
            for (std::size_t i = 0; i < down.size(); ++i) {
                if (!drop[i]) kept.push_back(down[i]);
            }
            down = std::move(kept);  // order (lexicographic) is preserved
        }
    }
    n = down.size();

    // 4. Normals and neighbourhood support.
    std::vector<Eigen::Vector3d> normals;
    std::vector<NormalNeighborhood> support;
    st = estimate_normals_with_support(
        down, normal_radius, static_cast<int>(params.normal_max_nn), normals,
        support, backend);
    if (!st.is_ok()) {
        return fail(diagnostics, map_adapter_outcome(backend), st.message());
    }
    if (normals.size() != n || support.size() != n) {
        return fail(diagnostics, PreprocessingOutcome::BackendFailure,
                    "backend returned a wrong normal or support count");
    }
    const PointCheck support_check =
        check_support(support, params.rank_relative_tolerance,
                      params.rank_absolute_tolerance, normal_radius);
    diagnostics.min_neighbor_count = support_check.min_neighbor_count;
    diagnostics.max_neighbor_count = support_check.max_neighbor_count;
    if (support_check.outcome != PreprocessingOutcome::Success) {
        diagnostics.failure_point_index = support_check.failure_index;
        return fail(diagnostics, support_check.outcome, support_check.message);
    }

    // 5. Normal validation and normalisation.
    const PointCheck normal_check = normalise_normals(normals);
    if (normal_check.outcome != PreprocessingOutcome::Success) {
        diagnostics.failure_point_index = normal_check.failure_index;
        return fail(diagnostics, normal_check.outcome, normal_check.message);
    }

    // 6. Orientation away from the centroid; ambiguity is recorded only.
    Eigen::Vector3d centroid = Eigen::Vector3d::Zero();
    for (const Eigen::Vector3d& p : down) centroid += p;
    centroid /= static_cast<double>(n);
    if (!centroid.allFinite()) {
        return fail(diagnostics, PreprocessingOutcome::NonFinite,
                    "non-finite centroid");
    }
    diagnostics.orientation_centroid_mm = centroid;
    for (std::size_t i = 0; i < n; ++i) {
        const Eigen::Vector3d d = down[i] - centroid;
        if (!d.allFinite()) {
            diagnostics.failure_point_index = i;
            return fail(diagnostics, PreprocessingOutcome::NonFinite,
                        "non-finite offset from centroid at point " +
                            std::to_string(i));
        }
        Eigen::Vector3d u;
        const double m = scale_by_max_abs(d, u);
        if (!(m > 0.0)) {
            diagnostics.orientation_ambiguous_indices.push_back(i);
            continue;
        }
        const double signed_cos = normals[i].dot(u) / u.norm();
        const double abs_cos = std::abs(signed_cos);
        if (!std::isfinite(abs_cos)) {
            diagnostics.failure_point_index = i;
            return fail(diagnostics, PreprocessingOutcome::NonFinite,
                        "non-finite orientation cosine at point " +
                            std::to_string(i));
        }
        if (!diagnostics.min_abs_orientation_cos ||
            abs_cos < *diagnostics.min_abs_orientation_cos) {
            diagnostics.min_abs_orientation_cos = abs_cos;
        }
        if (abs_cos <= params.orientation_ambiguity_abs_cos) {
            diagnostics.orientation_ambiguous_indices.push_back(i);
            continue;  // backend sign retained
        }
        if (signed_cos < 0.0) normals[i] = -normals[i];
    }

    // 7. FPFH.
    Eigen::Matrix<double, kFpfhDimension, Eigen::Dynamic> fpfh;
    st = compute_fpfh(down, normals, fpfh_radius,
                      static_cast<int>(params.fpfh_max_nn), fpfh, backend);
    if (!st.is_ok()) {
        return fail(diagnostics, map_adapter_outcome(backend), st.message());
    }
    if (fpfh.rows() != kFpfhDimension ||
        static_cast<std::size_t>(fpfh.cols()) != n) {
        return fail(diagnostics, PreprocessingOutcome::InvalidDescriptors,
                    "descriptor dimension or count mismatch");
    }
    for (Eigen::Index c = 0; c < fpfh.cols(); ++c) {
        bool all_zero = true;
        for (Eigen::Index r = 0; r < fpfh.rows(); ++r) {
            const double v = fpfh(r, c);
            if (!std::isfinite(v) || v < 0.0) {
                diagnostics.failure_point_index = static_cast<std::size_t>(c);
                return fail(diagnostics, PreprocessingOutcome::InvalidDescriptors,
                            "non-finite or negative descriptor value at point " +
                                std::to_string(c));
            }
            if (v != 0.0) all_zero = false;
        }
        if (all_zero) {
            diagnostics.failure_point_index = static_cast<std::size_t>(c);
            return fail(diagnostics, PreprocessingOutcome::InvalidDescriptors,
                        "all-zero descriptor at point " + std::to_string(c));
        }
    }

    // Assemble the result; `out` is touched only here.
    RegistrationCloud result;
    st = PointCloud::from_points(std::move(down), result.points_mm);
    if (!st.is_ok()) {
        return fail(diagnostics, PreprocessingOutcome::BackendFailure,
                    st.message());
    }
    result.normals = std::move(normals);
    result.fpfh = std::move(fpfh);
    out = std::move(result);
    diagnostics.outcome = PreprocessingOutcome::Success;
    return Status::ok();
}

}  // namespace

Status prepare_registration_cloud(const PointCloud& input_mm,
                                  const PreprocessingParameters& params,
                                  RegistrationCloud& out,
                                  PreprocessingDiagnostics& diagnostics) {
    diagnostics = PreprocessingDiagnostics{};
    try {
        return run(input_mm, params, out, diagnostics);
    } catch (const std::exception& e) {
        return fail(diagnostics, PreprocessingOutcome::BackendFailure,
                    std::string("exception: ") + e.what());
    } catch (...) {
        return fail(diagnostics, PreprocessingOutcome::BackendFailure,
                    "unknown exception");
    }
}


namespace {

Status run_normals(const PointCloud& input_mm,
                   const NormalEstimationParameters& params,
                   std::vector<Eigen::Vector3d>& normals_out,
                   NormalEstimationDiagnostics& diagnostics) {
    diagnostics.input_point_count = input_mm.size();
    auto nfail = [&](PreprocessingOutcome o, const std::string& m) {
        diagnostics.outcome = o;
        return Status::error("cloud normal estimation: " + m);
    };

    if (!finite_positive_with_square(params.radius_mm)) {
        return nfail(PreprocessingOutcome::InvalidParameters,
                     "radius must be finite and > 0 with a finite, > 0 square");
    }
    if (!max_nn_in_range(params.max_nn)) {
        return nfail(PreprocessingOutcome::InvalidParameters,
                     "max_nn must be in [3, INT_MAX]");
    }
    if (!std::isfinite(params.rank_relative_tolerance) ||
        params.rank_relative_tolerance < 0.0 ||
        params.rank_relative_tolerance >= 1.0) {
        return nfail(PreprocessingOutcome::InvalidParameters,
                     "rank_relative_tolerance must be finite and in [0, 1)");
    }
    if (!std::isfinite(params.rank_absolute_tolerance) ||
        params.rank_absolute_tolerance < 0.0) {
        return nfail(PreprocessingOutcome::InvalidParameters,
                     "rank_absolute_tolerance must be finite and >= 0");
    }
    diagnostics.radius_mm = params.radius_mm;

    const std::size_t n = input_mm.size();
    if (n == 0) {
        return nfail(PreprocessingOutcome::InvalidInput, "input cloud is empty");
    }
    if (n > static_cast<std::size_t>(INT_MAX)) {
        return nfail(PreprocessingOutcome::InvalidInput,
                     "input cloud exceeds the backend index range");
    }
    std::vector<Eigen::Vector3d> points;
    points.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!input_mm.is_finite(i)) {
            return nfail(PreprocessingOutcome::NonFinite,
                         "non-finite input coordinate at index " +
                             std::to_string(i));
        }
        points.push_back(input_mm.point_mm(i));
    }

    FeatureBackendOutcome backend = FeatureBackendOutcome::BackendFailure;
    std::vector<Eigen::Vector3d> normals;
    std::vector<NormalNeighborhood> support;
    Status st = estimate_normals_with_support(
        points, params.radius_mm, static_cast<int>(params.max_nn), normals,
        support, backend);
    if (!st.is_ok()) {
        return nfail(map_adapter_outcome(backend), st.message());
    }
    if (normals.size() != n || support.size() != n) {
        return nfail(PreprocessingOutcome::BackendFailure,
                     "backend returned a wrong normal or support count");
    }
    const PointCheck support_check =
        check_support(support, params.rank_relative_tolerance,
                      params.rank_absolute_tolerance, params.radius_mm);
    diagnostics.min_neighbor_count = support_check.min_neighbor_count;
    diagnostics.max_neighbor_count = support_check.max_neighbor_count;
    if (support_check.outcome != PreprocessingOutcome::Success) {
        diagnostics.failure_point_index = support_check.failure_index;
        return nfail(support_check.outcome, support_check.message);
    }
    const PointCheck normal_check = normalise_normals(normals);
    if (normal_check.outcome != PreprocessingOutcome::Success) {
        diagnostics.failure_point_index = normal_check.failure_index;
        return nfail(normal_check.outcome, normal_check.message);
    }
    normals_out = std::move(normals);
    diagnostics.outcome = PreprocessingOutcome::Success;
    return Status::ok();
}

}  // namespace

Status estimate_cloud_normals(const PointCloud& input_mm,
                              const NormalEstimationParameters& params,
                              std::vector<Eigen::Vector3d>& normals_out,
                              NormalEstimationDiagnostics& diagnostics) {
    diagnostics = NormalEstimationDiagnostics{};
    try {
        return run_normals(input_mm, params, normals_out, diagnostics);
    } catch (const std::exception& e) {
        diagnostics.outcome = PreprocessingOutcome::BackendFailure;
        return Status::error(std::string("cloud normal estimation: exception: ") +
                             e.what());
    } catch (...) {
        diagnostics.outcome = PreprocessingOutcome::BackendFailure;
        return Status::error("cloud normal estimation: unknown exception");
    }
}

}  // namespace scan_to_cad::registration
