#include "sim/scan_simulator.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "cad/mesh_geometry.hpp"
#include "cad/mesh_validation.hpp"
#include "core/rng.hpp"

namespace scan_to_cad {

namespace {

// Mathematical constants, not tunable parameters.
constexpr double kPi = 3.14159265358979323846;
// Floating-point safeguard: every non-negative integer below 2^53 is exactly
// representable as a double; used to bound the outlier-count arithmetic.
constexpr double kTwoPow53 = 9007199254740992.0;  // 2^53

bool transform_is_finite(const RigidTransform& T) {
    return T.rotation().allFinite() && T.translation_mm().allFinite();
}

// Validates the transform part of the configuration and derives the inverse
// (SPEC §10.1 step 3).
Status prepare_inverse(const SimulationConfig& config,
                       RigidTransform& T_cad_to_scan) {
    if (config.sample_count == 0) {
        return Status::error("sample count must be positive");
    }
    if (!transform_is_finite(config.T_scan_to_cad_true)) {
        return Status::error("T_scan_to_cad_true contains non-finite values");
    }
    RigidTransform inverse = config.T_scan_to_cad_true.inverse();
    if (!transform_is_finite(inverse)) {
        return Status::error(
            "T_cad_to_scan_true is not finite (overflow in the inverse)");
    }
    T_cad_to_scan = inverse;
    return Status::ok();
}

// Result of SPEC §10.1 steps 1 to 3, shared by both entry points.
struct IdealStages {
    SurfaceSamples samples;
    DefectedSurface defected;
    std::vector<Eigen::Vector3d> scan_points;  // scan frame, sample-indexed
};

// May throw std::bad_alloc or std::length_error; callers catch.
Status generate_ideal_stages(const TriangleMesh& mesh,
                             const SimulationConfig& config,
                             const RigidTransform& T_cad_to_scan,
                             IdealStages& stages) {
    // SPEC §10.1 step 1.
    SurfaceSamples samples;
    const Status ss =
        sample_surface(mesh, config.sample_count, config.seed, samples);
    if (!ss.is_ok()) {
        return ss;
    }

    // SPEC §10.1 step 2: defects in the CAD frame, before the rigid map.
    DefectedSurface defected;
    const Status ds = inject_defects(mesh, samples, config.defects, defected);
    if (!ds.is_ok()) {
        return ds;
    }

    // SPEC §10.1 step 3: p_scan = T_cad_to_scan_true * p_cad.
    std::vector<Eigen::Vector3d> scan_points;
    scan_points.reserve(defected.defected_cad_mm.size());
    for (std::size_t k = 0; k < defected.defected_cad_mm.size(); ++k) {
        const Eigen::Vector3d p_scan =
            T_cad_to_scan.apply(defected.defected_cad_mm[k]);
        if (!p_scan.allFinite()) {
            return Status::error("scan point " + std::to_string(k) +
                                 " is not finite");
        }
        scan_points.push_back(p_scan);
    }

    stages.samples = std::move(samples);
    stages.defected = std::move(defected);
    stages.scan_points = std::move(scan_points);
    return Status::ok();
}

// Builds the complete sample-indexed ground truth record. Moves the sample and
// defect arrays out of `stages`. May throw std::bad_alloc.
SimulationGroundTruth make_sample_truth(const SimulationConfig& config,
                                        const RigidTransform& T_cad_to_scan,
                                        IdealStages& stages) {
    SimulationGroundTruth truth;
    truth.seed = config.seed;
    truth.rng_engine_id = SeededRng::engine_id();
    truth.T_scan_to_cad_true = config.T_scan_to_cad_true;
    truth.T_cad_to_scan_true = T_cad_to_scan;
    truth.defects = config.defects;
    truth.nominal_cad = std::move(stages.samples);
    truth.defected = std::move(stages.defected);
    return truth;
}

// ---------------------------------------------------------------------------
// Imperfection validation
// ---------------------------------------------------------------------------

Status unit_direction(const Eigen::Vector3d& v, const char* name,
                      Eigen::Vector3d& unit) {
    if (!v.allFinite()) {
        return Status::error(std::string(name) + " must be finite");
    }
    const double n = v.stableNorm();
    if (!std::isfinite(n) || n == 0.0) {
        return Status::error(std::string(name) +
                             " must have a non-zero norm");
    }
    const Eigen::Vector3d u = v / n;
    if (!u.allFinite()) {
        return Status::error(std::string(name) +
                             " cannot be normalised to a finite vector");
    }
    unit = u;
    return Status::ok();
}

// Validated, normalised visibility parameters.
struct VisibilityPlan {
    VisibilityMode mode = VisibilityMode::DISABLED;
    Eigen::Vector3d d_hat = Eigen::Vector3d::Zero();  // VIEW_DIRECTION
    Eigen::Vector3d apex = Eigen::Vector3d::Zero();   // CONE
    Eigen::Vector3d a_hat = Eigen::Vector3d::Zero();  // CONE
    double half_angle_rad = 0.0;                      // CONE
    double grazing_tolerance = 0.0;
};

Status validate_imperfections(const ScannerImperfections& imp,
                              VisibilityPlan& plan) {
    if (!std::isfinite(imp.noise_sigma_mm) || imp.noise_sigma_mm < 0.0) {
        return Status::error(
            "noise sigma must be finite and non-negative");
    }
    if (!std::isfinite(imp.outlier_fraction) || imp.outlier_fraction < 0.0 ||
        imp.outlier_fraction >= 1.0) {
        return Status::error("outlier fraction must be finite and in [0, 1)");
    }

    VisibilityPlan p;
    const VisibilityConfig& vis = imp.visibility;
    switch (vis.mode) {
        case VisibilityMode::DISABLED:
            plan = p;
            return Status::ok();
        case VisibilityMode::VIEW_DIRECTION:
        case VisibilityMode::CONE:
            break;
        default:
            return Status::error("visibility mode is not a valid value");
    }
    p.mode = vis.mode;
    if (!std::isfinite(vis.grazing_tolerance) || vis.grazing_tolerance < 0.0 ||
        vis.grazing_tolerance >= 1.0) {
        return Status::error(
            "visibility grazing tolerance must be finite and in [0, 1)");
    }
    p.grazing_tolerance = vis.grazing_tolerance;

    if (vis.mode == VisibilityMode::VIEW_DIRECTION) {
        const Status s =
            unit_direction(vis.view_direction_scan, "view direction", p.d_hat);
        if (!s.is_ok()) {
            return s;
        }
    } else {
        if (!vis.cone_apex_mm.allFinite()) {
            return Status::error("cone apex must be finite");
        }
        const Status s =
            unit_direction(vis.cone_axis_scan, "cone axis", p.a_hat);
        if (!s.is_ok()) {
            return s;
        }
        if (!std::isfinite(vis.cone_half_angle_rad) ||
            !(vis.cone_half_angle_rad > 0.0) ||
            vis.cone_half_angle_rad > kPi) {
            return Status::error(
                "cone half-angle must be finite and in (0, pi]");
        }
        p.apex = vis.cone_apex_mm;
        p.half_angle_rad = vis.cone_half_angle_rad;
    }
    plan = p;
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Visibility
// ---------------------------------------------------------------------------

// Nominal outward unit normal of triangle `face`, rotated into the scan frame.
Status scan_frame_normal(const TriangleMesh& mesh, std::size_t face,
                         const Eigen::Matrix3d& R_cad_to_scan,
                         bool& has_normal, Eigen::Vector3d& n_scan) {
    std::optional<Eigen::Vector3d> n_cad;
    const Status s = triangle_unit_normal(mesh, face, n_cad);
    if (!s.is_ok()) {
        return s;
    }
    if (!n_cad.has_value()) {
        has_normal = false;
        return Status::ok();
    }
    const Eigen::Vector3d n = R_cad_to_scan * (*n_cad);
    if (!n.allFinite()) {
        return Status::error("scan-frame normal of triangle " +
                             std::to_string(face) + " is not finite");
    }
    has_normal = true;
    n_scan = n;
    return Status::ok();
}

// Marks each sample retained (1) or removed (0) on its scan-frame position.
Status evaluate_visibility(const TriangleMesh& mesh,
                           const VisibilityPlan& plan,
                           const Eigen::Matrix3d& R_cad_to_scan,
                           const IdealStages& stages,
                           std::vector<std::uint8_t>& visible,
                           std::size_t& visible_count) {
    const std::size_t n = stages.scan_points.size();
    if (stages.samples.face_index.size() != n) {
        return Status::error("sample arrays are inconsistent in size");
    }
    std::vector<std::uint8_t> flags(n, 1);
    std::size_t count = 0;
    for (std::size_t k = 0; k < n; ++k) {
        bool keep = true;
        if (plan.mode != VisibilityMode::DISABLED) {
            bool has_normal = false;
            Eigen::Vector3d normal = Eigen::Vector3d::Zero();
            const Status s =
                scan_frame_normal(mesh, stages.samples.face_index[k],
                                  R_cad_to_scan, has_normal, normal);
            if (!s.is_ok()) {
                return s;
            }
            if (!has_normal) {
                return Status::error("sample " + std::to_string(k) +
                                     " lies on a degenerate triangle with no "
                                     "normal; visibility is undefined");
            }
            if (plan.mode == VisibilityMode::VIEW_DIRECTION) {
                keep = normal.dot(plan.d_hat) < -plan.grazing_tolerance;
            } else {
                const Eigen::Vector3d w = stages.scan_points[k] - plan.apex;
                if (!w.allFinite()) {
                    return Status::error("apex-to-sample vector of sample " +
                                         std::to_string(k) +
                                         " is not finite");
                }
                const double wn = w.stableNorm();
                if (!std::isfinite(wn)) {
                    return Status::error("apex-to-sample distance of sample " +
                                         std::to_string(k) +
                                         " is not finite");
                }
                if (wn == 0.0) {
                    keep = false;  // coincides with the apex: undefined
                } else {
                    const Eigen::Vector3d w_hat = w / wn;
                    const double angle =
                        std::atan2(plan.a_hat.cross(w_hat).norm(),
                                   plan.a_hat.dot(w_hat));
                    if (!std::isfinite(angle)) {
                        return Status::error("cone angle of sample " +
                                             std::to_string(k) +
                                             " is not finite");
                    }
                    keep = angle <= plan.half_angle_rad &&
                           normal.dot(w_hat) < -plan.grazing_tolerance;
                }
            }
        }
        flags[k] = keep ? 1 : 0;
        if (keep) {
            ++count;
        }
    }
    visible = std::move(flags);
    visible_count = count;
    return Status::ok();
}

// Nominal-facing-area fraction of the mesh under the VIEW_DIRECTION predicate.
// Not occlusion-aware and not inspection coverage (SPEC §9.4).
Status nominal_facing_area_fraction(const TriangleMesh& mesh,
                                    const VisibilityPlan& plan,
                                    const Eigen::Matrix3d& R_cad_to_scan,
                                    double& fraction) {
    double facing = 0.0;
    double total = 0.0;
    for (std::size_t i = 0; i < mesh.triangle_count(); ++i) {
        double area = 0.0;
        const Status as = triangle_area_mm2(mesh, i, area);
        if (!as.is_ok()) {
            return as;
        }
        total += area;
        bool has_normal = false;
        Eigen::Vector3d normal = Eigen::Vector3d::Zero();
        const Status ns =
            scan_frame_normal(mesh, i, R_cad_to_scan, has_normal, normal);
        if (!ns.is_ok()) {
            return ns;
        }
        if (has_normal && normal.dot(plan.d_hat) < -plan.grazing_tolerance) {
            facing += area;
        }
        if (!std::isfinite(total) || !std::isfinite(facing)) {
            return Status::error("mesh area sum is not finite");
        }
    }
    if (!(total > 0.0)) {
        return Status::error("total mesh area must be positive");
    }
    const double f = facing / total;
    if (!std::isfinite(f)) {
        return Status::error("nominal facing-area fraction is not finite");
    }
    fraction = std::min(1.0, std::max(0.0, f));
    return Status::ok();
}

// ---------------------------------------------------------------------------
// Noise and outliers
// ---------------------------------------------------------------------------

// Adds per-axis Gaussian noise to the retained points. With sigma == 0 the
// coordinates are copied untouched and no random number is drawn.
Status apply_noise(const std::vector<Eigen::Vector3d>& pre, double sigma_mm,
                   std::uint64_t seed, std::vector<Eigen::Vector3d>& post,
                   std::vector<Eigen::Vector3d>& realized) {
    std::vector<Eigen::Vector3d> out = pre;
    std::vector<Eigen::Vector3d> diff(pre.size(), Eigen::Vector3d::Zero());
    if (sigma_mm > 0.0) {
        SeededRng rng(seed);
        for (std::size_t i = 0; i < pre.size(); ++i) {
            Eigen::Vector3d q = pre[i];
            for (int axis = 0; axis < 3; ++axis) {
                double value = 0.0;
                const Status s = rng.normal(pre[i][axis], sigma_mm, value);
                if (!s.is_ok()) {
                    return s;
                }
                q[axis] = value;
            }
            const Eigen::Vector3d d = q - pre[i];
            if (!q.allFinite() || !d.allFinite()) {
                return Status::error("noisy point " + std::to_string(i) +
                                     " or its noise vector is not finite");
            }
            out[i] = q;
            diff[i] = d;
        }
    }
    post = std::move(out);
    realized = std::move(diff);
    return Status::ok();
}

// n_out = round-half-up(f * n_in / (1 - f)), checked before any allocation.
Status outlier_count_for(double fraction, std::size_t n_in,
                         std::size_t& n_out) {
    if (fraction == 0.0) {
        n_out = 0;
        return Status::ok();
    }
    const double n_in_d = static_cast<double>(n_in);
    if (!(n_in_d < kTwoPow53)) {
        return Status::error("inlier count is too large for the outlier rule");
    }
    const double x = fraction * n_in_d / (1.0 - fraction);
    if (!std::isfinite(x)) {
        return Status::error("outlier count is not finite");
    }
    if (x >= kTwoPow53) {
        return Status::error("outlier count reaches 2^53");
    }
    const double fl = std::floor(x);
    const std::size_t count =
        static_cast<std::size_t>(fl) + (((x - fl) >= 0.5) ? 1u : 0u);

    const std::size_t limit =
        std::min(std::vector<Eigen::Vector3d>().max_size(),
                 std::vector<ScanPointTruth>().max_size());
    if (n_in > limit || count > limit - n_in) {
        return Status::error("outlier count cannot be stored");
    }
    n_out = count;
    return Status::ok();
}

// Draws `n_out` outliers uniformly in the tight box of the inlier points and
// appends them to `points`.
Status append_outliers(std::vector<Eigen::Vector3d>& points,
                       std::size_t n_out, std::uint64_t seed) {
    if (n_out == 0) {
        return Status::ok();
    }
    Eigen::Vector3d lo = points.front();
    Eigen::Vector3d hi = points.front();
    for (const Eigen::Vector3d& p : points) {
        lo = lo.cwiseMin(p);
        hi = hi.cwiseMax(p);
    }
    SeededRng rng(seed);
    std::vector<Eigen::Vector3d> outliers;
    outliers.reserve(n_out);
    for (std::size_t j = 0; j < n_out; ++j) {
        Eigen::Vector3d q = Eigen::Vector3d::Zero();
        for (int axis = 0; axis < 3; ++axis) {
            double value = 0.0;
            const Status s = rng.uniform(lo[axis], hi[axis], value);
            if (!s.is_ok()) {
                return s;
            }
            q[axis] = value;
        }
        if (!q.allFinite()) {
            return Status::error("outlier " + std::to_string(j) +
                                 " is not finite");
        }
        outliers.push_back(q);
    }
    points.reserve(points.size() + n_out);
    points.insert(points.end(), outliers.begin(), outliers.end());
    return Status::ok();
}

Status check_accounting(const ScannerSimulationGroundTruth& truth,
                        std::size_t scan_size) {
    const ScannerRealization& r = truth.realization;
    std::size_t visible_sum = 0;
    for (const std::uint8_t v : truth.visible_by_sample) {
        visible_sum += (v != 0) ? 1u : 0u;
    }
    if (r.sample_count != r.visible_count + r.removed_by_visibility ||
        scan_size != r.visible_count + r.outlier_count ||
        truth.scan_points.size() != scan_size ||
        truth.visible_by_sample.size() != r.sample_count ||
        visible_sum != r.visible_count) {
        return Status::error("internal scan accounting check failed");
    }
    return Status::ok();
}

}  // namespace

Status simulate_ideal_scan(const TriangleMesh& mesh,
                           const SimulationConfig& config,
                           PointCloud& scan_out,
                           SimulationGroundTruth& truth_out) {
    RigidTransform T_cad_to_scan;
    {
        const Status ps = prepare_inverse(config, T_cad_to_scan);
        if (!ps.is_ok()) {
            return ps;
        }
    }

    try {
        IdealStages stages;
        const Status gs =
            generate_ideal_stages(mesh, config, T_cad_to_scan, stages);
        if (!gs.is_ok()) {
            return gs;
        }

        PointCloud scan;
        const Status ps =
            PointCloud::from_points(std::move(stages.scan_points), scan);
        if (!ps.is_ok()) {
            return ps;
        }

        // Every allocation is made before any output changes.
        SimulationGroundTruth truth =
            make_sample_truth(config, T_cad_to_scan, stages);

        static_assert(std::is_nothrow_move_assignable<PointCloud>::value,
                      "commit must not throw");
        static_assert(
            std::is_nothrow_move_assignable<SimulationGroundTruth>::value,
            "commit must not throw");
        scan_out = std::move(scan);
        truth_out = std::move(truth);
        return Status::ok();
    } catch (const std::bad_alloc&) {
        return Status::error("out of memory while generating the scan");
    } catch (const std::length_error&) {
        return Status::error("allocation size exceeded while generating the scan");
    }
}

Status simulate_scan(const TriangleMesh& mesh, const SimulationConfig& config,
                     const ScannerImperfections& imperfections,
                     PointCloud& scan_out,
                     ScannerSimulationGroundTruth& truth_out) {
    RigidTransform T_cad_to_scan;
    {
        const Status ts = prepare_inverse(config, T_cad_to_scan);
        if (!ts.is_ok()) {
            return ts;
        }
    }
    VisibilityPlan plan;
    {
        const Status vs = validate_imperfections(imperfections, plan);
        if (!vs.is_ok()) {
            return vs;
        }
    }
    const Eigen::Matrix3d R_cad_to_scan = T_cad_to_scan.rotation();
    const bool visibility_enabled = plan.mode != VisibilityMode::DISABLED;

    try {
        // Visibility needs an outward-oriented mesh. With defects present,
        // inject_defects performs the same check, so it is not repeated.
        if (visibility_enabled && config.defects.empty()) {
            MeshValidationReport report;
            const Status vm = validate_mesh(mesh, report);
            if (!vm.is_ok()) {
                return vm;
            }
            if (!report.outward_oriented) {
                return Status::error(
                    "visibility requires an outward-oriented mesh");
            }
        }

        // SPEC §10.1 steps 1 to 3.
        IdealStages stages;
        {
            const Status gs =
                generate_ideal_stages(mesh, config, T_cad_to_scan, stages);
            if (!gs.is_ok()) {
                return gs;
            }
        }

        // Visibility on scan-frame positions and nominal normals.
        std::vector<std::uint8_t> visible;
        std::size_t visible_count = 0;
        {
            const Status es = evaluate_visibility(
                mesh, plan, R_cad_to_scan, stages, visible, visible_count);
            if (!es.is_ok()) {
                return es;
            }
        }
        if (visible_count == 0) {
            return Status::error(
                "visibility removed every sample; no point remains");
        }

        std::optional<double> facing_fraction;
        if (plan.mode == VisibilityMode::VIEW_DIRECTION) {
            double f = 0.0;
            const Status fs =
                nominal_facing_area_fraction(mesh, plan, R_cad_to_scan, f);
            if (!fs.is_ok()) {
                return fs;
            }
            facing_fraction = f;
        }

        // Retained samples, in sampling order.
        std::vector<Eigen::Vector3d> pre_noise;
        std::vector<std::size_t> source_index;
        pre_noise.reserve(visible_count);
        source_index.reserve(visible_count);
        for (std::size_t k = 0; k < visible.size(); ++k) {
            if (visible[k] != 0) {
                pre_noise.push_back(stages.scan_points[k]);
                source_index.push_back(k);
            }
        }

        // Noise.
        std::vector<Eigen::Vector3d> points;
        std::vector<Eigen::Vector3d> realized_noise;
        {
            const Status ns =
                apply_noise(pre_noise, imperfections.noise_sigma_mm,
                            imperfections.noise_seed, points, realized_noise);
            if (!ns.is_ok()) {
                return ns;
            }
        }

        // Outliers: the count is validated before any allocation for them.
        std::size_t outlier_count = 0;
        {
            const Status cs = outlier_count_for(imperfections.outlier_fraction,
                                                visible_count, outlier_count);
            if (!cs.is_ok()) {
                return cs;
            }
            const Status os = append_outliers(points, outlier_count,
                                              imperfections.outlier_seed);
            if (!os.is_ok()) {
                return os;
            }
        }

        // Scan-indexed records.
        std::vector<ScanPointTruth> scan_truth;
        scan_truth.reserve(points.size());
        for (std::size_t i = 0; i < visible_count; ++i) {
            ScanPointTruth t;
            t.role = ScanPointRole::INLIER;
            t.source_sample_index = source_index[i];
            t.realized_noise_mm = realized_noise[i];
            scan_truth.push_back(std::move(t));
        }
        for (std::size_t j = 0; j < outlier_count; ++j) {
            ScanPointTruth t;
            t.role = ScanPointRole::OUTLIER;
            scan_truth.push_back(std::move(t));
        }

        const std::size_t scan_size = points.size();
        PointCloud scan;
        {
            const Status cs = PointCloud::from_points(std::move(points), scan);
            if (!cs.is_ok()) {
                return cs;
            }
        }

        ScannerSimulationGroundTruth truth;
        truth.imperfections = imperfections;
        truth.visible_by_sample = std::move(visible);
        truth.scan_points = std::move(scan_truth);

        ScannerRealization& r = truth.realization;
        r.sample_count = config.sample_count;
        r.visible_count = visible_count;
        r.removed_by_visibility = config.sample_count - visible_count;
        r.outlier_count = outlier_count;
        r.visible_fraction_by_count = static_cast<double>(visible_count) /
                                      static_cast<double>(config.sample_count);
        r.nominal_facing_area_fraction = facing_fraction;
        r.requested_outlier_fraction = imperfections.outlier_fraction;
        r.realized_outlier_fraction =
            static_cast<double>(outlier_count) /
            static_cast<double>(visible_count + outlier_count);

        {
            const Status as = check_accounting(truth, scan_size);
            if (!as.is_ok()) {
                return as;
            }
        }
        if (!std::isfinite(r.visible_fraction_by_count) ||
            !std::isfinite(r.realized_outlier_fraction)) {
            return Status::error("realization fraction is not finite");
        }

        truth.sample_truth = make_sample_truth(config, T_cad_to_scan, stages);

        static_assert(std::is_nothrow_move_assignable<PointCloud>::value,
                      "commit must not throw");
        static_assert(
            std::is_nothrow_move_assignable<ScannerSimulationGroundTruth>::value,
            "commit must not throw");
        scan_out = std::move(scan);
        truth_out = std::move(truth);
        return Status::ok();
    } catch (const std::bad_alloc&) {
        return Status::error("out of memory while generating the scan");
    } catch (const std::length_error&) {
        return Status::error("allocation size exceeded while generating the scan");
    }
}

}  // namespace scan_to_cad
