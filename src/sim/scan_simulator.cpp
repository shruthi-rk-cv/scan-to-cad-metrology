#include "sim/scan_simulator.hpp"

#include <new>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "core/rng.hpp"

namespace scan_to_cad {

namespace {

bool transform_is_finite(const RigidTransform& T) {
    return T.rotation().allFinite() && T.translation_mm().allFinite();
}

}  // namespace

Status simulate_ideal_scan(const TriangleMesh& mesh,
                           const SimulationConfig& config,
                           PointCloud& scan_out,
                           SimulationGroundTruth& truth_out) {
    if (config.sample_count == 0) {
        return Status::error("sample count must be positive");
    }
    if (!transform_is_finite(config.T_scan_to_cad_true)) {
        return Status::error("T_scan_to_cad_true contains non-finite values");
    }
    const RigidTransform T_cad_to_scan = config.T_scan_to_cad_true.inverse();
    if (!transform_is_finite(T_cad_to_scan)) {
        return Status::error(
            "T_cad_to_scan_true is not finite (overflow in the inverse)");
    }

    try {
        // SPEC §10.1 step 1.
        SurfaceSamples samples;
        const Status ss =
            sample_surface(mesh, config.sample_count, config.seed, samples);
        if (!ss.is_ok()) {
            return ss;
        }

        // SPEC §10.1 step 2: defects in the CAD frame, before the rigid map.
        DefectedSurface defected;
        const Status ds =
            inject_defects(mesh, samples, config.defects, defected);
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

        PointCloud scan;
        const Status ps = PointCloud::from_points(std::move(scan_points), scan);
        if (!ps.is_ok()) {
            return ps;
        }

        // The only remaining allocation is made before any output changes.
        std::vector<DefectSpec> defects_copy = config.defects;

        // Commit only after every step has succeeded.
        scan_out = std::move(scan);
        truth_out.seed = config.seed;
        truth_out.rng_engine_id = SeededRng::engine_id();
        truth_out.T_scan_to_cad_true = config.T_scan_to_cad_true;
        truth_out.T_cad_to_scan_true = T_cad_to_scan;
        truth_out.nominal_cad = std::move(samples);
        truth_out.defected = std::move(defected);
        truth_out.defects = std::move(defects_copy);
        return Status::ok();
    } catch (const std::bad_alloc&) {
        return Status::error("out of memory while generating the scan");
    }
}

}  // namespace scan_to_cad
