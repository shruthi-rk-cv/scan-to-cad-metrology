#include "deviation/point_to_mesh_deviation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include "cad/mesh_geometry.hpp"

namespace scan_to_cad {

double mesh_coordinate_scale_mm(const TriangleMesh& mesh) {
    double s = 0.0;
    for (const Eigen::Vector3d& v : mesh.vertices_mm()) {
        s = std::max(s, v.cwiseAbs().maxCoeff());
    }
    return s;
}

double backend_consistency_tolerance_mm(double mesh_scale_mm,
                                        const Eigen::Vector3d& p_cad_mm) {
    // Floating-point safeguard: engineering allowance for Float32 backend
    // rounding (not a proven bound, not a manufacturing tolerance, SPEC §12);
    // derivation in include/deviation/point_to_mesh_deviation.hpp.
    constexpr double kFactor = 16.0;
    const double eps_f32 =
        static_cast<double>(std::numeric_limits<float>::epsilon());
    const double s = std::max(mesh_scale_mm, p_cad_mm.cwiseAbs().maxCoeff());
    return kFactor * eps_f32 * s;
}

Status refine_candidate(const TriangleMesh& cad_mesh_mm,
                        const Eigen::Vector3d& p_cad_mm,
                        const ClosestFaceCandidate& candidate,
                        double mesh_scale, SurfaceMeasurement& out) {
    if (candidate.face >= cad_mesh_mm.triangle_count()) {
        return Status::error("candidate face index is out of range");
    }
    if (!p_cad_mm.allFinite() || !candidate.closest_point_mm.allFinite() ||
        !std::isfinite(mesh_scale) || mesh_scale < 0.0) {
        return Status::error("refinement input is not finite");
    }
    Eigen::Vector3d closest;
    TriangleRegion region;
    const Status s = closest_point_on_triangle(cad_mesh_mm, candidate.face,
                                               p_cad_mm, closest, region);
    if (!s.is_ok()) {
        return s;
    }
    const double disagreement = (closest - candidate.closest_point_mm).norm();
    if (!std::isfinite(disagreement) ||
        disagreement > backend_consistency_tolerance_mm(mesh_scale, p_cad_mm)) {
        return Status::error(
            "backend closest point disagrees with the refined closest point");
    }
    const double distance = (p_cad_mm - closest).norm();
    if (!std::isfinite(distance)) {
        return Status::error("distance is not finite");
    }
    out.point_cad_mm = p_cad_mm;
    out.closest_cad_mm = closest;
    out.face = candidate.face;
    out.distance_mm = distance;
    out.region = region;
    return Status::ok();
}

Status compute_unsigned_deviation(const PointCloud& scan_mm,
                                  const RigidTransform& T_scan_to_cad,
                                  const TriangleMesh& cad_mesh_mm,
                                  const MeshDistanceIndex& index,
                                  UnsignedDeviationResult& out,
                                  DeviationOutcome& outcome) {
    const auto invalid = [&](const char* msg) {
        outcome = DeviationOutcome::InvalidInput;
        return Status::error(std::string("unsigned deviation: ") + msg);
    };
    if (scan_mm.size() == 0) {
        return invalid("scan point cloud is empty");
    }
    if (cad_mesh_mm.triangle_count() == 0) {
        return invalid("CAD mesh is empty");
    }
    if (!index.matches(cad_mesh_mm)) {
        return invalid("distance index is not built from this CAD mesh");
    }
    if (!T_scan_to_cad.homogeneous().allFinite()) {
        return invalid("transform is not finite");
    }

    const std::size_t n = scan_mm.size();
    UnsignedDeviationResult result;
    result.points.resize(n);

    // Transform (double) in input order; only finite results are queried.
    std::vector<Eigen::Vector3d> queries;
    std::vector<std::size_t> query_owner;
    queries.reserve(n);
    query_owner.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        result.points[i].index = i;
        if (!scan_mm.is_finite(i)) {
            result.points[i].validity = DeviationValidity::NonFinitePoint;
            continue;
        }
        const Eigen::Vector3d p_cad = T_scan_to_cad.apply(scan_mm.point_mm(i));
        result.points[i].validity = DeviationValidity::QueryFailed;
        if (p_cad.allFinite()) {
            queries.push_back(p_cad);
            query_owner.push_back(i);
        }
    }

    std::vector<std::optional<ClosestFaceCandidate>> candidates;
    MeshDistanceOutcome backend_outcome = MeshDistanceOutcome::Success;
    const Status qs = index.closest_faces(queries, candidates, backend_outcome);
    if (!qs.is_ok()) {
        outcome = backend_outcome == MeshDistanceOutcome::InvalidInput
                      ? DeviationOutcome::InvalidInput
                      : DeviationOutcome::BackendFailure;
        return Status::error("unsigned deviation: " + qs.message());
    }
    if (candidates.size() != queries.size()) {
        outcome = DeviationOutcome::BackendFailure;
        return Status::error(
            "unsigned deviation: backend returned an unexpected result count");
    }

    const double scale = mesh_coordinate_scale_mm(cad_mesh_mm);
    for (std::size_t k = 0; k < queries.size(); ++k) {
        PointDeviation& rec = result.points[query_owner[k]];
        if (!candidates[k].has_value()) {
            continue;  // stays QueryFailed
        }
        SurfaceMeasurement m;
        if (refine_candidate(cad_mesh_mm, queries[k], *candidates[k], scale, m)
                .is_ok()) {
            rec.validity = DeviationValidity::Valid;
            rec.measurement = m;
        }
    }

    DeviationCounts c;
    c.input_points = n;
    for (const PointDeviation& rec : result.points) {
        switch (rec.validity) {
            case DeviationValidity::NonFinitePoint: ++c.excluded_non_finite; break;
            case DeviationValidity::QueryFailed: ++c.query_failed; break;
            case DeviationValidity::Valid: ++c.measured; break;
        }
    }
    bool records_consistent = result.points.size() == n;
    for (std::size_t i = 0; i < result.points.size(); ++i) {
        records_consistent = records_consistent &&
                             result.points[i].index == i &&
                             result.points[i].measurement.has_value() ==
                                 result.points[i].is_valid();
    }
    if (!records_consistent ||
        c.input_points !=
            c.excluded_non_finite + c.query_failed + c.measured) {
        outcome = DeviationOutcome::LedgerViolation;
        return Status::error("unsigned deviation: point accounting violated");
    }
    result.counts = c;
    result.mesh_fingerprint = index.fingerprint();
    out = std::move(result);
    outcome = DeviationOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad
