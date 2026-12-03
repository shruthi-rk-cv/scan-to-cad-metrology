#include "deviation/signed_deviation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include "cad/mesh_geometry.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"

namespace scan_to_cad {

namespace {

struct SignClassification {
    SignState state = SignState::Ambiguous;
    SignAmbiguity ambiguity = SignAmbiguity::None;
    std::optional<SignedMeasurement> measurement;
};

// Sign of a valid unsigned measurement (see the header comment). `scale` is
// mesh_coordinate_scale_mm(mesh). `pn` may be unbuilt, which is Ambiguous.
SignClassification classify_sign(const SurfaceMeasurement& m, double scale,
                                 const TriangleMesh& mesh,
                                 const MeshPseudonormals& pn) {
    SignClassification r;
    if (m.distance_mm == 0.0) {
        r.state = SignState::Determined;
        r.measurement = SignedMeasurement{0.0, SideOfSurface::OnSurface};
        return r;
    }
    const double band = backend_consistency_tolerance_mm(scale, m.point_cad_mm);
    if (!(m.distance_mm > band)) {  // also true for a non-finite band
        r.ambiguity = SignAmbiguity::WithinFloat32Band;
        return r;
    }
    Eigen::Vector3d n;
    NormalSource source;
    if (!pn.normal_for(mesh, m.face, m.region, n, source).is_ok()) {
        r.ambiguity = SignAmbiguity::ReferenceNormalUndefined;
        return r;
    }
    const double dot = (m.point_cad_mm - m.closest_cad_mm).dot(n);
    if (!std::isfinite(dot) || dot == 0.0) {
        r.ambiguity = SignAmbiguity::DotProductNotDetermined;
        return r;
    }
    r.state = SignState::Determined;
    if (dot > 0.0) {
        r.measurement = SignedMeasurement{m.distance_mm, SideOfSurface::Outside};
    } else {
        r.measurement = SignedMeasurement{-m.distance_mm, SideOfSurface::Inside};
    }
    return r;
}

std::optional<NormalProjectedDeviation> normal_projected(
    const SurfaceMeasurement& m, const TriangleMesh& mesh,
    const MeshPseudonormals& pn) {
    Eigen::Vector3d n;
    NormalSource source;
    if (!pn.normal_for(mesh, m.face, m.region, n, source).is_ok()) {
        return std::nullopt;
    }
    const double v = (m.point_cad_mm - m.closest_cad_mm).dot(n);
    if (!std::isfinite(v)) {
        return std::nullopt;
    }
    return NormalProjectedDeviation{v, source, n};
}

// Numerical sign verification (SPEC §7 step 4). Returns true on success;
// otherwise `failure` describes the first failed probe.
bool verify_sign_convention(const TriangleMesh& mesh,
                            const MeshDistanceIndex& index,
                            const MeshPseudonormals& pn, std::string& failure) {
    const std::size_t T = mesh.triangle_count();
    const std::size_t K = std::min<std::size_t>(8, T);
    if (K == 0) {
        failure = "mesh has no triangles";
        return false;
    }
    std::vector<Eigen::Vector3d> probes;  // out_0, in_0, out_1, in_1, ...
    for (std::size_t k = 0; k < K; ++k) {
        const std::size_t id = k * T / K;
        const TriangleMesh::Triangle& t = mesh.triangle(id);
        std::optional<Eigen::Vector3d> n;
        if (!triangle_unit_normal(mesh, id, n).is_ok() || !n.has_value()) {
            failure = "verification triangle " + std::to_string(id) +
                      " has no unit normal";
            return false;
        }
        const Eigen::Vector3d c = (mesh.vertex_mm(static_cast<std::size_t>(t[0])) +
                                   mesh.vertex_mm(static_cast<std::size_t>(t[1])) +
                                   mesh.vertex_mm(static_cast<std::size_t>(t[2]))) /
                                  3.0;
        double r = std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j < T; ++j) {
            if (j == id) {
                continue;
            }
            Eigen::Vector3d q;
            TriangleRegion region;
            if (!closest_point_on_triangle(mesh, j, c, q, region).is_ok()) {
                failure = "clearance of verification triangle " +
                          std::to_string(id) + " could not be computed";
                return false;
            }
            r = std::min(r, (c - q).norm());
        }
        if (!std::isfinite(r) || !(r > 0.0)) {
            failure = "clearance of verification triangle " +
                      std::to_string(id) + " is not finite and positive";
            return false;
        }
        // Geometric parameter of the sign verification: the probe offset is half
        // the distance r from the triangle centroid to the nearest other
        // triangle, so the probe is not closer to any other face than to this one.
        const double h = 0.5 * r;
        const Eigen::Vector3d p_out = c + h * (*n);
        const Eigen::Vector3d p_in = c - h * (*n);
        if (!p_out.allFinite() || !p_in.allFinite()) {
            failure = "verification probe is not finite";
            return false;
        }
        probes.push_back(p_out);
        probes.push_back(p_in);
    }

    PointCloud cloud;
    if (!PointCloud::from_points(probes, cloud).is_ok()) {
        failure = "verification probes could not be assembled";
        return false;
    }
    UnsignedDeviationResult res;
    DeviationOutcome o = DeviationOutcome::InvalidInput;
    const Status us =
        compute_unsigned_deviation(cloud, RigidTransform(), mesh, index, res, o);
    if (!us.is_ok()) {
        failure = "verification probes could not be measured: " + us.message();
        return false;
    }
    const double scale = mesh_coordinate_scale_mm(mesh);
    for (std::size_t i = 0; i < res.points.size(); ++i) {
        const bool expect_outside = (i % 2 == 0);
        const std::string label = std::string(expect_outside ? "outside" : "inside") +
                                  " probe " + std::to_string(i / 2);
        if (!res.points[i].is_valid()) {
            failure = label + " has no valid unsigned measurement";
            return false;
        }
        const SignClassification c =
            classify_sign(*res.points[i].measurement, scale, mesh, pn);
        if (c.state != SignState::Determined) {
            failure = label + " sign is ambiguous";
            return false;
        }
        const SideOfSurface want =
            expect_outside ? SideOfSurface::Outside : SideOfSurface::Inside;
        if (c.measurement->side != want) {
            failure = label + " received the wrong side";
            return false;
        }
    }
    return true;
}

}  // namespace

Status select_deviation_mode(const MeshValidationReport& report,
                             const TriangleMesh& mesh,
                             const MeshDistanceIndex& index,
                             const MeshPseudonormals& pseudonormals,
                             DeviationModeDecision& out) {
    const std::uint64_t fp = mesh_fingerprint(mesh);
    if (report.mesh_fingerprint != fp) {
        return Status::error(
            "deviation mode: validation report was not generated for this mesh");
    }
    if (!index.matches(mesh)) {
        return Status::error(
            "deviation mode: distance index is not built from this mesh");
    }
    if (pseudonormals.is_built() && !pseudonormals.matches(mesh)) {
        return Status::error(
            "deviation mode: pseudonormal cache is not built from this mesh");
    }

    DeviationModeDecision d;
    d.mesh_fingerprint = fp;
    d.topology_prerequisites_met = report.topology_prerequisites_met;
    d.shell_nesting_inapplicable = report.component_count == 1;

    if (report.component_count != 1) {
        d.reasons.push_back(
            "mesh is not a single closed shell (disconnected or nested shells "
            "are not eligible)");
    }
    if (!report.watertight) {
        d.reasons.push_back("mesh is not established as watertight");
    }
    if (report.vertex_manifold != CheckResult::Pass) {
        d.reasons.push_back("vertex manifoldness is not established");
    }
    if (report.self_intersection != CheckResult::Pass) {
        d.reasons.push_back("absence of self-intersection is not established");
    }
    if (!report.orientation_consistent) {
        d.reasons.push_back("triangle orientation is not consistent");
    }
    if (!report.outward_oriented) {
        d.reasons.push_back("outward orientation is not established");
    }
    if (report.zero_area_triangle_count > 0) {
        d.reasons.push_back("mesh contains zero-area triangles");
    }
    if (!report.topology_prerequisites_met && d.reasons.empty()) {
        d.reasons.push_back("topology prerequisites are not met");
    }

    if (report.topology_prerequisites_met) {
        if (!pseudonormals.is_built()) {
            d.reasons.push_back("reference normals are unavailable");
        } else {
            std::string failure;
            if (verify_sign_convention(mesh, index, pseudonormals, failure)) {
                d.sign_verification = CheckResult::Pass;
            } else {
                d.sign_verification = CheckResult::Fail;
                d.reasons.push_back("sign verification failed: " + failure);
            }
        }
    }

    d.mode = d.reasons.empty() ? DeviationMode::Signed
                               : DeviationMode::UnsignedFallback;
    out = std::move(d);
    return Status::ok();
}

Status compute_signed_deviation(const UnsignedDeviationResult& unsigned_result,
                                const TriangleMesh& mesh,
                                const MeshPseudonormals& pseudonormals,
                                const DeviationModeDecision& decision,
                                SignedDeviationResult& out,
                                SignedOutcome& outcome) {
    const auto invalid = [&](const char* msg) {
        outcome = SignedOutcome::InvalidInput;
        return Status::error(std::string("signed deviation: ") + msg);
    };
    const std::size_t n = unsigned_result.points.size();
    if (n == 0 || unsigned_result.counts.input_points != n) {
        return invalid("unsigned result is empty or inconsistent");
    }
    const std::uint64_t fp = mesh_fingerprint(mesh);
    if (unsigned_result.mesh_fingerprint != fp) {
        return invalid("unsigned result refers to a different mesh");
    }
    if (decision.mesh_fingerprint != fp) {
        return invalid("mode decision refers to a different mesh");
    }
    if (pseudonormals.is_built() && !pseudonormals.matches(mesh)) {
        return invalid("pseudonormal cache refers to a different mesh");
    }
    const bool signed_mode = decision.mode == DeviationMode::Signed;
    if (signed_mode) {
        if (!decision.topology_prerequisites_met ||
            decision.sign_verification != CheckResult::Pass ||
            !decision.reasons.empty()) {
            return invalid("Signed mode decision is contradictory");
        }
        if (!pseudonormals.is_built()) {
            return invalid("Signed mode requires the pseudonormal cache");
        }
    } else if (decision.reasons.empty() ||
               decision.sign_verification == CheckResult::Pass) {
        return invalid("UnsignedFallback decision is contradictory");
    }

    const double scale = mesh_coordinate_scale_mm(mesh);
    SignedDeviationResult result;
    result.points.resize(n);
    SignCounts c;
    c.input_points = n;
    std::size_t valid_records = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const PointDeviation& u = unsigned_result.points[i];
        if (u.index != i || u.measurement.has_value() != u.is_valid()) {
            return invalid("unsigned records are malformed");
        }
        PointSignedDeviation& r = result.points[i];
        r.index = i;
        if (!u.is_valid()) {
            r.sign_state = SignState::NoUnsignedMeasurement;
            ++c.no_unsigned_measurement;
            continue;
        }
        ++valid_records;
        const SurfaceMeasurement& m = *u.measurement;
        if (pseudonormals.is_built()) {
            r.normal_projected = normal_projected(m, mesh, pseudonormals);
        }
        if (!signed_mode) {
            r.sign_state = SignState::NotAttempted;
            ++c.not_attempted;
            continue;
        }
        const SignClassification s = classify_sign(m, scale, mesh, pseudonormals);
        r.sign_state = s.state;
        r.ambiguity = s.ambiguity;
        r.signed_measurement = s.measurement;
        if (s.state == SignState::Determined) {
            ++c.determined;
        } else {
            ++c.ambiguous;
        }
    }
    c.unsigned_valid = valid_records;

    bool ok = c.unsigned_valid == unsigned_result.counts.measured &&
              c.input_points == c.no_unsigned_measurement + c.not_attempted +
                                    c.determined + c.ambiguous &&
              c.unsigned_valid == c.not_attempted + c.determined + c.ambiguous &&
              (signed_mode ? c.not_attempted == 0
                           : (c.determined == 0 && c.ambiguous == 0));
    for (const PointSignedDeviation& r : result.points) {
        ok = ok && (r.signed_measurement.has_value() ==
                    (r.sign_state == SignState::Determined)) &&
             ((r.sign_state == SignState::Ambiguous) ==
              (r.ambiguity != SignAmbiguity::None));
    }
    if (!ok) {
        outcome = SignedOutcome::LedgerViolation;
        return Status::error("signed deviation: sign-state accounting violated");
    }
    result.counts = c;
    out = std::move(result);
    outcome = SignedOutcome::Success;
    return Status::ok();
}

}  // namespace scan_to_cad
