#ifndef SCAN_TO_CAD_DEVIATION_POINT_TO_MESH_DEVIATION_HPP
#define SCAN_TO_CAD_DEVIATION_POINT_TO_MESH_DEVIATION_HPP

// Unsigned point-to-CAD-mesh deviation (SPEC §2, §6.6, §9.1, §13).
//
// Every scan point is transformed with T_scan_to_cad (p_cad = R p + t, mm) and
// its distance to the nominal CAD triangle surface is computed. This is the
// unsigned Euclidean distance |d| to the closest point of the triangles, not
// a nearest-neighbour distance to sampled points. No sign, normal projection
// or tolerance decision is made here.
//
// Algorithm and precision
// -----------------------
//   1. Candidate selection: the Open3D RaycastingScene (Float32, adapters/)
//      selects a closest triangle for each transformed point.
//   2. Refinement: the closest point of that selected triangle to the point
//      is computed in double precision (cad/mesh_geometry), and
//      distance_mm = |p_cad - closest|.
//
// The refinement is exact in double precision *for the selected triangle*
// only. The overall result is not a globally exact nearest-surface distance:
// the Float32 stage can select a different triangle than the true nearest
// one when two or more triangles are nearly equidistant, and then the
// reported distance is the distance to a triangle that is not the nearest.
// No accuracy bound is claimed for that selection; measured behaviour is
// documented with the tests as an empirical observation.
//
// Consistency check
// -----------------
// The Float32 closest point of the backend is compared with the double
// closest point on the same triangle. A disagreement larger than
// backend_consistency_tolerance_mm() marks the record QueryFailed. This is a
// numerical safeguard; it is unrelated to manufacturing tolerances (SPEC §12).
//
// Point accounting (SPEC §11)
// ---------------------------
// Every input point yields exactly one record, in input order, with its input
// index. Records are never dropped or reordered. The counts satisfy
//     input_points = excluded_non_finite + query_failed + measured
// which is checked before returning; a violation is an internal error
// (DeviationOutcome::LedgerViolation) and no output is produced. ROI
// exclusion is a later disposition, owned by `inspection` (SPEC §11.2), and is
// not applied here: it would add a term to this identity.
//
// Failure
// -------
// Whole-call failures return an error Status and a typed outcome, leave the
// output unchanged and publish no records. Per-point failures are explicit
// validity states. A record that is not Valid carries no measurement, so its
// distance cannot be mistaken for a genuine zero deviation.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "adapters/mesh_distance_query.hpp"
#include "cad/mesh_geometry.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class DeviationValidity {
    Valid,
    // The scan point has a non-finite coordinate; it is not evaluated.
    NonFinitePoint,
    // The point is finite but no verified measurement exists: the transformed
    // point is not finite or not representable in Float32, the backend gave
    // no usable candidate, refinement failed, or the backend and refinement
    // disagree beyond the consistency tolerance.
    QueryFailed
};

enum class DeviationOutcome {
    Success,
    // Empty cloud or mesh, unbuilt index, index built from a different mesh
    // (different vertices or triangles), or a non-finite transform.
    InvalidInput,
    // The distance backend failed structurally (see MeshDistanceOutcome).
    BackendFailure,
    // The point-accounting identity does not hold (internal error).
    LedgerViolation
};

struct SurfaceMeasurement {
    Eigen::Vector3d point_cad_mm = Eigen::Vector3d::Zero();    // T * p_scan
    Eigen::Vector3d closest_cad_mm = Eigen::Vector3d::Zero();  // on `face`
    std::size_t face = 0;      // zero-based triangle index in the CAD mesh
    double distance_mm = 0.0;  // unsigned, finite, >= 0
    // Feature of `face` on which `closest_cad_mm` lies, as classified by
    // closest_point_on_triangle (cad/mesh_geometry.hpp). On a region boundary
    // either neighbouring label may be reported; the closest point is the
    // same.
    TriangleRegion region = TriangleRegion::Interior;
};

struct PointDeviation {
    std::size_t index = 0;  // zero-based index of the point in the scan
    DeviationValidity validity = DeviationValidity::NonFinitePoint;
    // Has a value if and only if validity == Valid.
    std::optional<SurfaceMeasurement> measurement;

    [[nodiscard]] bool is_valid() const {
        return validity == DeviationValidity::Valid;
    }
};

struct DeviationCounts {
    std::size_t input_points = 0;
    std::size_t excluded_non_finite = 0;
    std::size_t query_failed = 0;
    std::size_t measured = 0;
};

struct UnsignedDeviationResult {
    std::vector<PointDeviation> points;  // one per input point, input order
    DeviationCounts counts;
    // mesh_fingerprint() of the CAD mesh these records refer to (taken from
    // the distance index after it was verified against that mesh). Consumers
    // of the records compare it with their own mesh.
    std::uint64_t mesh_fingerprint = 0;
};

// Largest absolute vertex coordinate of the mesh (mm): the coordinate scale
// used by backend_consistency_tolerance_mm().
[[nodiscard]] double mesh_coordinate_scale_mm(const TriangleMesh& mesh);

// Scale-aware tolerance (mm) for the Float32-versus-double consistency check:
//     k * eps_f32 * max(mesh_scale_mm, max|p_cad|_inf)
// with eps_f32 = std::numeric_limits<float>::epsilon() and k = 16.
// Derivation: the backend rounds the mesh vertices and the query to Float32
// (each coordinate within eps_f32/2 of its magnitude, at most the scale s),
// and evaluates dot products and a division of vectors whose magnitudes are
// bounded by 2 s; k = 16 allows these roundings and a few multiply-add steps
// with a wide margin. It is an engineering allowance, not a proven bound.
// Because the comparison is against the same selected triangle, legitimate
// edge, vertex and near-tie cases do not affect it. A very thin sliver
// triangle can be rejected (conservatively) because the position of the
// projection along it is ill-conditioned in Float32.
// `mesh_scale_mm` is the largest absolute vertex coordinate of the CAD mesh.
[[nodiscard]] double backend_consistency_tolerance_mm(
    double mesh_scale_mm, const Eigen::Vector3d& p_cad_mm);

// Refines `candidate` on its own triangle in double precision and applies the
// consistency check. Error Status when the face index is out of range, the
// triangle is degenerate, the point is not finite, the backend point differs
// from the refined point by more than the tolerance, or the result is not
// finite. `out` is unchanged on error.
[[nodiscard]] Status refine_candidate(const TriangleMesh& cad_mesh_mm,
                                      const Eigen::Vector3d& p_cad_mm,
                                      const ClosestFaceCandidate& candidate,
                                      double mesh_scale_mm,
                                      SurfaceMeasurement& out);

// Computes the unsigned deviation of every point of `scan_mm` (original,
// full-resolution scan; no resampling) after applying T_scan_to_cad. `index`
// must have been built from `cad_mesh_mm`; a different mesh, even with the same
// triangle count, is rejected (InvalidInput). The caller must have established
// registration SUCCESS (SPEC §8.5) before calling; no verdict is derived
// here. On whole-call failure `out` is unchanged. The transform is checked
// for finiteness only; rigidity is the responsibility of RigidTransform's
// validating constructors.
[[nodiscard]] Status compute_unsigned_deviation(
    const PointCloud& scan_mm, const RigidTransform& T_scan_to_cad,
    const TriangleMesh& cad_mesh_mm, const MeshDistanceIndex& index,
    UnsignedDeviationResult& out, DeviationOutcome& outcome);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_DEVIATION_POINT_TO_MESH_DEVIATION_HPP
