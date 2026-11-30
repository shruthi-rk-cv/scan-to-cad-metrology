#ifndef SCAN_TO_CAD_DEVIATION_SIGNED_DEVIATION_HPP
#define SCAN_TO_CAD_DEVIATION_SIGNED_DEVIATION_HPP

// Signed point-to-mesh deviation and normal-projected deviation
// (SPEC §2, §7, §9.1). Millimetres, double precision.
//
// This module consumes the result of compute_unsigned_deviation() and does
// not change it. The magnitude of every signed value is the existing
// double-refined unsigned distance; only the sign is added.
//
// Deviation mode (SPEC §7)
// ------------------------
// select_deviation_mode() makes the one final signed-or-fallback decision:
//   1. preliminary topology validation, from MeshValidationReport
//      (`topology_prerequisites_met`: exactly one closed, manifold,
//      consistently outward-oriented, non-self-intersecting shell, no
//      zero-area triangle). With exactly one shell, nesting between shells is
//      inapplicable under the restricted solid model of SPEC §7 step 3;
//   2. numerical sign verification: up to eight deterministic reference
//      probes (see select_deviation_mode) must receive the expected side
//      from the production sign classification.
// The mode is Signed only if both hold; otherwise it is UnsignedFallback and
// `reasons` lists every failed check. The validation report's own
// `signed_distance_eligible` is never a final claim (see mesh_validation.hpp).
// The probes are a numerical sanity check, not an exhaustive verification of
// the sign convention and not a proof of global accuracy.
//
// Sign classification
// -------------------
// For a valid unsigned measurement with refined distance d, closest point c
// on the selected triangle and reference normal n (pseudonormal of the
// closest feature, cad/mesh_pseudonormals.hpp):
//   - d == 0 exactly: OnSurface, signed value 0 (a point exactly on a
//     triangle is on the surface whichever triangle was selected);
//   - d <= backend_consistency_tolerance_mm(): Ambiguous (WithinFloat32Band);
//   - n undefined: Ambiguous (ReferenceNormalUndefined);
//   - (p - c) . n non-finite or exactly zero: Ambiguous
//     (DotProductNotDetermined);
//   - otherwise Outside (+d) if the dot product is positive, Inside (-d) if
//     negative.
// The ambiguity band is the scale-aware Float32 allowance of SPEC §6.10
// reused as a conservative engineering policy. A point beyond the band is NOT
// guaranteed to have a correctly selected nearest feature or a correct sign:
// the Float32 backend selects a candidate triangle, the pseudonormal sign
// theorem assumes the true global closest point, and the refinement is exact
// only for the selected triangle. A nonzero distance within the band is never
// reported as zero; the unsigned measurement is kept.
//
// Normal-projected deviation
// --------------------------
// d_normal = (p - c) . n with the same selected feature's reference normal.
// It is an approximation, separate from the signed Euclidean distance: it
// equals the signed distance for a closest point in a triangle interior
// (p - c is parallel to the face normal) and is smaller in magnitude at
// edges and vertices. It is published only when the pseudonormal cache is
// built (orientation established) and the normal is defined; otherwise it is
// absent, never zero. It carries no sign-reliability flag: values whose
// distance lies within the ambiguity band must be treated as unreliable in
// sign by consumers.
//
// Accounting
// ----------
// One record per unsigned record, same order and index. With
//     input_points = no_unsigned_measurement + not_attempted + determined
//                    + ambiguous
//     unsigned_valid = not_attempted + determined + ambiguous
// In Signed mode every valid unsigned measurement is Determined or
// Ambiguous (not_attempted == 0); in UnsignedFallback mode it is
// NotAttempted (determined == ambiguous == 0). Whole-call failures leave the
// output unchanged. No tolerance or part-level decision is made here.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "adapters/mesh_distance_query.hpp"
#include "cad/mesh_pseudonormals.hpp"
#include "cad/mesh_validation.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/point_to_mesh_deviation.hpp"

namespace scan_to_cad {

enum class DeviationMode { Signed, UnsignedFallback };

struct DeviationModeDecision {
    DeviationMode mode = DeviationMode::UnsignedFallback;
    // Preliminary topology validation passed (validation evidence).
    bool topology_prerequisites_met = false;
    // Exactly one shell: nesting between shells is inapplicable.
    bool shell_nesting_inapplicable = false;
    // Final numerical sign verification: NotEvaluated when topology failed.
    CheckResult sign_verification = CheckResult::NotEvaluated;
    // Every failed check; empty if and only if mode == Signed.
    std::vector<std::string> reasons;
    // mesh_fingerprint() of the mesh the decision was made for.
    std::uint64_t mesh_fingerprint = 0;
};

// Decides the deviation mode. `pseudonormals` is the cache built from the
// same mesh and report (it may be unbuilt when the mesh is not outward
// oriented). `index` is the distance index of the mesh.
//
// Sign verification construction (deterministic): K = min(8, T) distinct
// triangles with indices floor(k * T / K), k = 0..K-1. For each triangle: c
// is its centroid, n its unit normal, r the minimum double-precision distance
// from c to every other triangle; r must be finite and positive. The probes
// c + (r/2) n and c - (r/2) n (the segments from c touch the surface only at
// c) are evaluated with compute_unsigned_deviation() and the same sign
// classification used for measurements, and must be Determined as Outside and
// Inside respectively. K and the factor 1/2 are construction conventions, not
// numerical tolerances.
//
// Errors (the call fails, decision unchanged): the report was not generated
// for `mesh` (fingerprint mismatch or missing), the index or the pseudonormal
// cache was not built from `mesh`.
// Ineligibility is not an error; it yields UnsignedFallback with reasons.
[[nodiscard]] Status select_deviation_mode(
    const MeshValidationReport& report, const TriangleMesh& mesh,
    const MeshDistanceIndex& index, const MeshPseudonormals& pseudonormals,
    DeviationModeDecision& out);

enum class SignState {
    NotAttempted,           // valid unsigned measurement, mode UnsignedFallback
    NoUnsignedMeasurement,  // the unsigned record is not Valid
    Determined,             // sign established (see header comment)
    Ambiguous               // valid unsigned measurement, sign not reliable
};

enum class SideOfSurface { Outside, Inside, OnSurface };

enum class SignAmbiguity {
    None,
    WithinFloat32Band,
    ReferenceNormalUndefined,
    DotProductNotDetermined
};

struct SignedMeasurement {
    double signed_distance_mm = 0.0;  // +outside, -inside, 0 on surface
    SideOfSurface side = SideOfSurface::OnSurface;
};

struct NormalProjectedDeviation {
    double value_mm = 0.0;  // (p - c) . n; approximate, not a distance
    NormalSource source = NormalSource::Face;
    Eigen::Vector3d reference_normal = Eigen::Vector3d::Zero();  // unit
};

struct PointSignedDeviation {
    std::size_t index = 0;  // same as the unsigned record
    SignState sign_state = SignState::NoUnsignedMeasurement;
    SignAmbiguity ambiguity = SignAmbiguity::None;  // None unless Ambiguous
    // Has a value if and only if sign_state == Determined.
    std::optional<SignedMeasurement> signed_measurement;
    // Present only for a valid unsigned measurement with a defined reference
    // normal and a built pseudonormal cache.
    std::optional<NormalProjectedDeviation> normal_projected;
};

struct SignCounts {
    std::size_t input_points = 0;
    std::size_t unsigned_valid = 0;
    std::size_t no_unsigned_measurement = 0;
    std::size_t not_attempted = 0;
    std::size_t determined = 0;
    std::size_t ambiguous = 0;
};

struct SignedDeviationResult {
    std::vector<PointSignedDeviation> points;  // parallel to the unsigned records
    SignCounts counts;
};

enum class SignedOutcome {
    Success,
    // Inputs refer to different geometry, a contradictory decision, an
    // unbuilt cache in Signed mode, or malformed unsigned records.
    InvalidInput,
    // The accounting identities do not hold (internal error).
    LedgerViolation
};

// Adds the sign state, signed measurement and normal-projected deviation to
// every record of `unsigned_result`. The unsigned result, mesh, decision and
// pseudonormal cache must all refer to the same mesh (mesh_fingerprint()); a
// mismatch, including a mesh with the same triangle count, is InvalidInput.
// `pseudonormals` may be unbuilt only in UnsignedFallback mode; normal-
// projected deviations are then absent. On failure `out` is unchanged.
[[nodiscard]] Status compute_signed_deviation(
    const UnsignedDeviationResult& unsigned_result, const TriangleMesh& mesh,
    const MeshPseudonormals& pseudonormals,
    const DeviationModeDecision& decision, SignedDeviationResult& out,
    SignedOutcome& outcome);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_DEVIATION_SIGNED_DEVIATION_HPP
