#ifndef SCAN_TO_CAD_CAD_MESH_VALIDATION_HPP
#define SCAN_TO_CAD_CAD_MESH_VALIDATION_HPP

// CAD mesh validation and diagnostics (SPEC §4.1, §7, §17).
//
// Validation reports; it never repairs, removes or reorders anything.
// Quantities are in mm, mm^2 and mm^3.
//
// Edge accounting uses undirected edges between distinct vertex indices of
// triangles that have no repeated vertex index. A triangle with a repeated
// index is counted as degenerate and takes no part in edge accounting or
// shells, so its neighbours show boundary edges. Triangles that are
// degenerate only through an exactly zero cross product keep their edges.
//
// Checks delegated to Open3D through adapters/mesh_topology.hpp: vertex
// manifoldness and self-intersection. They are skipped and reported as
// NotEvaluated when the mesh contains any degenerate triangle, and also when
// they cannot be run; watertightness, outward orientation and
// topology_prerequisites_met are then false. Open3D's self-intersection test is quadratic in the triangle
// count.
//
// Shell nesting and the numerical sign verification (SPEC §7 steps 2 and 4)
// are not evaluated by this function; they are always NotEvaluated, so
// `signed_distance_eligible` here is never true. It is validation-stage
// evidence only. The final signed-or-fallback decision is made by
// select_deviation_mode() (deviation/signed_deviation.hpp), which uses
// `topology_prerequisites_met` and runs the numerical sign verification.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "cad/mesh_geometry.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class CheckResult { Pass, Fail, NotEvaluated };

// One edge-connected face component.
struct ShellInfo {
    std::size_t triangle_count = 0;
    // Every edge of the shell bounds exactly two of its triangles.
    bool closed = false;
    // About the origin; meaningful as a volume only for a closed,
    // consistently wound shell.
    double signed_volume_mm3 = 0.0;
};

struct MeshValidationReport {
    std::size_t vertex_count = 0;
    std::size_t triangle_count = 0;
    // mesh_fingerprint() (cad/triangle_mesh.hpp) of the mesh this report was
    // generated for; 0 in a report that was not produced by validate_mesh.
    // Provenance only: consumers of the evidence compare it with their mesh.
    std::uint64_t mesh_fingerprint = 0;

    // Triangles with a repeated vertex index or an exactly zero cross
    // product (includes the repeated-index triangles counted below).
    std::size_t zero_area_triangle_count = 0;
    std::size_t repeated_index_triangle_count = 0;

    std::size_t boundary_edge_count = 0;      // edges with one triangle
    std::size_t non_manifold_edge_count = 0;  // edges with more than two
    // Two-triangle edges traversed in the same direction by both triangles.
    std::size_t inconsistent_edge_count = 0;

    CheckResult vertex_manifold = CheckResult::NotEvaluated;
    CheckResult self_intersection = CheckResult::NotEvaluated;  // Pass: none
    CheckResult shell_nesting = CheckResult::NotEvaluated;
    CheckResult sign_verification = CheckResult::NotEvaluated;

    // No boundary edges, no non-manifold edges, vertex manifold and not
    // self-intersecting. False when a delegated check is NotEvaluated.
    bool watertight = false;
    // No inconsistent edge and no non-manifold edge.
    bool orientation_consistent = false;

    std::vector<ShellInfo> shells;  // ordered by lowest triangle index
    std::size_t component_count = 0;

    // Watertight, orientation consistent, at least one shell, and every
    // shell has a positive signed volume. A positive volume alone does not
    // set this.
    bool outward_oriented = false;

    double total_area_mm2 = 0.0;
    double signed_volume_mm3 = 0.0;  // whole mesh, about the origin
    MeshBounds bounds;

    // Everything evaluable here holds: one shell, watertight, orientation
    // consistent, outward oriented, no zero-area triangle.
    bool topology_prerequisites_met = false;
    // topology_prerequisites_met and shell_nesting and sign_verification
    // both Pass. Always false here, because validation does not run those
    // checks; not a final eligibility claim (see the file comment).
    bool signed_distance_eligible = false;

    std::vector<std::string> warnings;
};

// Fills `report`. Returns an error, leaving `report` unchanged, only when a
// geometric quantity is not finite (SPEC §13). A failed Open3D check is not
// an error; it is recorded as NotEvaluated with a warning.
[[nodiscard]] Status validate_mesh(const TriangleMesh& mesh,
                                   MeshValidationReport& report);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_MESH_VALIDATION_HPP
