#ifndef SCAN_TO_CAD_CAD_MESH_PSEUDONORMALS_HPP
#define SCAN_TO_CAD_CAD_MESH_PSEUDONORMALS_HPP

// Reference normals of a closed, consistently outward-oriented triangle mesh
// for the nearest surface feature (SPEC §2, §7, §9.1). Double precision, mm.
//
// For a query whose closest surface point lies in
//   - the interior of a triangle: the unit face normal;
//   - the interior of an edge: the normalised sum of the unit normals of the
//     two triangles sharing the edge;
//   - at a vertex: the normalised sum over the incident triangles of
//     (interior angle at the vertex) * (unit face normal)
//     (angle-weighted pseudonormal; Bærentzen and Aanæs).
// For the true closest point of a closed manifold surface, the sign of
// (p - closest) . normal tells whether p is outside (+) or inside (-) the
// solid. This is a property of the true global closest point. Callers that
// obtain the closest triangle from a Float32 candidate (see
// adapters/mesh_distance_query.hpp) must not assume that the selected feature
// is the global nearest one.
//
// The corner angle is atan2(|e1 x e2|, e1 . e2) of the two incident edge
// vectors, which is well conditioned for all angles; no angular threshold is
// used. A pseudonormal whose sum is non-finite or has exactly zero norm is
// stored as undefined (not as a zero vector) and normal_for() reports an
// error for it.
//
// The cache stores normals only, not connectivity. It records the
// mesh_fingerprint() of the mesh it was built from; normal_for() takes the
// mesh so that the triangle's vertex indices are the mesh's own, and callers
// must have verified matches() once beforehand.

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "cad/mesh_geometry.hpp"
#include "cad/mesh_validation.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class NormalSource { Face, Edge, Vertex };

class MeshPseudonormals {
public:
    // Unbuilt object; only a successful build() yields a built cache.
    MeshPseudonormals() = default;

    // Builds the cache. Requires validation evidence for this mesh with
    // `report.outward_oriented` (closed, consistently wound, positive volume
    // for every shell) and a report generated for this mesh
    // (`report.mesh_fingerprint` equals mesh_fingerprint(mesh)); the mesh's
    // own edge structure is then re-checked: every undirected edge belongs
    // to exactly two triangles that traverse it in opposite directions, and
    // no triangle is degenerate. Any failure is an error and `out` is left
    // unchanged.
    [[nodiscard]] static Status build(const TriangleMesh& mesh,
                                      const MeshValidationReport& report,
                                      MeshPseudonormals& out);

    [[nodiscard]] bool is_built() const { return built_; }
    [[nodiscard]] std::uint64_t fingerprint() const { return fingerprint_; }

    // True when built from a mesh with the same mesh_fingerprint().
    [[nodiscard]] bool matches(const TriangleMesh& mesh) const {
        return built_ && fingerprint_ == mesh_fingerprint(mesh);
    }

    // Unit reference normal for the closest point of `face` in `region` (the
    // TriangleRegion reported by closest_point_on_triangle). Errors: not
    // built, face out of range, or the normal is undefined. Outputs are
    // unchanged on error.
    [[nodiscard]] Status normal_for(const TriangleMesh& mesh, std::size_t face,
                                    TriangleRegion region,
                                    Eigen::Vector3d& unit_normal,
                                    NormalSource& source) const;

private:
    bool built_ = false;
    std::uint64_t fingerprint_ = 0;
    std::vector<Eigen::Vector3d> face_;  // unit, defined for every triangle
    // edge_[f][k]: edge k of triangle f joins its vertices k and (k + 1) % 3
    // (k = 0: Edge01, 1: Edge12, 2: Edge20).
    std::vector<std::array<std::optional<Eigen::Vector3d>, 3>> edge_;
    std::vector<std::optional<Eigen::Vector3d>> vertex_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_MESH_PSEUDONORMALS_HPP
