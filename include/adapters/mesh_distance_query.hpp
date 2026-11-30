#ifndef SCAN_TO_CAD_ADAPTERS_MESH_DISTANCE_QUERY_HPP
#define SCAN_TO_CAD_ADAPTERS_MESH_DISTANCE_QUERY_HPP

// Closest-triangle candidate selection over a fixed CAD mesh (SPEC §6.10).
// Wraps the Open3D 0.19 tensor RaycastingScene (CPU); this header exposes no
// Open3D types and only the implementation file includes Open3D headers
// (SPEC §3.2).
//
// Precision
// ---------
// The backend works in Float32 only: vertices and query points are converted
// from double, and the returned closest point is a Float32 value. The result
// of this adapter is therefore a *candidate*: the triangle index is the
// backend's selection, and for a query that is nearly equidistant from two
// triangles the backend may select either, or a triangle that is not the
// nearest in double precision. The returned point is only a Float32-accuracy
// position on (or very near) the selected triangle. Callers that need a
// double-precision distance must refine on the selected triangle themselves
// (see deviation/point_to_mesh_deviation.hpp). No accuracy guarantee is made
// here; the error scales with the Float32 epsilon times the coordinate
// magnitude.
//
// Ownership and failure
// ---------------------
// build() converts and copies the mesh into the backend scene; the index owns
// it and does not depend on the lifetime of the TriangleMesh. The class is
// move-only; a moved-from index reports is_built() == false. Every
// whole-call failure returns an error Status and sets the typed outcome
// (callers must not parse messages); on failure the output object is left
// unchanged and the outcome argument is always assigned. A query that cannot
// be answered individually yields std::nullopt at its position and is not a
// whole-call failure; results keep the query order and count.

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class MeshDistanceOutcome {
    Success,
    // Unbuilt index, negative thread count, a mesh too large for the backend
    // index range, or a similar caller error.
    InvalidInput,
    // build(): a vertex is not representable in Float32, or a triangle that
    // is non-degenerate in double has zero area after Float32 conversion.
    Float32Conversion,
    // The backend threw, or returned a structurally inconsistent result
    // (wrong shape, dtype, device or count, or a geometry or triangle id
    // outside the scene).
    BackendFailure
};

struct ClosestFaceCandidate {
    std::size_t face = 0;  // zero-based triangle index in the built mesh
    // Float32 backend result widened to double, mm; finite.
    Eigen::Vector3d closest_point_mm = Eigen::Vector3d::Zero();
};

class MeshDistanceIndex {
public:
    MeshDistanceIndex();
    ~MeshDistanceIndex();
    MeshDistanceIndex(MeshDistanceIndex&&) noexcept;
    MeshDistanceIndex& operator=(MeshDistanceIndex&&) noexcept;
    MeshDistanceIndex(const MeshDistanceIndex&) = delete;
    MeshDistanceIndex& operator=(const MeshDistanceIndex&) = delete;

    // Builds the backend scene for `mesh_mm`. thread_count is passed to the
    // backend for every query on this index: 0 selects the backend's
    // automatic setting, 1 gives single-threaded execution (SPEC §14, D10);
    // a negative value is InvalidInput. Fails with Float32Conversion when a
    // vertex coordinate is not finite after conversion to Float32, or when a
    // triangle that has non-zero area in double has exactly zero area (zero
    // cross product, computed in double from the converted vertices, or a
    // repeated converted vertex) after conversion. Triangles that are already
    // degenerate in double are accepted unchanged: reporting them is the task
    // of mesh validation (SPEC §7).
    [[nodiscard]] static Status build(const TriangleMesh& mesh_mm,
                                      int thread_count, MeshDistanceIndex& out,
                                      MeshDistanceOutcome& outcome);

    [[nodiscard]] bool is_built() const;
    // Number of triangles in the built scene; 0 when not built.
    [[nodiscard]] std::size_t triangle_count() const;

    // True when the index is built and `mesh_mm` has exactly the vertices
    // and triangles (bit patterns and order) of the mesh it was built from.
    // Compared through mesh_fingerprint() (cad/triangle_mesh.hpp), taken at
    // build time; cost is linear in the mesh size, once per call.
    [[nodiscard]] bool matches(const TriangleMesh& mesh_mm) const;

    // The mesh_fingerprint() of the mesh the index was built from; 0 when not
    // built.
    [[nodiscard]] std::uint64_t fingerprint() const;

    // Closest-triangle candidates for `queries_mm`, one entry per query, in
    // order. An entry is std::nullopt when the query is not finite, is not
    // representable in Float32, or the backend reports no surface for it.
    // Whole-call failure (BackendFailure) for any structural inconsistency
    // of the backend result; `out` is then unchanged.
    [[nodiscard]] Status closest_faces(
        const std::vector<Eigen::Vector3d>& queries_mm,
        std::vector<std::optional<ClosestFaceCandidate>>& out,
        MeshDistanceOutcome& outcome) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_MESH_DISTANCE_QUERY_HPP
