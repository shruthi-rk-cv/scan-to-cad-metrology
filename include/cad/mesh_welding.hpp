#ifndef SCAN_TO_CAD_CAD_MESH_WELDING_HPP
#define SCAN_TO_CAD_CAD_MESH_WELDING_HPP

// Exact-coordinate vertex welding (SPEC §4.1, §6.3).

#include <cstddef>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

struct WeldSummary {
    std::size_t input_vertices = 0;
    std::size_t output_vertices = 0;
};

// Merges vertices whose three coordinates (mm) are exactly equal as doubles;
// -0.0 and +0.0 are equal. No tolerance, snapping or rounding is applied.
// Output vertex ids follow the order of first occurrence in the input. The
// triangle order, the vertex order within each triangle (winding) and the
// triangle count are unchanged; no triangle is removed, so a triangle whose
// vertices coincide remains and is reported by validation. Vertices
// referenced by no triangle are kept unless they equal another vertex. On
// failure `out` is left unchanged. `in` and `out` must be distinct objects.
[[nodiscard]] Status weld_vertices_exact(const TriangleMesh& in,
                                         TriangleMesh& out,
                                         WeldSummary* summary = nullptr);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_MESH_WELDING_HPP
