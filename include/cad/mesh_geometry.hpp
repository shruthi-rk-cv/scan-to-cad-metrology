#ifndef SCAN_TO_CAD_CAD_MESH_GEOMETRY_HPP
#define SCAN_TO_CAD_CAD_MESH_GEOMETRY_HPP

// Triangle and mesh geometry in millimetres (SPEC §2, §7, §13).
//
// Every function returns an error Status instead of a non-finite result
// (overflow of an intermediate or final value). On error the output argument
// is left unchanged. Triangle indices out of range are errors. A triangle is
// degenerate (zero area) when two of its vertex indices are equal or when
// the cross product of its edge vectors is exactly zero in double precision;
// no threshold is used.

#include <cstddef>
#include <optional>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

struct MeshBounds {
    Eigen::Vector3d min_mm = Eigen::Vector3d::Zero();
    Eigen::Vector3d max_mm = Eigen::Vector3d::Zero();
    Eigen::Vector3d extent_mm = Eigen::Vector3d::Zero();  // max - min
};

// Area in mm^2 of triangle i: 0.5 * |(v1 - v0) x (v2 - v0)|.
[[nodiscard]] Status triangle_area_mm2(const TriangleMesh& mesh, std::size_t i,
                                       double& area_mm2);

// Unit normal (dimensionless) from the winding (v1 - v0) x (v2 - v0);
// `normal` is std::nullopt for a degenerate triangle.
[[nodiscard]] Status triangle_unit_normal(
    const TriangleMesh& mesh, std::size_t i,
    std::optional<Eigen::Vector3d>& normal);

[[nodiscard]] Status is_degenerate_triangle(const TriangleMesh& mesh,
                                            std::size_t i, bool& degenerate);

[[nodiscard]] Status total_area_mm2(const TriangleMesh& mesh,
                                    double& area_mm2);

// V = (1/6) sum det(v0, v1, v2) in mm^3 about the coordinate origin
// (SPEC §7 step 3). It is a volume only for a closed, consistently wound
// mesh or shell; callers must establish that separately.
[[nodiscard]] Status signed_volume_mm3(const TriangleMesh& mesh,
                                       double& volume_mm3);
[[nodiscard]] Status signed_volume_mm3(
    const TriangleMesh& mesh, const std::vector<std::size_t>& triangle_indices,
    double& volume_mm3);

// Feature of triangle i on which its closest point to a query lies. Edge01
// joins vertices 0 and 1 of the triangle (as stored), Edge12 joins 1 and 2,
// Edge20 joins 2 and 0. The label is the region of the Voronoi partition in
// which the query falls; for a query exactly on a region boundary either
// neighbouring label may be returned, but the closest point is the same.
enum class TriangleRegion {
    Interior,
    Edge01,
    Edge12,
    Edge20,
    Vertex0,
    Vertex1,
    Vertex2
};

// Closest point of triangle i (a closed, flat triangle) to the query p, in
// mm, in double precision. The result is the exact closest point of the
// triangle as stored, up to double rounding; it is not an estimate of the
// distance to the whole mesh. Errors: index out of range, non-finite query,
// degenerate triangle (zero area as defined above; the closest point of a
// degenerate triangle is not defined by this function), or a non-finite
// intermediate. On error the outputs are left unchanged.
[[nodiscard]] Status closest_point_on_triangle(const TriangleMesh& mesh,
                                               std::size_t i,
                                               const Eigen::Vector3d& p_mm,
                                               Eigen::Vector3d& closest_mm,
                                               TriangleRegion& region);

// Axis-aligned bounds over all vertices of the mesh.
[[nodiscard]] Status mesh_bounds(const TriangleMesh& mesh, MeshBounds& bounds);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_MESH_GEOMETRY_HPP
