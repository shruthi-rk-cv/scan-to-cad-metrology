#ifndef SCAN_TO_CAD_CAD_SURFACE_SAMPLING_HPP
#define SCAN_TO_CAD_CAD_SURFACE_SAMPLING_HPP

// Deterministic area-weighted sampling of the CAD surface (SPEC §6.3, §7
// step 6, §14). Points are in millimetres in the CAD frame (SPEC §2).
//
// Barycentric convention: a sample on triangle (V0, V1, V2) with
// coordinates (u, v, w) is P = w*V0 + u*V1 + v*V2 with w = 1 - u - v.
//
// The sampler does not require a validated mesh. A triangle of zero area
// (SPEC §17 treats such meshes as a warning, not a failure) has zero
// selection weight and is counted in the result.
//
// All failures return an error Status and leave the output argument
// unchanged.

#include <cstddef>
#include <cstdint>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

struct Barycentric {
    double u = 0.0;  // weight of V1
    double v = 0.0;  // weight of V2
    double w = 0.0;  // weight of V0; w = 1 - u - v
};

struct SurfaceSamples {
    PointCloud points;                     // mm, CAD frame, in draw order
    std::vector<std::size_t> face_index;   // source triangle of each point
    std::vector<Barycentric> barycentric;  // coordinates on that triangle
    std::uint64_t seed = 0;                // seed used, for manifests (§14)
    std::size_t zero_area_triangle_count = 0;  // triangles with area == 0
    double total_area_mm2 = 0.0;
};

// Draws `sample_count` points with probability proportional to triangle
// area, using SeededRng(seed). Each sample consumes exactly three
// uniform_01() draws in a fixed order (triangle, then the two barycentric
// draws), so the first N samples of a longer run equal an N-sample run.
//
// Triangle choice: inverse transform over the cumulative area table.
// Position: square-root barycentric sampling. With r1, r2 in [0, 1) and
// s = sqrt(r1): u = s*(1 - r2), v = s - u, w = 1 - s. Since 0 <= u <= s <= 1,
// all three weights are nonnegative by construction (no clamping), and
// u + v + w equals 1 to within a few rounding errors.
//
// Errors: sample_count == 0; a sample count that cannot be stored; a
// non-finite area, cumulative area or point; zero total surface area; a
// strictly positive triangle area that does not increase the cumulative
// area (it would otherwise receive zero selection probability).
[[nodiscard]] Status sample_surface(const TriangleMesh& mesh,
                                    std::size_t sample_count,
                                    std::uint64_t seed, SurfaceSamples& out);

// Evaluates P = w*V0 + u*V1 + v*V2 on triangle `face`.
//
// Acceptance rule for `b`: u, v and w are finite, each is >= 0 (exactly; the
// sampler never produces a negative weight), and |u + v + w - 1| <=
// 4 * DBL_EPSILON. Rationale: for weights in [0, 1] the sampler's rounding
// in v = s - u, w = 1 - s and in the sum is bounded by about one
// DBL_EPSILON, and the factor 4 leaves margin. The bound is a numerical
// rounding bound only (SPEC §13), not a geometric or manufacturing
// tolerance (SPEC §12). Errors also for a face index out of range and for a
// non-finite result.
[[nodiscard]] Status point_from_barycentric(const TriangleMesh& mesh,
                                            std::size_t face,
                                            const Barycentric& b,
                                            Eigen::Vector3d& point_mm);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CAD_SURFACE_SAMPLING_HPP
