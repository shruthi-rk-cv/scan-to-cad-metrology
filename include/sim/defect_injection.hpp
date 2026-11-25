#ifndef SCAN_TO_CAD_SIM_DEFECT_INJECTION_HPP
#define SCAN_TO_CAD_SIM_DEFECT_INJECTION_HPP

// Deterministic defect injection on nominal CAD surface samples (SPEC §6.4,
// §10.1 step 2). Millimetres, CAD frame (SPEC §2). The function draws no
// random numbers.
//
// Each defect is a displacement field defined on a patch of the CAD surface.
// The patch is the set of triangles reachable from the centre triangle over
// shared edges through triangles that are non-degenerate and coplanar with
// the centre triangle. Coplanarity is always judged against the original
// centre triangle: the angle between unit normals must not exceed the angle
// tolerance and every vertex must lie within the distance tolerance of the
// centre triangle's plane. A sample is displaced when its source triangle is
// in the patch and its Euclidean distance r to the centre point is at most
// the support radius R.
//
// Displacement: p' = p + delta * n, with n the outward unit normal of the
// sample's source triangle and delta = amplitude_mm * phi(r).
//   GAUSSIAN:    phi is a Gaussian shifted and renormalised so that phi(0) = 1
//                and phi(R) = 0; sigma_mm sets the width.
//   FLAT_POCKET: phi = 1 for r <= R. The amplitude must be negative.
//
// Interpretation limits:
//  - The injected displacement is the known displacement along the
//    originating face's outward unit normal. It is NOT the nearest-surface
//    signed distance: |d| <= |delta|, with equality only where the original
//    point is the closest point of the deformed surface (for example a planar
//    interior away from edges).
//  - FLAT_POCKET is a recessed surface point set, not a machined cavity with
//    side walls.
//  - Excessive depth relative to the local thickness can yield physically
//    invalid geometry; this is not detected.
//  - Displaced points keep the nominal CAD sampling density; they are not
//    area-weighted samples of the deformed surface.
//  - Repeatability is per build: std::exp and std::expm1 are not guaranteed
//    to be bit-identical across standard-library implementations.
//
// Overlap: two defects whose patches share a triangle and whose centres are
// within R_i + R_j of each other are rejected, so at most one defect applies
// to any sample. A non-finite distance or radius sum is treated as overlap.
//
// Preconditions on the mesh when defects are given: validate_mesh succeeds
// and reports outward orientation (only outward orientation is required, not
// signed-distance eligibility). That check is quadratic in the triangle
// count.
//
// All failures return an error Status and leave the output unchanged.

#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class DefectProfile { GAUSSIAN, FLAT_POCKET };

// There are no defaults: every field must be set by the caller.
struct DefectSpec {
    std::string id;                       // non-empty, unique within the list
    std::size_t centre_face = 0;          // triangle index of the centre
    Barycentric centre_barycentric;       // validated by point_from_barycentric
    DefectProfile profile = DefectProfile::GAUSSIAN;
    double amplitude_mm = 0.0;            // signed; > 0 bump, < 0 dent
    double support_radius_mm = 0.0;       // R, finite and > 0
    double sigma_mm = 0.0;                // GAUSSIAN only; ignored otherwise
    // Coplanarity criteria for the patch; angle in [0, pi/2), distance >= 0.
    double coplanarity_angle_tolerance_rad = 0.0;
    double coplanarity_distance_tolerance_mm = 0.0;
};

// Index-aligned with the nominal samples.
struct DefectedSurface {
    std::vector<Eigen::Vector3d> defected_cad_mm;
    // Signed injected displacement along the face normal; exactly +0.0 where
    // no defect applies.
    std::vector<double> displacement_mm;
    // Id of the applying defect; empty iff the displacement is exactly zero.
    std::vector<std::string> defect_id;
};

// Validates the specification and displaces the nominal samples. An empty
// `defects` list yields exact copies of the nominal points, zero displacement
// and empty ids, and does not call validate_mesh.
//
// Errors: inconsistent sample arrays; a face index out of range; mesh
// validation failure or a mesh that is not outward oriented; an invalid
// profile, id, centre, amplitude, sigma, support radius or tolerance; a
// degenerate centre triangle; overlapping defects; a non-finite distance,
// profile value or displaced point; out of memory.
[[nodiscard]] Status inject_defects(const TriangleMesh& mesh,
                                    const SurfaceSamples& nominal,
                                    const std::vector<DefectSpec>& defects,
                                    DefectedSurface& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_SIM_DEFECT_INJECTION_HPP
