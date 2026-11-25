#ifndef SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP
#define SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP

// Synthetic scan generation with simulator-owned ground truth (SPEC §6.4,
// §10). This header covers generation steps 1 to 3 of SPEC §10.1: surface
// sampling in the CAD frame, optional defect injection in the CAD frame
// (sim/defect_injection.hpp) and the mapping into the scan frame. Visibility,
// noise and outliers are not part of this interface.
//
// Frames and units (SPEC §2): millimetres, right-handed, column vectors.
// T_scan_to_cad_true is the authoritative transform and maps scan
// coordinates into CAD coordinates, p_cad = T_scan_to_cad_true * p_scan. The
// scan is generated with its inverse, p_scan = T_cad_to_scan_true * p_cad.
//
// Separation (SPEC §10.4): the scan and the ground truth are returned in two
// distinct objects. Only the PointCloud is intended for registration and
// inspection; the inspection path never includes this header.
//
// Output ordering: scan point k, nominal_cad.points[k], face_index[k] and
// barycentric[k] all describe the same sample, in surface-sampling draw
// order.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "sim/defect_injection.hpp"

namespace scan_to_cad {

struct SimulationConfig {
    std::size_t sample_count = 0;       // must be > 0
    std::uint64_t seed = 0;             // any value is valid
    RigidTransform T_scan_to_cad_true;  // default: identity
    std::vector<DefectSpec> defects;    // empty = defect injection disabled
};

// Simulator-owned records (SPEC §10.3). Not an input to inspection.
struct SimulationGroundTruth {
    std::uint64_t seed = 0;
    std::string rng_engine_id;          // SeededRng::engine_id()
    RigidTransform T_scan_to_cad_true;  // authoritative, as supplied
    RigidTransform T_cad_to_scan_true;  // derived: T_scan_to_cad_true.inverse()
    // Nominal CAD-frame samples (undisplaced): points in mm, source triangle
    // and barycentric coordinates, index-aligned with the scan.
    SurfaceSamples nominal_cad;
    // CAD-frame points after defect injection, injected displacements and
    // defect ids, index-aligned with the scan. With no defects the points
    // equal nominal_cad and every displacement is zero.
    DefectedSurface defected;
    // Copy of the configured defects, for a future manifest.
    std::vector<DefectSpec> defects;
};

// Samples config.sample_count points on the CAD surface with
// SeededRng(config.seed), maps them with T_cad_to_scan_true and returns the
// scan (scan frame, mm) and the ground truth.
//
// Reliance on the supplied transform: the inverse is the transpose-based
// RigidTransform::inverse(), which is the exact inverse only for an
// orthonormal rotation. RigidTransform construction bounds the deviation
// from orthonormality only by the rotation tolerance chosen by the caller,
// and this function introduces no tolerance of its own. The caller is
// responsible for supplying a valid rigid transform built with a tolerance
// appropriate to the use. This function checks that the supplied transform,
// the computed inverse and every generated scan coordinate are finite.
//
// Errors (Status; both outputs are left unchanged): zero sample count;
// failures of sample_surface (empty mesh, zero total area, non-finite area
// or point, unstorable count); failures of inject_defects; non-finite
// supplied transform or inverse; a non-finite scan coordinate (overflow); out
// of memory.
[[nodiscard]] Status simulate_ideal_scan(const TriangleMesh& mesh,
                                         const SimulationConfig& config,
                                         PointCloud& scan_out,
                                         SimulationGroundTruth& truth_out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_SIM_SCAN_SIMULATOR_HPP
