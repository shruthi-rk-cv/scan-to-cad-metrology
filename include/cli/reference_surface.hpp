#ifndef SCAN_TO_CAD_CLI_REFERENCE_SURFACE_HPP
#define SCAN_TO_CAD_CLI_REFERENCE_SURFACE_HPP

// CAD reference-surface workflow (SPEC §6.9, §7 steps 1, 2 and 6, §14):
// load the STL with a declared unit, validate it, sample its surface
// (area-weighted, explicit count and seed) and export the points as PLY.
// No distance, registration or tolerance evaluation is performed.

#include <cstddef>
#include <cstdint>
#include <string>

#include "cad/mesh_validation.hpp"
#include "core/status.hpp"
#include "core/units.hpp"

namespace scan_to_cad {

struct ReferenceSurfaceConfig {
    std::string cad_path;
    LengthUnit unit = LengthUnit::Millimetre;  // declared unit of the STL
    std::size_t sample_count = 0;              // must be explicit and > 0
    std::uint64_t seed = 0;
    std::string output_path;                   // ".ply"; never the CAD path
};

struct ReferenceSurfaceResult {
    // Geometry (bounds, total_area_mm2, signed_volume_mm3 in mm, mm^2, mm^3),
    // topology and check results come from validate_mesh; nothing is
    // recomputed. Validation findings are warnings, not failures (SPEC §17).
    MeshValidationReport validation;
    std::size_t sample_count = 0;
    std::uint64_t seed = 0;
    std::string output_path;
};

// Errors: an output path that refers to the CAD file (compared after path
// normalisation, and by file identity when both exist); load, validation,
// sampling or PLY write failure. On failure `result` is left unchanged.
[[nodiscard]] Status run_reference_surface(const ReferenceSurfaceConfig& config,
                                           ReferenceSurfaceResult& result);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_REFERENCE_SURFACE_HPP
