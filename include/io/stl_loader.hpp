#ifndef SCAN_TO_CAD_IO_STL_LOADER_HPP
#define SCAN_TO_CAD_IO_STL_LOADER_HPP

// STL CAD reference loader (SPEC §4.1, §6.2, §17).

#include <string>

#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "core/units.hpp"

namespace scan_to_cad {

// Loads a binary or ASCII STL file and converts its coordinates from
// `declared_unit` to millimetres. Errors: unsupported unit, missing,
// non-regular, empty or non-".stl" file, a file the reader rejects, an empty
// mesh, a non-finite or overflowing coordinate, an out-of-range index. The
// error message names the path. On failure `out` is left unchanged. Vertices
// with exactly equal coordinates (mm) are welded (cad/mesh_welding.hpp);
// triangle order, winding and count are unchanged. Mesh validation (SPEC §7)
// is not performed; call validate_mesh (cad/mesh_validation.hpp).
[[nodiscard]] Status load_stl(const std::string& path,
                              LengthUnit declared_unit, TriangleMesh& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_STL_LOADER_HPP
