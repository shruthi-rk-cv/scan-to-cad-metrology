#ifndef SCAN_TO_CAD_IO_SCAN_READER_HPP
#define SCAN_TO_CAD_IO_SCAN_READER_HPP

// Production scan reader (SPEC §4.2, §6.2, §11, §17). Reads a PLY or PCD point
// cloud through the adapter of adapters/point_cloud_reader.hpp (supported
// variants and the structural pre-check are documented there), converts the
// coordinates from the declared unit to millimetres and returns the points in
// file order.
//
// Point identity: the index of a point is its zero-based position in the file.
// Every point of the file is returned, including points with non-finite
// coordinates, which pass through unit conversion unchanged; their disposition
// belongs to the point ledger (SPEC §11). Nothing is filtered, reordered or
// repaired. An empty cloud, an unsupported or malformed file, a backend failure
// and a finite coordinate whose conversion overflows are errors that name the
// file (SPEC §17). On failure `out` is left unchanged.

#include <string>

#include "core/point_cloud.hpp"
#include "core/status.hpp"
#include "core/units.hpp"

namespace scan_to_cad {

[[nodiscard]] Status load_scan(const std::string& path, LengthUnit declared_unit,
                               PointCloud& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_SCAN_READER_HPP
