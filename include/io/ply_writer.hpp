#ifndef SCAN_TO_CAD_IO_PLY_WRITER_HPP
#define SCAN_TO_CAD_IO_PLY_WRITER_HPP

// ASCII PLY point-cloud writer (SPEC §6.2, §14, §17, §18.3).
//
// Format: PLY 1.0 ASCII, LF line endings, `property double x/y/z`, one
// vertex per line in cloud order, coordinates in millimetres. Each
// coordinate is written with the shortest decimal representation that
// round-trips to the identical double (std::to_chars), independent of the
// locale. Identical input therefore gives byte-identical output; the header
// holds no timestamp, path or version.

#include <string>

#include "core/point_cloud.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

// Writes `cloud` to `path`, which must end in ".ply" (case-insensitive).
//
// Errors: empty cloud; any non-finite coordinate (the message names the
// point index; nothing is written); empty path; wrong extension; a path that
// is a directory; a missing parent directory (directories are not created);
// failure to create, write, flush, close or rename the file.
//
// The content is written to a temporary file created exclusively next to the
// destination (an existing file is never opened or overwritten) and then
// renamed onto `path`. On any failure only the temporary file created by this
// call is removed, and an existing destination is left unchanged. POSIX
// file APIs are used.
[[nodiscard]] Status write_ply_point_cloud(const std::string& path,
                                           const PointCloud& cloud);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_PLY_WRITER_HPP
