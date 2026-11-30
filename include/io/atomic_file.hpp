#ifndef SCAN_TO_CAD_IO_ATOMIC_FILE_HPP
#define SCAN_TO_CAD_IO_ATOMIC_FILE_HPP

// Atomic file publication shared by the PLY and CSV writers (SPEC §6.2, §14,
// §17). POSIX file APIs are used.
//
// The content is written to a temporary file created exclusively next to the
// destination (an existing file is never opened or overwritten) and renamed
// onto `path` after a successful flush and close. On any failure only the
// temporary file created by this call is removed, and an existing destination
// is left unchanged.

#include <functional>
#include <string>

#include "core/status.hpp"

namespace scan_to_cad {

// `label` (for example "PLY") and `extension` (for example ".ply") only shape
// the error messages and the case-insensitive extension check. Errors: empty
// path; wrong extension; a path that is a directory; a missing parent
// directory (directories are not created); failure to create, write, flush,
// close or rename the file.
//
// `next_chunk` is called repeatedly with an empty string to fill. It returns
// true when it may be called again and false after the last chunk (the chunk
// it fills on its final call is still written). The bytes of all chunks, in
// order, are the file content.
[[nodiscard]] Status write_file_atomic(
    const std::string& path, const std::string& label,
    const std::string& extension,
    const std::function<bool(std::string& chunk)>& next_chunk);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_ATOMIC_FILE_HPP
