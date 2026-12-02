#ifndef SCAN_TO_CAD_IO_FILE_HASH_HPP
#define SCAN_TO_CAD_IO_FILE_HASH_HPP

// SHA-256 identity of a file (SPEC §18.1, §18.5): the file is streamed, never
// loaded whole. The identity is the hash and the byte size of the content read
// at call time; it is not a snapshot (a file can change after it was hashed).

#include <cstdint>
#include <string>

#include "core/status.hpp"

namespace scan_to_cad {

struct FileIdentity {
    std::string file_name;  // base name only (no directory is recorded)
    std::uint64_t size_bytes = 0;
    std::string sha256;  // 64 lower-case hexadecimal characters
};

// Errors (naming the path): not a regular readable file, read failure.
// `out` is unchanged on error.
[[nodiscard]] Status hash_file(const std::string& path, FileIdentity& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_IO_FILE_HASH_HPP
