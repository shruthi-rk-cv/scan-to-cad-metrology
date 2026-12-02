#include "io/file_hash.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <vector>

#include "core/sha256.hpp"

namespace scan_to_cad {

Status hash_file(const std::string& path, FileIdentity& out) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::is_regular_file(fs::path(path), ec)) {
        return Status::error("cannot hash input, not a regular file: " + path);
    }
    std::ifstream in(path, std::ios::binary);
    if (!in) return Status::error("cannot open input for hashing: " + path);
    Sha256 h;
    std::vector<char> buf(1 << 16);
    std::uint64_t total = 0;
    while (in) {
        in.read(buf.data(), static_cast<std::streamsize>(buf.size()));
        const std::streamsize n = in.gcount();
        if (n > 0) {
            h.update(buf.data(), static_cast<std::size_t>(n));
            total += static_cast<std::uint64_t>(n);
        }
    }
    if (in.bad()) return Status::error("read failure while hashing input: " + path);
    out.file_name = fs::path(path).filename().string();
    out.size_bytes = total;
    out.sha256 = h.finish_hex();
    return Status::ok();
}

}  // namespace scan_to_cad
