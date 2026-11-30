#include "io/atomic_file.hpp"

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <system_error>

namespace scan_to_cad {

namespace {

bool has_extension(const std::filesystem::path& p, const std::string& wanted) {
    std::string ext = p.extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return ext == wanted;
}

Status io_error(const std::string& what, const std::string& path, int err) {
    return Status::error(what + " (" + path + "): " + std::strerror(err));
}

bool write_all(int fd, const char* data, std::size_t size, int& err) {
    while (size > 0) {
        const ssize_t n = ::write(fd, data, size);
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            err = errno;
            return false;
        }
        data += n;
        size -= static_cast<std::size_t>(n);
    }
    return true;
}

}  // namespace

Status write_file_atomic(
    const std::string& path, const std::string& label,
    const std::string& extension,
    const std::function<bool(std::string& chunk)>& next_chunk) {
    if (path.empty()) {
        return Status::error(label + " output path is empty");
    }
    const std::filesystem::path dest(path);
    if (!has_extension(dest, extension)) {
        return Status::error(label + " output path must end in " + extension +
                             " (" + path + ")");
    }

    std::error_code ec;
    if (std::filesystem::is_directory(dest, ec)) {
        return Status::error(label + " output path is a directory (" + path +
                             ")");
    }
    std::filesystem::path parent = dest.parent_path();
    if (parent.empty()) {
        parent = ".";
    }
    if (!std::filesystem::is_directory(parent, ec)) {
        return Status::error(label + " output directory does not exist (" +
                             parent.string() + ")");
    }

    // Exclusive creation: an existing file is never opened, so an unrelated
    // temporary file cannot be overwritten or later removed.
    int fd = -1;
    std::string tmp_path;
    for (unsigned attempt = 0; attempt < 1000 && fd < 0; ++attempt) {
        tmp_path = path + ".tmp." + std::to_string(::getpid()) + "." +
                   std::to_string(attempt);
        fd = ::open(tmp_path.c_str(),
                    O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0644);
        if (fd < 0 && errno != EEXIST) {
            return io_error("cannot create temporary " + label + " file",
                            tmp_path, errno);
        }
    }
    if (fd < 0) {
        return Status::error("cannot create a unique temporary " + label +
                             " file for " + path);
    }

    // From here the temporary file is ours and is removed on failure.
    auto fail = [&](const Status& s) {
        ::close(fd);
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return s;
    };

    std::string chunk;
    int err = 0;
    bool more = true;
    while (more) {
        chunk.clear();
        more = next_chunk(chunk);
        if (!chunk.empty() && !write_all(fd, chunk.data(), chunk.size(), err)) {
            return fail(io_error("failed writing " + label, tmp_path, err));
        }
    }
    if (::fsync(fd) != 0) {
        return fail(io_error("failed flushing " + label, tmp_path, errno));
    }
    if (::close(fd) != 0) {
        const int close_err = errno;
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return io_error("failed closing " + label, tmp_path, close_err);
    }

    std::filesystem::rename(tmp_path, dest, ec);
    if (ec) {
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return Status::error("cannot move " + label + " into place (" + path +
                             "): " + ec.message());
    }
    return Status::ok();
}

}  // namespace scan_to_cad
