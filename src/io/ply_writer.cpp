#include "io/ply_writer.hpp"

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>

namespace scan_to_cad {

namespace {

constexpr std::size_t kFlushBytes = 1 << 16;
// Longest to_chars double is below 32 characters; three plus separators fit.
constexpr std::size_t kLineMaxBytes = 128;

bool has_ply_extension(const std::filesystem::path& p) {
    std::string ext = p.extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return ext == ".ply";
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

// Appends the shortest round-trip decimal form of `v` and returns the new end.
char* put_double(char* first, char* last, double v) {
    const std::to_chars_result r = std::to_chars(first, last, v);
    return r.ptr;  // buffer is sized so that to_chars cannot fail
}

}  // namespace

Status write_ply_point_cloud(const std::string& path, const PointCloud& cloud) {
    if (cloud.size() == 0) {
        return Status::error("point cloud is empty; PLY not written");
    }
    for (std::size_t i = 0; i < cloud.size(); ++i) {
        if (!cloud.is_finite(i)) {
            return Status::error("point " + std::to_string(i) +
                                 " has a non-finite coordinate; PLY not written");
        }
    }
    if (path.empty()) {
        return Status::error("PLY output path is empty");
    }
    const std::filesystem::path dest(path);
    if (!has_ply_extension(dest)) {
        return Status::error("PLY output path must end in .ply (" + path + ")");
    }

    std::error_code ec;
    if (std::filesystem::is_directory(dest, ec)) {
        return Status::error("PLY output path is a directory (" + path + ")");
    }
    std::filesystem::path parent = dest.parent_path();
    if (parent.empty()) {
        parent = ".";
    }
    if (!std::filesystem::is_directory(parent, ec)) {
        return Status::error("PLY output directory does not exist (" +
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
            return io_error("cannot create temporary PLY file", tmp_path, errno);
        }
    }
    if (fd < 0) {
        return Status::error("cannot create a unique temporary PLY file for " +
                             path);
    }

    // From here the temporary file is ours and is removed on failure.
    auto fail = [&](const Status& s) {
        ::close(fd);
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return s;
    };

    std::string buffer;
    buffer.reserve(kFlushBytes + kLineMaxBytes);
    buffer += "ply\nformat ascii 1.0\ncomment unit mm\nelement vertex ";
    buffer += std::to_string(cloud.size());
    buffer +=
        "\nproperty double x\nproperty double y\nproperty double z\n"
        "end_header\n";

    int err = 0;
    for (std::size_t i = 0; i < cloud.size(); ++i) {
        char line[kLineMaxBytes];
        char* p = line;
        char* const end = line + kLineMaxBytes;
        for (int k = 0; k < 3; ++k) {
            if (k > 0) {
                *p++ = ' ';
            }
            p = put_double(p, end - 1, cloud.point_mm(i)[k]);
        }
        *p++ = '\n';
        buffer.append(line, static_cast<std::size_t>(p - line));
        if (buffer.size() >= kFlushBytes) {
            if (!write_all(fd, buffer.data(), buffer.size(), err)) {
                return fail(io_error("failed writing PLY", tmp_path, err));
            }
            buffer.clear();
        }
    }
    if (!buffer.empty() && !write_all(fd, buffer.data(), buffer.size(), err)) {
        return fail(io_error("failed writing PLY", tmp_path, err));
    }
    if (::fsync(fd) != 0) {
        return fail(io_error("failed flushing PLY", tmp_path, errno));
    }
    if (::close(fd) != 0) {
        const int close_err = errno;
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return io_error("failed closing PLY", tmp_path, close_err);
    }

    std::filesystem::rename(tmp_path, dest, ec);
    if (ec) {
        std::error_code rm_ec;
        std::filesystem::remove(tmp_path, rm_ec);
        return Status::error("cannot move PLY into place (" + path +
                             "): " + ec.message());
    }
    return Status::ok();
}

}  // namespace scan_to_cad
