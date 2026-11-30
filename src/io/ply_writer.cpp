#include "io/ply_writer.hpp"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <string>

#include "io/atomic_file.hpp"

namespace scan_to_cad {

namespace {

constexpr std::size_t kFlushBytes = 1 << 16;
// Longest to_chars double is below 32 characters; three plus separators and
// three colour bytes fit.
constexpr std::size_t kLineMaxBytes = 160;

// Appends the shortest round-trip decimal form of `v` and returns the new end.
char* put_double(char* first, char* last, double v) {
    const std::to_chars_result r = std::to_chars(first, last, v);
    return r.ptr;  // buffer is sized so that to_chars cannot fail
}

char* put_byte(char* first, char* last, std::uint8_t v) {
    return std::to_chars(first, last, static_cast<unsigned>(v)).ptr;
}

Status check_cloud(const PointCloud& cloud) {
    if (cloud.size() == 0) {
        return Status::error("point cloud is empty; PLY not written");
    }
    for (std::size_t i = 0; i < cloud.size(); ++i) {
        if (!cloud.is_finite(i)) {
            return Status::error("point " + std::to_string(i) +
                                 " has a non-finite coordinate; PLY not written");
        }
    }
    return Status::ok();
}

// Shared body writer: `colors` is null for the uncoloured format.
Status write_ply(const std::string& path, const PointCloud& cloud,
                 const std::vector<Rgb8>* colors) {
    std::string header = "ply\nformat ascii 1.0\ncomment unit mm\nelement vertex ";
    header += std::to_string(cloud.size());
    header += "\nproperty double x\nproperty double y\nproperty double z\n";
    if (colors != nullptr) {
        header +=
            "property uchar red\nproperty uchar green\nproperty uchar blue\n";
    }
    header += "end_header\n";

    std::size_t next = 0;
    bool header_done = false;
    return write_file_atomic(
        path, "PLY", ".ply", [&](std::string& chunk) {
            if (!header_done) {
                chunk = header;
                header_done = true;
            }
            while (next < cloud.size() && chunk.size() < kFlushBytes) {
                char line[kLineMaxBytes];
                char* p = line;
                char* const end = line + kLineMaxBytes;
                for (int k = 0; k < 3; ++k) {
                    if (k > 0) {
                        *p++ = ' ';
                    }
                    p = put_double(p, end - 1, cloud.point_mm(next)[k]);
                }
                if (colors != nullptr) {
                    const Rgb8& c = (*colors)[next];
                    *p++ = ' ';
                    p = put_byte(p, end - 1, c.r);
                    *p++ = ' ';
                    p = put_byte(p, end - 1, c.g);
                    *p++ = ' ';
                    p = put_byte(p, end - 1, c.b);
                }
                *p++ = '\n';
                chunk.append(line, static_cast<std::size_t>(p - line));
                ++next;
            }
            return next < cloud.size();
        });
}

}  // namespace

Status write_ply_point_cloud(const std::string& path, const PointCloud& cloud) {
    const Status s = check_cloud(cloud);
    if (!s.is_ok()) {
        return s;
    }
    return write_ply(path, cloud, nullptr);
}

Status write_ply_colored_point_cloud(const std::string& path,
                                     const PointCloud& cloud,
                                     const std::vector<Rgb8>& colors) {
    const Status s = check_cloud(cloud);
    if (!s.is_ok()) {
        return s;
    }
    if (colors.size() != cloud.size()) {
        return Status::error("colour count " + std::to_string(colors.size()) +
                             " does not equal point count " +
                             std::to_string(cloud.size()) + "; PLY not written");
    }
    return write_ply(path, cloud, &colors);
}

}  // namespace scan_to_cad
