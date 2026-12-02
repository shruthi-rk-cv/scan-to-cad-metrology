// The only translation unit of the scan-reading path that includes Open3D
// headers (SPEC §3.2, §6.10). See adapters/point_cloud_reader.hpp for the
// supported variants and the structural pre-check.

#include "adapters/point_cloud_reader.hpp"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <open3d/geometry/PointCloud.h>
#include <open3d/io/PointCloudIO.h>
#include <open3d/utility/Logging.h>

namespace scan_to_cad {

namespace {

// Upper bound on the text header that is parsed. It is an implementation limit
// that keeps the pre-check bounded; it is not a physical or tolerance value.
constexpr std::size_t kMaxHeaderBytes = 1u << 20;

struct Layout {
    bool is_ply = false;
    bool binary = false;
    bool big_endian = false;  // informational; the byte size does not depend on it
    std::size_t point_count = 0;
    std::size_t property_count = 0;  // tokens per ASCII data line
    std::size_t stride_bytes = 0;    // binary record size
    std::size_t data_offset = 0;     // first byte after the header
};

Status fail(const std::string& path, const std::string& why) {
    return Status::error("cannot read point cloud " + path + ": " + why);
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::vector<std::string> split_ws(const std::string& line) {
    std::vector<std::string> t;
    std::istringstream is(line);
    std::string w;
    while (is >> w) t.push_back(w);
    return t;
}

bool parse_count(const std::string& s, std::size_t& out) {
    if (s.empty() || s.size() > 18) return false;
    std::size_t v = 0;
    for (const char c : s) {
        if (c < '0' || c > '9') return false;
        v = v * 10 + static_cast<std::size_t>(c - '0');
    }
    out = v;
    return true;
}

// Byte size of a PLY scalar type, 0 when the type is not a supported scalar.
std::size_t ply_type_size(const std::string& t) {
    if (t == "char" || t == "uchar" || t == "int8" || t == "uint8") return 1;
    if (t == "short" || t == "ushort" || t == "int16" || t == "uint16") return 2;
    if (t == "int" || t == "uint" || t == "float" || t == "int32" || t == "uint32" ||
        t == "float32") {
        return 4;
    }
    if (t == "double" || t == "float64") return 8;
    return 0;
}

bool is_float_type(const std::string& t) {
    return t == "float" || t == "double" || t == "float32" || t == "float64";
}

// Reads one header line (LF or CRLF) from `bytes` starting at `pos`; advances
// `pos` past the terminator. False at end of data.
bool next_line(const std::string& bytes, std::size_t& pos, std::string& line) {
    if (pos >= bytes.size()) return false;
    const std::size_t nl = bytes.find('\n', pos);
    if (nl == std::string::npos) return false;
    line = bytes.substr(pos, nl - pos);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    pos = nl + 1;
    return true;
}

// ASCII payload check: exactly `count` non-blank lines of `tokens` tokens each.
// `has_inf` reports an `inf` token (ASCII PLY limitation of the backend).
Status check_ascii_payload(const std::string& path, std::ifstream& f, const Layout& L,
                           bool& has_inf) {
    has_inf = false;
    f.clear();
    f.seekg(static_cast<std::streamoff>(L.data_offset));
    std::string line;
    std::size_t lines = 0;
    while (std::getline(f, line)) {
        const std::vector<std::string> t = split_ws(line);
        if (t.empty()) continue;
        ++lines;
        if (t.size() != L.property_count) {
            return fail(path, "data line " + std::to_string(lines) + " has " +
                                  std::to_string(t.size()) + " values, the header declares " +
                                  std::to_string(L.property_count));
        }
        for (const std::string& w : t) {
            const std::string lw = lower(w);
            if (lw.find("inf") != std::string::npos) has_inf = true;
        }
    }
    if (lines != L.point_count) {
        return fail(path, "the header declares " + std::to_string(L.point_count) +
                              " points but the file holds " + std::to_string(lines) +
                              " data lines");
    }
    return Status::ok();
}

Status parse_ply_header(const std::string& path, const std::string& head, Layout& L) {
    std::size_t pos = 0;
    std::string line;
    if (!next_line(head, pos, line) || line != "ply") return fail(path, "not a PLY file");
    L.is_ply = true;
    bool have_format = false, have_end = false;
    std::size_t elements = 0;
    bool in_vertex = false;
    bool have_x = false, have_y = false, have_z = false;
    std::size_t stride = 0, props = 0;
    while (next_line(head, pos, line)) {
        const std::vector<std::string> t = split_ws(line);
        if (t.empty()) continue;
        if (t[0] == "comment" || t[0] == "obj_info") continue;
        if (t[0] == "format") {
            if (have_format || t.size() != 3 || t[2] != "1.0") {
                return fail(path, "unsupported or repeated PLY format line");
            }
            if (t[1] == "ascii") {
                L.binary = false;
            } else if (t[1] == "binary_little_endian") {
                L.binary = true;
            } else if (t[1] == "binary_big_endian") {
                L.binary = true;
                L.big_endian = true;
            } else {
                return fail(path, "unsupported PLY format '" + t[1] + "'");
            }
            have_format = true;
        } else if (t[0] == "element") {
            ++elements;
            if (t.size() != 3 || t[1] != "vertex" || elements != 1) {
                return fail(path,
                            "unsupported PLY element '" + (t.size() > 1 ? t[1] : "") +
                                "': only a single `vertex` element is supported (point "
                                "clouds only; meshes are rejected)");
            }
            if (!parse_count(t[2], L.point_count)) {
                return fail(path, "invalid vertex count '" + t[2] + "'");
            }
            in_vertex = true;
        } else if (t[0] == "property") {
            if (!in_vertex) return fail(path, "property outside the vertex element");
            if (t.size() != 3) {
                return fail(path, "unsupported PLY property (list properties are rejected)");
            }
            const std::size_t sz = ply_type_size(t[1]);
            if (sz == 0) return fail(path, "unsupported PLY property type '" + t[1] + "'");
            if (t[2] == "x" || t[2] == "y" || t[2] == "z") {
                if (!is_float_type(t[1])) {
                    return fail(path, "coordinate property '" + t[2] + "' is not a float type");
                }
                bool& have = t[2] == "x" ? have_x : (t[2] == "y" ? have_y : have_z);
                if (have) return fail(path, "repeated property '" + t[2] + "'");
                have = true;
            }
            stride += sz;
            ++props;
        } else if (t[0] == "end_header") {
            have_end = true;
            break;
        } else {
            return fail(path, "unsupported PLY header line '" + t[0] + "'");
        }
    }
    if (!have_end || !have_format) return fail(path, "incomplete PLY header");
    if (elements != 1) return fail(path, "the PLY file has no vertex element");
    if (!(have_x && have_y && have_z)) {
        return fail(path, "the vertex element does not declare all of x, y and z");
    }
    if (L.point_count == 0) return fail(path, "the point cloud is empty");
    L.property_count = props;
    L.stride_bytes = stride;
    L.data_offset = pos;
    return Status::ok();
}

Status parse_pcd_header(const std::string& path, const std::string& head, Layout& L) {
    std::size_t pos = 0;
    std::string line;
    std::vector<std::string> fields, types;
    std::vector<std::string> sizes, counts;
    std::size_t width = 0, height = 0, points = 0;
    bool have_width = false, have_height = false, have_points = false, have_data = false;
    while (next_line(head, pos, line)) {
        const std::vector<std::string> t = split_ws(line);
        if (t.empty() || t[0][0] == '#') continue;
        const std::string key = t[0];
        if (key == "VERSION" || key == "VIEWPOINT") continue;
        if (key == "FIELDS") {
            fields.assign(t.begin() + 1, t.end());
        } else if (key == "SIZE") {
            sizes.assign(t.begin() + 1, t.end());
        } else if (key == "TYPE") {
            types.assign(t.begin() + 1, t.end());
        } else if (key == "COUNT") {
            counts.assign(t.begin() + 1, t.end());
        } else if (key == "WIDTH" || key == "HEIGHT" || key == "POINTS") {
            std::size_t v = 0;
            if (t.size() != 2 || !parse_count(t[1], v)) {
                return fail(path, "invalid PCD " + key + " line");
            }
            (key == "WIDTH" ? width : (key == "HEIGHT" ? height : points)) = v;
            (key == "WIDTH" ? have_width : (key == "HEIGHT" ? have_height : have_points)) =
                true;
        } else if (key == "DATA") {
            if (t.size() != 2) return fail(path, "invalid PCD DATA line");
            if (t[1] == "ascii") {
                L.binary = false;
            } else if (t[1] == "binary") {
                L.binary = true;
            } else {
                return fail(path, "unsupported PCD DATA layout '" + t[1] +
                                      "' (only ascii and binary are supported)");
            }
            have_data = true;
            break;
        } else {
            return fail(path, "unsupported PCD header line '" + key + "'");
        }
    }
    if (!have_data || !have_width || !have_height || !have_points || fields.empty()) {
        return fail(path, "incomplete PCD header");
    }
    if (types.size() != fields.size() || sizes.size() != fields.size() ||
        counts.size() != fields.size()) {
        return fail(path, "PCD FIELDS, SIZE, TYPE and COUNT disagree");
    }
    if (width != 0 && height > SIZE_MAX / width) return fail(path, "PCD size overflow");
    if (points != width * height) {
        return fail(path, "PCD POINTS (" + std::to_string(points) + ") differs from WIDTH * " +
                              "HEIGHT (" + std::to_string(width * height) + ")");
    }
    std::size_t stride = 0;
    bool have_x = false, have_y = false, have_z = false;
    for (std::size_t i = 0; i < fields.size(); ++i) {
        std::size_t sz = 0, cnt = 0;
        if (!parse_count(sizes[i], sz) || sz == 0 || !parse_count(counts[i], cnt) || cnt != 1) {
            return fail(path, "unsupported PCD field '" + fields[i] +
                                  "' (only COUNT 1 and a positive SIZE are supported)");
        }
        if (fields[i] == "x" || fields[i] == "y" || fields[i] == "z") {
            if (types[i] != "F" || (sz != 4 && sz != 8)) {
                return fail(path, "coordinate field '" + fields[i] + "' is not TYPE F SIZE 4 or 8");
            }
            if (L.binary && sz != 4) {
                // Observed with Open3D 0.19.0: a binary PCD with 8-byte coordinates is
                // reported as read successfully but every coordinate is zero.
                return fail(path, "binary PCD coordinates must be 4-byte floats (Open3D 0.19.0 "
                                  "reads 8-byte binary PCD coordinates as zero); use SIZE 4 or "
                                  "DATA ascii");
            }
            bool& have = fields[i] == "x" ? have_x : (fields[i] == "y" ? have_y : have_z);
            if (have) return fail(path, "repeated field '" + fields[i] + "'");
            have = true;
        }
        stride += sz;
    }
    if (!(have_x && have_y && have_z)) {
        return fail(path, "the PCD file does not declare all of x, y and z");
    }
    if (points == 0) return fail(path, "the point cloud is empty");
    L.point_count = points;
    L.property_count = fields.size();
    L.stride_bytes = stride;
    L.data_offset = pos;
    return Status::ok();
}

Status precheck(const std::string& path, const std::string& ext, Layout& L, bool& ascii_ply_inf) {
    ascii_ply_inf = false;
    std::error_code ec;
    if (!std::filesystem::is_regular_file(path, ec)) {
        return fail(path, "not a readable regular file");
    }
    const std::uintmax_t size = std::filesystem::file_size(path, ec);
    if (ec) return fail(path, "cannot determine the file size: " + ec.message());
    if (size == 0) return fail(path, "the file is empty");
    std::ifstream f(path, std::ios::binary);
    if (!f) return fail(path, "cannot open the file");
    std::string head(static_cast<std::size_t>(std::min<std::uintmax_t>(size, kMaxHeaderBytes)),
                     '\0');
    f.read(&head[0], static_cast<std::streamsize>(head.size()));
    head.resize(static_cast<std::size_t>(f.gcount()));

    Status s = ext == ".ply" ? parse_ply_header(path, head, L) : parse_pcd_header(path, head, L);
    if (!s.is_ok()) return s;

    if (L.binary) {
        if (L.point_count > (SIZE_MAX - L.data_offset) / L.stride_bytes) {
            return fail(path, "declared payload size overflows");
        }
        const std::uintmax_t expected = L.data_offset + L.point_count * L.stride_bytes;
        if (size != expected) {
            return fail(path, "the binary payload is " +
                                  std::string(size < expected ? "incomplete" : "longer than "
                                                                              "declared") +
                                  ": the header implies " + std::to_string(expected) +
                                  " bytes, the file has " + std::to_string(size));
        }
    } else {
        bool has_inf = false;
        s = check_ascii_payload(path, f, L, has_inf);
        if (!s.is_ok()) return s;
        ascii_ply_inf = has_inf && L.is_ply;
    }
    return Status::ok();
}

}  // namespace

Status read_point_cloud_arrays(const std::string& path, std::vector<Eigen::Vector3d>& points) {
    std::string ext = std::filesystem::path(path).extension().string();
    ext = lower(ext);
    if (ext != ".ply" && ext != ".pcd") {
        return fail(path, "unsupported file extension (supported: .ply, .pcd)");
    }
    Layout L;
    bool ascii_ply_inf = false;
    Status s = precheck(path, ext, L, ascii_ply_inf);
    if (!s.is_ok()) return s;

    open3d::geometry::PointCloud cloud;
    open3d::io::ReadPointCloudOption options;
    options.remove_nan_points = false;
    options.remove_infinite_points = false;
    options.print_progress = false;
    open3d::utility::VerbosityContextManager quiet(open3d::utility::VerbosityLevel::Error);
    quiet.Enter();
    const bool ok = open3d::io::ReadPointCloud(path, cloud, options);
    quiet.Exit();
    if (!ok) {
        if (ascii_ply_inf) {
            return fail(path,
                        "Open3D 0.19.0 rejects an ASCII PLY file that contains `inf` "
                        "coordinates (known backend limitation); use a binary PLY or a PCD file");
        }
        return fail(path, "Open3D could not read the file (malformed content; the backend "
                          "reports no position)");
    }
    if (cloud.points_.size() != L.point_count) {
        return fail(path, "the backend returned " + std::to_string(cloud.points_.size()) +
                              " points, the header declares " + std::to_string(L.point_count));
    }
    points.assign(cloud.points_.begin(), cloud.points_.end());
    return Status::ok();
}

}  // namespace scan_to_cad
