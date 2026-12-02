// Test-only writers of small PLY and PCD files, including the malformed
// variants of the scan-reader tests. Not production code.

#ifndef SCAN_TO_CAD_TESTS_IO_SCAN_TEST_FILES_HPP
#define SCAN_TO_CAD_TESTS_IO_SCAN_TEST_FILES_HPP

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace scan_to_cad::testfiles {

using Row = std::vector<double>;  // one point: x y z (+ extra values)

inline std::filesystem::path make_temp_dir(const std::string& name) {
    const std::filesystem::path d = std::filesystem::temp_directory_path() / name;
    std::filesystem::remove_all(d);
    std::filesystem::create_directories(d);
    return d;
}

inline void write_bytes(const std::filesystem::path& p, const std::string& bytes) {
    std::ofstream f(p, std::ios::binary);
    f.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

template <typename T>
inline void put(std::string& out, T v, bool big_endian) {
    char b[sizeof(T)];
    std::memcpy(b, &v, sizeof(T));
    if (big_endian) {
        for (std::size_t i = 0; i < sizeof(T) / 2; ++i) std::swap(b[i], b[sizeof(T) - 1 - i]);
    }
    out.append(b, sizeof(T));
}

// Binary PLY with float or double x, y, z. `declared` is the vertex count in
// the header (it may differ from rows.size() to build malformed files).
inline std::string ply_binary(const std::vector<Row>& rows, bool as_double, bool big_endian,
                              std::size_t declared, const std::string& extra_header = "") {
    std::ostringstream h;
    const char* t = as_double ? "double" : "float";
    h << "ply\nformat " << (big_endian ? "binary_big_endian" : "binary_little_endian")
      << " 1.0\nelement vertex " << declared << "\nproperty " << t << " x\nproperty " << t
      << " y\nproperty " << t << " z\n" << extra_header << "end_header\n";
    std::string s = h.str();
    for (const Row& r : rows) {
        for (int k = 0; k < 3; ++k) {
            if (as_double) put<double>(s, r[k], big_endian);
            else put<float>(s, static_cast<float>(r[k]), big_endian);
        }
    }
    return s;
}

inline std::string num_text(double v) {
    if (v != v) return "nan";
    if (v == std::numeric_limits<double>::infinity()) return "inf";
    if (v == -std::numeric_limits<double>::infinity()) return "-inf";
    std::ostringstream o;
    o.precision(17);
    o << v;
    return o.str();
}

inline std::string ply_ascii(const std::vector<Row>& rows, std::size_t declared,
                             const std::string& props = "property double x\nproperty double y\n"
                                                        "property double z\n",
                             const std::string& elements_after = "") {
    std::ostringstream o;
    o << "ply\nformat ascii 1.0\nelement vertex " << declared << "\n" << props << elements_after
      << "end_header\n";
    for (const Row& r : rows) {
        for (std::size_t k = 0; k < r.size(); ++k) o << (k ? " " : "") << num_text(r[k]);
        o << "\n";
    }
    return o.str();
}

inline std::string pcd_header(std::size_t width, std::size_t height, std::size_t points,
                              const std::string& data, const std::string& fields = "x y z",
                              const std::string& sizes = "8 8 8",
                              const std::string& types = "F F F",
                              const std::string& counts = "1 1 1") {
    std::ostringstream h;
    h << "# .PCD v0.7\nVERSION 0.7\nFIELDS " << fields << "\nSIZE " << sizes << "\nTYPE " << types
      << "\nCOUNT " << counts << "\nWIDTH " << width << "\nHEIGHT " << height
      << "\nVIEWPOINT 0 0 0 1 0 0 0\nPOINTS " << points << "\nDATA " << data << "\n";
    return h.str();
}

inline std::string pcd_ascii(const std::vector<Row>& rows, std::size_t declared) {
    std::string s = pcd_header(declared, 1, declared, "ascii");
    for (const Row& r : rows) {
        for (std::size_t k = 0; k < r.size(); ++k) s += (k ? " " : "") + num_text(r[k]);
        s += "\n";
    }
    return s;
}

inline std::string pcd_binary(const std::vector<Row>& rows, std::size_t declared,
                              bool as_double = true) {
    std::string s = pcd_header(declared, 1, declared, "binary", "x y z",
                               as_double ? "8 8 8" : "4 4 4");
    for (const Row& r : rows) {
        for (int k = 0; k < 3; ++k) {
            if (as_double) put<double>(s, r[k], false);
            else put<float>(s, static_cast<float>(r[k]), false);
        }
    }
    return s;
}

}  // namespace scan_to_cad::testfiles

#endif  // SCAN_TO_CAD_TESTS_IO_SCAN_TEST_FILES_HPP
