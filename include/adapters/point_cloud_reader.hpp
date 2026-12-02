#ifndef SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_READER_HPP
#define SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_READER_HPP

// Point-cloud reader adapter (SPEC §4.2, §6.10, §17). This header exposes no
// Open3D types; only the implementation file includes Open3D headers
// (SPEC §3.2).
//
// Supported inputs (point clouds only; no mesh, no repair)
//   PLY  ASCII, binary little endian, binary big endian. Exactly one element,
//        `vertex`, with scalar properties only, including x, y and z. Any other
//        element (for example `face`) or a list property is rejected.
//   PCD  DATA ascii (coordinate SIZE 4 or 8) or binary (coordinate SIZE 4
//        only). Fields x, y and z of TYPE F with COUNT 1 for every field;
//        POINTS equal to WIDTH * HEIGHT. `binary_compressed` and binary
//        8-byte coordinates are rejected.
//
// Structural pre-check. Open3D 0.19.0 was observed to accept, without error,
// files whose result is wrong: a PLY without a `z` property (coordinates read
// from stale memory), an ASCII file holding fewer points than declared
// (uninitialised coordinates for the missing points) and a file holding more
// points than declared (the surplus is dropped silently). Before calling the
// backend the adapter therefore parses the text header and confirms
//   * the declared layout is one of the supported variants above;
//   * x, y and z are declared;
//   * the payload is complete and exact: the data size of a binary file, or the
//     number of non-blank data lines and the number of tokens per line of an
//     ASCII file, equal the declared point count and layout.
// A file that does not satisfy every check is rejected with an error naming the
// file and the reason. After the backend read, the number of returned points
// must equal the declared count.
//
// Non-finite coordinates are preserved: binary PLY and PCD and ASCII PCD keep
// NaN and Inf, and ASCII PLY keeps `nan`. The backend rejects an ASCII PLY that
// contains `inf` (observed with Open3D 0.19.0); the adapter detects the token
// and reports this limitation explicitly. Point order is the file order.
// Neither the backend nor the adapter removes, reorders or repairs a point
// (`remove_nan_points` and `remove_infinite_points` are false).
//
// Open3D reports failure as a boolean only, so no byte offset or line is
// available for a backend failure. The backend's RPly library may additionally
// write its own diagnostic to standard error.
//
// Coordinates are returned as stored in the file (no unit conversion), widened
// to double. On failure the output is left unchanged.

#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/status.hpp"

namespace scan_to_cad {

[[nodiscard]] Status read_point_cloud_arrays(const std::string& path,
                                             std::vector<Eigen::Vector3d>& points);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_POINT_CLOUD_READER_HPP
