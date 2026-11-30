#ifndef SCAN_TO_CAD_ADAPTERS_NEAREST_NEIGHBOR_INDEX_HPP
#define SCAN_TO_CAD_ADAPTERS_NEAREST_NEIGHBOR_INDEX_HPP

// Nearest-neighbour search over a fixed target point set (SPEC §6.10, §24 D1).
// Wraps open3d::geometry::KDTreeFlann; this header exposes no Open3D types and
// only the implementation file includes Open3D headers (SPEC §3.2).
//
// Ownership
// ---------
// build() copies the target coordinates into the index. The index owns its
// data and does not depend on the lifetime of the PointCloud it was built
// from. The class is move-only; a moved-from index reports is_built() == false.
// The target index reported by nearest() is the zero-based position in the
// PointCloud given to build(); nothing is filtered, reordered or deduplicated.
// The returned target coordinates are read from the index's own data.
//
// Ties
// ----
// When several target points are equidistant from a query, which one is
// returned is unspecified by Open3D. It is deterministic for a given build,
// data set and query, but is not guaranteed across Open3D versions. The
// squared distance is the reproducible quantity. No canonical tie-break is
// applied.
//
// Radius query
// ------------
// radius_neighbors() returns every indexed point whose squared distance to the
// query, computed in double as dx*dx + dy*dy + dz*dz, does not exceed
// radius_mm * radius_mm (inclusive boundary), as zero-based indices in
// ascending order. The query point itself is returned when it is indexed
// (duplicate coordinates are all returned). The backend is queried with a
// slightly larger radius (relative margin kRadiusCandidateMargin, covering
// the rounding difference between the backend's and this module's squared
// distance) and the candidates are filtered exactly in double; the filter
// alone decides membership. Completeness relies on the backend returning every
// point whose own squared distance is below the enlarged squared radius; this
// is established by the boundary tests against a brute-force reference, not
// proven for every input. Supported radii: finite, radius_mm^2 a normal
// positive double (>= DBL_MIN), and the enlarged squared radius finite; any
// other radius is InvalidInput. A point whose squared distance overflows is
// never within a supported radius. The backend ordering and tie behaviour do
// not influence the result.
//
// Failure
// -------
// Every failure returns an error Status and sets the typed outcome; callers
// must not parse messages. On failure the output object is left unchanged.
// The outcome argument is always assigned.

#include <cstddef>
#include <memory>
#include <vector>

#include <Eigen/Core>

#include "core/point_cloud.hpp"
#include "core/status.hpp"

namespace scan_to_cad {

enum class NearestNeighborOutcome {
    Success,
    // Empty target, target larger than the backend index range, an unbuilt
    // index, or similar caller error.
    InvalidInput,
    // build(): a non-finite target coordinate. nearest(): a non-finite query
    // coordinate, or a non-finite squared distance (arithmetic overflow).
    NonFinite,
    // The backend threw, reported failure, or returned an inconsistent
    // result (wrong result count, index out of range, negative distance).
    BackendFailure
};

struct NearestNeighbor {
    std::size_t target_index = 0;           // position in the indexed cloud
    Eigen::Vector3d target_point_mm = Eigen::Vector3d::Zero();  // mm
    double squared_distance_mm2 = 0.0;      // mm^2, finite and >= 0
};

class NearestNeighborIndex {
public:
    NearestNeighborIndex();
    ~NearestNeighborIndex();
    NearestNeighborIndex(NearestNeighborIndex&&) noexcept;
    NearestNeighborIndex& operator=(NearestNeighborIndex&&) noexcept;
    NearestNeighborIndex(const NearestNeighborIndex&) = delete;
    NearestNeighborIndex& operator=(const NearestNeighborIndex&) = delete;

    // Builds the index over `target_mm`. Fails (and leaves `out` unchanged)
    // for an empty cloud, a cloud too large for the backend, or any
    // non-finite coordinate (reported with the first offending index in the
    // message; points are never dropped, so indices stay valid).
    [[nodiscard]] static Status build(const PointCloud& target_mm,
                                      NearestNeighborIndex& out,
                                      NearestNeighborOutcome& outcome);

    [[nodiscard]] bool is_built() const;
    // Number of indexed target points; 0 when not built.
    [[nodiscard]] std::size_t size() const;

    // Nearest indexed point to `query_mm` (mm). Does not modify the index.
    [[nodiscard]] Status nearest(const Eigen::Vector3d& query_mm,
                                 NearestNeighbor& out,
                                 NearestNeighborOutcome& outcome) const;

    // Relative enlargement of the backend query radius (see above).
    static constexpr double kRadiusCandidateMargin = 16.0 * 2.220446049250313e-16;

    [[nodiscard]] Status radius_neighbors(const Eigen::Vector3d& query_mm,
                                          double radius_mm,
                                          std::vector<std::size_t>& indices,
                                          NearestNeighborOutcome& outcome) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_ADAPTERS_NEAREST_NEIGHBOR_INDEX_HPP
