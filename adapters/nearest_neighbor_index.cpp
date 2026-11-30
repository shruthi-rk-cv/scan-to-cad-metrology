// Nearest-neighbour index over a fixed target point set (SPEC §6.10, §24 D1).
// This is the only translation unit of the index that includes Open3D headers
// (SPEC §3.2).

#include "adapters/nearest_neighbor_index.hpp"

#include <climits>
#include <cmath>
#include <algorithm>
#include <cfloat>
#include <exception>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <open3d/geometry/KDTreeFlann.h>

namespace scan_to_cad {

namespace {

void set_outcome(NearestNeighborOutcome& outcome, NearestNeighborOutcome value) {
    outcome = value;
}

}  // namespace

// KDTreeFlann is neither copyable nor movable and its search structure refers
// into its own data_, so the object is pinned on the heap. The derived struct
// exposes the protected data_ (3 x N, column i = target point i) so the index
// keeps a single persistent copy of the coordinates.
struct NearestNeighborIndex::Impl : public open3d::geometry::KDTreeFlann {
    Impl() = default;

    [[nodiscard]] const Eigen::MatrixXd& data() const { return data_; }
};

NearestNeighborIndex::NearestNeighborIndex() = default;
NearestNeighborIndex::~NearestNeighborIndex() = default;
NearestNeighborIndex::NearestNeighborIndex(NearestNeighborIndex&&) noexcept = default;
NearestNeighborIndex& NearestNeighborIndex::operator=(
    NearestNeighborIndex&&) noexcept = default;

bool NearestNeighborIndex::is_built() const { return impl_ != nullptr; }

std::size_t NearestNeighborIndex::size() const {
    if (!impl_) return 0;
    return static_cast<std::size_t>(impl_->data().cols());
}

Status NearestNeighborIndex::build(const PointCloud& target_mm,
                                   NearestNeighborIndex& out,
                                   NearestNeighborOutcome& outcome) {
    const std::size_t n = target_mm.size();
    if (n == 0) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error("nearest-neighbour index: target cloud is empty");
    }
    if (n > static_cast<std::size_t>(INT_MAX)) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error(
            "nearest-neighbour index: target cloud exceeds the backend index range");
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (!target_mm.is_finite(i)) {
            set_outcome(outcome, NearestNeighborOutcome::NonFinite);
            return Status::error(
                "nearest-neighbour index: non-finite target coordinate at index " +
                std::to_string(i));
        }
    }

    try {
        std::unique_ptr<Impl> impl(new Impl());
        {
            // Transient copy; Open3D keeps its own copy and this one is freed
            // when the scope ends.
            Eigen::MatrixXd data(3, static_cast<Eigen::Index>(n));
            for (std::size_t i = 0; i < n; ++i) {
                data.col(static_cast<Eigen::Index>(i)) = target_mm.point_mm(i);
            }
            if (!impl->SetMatrixData(data)) {
                set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
                return Status::error(
                    "nearest-neighbour index: backend failed to build the search tree");
            }
        }
        if (static_cast<std::size_t>(impl->data().cols()) != n) {
            set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
            return Status::error(
                "nearest-neighbour index: backend point count differs from the target");
        }
        out.impl_ = std::move(impl);
    } catch (const std::exception& e) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error(
            std::string("nearest-neighbour index: backend exception during build: ") +
            e.what());
    } catch (...) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error(
            "nearest-neighbour index: unknown backend exception during build");
    }

    set_outcome(outcome, NearestNeighborOutcome::Success);
    return Status::ok();
}

Status NearestNeighborIndex::nearest(const Eigen::Vector3d& query_mm,
                                     NearestNeighbor& out,
                                     NearestNeighborOutcome& outcome) const {
    if (!impl_) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error("nearest-neighbour query: index is not built");
    }
    if (!query_mm.allFinite()) {
        set_outcome(outcome, NearestNeighborOutcome::NonFinite);
        return Status::error("nearest-neighbour query: non-finite query coordinate");
    }

    try {
        std::vector<int> indices;
        std::vector<double> distance2;
        const int found = impl_->SearchKNN(query_mm, 1, indices, distance2);
        if (found == 0 && indices.empty() && distance2.empty()) {
            // The query and every indexed point are finite, so the backend
            // can return no neighbour only when every squared distance
            // overflows to Inf (observed: a candidate is admitted only when
            // its distance is below the initial worst distance, Inf).
            set_outcome(outcome, NearestNeighborOutcome::NonFinite);
            return Status::error(
                "nearest-neighbour query: no finite squared distance (overflow)");
        }
        if (found != 1 || indices.size() != 1 || distance2.size() != 1) {
            set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
            return Status::error(
                "nearest-neighbour query: backend returned an unexpected result count");
        }
        const int idx = indices[0];
        if (idx < 0 || static_cast<std::size_t>(idx) >= size()) {
            set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
            return Status::error(
                "nearest-neighbour query: backend returned an out-of-range index");
        }
        const double d2 = distance2[0];
        if (!std::isfinite(d2)) {
            set_outcome(outcome, NearestNeighborOutcome::NonFinite);
            return Status::error(
                "nearest-neighbour query: squared distance is not finite");
        }
        if (d2 < 0.0) {
            set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
            return Status::error(
                "nearest-neighbour query: backend returned a negative squared distance");
        }

        out.target_index = static_cast<std::size_t>(idx);
        out.target_point_mm = impl_->data().col(idx);
        out.squared_distance_mm2 = d2;
    } catch (const std::exception& e) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error(
            std::string("nearest-neighbour query: backend exception: ") + e.what());
    } catch (...) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error("nearest-neighbour query: unknown backend exception");
    }

    set_outcome(outcome, NearestNeighborOutcome::Success);
    return Status::ok();
}

Status NearestNeighborIndex::radius_neighbors(
    const Eigen::Vector3d& query_mm, double radius_mm,
    std::vector<std::size_t>& indices, NearestNeighborOutcome& outcome) const {
    if (!impl_) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error("radius query: index is not built");
    }
    if (!query_mm.allFinite()) {
        set_outcome(outcome, NearestNeighborOutcome::NonFinite);
        return Status::error("radius query: non-finite query coordinate");
    }
    if (!std::isfinite(radius_mm) || radius_mm <= 0.0) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error("radius query: radius must be finite and positive");
    }
    const double radius2 = radius_mm * radius_mm;
    const double query_radius = radius_mm * (1.0 + kRadiusCandidateMargin);
    const double query_radius2 = query_radius * query_radius;
    if (!(radius2 >= DBL_MIN) || !std::isfinite(radius2) ||
        !std::isfinite(query_radius2)) {
        set_outcome(outcome, NearestNeighborOutcome::InvalidInput);
        return Status::error(
            "radius query: radius is outside the supported numerical range");
    }

    std::vector<std::size_t> result;
    try {
        std::vector<int> found;
        std::vector<double> distance2;
        (void)impl_->SearchRadius(query_mm, query_radius, found, distance2);
        if (found.size() != distance2.size()) {
            set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
            return Status::error("radius query: backend returned inconsistent result sizes");
        }
        const Eigen::MatrixXd& data = impl_->data();
        result.reserve(found.size());
        for (const int idx : found) {
            if (idx < 0 || static_cast<std::size_t>(idx) >= size()) {
                set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
                return Status::error("radius query: backend returned an out-of-range index");
            }
            const double dx = data(0, idx) - query_mm.x();
            const double dy = data(1, idx) - query_mm.y();
            const double dz = data(2, idx) - query_mm.z();
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (std::isfinite(d2) && d2 <= radius2) {
                result.push_back(static_cast<std::size_t>(idx));
            }
        }
    } catch (const std::exception& e) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error(std::string("radius query: backend exception: ") + e.what());
    } catch (...) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error("radius query: unknown backend exception");
    }
    std::sort(result.begin(), result.end());
    if (std::adjacent_find(result.begin(), result.end()) != result.end()) {
        set_outcome(outcome, NearestNeighborOutcome::BackendFailure);
        return Status::error("radius query: backend returned a duplicate index");
    }
    indices = std::move(result);
    set_outcome(outcome, NearestNeighborOutcome::Success);
    return Status::ok();
}

}  // namespace scan_to_cad
