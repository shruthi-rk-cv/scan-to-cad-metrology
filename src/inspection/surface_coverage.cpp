#include "inspection/surface_coverage.hpp"

#include <cmath>
#include <string>
#include <utility>

#include "adapters/nearest_neighbor_index.hpp"
#include "cad/surface_sampling.hpp"
#include "core/point_cloud.hpp"

namespace scan_to_cad {

namespace {

Status failure(const std::string& what) {
    return Status::error("surface coverage: " + what);
}

}  // namespace

Status estimate_surface_coverage(const TriangleMesh& mesh,
                                 const UnsignedDeviationResult& unsigned_result,
                                 const InspectionPopulation& population,
                                 const std::optional<InspectionRegion>& region,
                                 const CoverageParameters& p, CoverageResult& out) {
    if (p.reference_sample_count < 1) {
        return failure("reference_sample_count must be at least 1");
    }
    if (!std::isfinite(p.support_radius_mm) || p.support_radius_mm <= 0.0) {
        return failure("support_radius_mm must be finite and positive");
    }
    if (p.min_support_points < 1) {
        return failure("min_support_points must be at least 1");
    }
    if (!(p.min_coverage_fraction > 0.0) || !(p.min_coverage_fraction <= 1.0)) {
        return failure("min_coverage_fraction must lie in (0, 1]");
    }
    const std::size_t n = unsigned_result.points.size();
    if (n == 0 || population.dispositions.size() != n || population.ledger.input_points != n) {
        return failure("the population and measurements have different sizes");
    }
    const std::uint64_t fingerprint = mesh_fingerprint(mesh);
    if (fingerprint != unsigned_result.mesh_fingerprint ||
        fingerprint != population.mesh_fingerprint) {
        return failure("the mesh differs from the one the measurements refer to");
    }

    // Support points: valid, evaluated closest correspondences.
    std::vector<Eigen::Vector3d> support;
    for (std::size_t i = 0; i < n; ++i) {
        const PointDeviation& u = unsigned_result.points[i];
        if (population.dispositions[i] == PointDisposition::Evaluated && u.is_valid()) {
            support.push_back(u.measurement->closest_cad_mm);
        }
    }
    if (support.size() != population.ledger.measured_in_roi()) {
        return failure("the support count differs from the population ledger");
    }

    SurfaceSamples samples;
    Status st = sample_surface(mesh, p.reference_sample_count, p.sampling_seed, samples);
    if (!st.is_ok()) {
        return st;
    }

    CoverageResult r;
    r.mesh_fingerprint = fingerprint;
    r.input_points = n;
    r.parameters = p;
    r.reference_samples = p.reference_sample_count;
    r.support_points = support.size();

    NearestNeighborIndex index;
    if (!support.empty()) {
        PointCloud cloud;
        st = PointCloud::from_points(support, cloud);
        if (!st.is_ok()) return st;
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        st = NearestNeighborIndex::build(cloud, index, outcome);
        if (!st.is_ok()) return st;
    }

    std::vector<std::size_t> neighbours;
    for (std::size_t s = 0; s < samples.points.size(); ++s) {
        const Eigen::Vector3d position = samples.points.point_mm(s);
        if (region && !region->contains(position)) {
            continue;
        }
        ++r.samples_in_roi;
        std::size_t count = 0;
        if (index.is_built()) {
            NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
            st = index.radius_neighbors(position, p.support_radius_mm, neighbours, outcome);
            if (!st.is_ok()) return st;
            count = neighbours.size();
        }
        if (count >= p.min_support_points) {
            ++r.supported_samples;
        } else {
            r.unobserved.push_back({s, samples.face_index[s], position, count});
        }
    }

    if (r.samples_in_roi == 0) {
        r.status = CoverageStatus::EmptyRequiredSurface;
    } else {
        r.coverage_fraction = static_cast<double>(r.supported_samples) /
                              static_cast<double>(r.samples_in_roi);
        if (r.support_points == 0) {
            r.status = CoverageStatus::NoValidMeasurements;
        } else if (*r.coverage_fraction >= p.min_coverage_fraction) {
            r.status = CoverageStatus::Sufficient;
        } else {
            r.status = CoverageStatus::BelowMinimum;
        }
    }
    if (r.supported_samples + r.unobserved.size() != r.samples_in_roi) {
        return failure("an accounting identity does not hold");
    }
    out = std::move(r);
    return Status::ok();
}

}  // namespace scan_to_cad
