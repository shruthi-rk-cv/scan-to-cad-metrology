#include "inspection/defect_regions.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "adapters/nearest_neighbor_index.hpp"
#include "core/point_cloud.hpp"

namespace scan_to_cad {

namespace {

Status failure(const std::string& what) {
    return Status::error("defect grouping: " + what);
}

// Union-find over local candidate indices. The smaller root always survives,
// so the root of a component is its smallest local (hence scan) index.
class DisjointSets {
public:
    explicit DisjointSets(std::size_t n) : parent_(n) {
        for (std::size_t i = 0; i < n; ++i) parent_[i] = i;
    }
    std::size_t find(std::size_t x) {
        std::size_t root = x;
        while (parent_[root] != root) root = parent_[root];
        while (parent_[x] != root) {
            const std::size_t next = parent_[x];
            parent_[x] = root;
            x = next;
        }
        return root;
    }
    void unite(std::size_t a, std::size_t b) {
        const std::size_t ra = find(a);
        const std::size_t rb = find(b);
        if (ra == rb) return;
        if (ra < rb) parent_[rb] = ra; else parent_[ra] = rb;
    }

private:
    std::vector<std::size_t> parent_;
};

Status describe_region(const std::vector<std::size_t>& members,  // scan indices, ascending
                       std::size_t region_id,
                       const UnsignedDeviationResult& u,
                       const SignedDeviationResult& g, DefectRegion& r) {
    r = DefectRegion();
    r.region_id = region_id;
    r.point_indices = members;
    r.point_count = members.size();
    Eigen::Vector3d sum = Eigen::Vector3d::Zero();
    double abs_sum = 0.0;
    bool first = true;
    for (const std::size_t idx : members) {
        const SurfaceMeasurement& m = *u.points[idx].measurement;
        const PointSignedDeviation& s = g.points[idx];
        sum += m.closest_cad_mm;
        abs_sum += m.distance_mm;
        if (first) {
            r.bbox_min_cad_mm = m.closest_cad_mm;
            r.bbox_max_cad_mm = m.closest_cad_mm;
            r.peak_abs_deviation_mm = m.distance_mm;
            r.peak_point_index = idx;
            first = false;
        } else {
            r.bbox_min_cad_mm = r.bbox_min_cad_mm.cwiseMin(m.closest_cad_mm);
            r.bbox_max_cad_mm = r.bbox_max_cad_mm.cwiseMax(m.closest_cad_mm);
            // Strictly greater: a tie keeps the smallest scan index.
            if (m.distance_mm > r.peak_abs_deviation_mm) {
                r.peak_abs_deviation_mm = m.distance_mm;
                r.peak_point_index = idx;
            }
        }
        switch (s.sign_state) {
            case SignState::Determined: {
                if (!s.signed_measurement) {
                    return failure("a Determined record has no signed value");
                }
                const double d = s.signed_measurement->signed_distance_mm;
                ++r.n_sign_determined;
                if (d > 0.0) ++r.n_positive;
                if (d < 0.0) ++r.n_negative;
                if (!r.max_signed_mm || d > *r.max_signed_mm) r.max_signed_mm = d;
                if (!r.min_signed_mm || d < *r.min_signed_mm) r.min_signed_mm = d;
                break;
            }
            case SignState::Ambiguous: ++r.n_sign_ambiguous; break;
            case SignState::NotAttempted: ++r.n_sign_not_attempted; break;
            case SignState::NoUnsignedMeasurement:
                return failure("a candidate has no unsigned measurement");
        }
    }
    const double n = static_cast<double>(members.size());
    r.centroid_cad_mm = sum / n;
    r.mean_abs_deviation_mm = abs_sum / n;
    if (!r.centroid_cad_mm.allFinite() || !std::isfinite(r.mean_abs_deviation_mm) ||
        !std::isfinite(r.peak_abs_deviation_mm)) {
        return failure("a region descriptor is not finite");
    }
    if (r.n_sign_determined == 0) {
        r.direction = RegionDirection::Undetermined;
    } else if (r.n_positive > 0 && r.n_negative > 0) {
        r.direction = RegionDirection::Mixed;
    } else if (r.n_positive > 0) {
        r.direction = RegionDirection::Positive;
    } else if (r.n_negative > 0) {
        r.direction = RegionDirection::Negative;
    } else {
        r.direction = RegionDirection::Undetermined;  // determined values all zero
    }
    return Status::ok();
}

}  // namespace

Status group_defect_regions(const UnsignedDeviationResult& unsigned_result,
                            const SignedDeviationResult& signed_result,
                            const ToleranceClassificationResult& classification,
                            const InspectionPopulation& population,
                            const DefectGroupingParameters& parameters,
                            DefectRegionAnalysis& out) {
    if (!std::isfinite(parameters.cluster_radius_mm) || parameters.cluster_radius_mm <= 0.0) {
        return failure("cluster_radius_mm must be finite and positive");
    }
    if (parameters.min_region_points < 1) {
        return failure("min_region_points must be at least 1");
    }
    const Status structure = check_classification_structure(unsigned_result, classification);
    if (!structure.is_ok()) {
        return structure;
    }
    const std::size_t n = unsigned_result.points.size();
    if (signed_result.points.size() != n || population.dispositions.size() != n ||
        population.ledger.input_points != n) {
        return failure("the inputs have different sizes");
    }
    if (population.mesh_fingerprint != unsigned_result.mesh_fingerprint) {
        return failure("the population and measurements refer to different meshes");
    }

    std::vector<std::size_t> candidates;  // scan indices, ascending
    for (std::size_t i = 0; i < n; ++i) {
        if (signed_result.points[i].index != i) {
            return failure("signed record index differs from position");
        }
        if (population.dispositions[i] == PointDisposition::Evaluated &&
            classification.points[i].state == ToleranceState::OutOfTolerance) {
            candidates.push_back(i);
        }
    }
    if (candidates.size() != population.ledger.out_of_tolerance) {
        return failure("the candidate count differs from the population ledger");
    }

    DefectRegionAnalysis a;
    a.mesh_fingerprint = unsigned_result.mesh_fingerprint;
    a.input_points = n;
    a.parameters = parameters;
    a.candidate_points = candidates.size();

    if (!candidates.empty()) {
        std::vector<Eigen::Vector3d> positions;
        positions.reserve(candidates.size());
        for (const std::size_t idx : candidates) {
            positions.push_back(unsigned_result.points[idx].measurement->closest_cad_mm);
        }
        PointCloud cloud;
        Status st = PointCloud::from_points(positions, cloud);
        if (!st.is_ok()) return st;
        NearestNeighborIndex index;
        NearestNeighborOutcome outcome = NearestNeighborOutcome::BackendFailure;
        st = NearestNeighborIndex::build(cloud, index, outcome);
        if (!st.is_ok()) return st;

        DisjointSets sets(candidates.size());
        std::vector<std::size_t> neighbours;
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            st = index.radius_neighbors(positions[i], parameters.cluster_radius_mm,
                                        neighbours, outcome);
            if (!st.is_ok()) return st;
            for (const std::size_t j : neighbours) {
                sets.unite(i, j);
            }
        }

        // Components in ascending order of their smallest member.
        std::vector<std::size_t> component_of(candidates.size(), 0);
        std::vector<std::vector<std::size_t>> members;  // scan indices per component
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            if (sets.find(i) == i) {
                component_of[i] = members.size();
                members.emplace_back();
            }
        }
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            members[component_of[sets.find(i)]].push_back(candidates[i]);
        }
        a.candidate_components = members.size();
        for (const std::vector<std::size_t>& m : members) {
            if (m.size() >= parameters.min_region_points) {
                DefectRegion r;
                st = describe_region(m, a.regions.size(), unsigned_result, signed_result, r);
                if (!st.is_ok()) return st;
                a.points_in_regions += r.point_count;
                a.regions.push_back(std::move(r));
            } else if (m.size() == 1) {
                a.isolated_point_indices.push_back(m.front());
            } else {
                a.undersupported_point_indices.insert(a.undersupported_point_indices.end(),
                                                      m.begin(), m.end());
            }
        }
        std::sort(a.undersupported_point_indices.begin(), a.undersupported_point_indices.end());
        std::sort(a.isolated_point_indices.begin(), a.isolated_point_indices.end());
    }

    if (a.candidate_points != a.points_in_regions + a.unsupported_points()) {
        return failure("an accounting identity does not hold");
    }
    out = std::move(a);
    return Status::ok();
}

}  // namespace scan_to_cad
