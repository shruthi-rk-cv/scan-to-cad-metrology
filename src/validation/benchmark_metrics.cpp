#include "validation/benchmark_metrics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cad/mesh_geometry.hpp"
#include "cad/surface_sampling.hpp"
#include "validation/validation_helpers.hpp"

namespace scan_to_cad::validation {

using Eigen::Vector3d;

namespace {
// Fixed seed of the symmetry-verification surface samples.
constexpr std::uint64_t kSymmetrySampleSeed = 20240917;
}  // namespace

PoseError evaluate_pose(const RigidTransform& est, const RigidTransform& ref,
                        const std::vector<Vector3d>& pts) {
    PoseError e;
    e.rotation_error_rad = rotation_error_rad(est, ref);
    e.translation_error_mm_origin_dependent =
        (est.translation_mm() - ref.translation_mm()).norm();
    const Displacement d = displacement(est, ref, pts);
    e.disp_rms_mm = d.rms_mm;
    e.disp_max_mm = d.max_mm;
    return e;
}

bool within_accuracy(const PoseError& whole_part, double h_mm, double bbox_diagonal_mm) {
    return whole_part.disp_max_mm <= h_mm &&
           whole_part.rotation_error_rad <= h_mm / bbox_diagonal_mm;
}

const char* pose_label_name(PoseLabel label) {
    switch (label) {
        case PoseLabel::TruePose: return "TRUE_POSE";
        case PoseLabel::SymmetryEquivalent: return "SYMMETRY_EQUIVALENT";
        case PoseLabel::Inaccurate: return "INACCURATE";
    }
    return "UNKNOWN";
}

const char* result_class_name(ResultClass c) {
    switch (c) {
        case ResultClass::AcceptedAccurate: return "ACCEPTED_ACCURATE";
        case ResultClass::AcceptedSymmetryEquivalent: return "ACCEPTED_SYMMETRY_EQUIVALENT";
        case ResultClass::AcceptedInaccurate: return "ACCEPTED_INACCURATE";
        case ResultClass::Rejected: return "REJECTED";
    }
    return "UNKNOWN";
}

ResultClass classify_result(bool accepted, PoseLabel label) {
    if (!accepted) return ResultClass::Rejected;
    switch (label) {
        case PoseLabel::TruePose: return ResultClass::AcceptedAccurate;
        case PoseLabel::SymmetryEquivalent: return ResultClass::AcceptedSymmetryEquivalent;
        case PoseLabel::Inaccurate: return ResultClass::AcceptedInaccurate;
    }
    return ResultClass::AcceptedInaccurate;
}

namespace {

PoseLabel label_for(const std::vector<PoseError>& whole_by_symmetry, double h_mm, double L_mm) {
    if (within_accuracy(whole_by_symmetry[0], h_mm, L_mm)) return PoseLabel::TruePose;
    for (std::size_t k = 1; k < whole_by_symmetry.size(); ++k) {
        if (within_accuracy(whole_by_symmetry[k], h_mm, L_mm)) {
            return PoseLabel::SymmetryEquivalent;
        }
    }
    return PoseLabel::Inaccurate;
}

}  // namespace

PoseAssessment assess_pose(const RigidTransform& est, const RigidTransform& T_true,
                           const std::vector<RigidTransform>& symmetries,
                           const std::vector<Vector3d>& whole_part,
                           const std::vector<Vector3d>& visible,
                           const AccuracyScales& scales) {
    PoseAssessment a;
    std::vector<PoseError> whole_by_k;
    whole_by_k.reserve(symmetries.size());
    std::vector<RigidTransform> refs;
    refs.reserve(symmetries.size());
    for (const RigidTransform& S : symmetries) {
        refs.push_back(S.compose(T_true));
        whole_by_k.push_back(evaluate_pose(est, refs.back(), whole_part));
    }
    a.raw_whole = whole_by_k[0];
    a.raw_visible = evaluate_pose(est, refs[0], visible);
    std::size_t best = 0;
    for (std::size_t k = 1; k < whole_by_k.size(); ++k) {
        if (whole_by_k[k].disp_rms_mm < whole_by_k[best].disp_rms_mm) best = k;
    }
    a.best_symmetry_index = best;
    a.adjusted_whole = whole_by_k[best];
    a.adjusted_visible = evaluate_pose(est, refs[best], visible);
    a.label_fixed_ref = label_for(whole_by_k, scales.h_fixed_ref_mm, scales.bbox_diagonal_mm);
    a.label_sampling_relative =
        label_for(whole_by_k, scales.h_sampling_relative_mm, scales.bbox_diagonal_mm);
    return a;
}

double point_triangle_distance_mm(const Vector3d& p, const Vector3d& a, const Vector3d& b,
                                  const Vector3d& c) {
    // Closest point on a triangle (Ericson, Real-Time Collision Detection).
    const Vector3d ab = b - a, ac = c - a, ap = p - a;
    const double d1 = ab.dot(ap), d2 = ac.dot(ap);
    Vector3d q;
    if (d1 <= 0.0 && d2 <= 0.0) {
        q = a;
    } else {
        const Vector3d bp = p - b;
        const double d3 = ab.dot(bp), d4 = ac.dot(bp);
        if (d3 >= 0.0 && d4 <= d3) {
            q = b;
        } else {
            const double vc = d1 * d4 - d3 * d2;
            if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
                q = a + (d1 / (d1 - d3)) * ab;
            } else {
                const Vector3d cp = p - c;
                const double d5 = ab.dot(cp), d6 = ac.dot(cp);
                if (d6 >= 0.0 && d5 <= d6) {
                    q = c;
                } else {
                    const double vb = d5 * d2 - d1 * d6;
                    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
                        q = a + (d2 / (d2 - d6)) * ac;
                    } else {
                        const double va = d3 * d6 - d5 * d4;
                        if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
                            q = b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
                        } else {
                            const double denom = 1.0 / (va + vb + vc);
                            q = a + ab * (vb * denom) + ac * (vc * denom);
                        }
                    }
                }
            }
        }
    }
    return (p - q).norm();
}

namespace {

double distance_to_surface(const TriangleMesh& mesh, const Vector3d& p) {
    double best = std::numeric_limits<double>::infinity();
    for (const auto& t : mesh.triangles()) {
        best = std::min(best, point_triangle_distance_mm(
                                  p, mesh.vertex_mm(static_cast<std::size_t>(t[0])),
                                  mesh.vertex_mm(static_cast<std::size_t>(t[1])),
                                  mesh.vertex_mm(static_cast<std::size_t>(t[2]))));
    }
    return best;
}

}  // namespace

Status verify_symmetry_candidates(const TriangleMesh& mesh, std::size_t surface_sample_count,
                                  double tolerance_mm, SymmetrySet& out) {
    if (surface_sample_count == 0 || !std::isfinite(tolerance_mm) || tolerance_mm < 0.0) {
        return Status::error("invalid symmetry verification parameters");
    }
    MeshBounds bounds;
    Status st = mesh_bounds(mesh, bounds);
    if (!st.is_ok()) return st;
    const Vector3d centre = 0.5 * (bounds.min_mm + bounds.max_mm);
    SurfaceSamples samples;
    st = sample_surface(mesh, surface_sample_count, kSymmetrySampleSeed, samples);
    if (!st.is_ok()) return st;

    SymmetrySet r;
    r.poses.emplace_back();
    r.names.emplace_back("identity");
    const char* axis_names[3] = {"rot180_about_bbox_x", "rot180_about_bbox_y",
                                 "rot180_about_bbox_z"};
    for (int k = 0; k < 3; ++k) {
        Eigen::Matrix3d R = -Eigen::Matrix3d::Identity();
        R(k, k) = 1.0;  // proper rotation by pi about axis k
        RigidTransform S;
        st = RigidTransform::from_rotation_translation(R, centre - R * centre, 1e-12, S);
        if (!st.is_ok()) return st;
        double worst = 0.0;
        for (const Vector3d& v : mesh.vertices_mm()) {
            worst = std::max(worst, distance_to_surface(mesh, S.apply(v)));
        }
        for (std::size_t i = 0; i < samples.points.size(); ++i) {
            worst = std::max(worst, distance_to_surface(mesh, S.apply(samples.points.point_mm(i))));
        }
        const bool ok = worst <= tolerance_mm;
        r.candidate_names.emplace_back(axis_names[k]);
        r.candidate_max_surface_deviation_mm.push_back(worst);
        r.candidate_verified.push_back(ok);
        if (ok) {
            r.poses.push_back(S);
            r.names.emplace_back(axis_names[k]);
        }
    }
    out = std::move(r);
    return Status::ok();
}

}  // namespace scan_to_cad::validation
