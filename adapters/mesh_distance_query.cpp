// Closest-triangle candidate selection (SPEC §6.10). This is the only
// translation unit of the index that includes Open3D headers (SPEC §3.2).

#include "adapters/mesh_distance_query.hpp"

#include <cfloat>
#include <climits>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <exception>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>

#include <open3d/core/Tensor.h>
#include <open3d/t/geometry/RaycastingScene.h>

namespace scan_to_cad {

namespace {

namespace o3c = open3d::core;
namespace o3t = open3d::t::geometry;

void set_outcome(MeshDistanceOutcome& outcome, MeshDistanceOutcome value) {
    outcome = value;
}

// Float32 value of a double coordinate; false if the result is not finite
// (overflow of a finite double, or a non-finite input).
// The range is tested before the cast: converting a double outside the float
// range is undefined behaviour in C++. A finite value above FLT_MAX in
// magnitude is rejected even if round-to-nearest would give FLT_MAX.
bool to_float(double x, float& f) {
    if (!std::isfinite(x) || std::fabs(x) > static_cast<double>(FLT_MAX)) {
        return false;
    }
    f = static_cast<float>(x);
    return std::isfinite(f);
}

// 64-bit FNV-1a over the vertex bit patterns, triangle indices and counts.
std::uint64_t mesh_fingerprint(const TriangleMesh& mesh) {
    std::uint64_t h = 1469598103934665603ull;
    const auto mix = [&h](const void* data, std::size_t n) {
        const unsigned char* b = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < n; ++i) {
            h ^= b[i];
            h *= 1099511628211ull;
        }
    };
    const std::uint64_t nv = mesh.vertex_count();
    const std::uint64_t nt = mesh.triangle_count();
    mix(&nv, sizeof nv);
    mix(&nt, sizeof nt);
    for (const Eigen::Vector3d& v : mesh.vertices_mm()) {
        for (int k = 0; k < 3; ++k) {
            const double x = v[k];
            mix(&x, sizeof x);
        }
    }
    for (const TriangleMesh::Triangle& t : mesh.triangles()) {
        for (int k = 0; k < 3; ++k) {
            const int x = t[static_cast<std::size_t>(k)];
            mix(&x, sizeof x);
        }
    }
    return h;
}

}  // namespace

struct MeshDistanceIndex::Impl {
    explicit Impl(int nthreads)
        : scene(nthreads), thread_count(nthreads) {}

    o3t::RaycastingScene scene;
    int thread_count = 0;
    uint32_t geometry_id = 0;
    std::size_t triangles = 0;
    std::uint64_t fingerprint = 0;
};

MeshDistanceIndex::MeshDistanceIndex() = default;
MeshDistanceIndex::~MeshDistanceIndex() = default;
MeshDistanceIndex::MeshDistanceIndex(MeshDistanceIndex&&) noexcept = default;
MeshDistanceIndex& MeshDistanceIndex::operator=(MeshDistanceIndex&&) noexcept =
    default;

bool MeshDistanceIndex::is_built() const { return impl_ != nullptr; }

std::size_t MeshDistanceIndex::triangle_count() const {
    return impl_ ? impl_->triangles : 0;
}

bool MeshDistanceIndex::matches(const TriangleMesh& mesh_mm) const {
    return impl_ != nullptr && impl_->triangles == mesh_mm.triangle_count() &&
           impl_->fingerprint == mesh_fingerprint(mesh_mm);
}

Status MeshDistanceIndex::build(const TriangleMesh& mesh_mm, int thread_count,
                                MeshDistanceIndex& out,
                                MeshDistanceOutcome& outcome) {
    if (thread_count < 0) {
        set_outcome(outcome, MeshDistanceOutcome::InvalidInput);
        return Status::error("mesh distance index: thread count is negative");
    }
    const std::size_t nv = mesh_mm.vertex_count();
    const std::size_t nt = mesh_mm.triangle_count();
    if (nv == 0 || nt == 0) {
        set_outcome(outcome, MeshDistanceOutcome::InvalidInput);
        return Status::error("mesh distance index: mesh is empty");
    }
    if (nv > static_cast<std::size_t>(INT_MAX) ||
        nt > static_cast<std::size_t>(INT_MAX)) {
        set_outcome(outcome, MeshDistanceOutcome::InvalidInput);
        return Status::error(
            "mesh distance index: mesh exceeds the backend index range");
    }

    // Float32 conversion of the vertices (the backend's only precision).
    std::vector<float> vf(nv * 3);
    for (std::size_t i = 0; i < nv; ++i) {
        const Eigen::Vector3d& v = mesh_mm.vertex_mm(i);
        for (int k = 0; k < 3; ++k) {
            if (!to_float(v[k], vf[3 * i + static_cast<std::size_t>(k)])) {
                set_outcome(outcome, MeshDistanceOutcome::Float32Conversion);
                return Status::error("mesh distance index: vertex " +
                                     std::to_string(i) +
                                     " is not representable in Float32");
            }
        }
    }

    // A triangle with non-zero area in double must keep non-zero area after
    // conversion (cross product evaluated in double from the converted
    // vertices). Zero-area triangles of the input are left as they are.
    std::vector<uint32_t> tf(nt * 3);
    for (std::size_t t = 0; t < nt; ++t) {
        const TriangleMesh::Triangle& tri = mesh_mm.triangle(t);
        Eigen::Vector3d d[3];
        Eigen::Vector3d f[3];
        for (int k = 0; k < 3; ++k) {
            const std::size_t vi = static_cast<std::size_t>(tri[static_cast<std::size_t>(k)]);
            d[k] = mesh_mm.vertex_mm(vi);
            f[k] = Eigen::Vector3d(vf[3 * vi], vf[3 * vi + 1], vf[3 * vi + 2]);
            tf[3 * t + static_cast<std::size_t>(k)] = static_cast<uint32_t>(vi);
        }
        const Eigen::Vector3d cd = (d[1] - d[0]).cross(d[2] - d[0]);
        const Eigen::Vector3d cf = (f[1] - f[0]).cross(f[2] - f[0]);
        const bool zero_d = cd.isZero(0.0);
        const bool zero_f = cf.isZero(0.0) || !cf.allFinite();
        if (!zero_d && zero_f) {
            set_outcome(outcome, MeshDistanceOutcome::Float32Conversion);
            return Status::error("mesh distance index: triangle " +
                                 std::to_string(t) +
                                 " is degenerate after Float32 conversion");
        }
    }

    try {
        std::unique_ptr<Impl> impl(new Impl(thread_count));
        const o3c::Tensor vt(vf, {static_cast<int64_t>(nv), 3}, o3c::Float32);
        const o3c::Tensor tt(tf, {static_cast<int64_t>(nt), 3}, o3c::UInt32);
        impl->geometry_id = impl->scene.AddTriangles(vt, tt);
        impl->triangles = nt;
        impl->fingerprint = mesh_fingerprint(mesh_mm);
        out.impl_ = std::move(impl);
    } catch (const std::exception& e) {
        set_outcome(outcome, MeshDistanceOutcome::BackendFailure);
        return Status::error(
            std::string("mesh distance index: backend exception during build: ") +
            e.what());
    } catch (...) {
        set_outcome(outcome, MeshDistanceOutcome::BackendFailure);
        return Status::error(
            "mesh distance index: unknown backend exception during build");
    }
    set_outcome(outcome, MeshDistanceOutcome::Success);
    return Status::ok();
}

Status MeshDistanceIndex::closest_faces(
    const std::vector<Eigen::Vector3d>& queries_mm,
    std::vector<std::optional<ClosestFaceCandidate>>& out,
    MeshDistanceOutcome& outcome) const {
    if (!impl_) {
        set_outcome(outcome, MeshDistanceOutcome::InvalidInput);
        return Status::error("mesh distance query: index is not built");
    }
    const std::size_t n = queries_mm.size();
    if (n > static_cast<std::size_t>(INT_MAX)) {
        set_outcome(outcome, MeshDistanceOutcome::InvalidInput);
        return Status::error("mesh distance query: too many queries");
    }
    if (n == 0) {
        out.clear();
        set_outcome(outcome, MeshDistanceOutcome::Success);
        return Status::ok();
    }

    // Queries that cannot be sent to the backend are replaced by the origin
    // in the tensor and reported as std::nullopt.
    std::vector<float> qf(n * 3, 0.0f);
    std::vector<bool> sendable(n, false);
    for (std::size_t i = 0; i < n; ++i) {
        const Eigen::Vector3d& q = queries_mm[i];
        float f[3];
        if (q.allFinite() && to_float(q[0], f[0]) && to_float(q[1], f[1]) &&
            to_float(q[2], f[2])) {
            sendable[i] = true;
            qf[3 * i] = f[0];
            qf[3 * i + 1] = f[1];
            qf[3 * i + 2] = f[2];
        }
    }

    std::vector<std::optional<ClosestFaceCandidate>> result(n);
    try {
        const o3c::Tensor qt(qf, {static_cast<int64_t>(n), 3}, o3c::Float32);
        std::unordered_map<std::string, o3c::Tensor> r =
            impl_->scene.ComputeClosestPoints(qt, impl_->thread_count);

        const auto fail = [&](const char* msg) {
            set_outcome(outcome, MeshDistanceOutcome::BackendFailure);
            return Status::error(std::string("mesh distance query: ") + msg);
        };
        const auto pts_it = r.find("points");
        const auto prim_it = r.find("primitive_ids");
        const auto geom_it = r.find("geometry_ids");
        if (pts_it == r.end() || prim_it == r.end() || geom_it == r.end()) {
            return fail("backend result is missing an expected tensor");
        }
        const int64_t ni = static_cast<int64_t>(n);
        const o3c::Tensor pts = pts_it->second.Contiguous();
        const o3c::Tensor prim = prim_it->second.Contiguous();
        const o3c::Tensor geom = geom_it->second.Contiguous();
        if (pts.GetDtype() != o3c::Float32 || prim.GetDtype() != o3c::UInt32 ||
            geom.GetDtype() != o3c::UInt32) {
            return fail("backend result has an unexpected data type");
        }
        if (!pts.GetDevice().IsCPU() || !prim.GetDevice().IsCPU() ||
            !geom.GetDevice().IsCPU()) {
            return fail("backend result is not on the CPU");
        }
        if (pts.GetShape() != o3c::SizeVector{ni, 3} ||
            prim.GetShape() != o3c::SizeVector{ni} ||
            geom.GetShape() != o3c::SizeVector{ni}) {
            return fail("backend result has an unexpected shape or count");
        }
        const float* pp = pts.GetDataPtr<float>();
        const uint32_t* pid = prim.GetDataPtr<uint32_t>();
        const uint32_t* gid = geom.GetDataPtr<uint32_t>();
        const uint32_t invalid = o3t::RaycastingScene::INVALID_ID();

        for (std::size_t i = 0; i < n; ++i) {
            if (!sendable[i]) {
                continue;
            }
            if (gid[i] == invalid && pid[i] == invalid) {
                continue;  // backend reports no surface for this query
            }
            if (gid[i] != impl_->geometry_id || pid[i] >= impl_->triangles) {
                return fail("backend returned a geometry or triangle id "
                            "outside the scene");
            }
            const Eigen::Vector3d p(pp[3 * i], pp[3 * i + 1], pp[3 * i + 2]);
            if (!p.allFinite()) {
                continue;  // no usable closest point for this query
            }
            ClosestFaceCandidate c;
            c.face = static_cast<std::size_t>(pid[i]);
            c.closest_point_mm = p;
            result[i] = c;
        }
    } catch (const std::exception& e) {
        set_outcome(outcome, MeshDistanceOutcome::BackendFailure);
        return Status::error(
            std::string("mesh distance query: backend exception: ") + e.what());
    } catch (...) {
        set_outcome(outcome, MeshDistanceOutcome::BackendFailure);
        return Status::error("mesh distance query: unknown backend exception");
    }

    out = std::move(result);
    set_outcome(outcome, MeshDistanceOutcome::Success);
    return Status::ok();
}

}  // namespace scan_to_cad
