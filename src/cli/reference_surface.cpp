#include "cli/reference_surface.hpp"

#include <filesystem>
#include <system_error>
#include <utility>

#include "cad/surface_sampling.hpp"
#include "cad/triangle_mesh.hpp"
#include "io/ply_writer.hpp"
#include "io/stl_loader.hpp"

namespace scan_to_cad {

namespace {

bool refers_to_same_file(const std::string& a, const std::string& b) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (fs::exists(a, ec) && fs::exists(b, ec)) {
        const bool same = fs::equivalent(a, b, ec);
        if (!ec && same) {
            return true;
        }
    }
    std::error_code ec_a, ec_b;
    return fs::weakly_canonical(a, ec_a) == fs::weakly_canonical(b, ec_b) &&
           !ec_a && !ec_b;
}

}  // namespace

Status run_reference_surface(const ReferenceSurfaceConfig& config,
                             ReferenceSurfaceResult& result) {
    if (refers_to_same_file(config.cad_path, config.output_path)) {
        return Status::error("output path refers to the input CAD file (" +
                             config.output_path + ")");
    }

    TriangleMesh mesh;
    Status s = load_stl(config.cad_path, config.unit, mesh);
    if (!s.is_ok()) {
        return s;
    }

    MeshValidationReport report;
    s = validate_mesh(mesh, report);
    if (!s.is_ok()) {
        return s;
    }

    SurfaceSamples samples;
    s = sample_surface(mesh, config.sample_count, config.seed, samples);
    if (!s.is_ok()) {
        return s;
    }

    s = write_ply_point_cloud(config.output_path, samples.points);
    if (!s.is_ok()) {
        return s;
    }

    result.validation = std::move(report);
    result.sample_count = samples.points.size();
    result.seed = samples.seed;
    result.output_path = config.output_path;
    return Status::ok();
}

}  // namespace scan_to_cad
