#ifndef SCAN_TO_CAD_CLI_SIMULATION_RECORDS_HPP
#define SCAN_TO_CAD_CLI_SIMULATION_RECORDS_HPP

// Serializers for the simulation ground-truth CSV and manifest (SPEC §10.3,
// §14, §17). Pure functions: no file I/O, no timestamps, no absolute paths.
// Output is deterministic: fixed field and row order, LF line endings,
// locale-independent number formatting. On error the output string is left
// unchanged and nothing is emitted. No NaN or Inf is ever written.

#include <cstddef>
#include <cstdint>
#include <string>

#include "cli/simulate_scan.hpp"
#include "core/status.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"

namespace scan_to_cad {

struct CadIdentity {
    std::string file_name;  // base name only
    std::uint64_t file_size_bytes = 0;
    std::string declared_unit;
    std::size_t vertex_count = 0;
    std::size_t triangle_count = 0;
};

struct TransformProvenance {
    TransformMode mode = TransformMode::EXPLICIT;
    double rotation_tolerance = 0.0;
    TransformSamplingConfig sampling;  // meaningful only when mode == SAMPLED
    std::size_t rotation_attempts = 0;  // SAMPLED only
};

struct LibraryVersions {
    std::string open3d;
    std::string eigen;
};

struct SimulationManifestInput {
    CadIdentity cad;
    TransformProvenance transform;
    LibraryVersions versions;
    std::string scan_file_name;  // "scan.ply"
    std::size_t scan_point_count = 0;
    const ScannerSimulationGroundTruth* truth = nullptr;  // required
};

// One row per scan point in scan order. Columns: index, gt_role,
// gt_cad_face, gt_cad_barycentric_u/v/w, gt_defect_displacement_mm,
// gt_defect_id. INLIER fields are resolved through source_sample_index;
// OUTLIER rows carry empty fields. Errors: inconsistent truth (array sizes,
// roles, correspondence, counts), non-finite value, invalid defect id.
[[nodiscard]] Status serialize_ground_truth_csv(
    const ScannerSimulationGroundTruth& truth, std::size_t scan_point_count,
    std::string& csv_out);

// JSON manifest with deterministic key order. Same consistency checks as the
// CSV serializer; additionally rejects non-finite values and invalid UTF-8.
[[nodiscard]] Status serialize_simulation_manifest(
    const SimulationManifestInput& input, std::string& json_out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_SIMULATION_RECORDS_HPP
