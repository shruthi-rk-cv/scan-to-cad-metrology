#ifndef SCAN_TO_CAD_CLI_SIMULATE_SCAN_HPP
#define SCAN_TO_CAD_CLI_SIMULATE_SCAN_HPP

// Synthetic scan generation workflow (SPEC §6.9, §10, §14).
//
// Loads and validates the CAD reference, determines the true transform
// (explicit or sampled, SPEC §10.2), generates the imperfect scan and writes
//   <out_dir>/scan.ply
//   <out_dir>/simulation/ground_truth.csv
//   <out_dir>/simulation/simulation_manifest.json
// The ground-truth files are validation-only artifacts (SPEC §10.4).
//
// Output safety: none of the three artifact paths may exist (symbolic links,
// dangling or not, and directories included), `<out_dir>/simulation` must be
// absent or a real directory, and no artifact path may refer to the CAD file.
// Existing entries are never replaced. On failure only entries created by the
// invocation are removed; entries that cannot be removed are listed in
// `incomplete_paths` and named in the error message. The manifest is written
// last.
//
// Error classification (SPEC §6.9). Status carries no category, so
// SimulateErrorKind is assigned by the workflow stage that failed: path,
// CAD loading and validation, transform and scan-generation failures are
// INPUT_OR_CONFIG; serialization, directory creation, write and unexpected
// failures are INTERNAL. A failure inside simulate_scan that is not caused by
// the input (for example memory exhaustion) is therefore reported as
// INPUT_OR_CONFIG. The Status type is intentionally not extended for this.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "cad/mesh_validation.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "sim/defect_injection.hpp"
#include "sim/scan_simulator.hpp"
#include "sim/transform_sampling.hpp"

namespace scan_to_cad {

enum class TransformMode { EXPLICIT, SAMPLED };
enum class SimulateErrorKind { NONE, INPUT_OR_CONFIG, INTERNAL };

struct SimulateScanConfig {
    std::string cad_path;
    LengthUnit cad_unit = LengthUnit::Millimetre;
    std::string cad_unit_label;  // "mm"|"cm"|"m"|"um"|"in", recorded in the manifest
    std::string out_dir;
    std::size_t sample_count = 0;
    std::uint64_t seed = 0;           // sampling seed (SimulationConfig::seed)
    double rotation_tolerance = 0.0;  // finite, >= 0; used in both transform modes
    TransformMode transform_mode = TransformMode::EXPLICIT;
    RigidTransform explicit_T_scan_to_cad;  // EXPLICIT only, already validated
    TransformSamplingConfig sampling;       // SAMPLED only; rotation_tolerance is overwritten
    std::vector<DefectSpec> defects;
    ScannerImperfections imperfections;  // unused seeds hold 0 and are reported as inactive
};

struct SimulateScanResult {
    SimulateErrorKind error_kind = SimulateErrorKind::NONE;
    MeshValidationReport validation;  // warnings only, never a failure
    RigidTransform T_scan_to_cad_true;
    std::size_t rotation_attempts = 0;  // SAMPLED only
    std::size_t scan_point_count = 0;
    ScannerRealization realization;
    std::string scan_path, ground_truth_path, manifest_path;  // set on success
    std::vector<std::string> incomplete_paths;  // entries that could not be removed after a failure
};

// Publishes `cloud` as the PLY file `target` without ever replacing an
// existing entry (a file, a directory or a symbolic link, dangling or not).
// The existing PLY writer serialises into a private staging directory created
// next to `target`; the staged file is then linked into place and the staging
// entries are removed. On failure `target` is left exactly as it was, and
// staging entries that could not be removed are appended to `leftovers`. The
// parent directory must exist. Used by run_simulate_scan; exposed for testing.
[[nodiscard]] Status publish_ply_no_replace(const std::string& target,
                                            const PointCloud& cloud,
                                            std::vector<std::string>& leftovers);

[[nodiscard]] Status run_simulate_scan(const SimulateScanConfig& config,
                                       SimulateScanResult& result);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_SIMULATE_SCAN_HPP
