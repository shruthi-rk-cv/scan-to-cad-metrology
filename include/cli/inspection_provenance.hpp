#ifndef SCAN_TO_CAD_CLI_INSPECTION_PROVENANCE_HPP
#define SCAN_TO_CAD_CLI_INSPECTION_PROVENANCE_HPP

// Provenance of one `inspect` run (SPEC §7 step 5, §14, §17, §18.1, §18.5):
// effective parameters, software versions, command-line normalization and the
// unit plausibility check. Nothing here changes a measurement, a threshold or
// a registration parameter.
//
// Unit plausibility check (SPEC §17). One-sided geometric diagnostic, not a
// reliable general unit-mismatch detector. With r = d_scan / d_cad (the
// diagonals of the axis-aligned bounding boxes, in mm after conversion with
// the declared units), an axis-aligned box diagonal of a point set never
// exceeds sqrt(3) times its diameter. For a noise-free scan that is a subset
// of the reference geometry under a rigid transformation, the scan diameter is
// at most the CAD diameter, which is at most the CAD box diagonal, so
// r <= sqrt(3). The bound sqrt(3) is derived, not tuned. r > sqrt(3) is a
// SUSPECTED mismatch only: noise, clutter, outliers and genuine geometric
// changes can trigger it. The opposite direction (a small r) is not evidence of
// a mismatch (partial scans are legitimately small) and no lower threshold is
// applied. The check cannot say which declared unit is wrong; nothing is
// rescaled and no declared unit is changed.

#include <string>
#include <vector>

#include "cad/mesh_geometry.hpp"
#include "cli/inspection_config.hpp"
#include "core/point_cloud.hpp"
#include "core/status.hpp"
#include "core/units.hpp"
#include "report/inspection_manifest.hpp"
#include "report/inspection_report.hpp"

namespace scan_to_cad {

[[nodiscard]] const char* length_unit_label(LengthUnit u);

// Active parameters only: configuration values of the method that runs, with
// the optional features present only when enabled. Dotted names follow the
// configuration schema. The numerical coordinate scale (SPEC §8.3), derived by
// the workflow, is appended by the caller as "derived.coordinate_scale_mm".
[[nodiscard]] std::vector<ParameterEntry> effective_parameters(const InspectionConfig& c);

// Never fails: unavailable inputs give status "NOT_AVAILABLE" with the reason.
[[nodiscard]] UnitCheckReport evaluate_unit_check(const MeshBounds& cad_bounds,
                                                  const PointCloud& scan, LengthUnit cad_unit,
                                                  LengthUnit scan_unit, UnitMismatchAction action);

// Software and environment of this build (actual values; "unknown" only where
// the build supplied nothing).
[[nodiscard]] ManifestSoftware current_software();
[[nodiscard]] VersionInfo current_versions();
[[nodiscard]] std::optional<std::string> omp_num_threads_environment();

// Hashes a file into an input record (SPEC §18.5). The record describes the
// bytes read at call time.
[[nodiscard]] Status hash_input_file(const std::string& path, InputFileRecord& out);

// Re-hashes `path` and requires size and SHA-256 to equal `before`. Detects a
// modification between the two hashings; it is NOT an immutable snapshot and
// does not exclude every concurrent modification (a file may change after this
// check, or between its hashing and its loading).
[[nodiscard]] Status verify_input_unchanged(const std::string& path, const InputFileRecord& before);

// Arguments after the program name, with the value of every path-valued flag
// (--cad, --scan, --config, --out-dir) reduced to its base name.
[[nodiscard]] std::vector<std::string> normalize_command_line(const std::vector<std::string>& args);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_INSPECTION_PROVENANCE_HPP
