#ifndef SCAN_TO_CAD_REPORT_INSPECTION_MANIFEST_HPP
#define SCAN_TO_CAD_REPORT_INSPECTION_MANIFEST_HPP

// Inspection manifest (SPEC §5.1, §7 step 5, §14, §18.5): run provenance for
// reproducibility. Pure serializer; no file I/O, no timestamps, no host or
// user names, no absolute paths, no timings, and no simulator ground truth
// (SPEC §10.4). The scientific effective parameters are in result.json
// (SPEC §18.1) and are not repeated here; the manifest identifies the
// configuration by file name and SHA-256.
//
// Command line. `command_line` is the argument vector after path-valued flags
// were normalized to their base names (`path_policy`: "BASENAME_ONLY"). It is
// NOT the verbatim command line. Normalization keeps absolute paths (and user
// names inside them) out of the artifact and makes repeated runs in different
// directories comparable.
//
// Determinism. `determinism.expectation` states the SPEC §14 expectation under
// controlled conditions; it is not an unconditional guarantee. The recorded
// OMP_NUM_THREADS setting is an environment setting; it is not proof that
// every dependency executed single-threaded.

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/status.hpp"
#include "deviation/signed_deviation.hpp"
#include "report/inspection_report.hpp"

namespace scan_to_cad {

struct ManifestSoftware {
    std::string project;
    std::string open3d;      // "unknown" only when the build could not supply it
    std::string eigen;
    std::string compiler;
    std::string build_type;  // empty: not specified by the build
    std::string cxx_standard;
};

struct InspectionManifestInput {
    InputProvenance inputs;
    std::vector<std::string> command_line;  // normalized, see above
    std::string scan_source_declared;       // "REAL" or "SYNTHETIC"
    // Known configured seeds: name and value (for example ransac_seed).
    std::vector<std::pair<std::string, std::uint64_t>> seeds;
    DeviationModeDecision deviation_mode;   // CAD fact, independent of registration
    ManifestSoftware software;
    std::optional<std::string> omp_num_threads_env;  // absent: variable not set
    // Total interpreted input-modification check performed before publication.
    bool inputs_rechecked_before_publication = false;
};

// Errors: a malformed hash, a non-finite value, invalid UTF-8.
[[nodiscard]] Status serialize_inspection_manifest(const InspectionManifestInput& in,
                                                   std::string& out);

// Structural validation of manifest text before publication (strict JSON,
// schema_version 1, the three input hashes present).
[[nodiscard]] Status validate_manifest_text(const std::string& text);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_INSPECTION_MANIFEST_HPP
