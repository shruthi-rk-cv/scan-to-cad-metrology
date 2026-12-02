#ifndef SCAN_TO_CAD_REPORT_INSPECTION_PUBLISH_HPP
#define SCAN_TO_CAD_REPORT_INSPECTION_PUBLISH_HPP

// Publication of the inspection artifact set (SPEC §14, §17, §18).
//
// Contract
//   * The content of every artifact is produced from the validated
//     InspectionReportModel BEFORE the first file is written: the JSON and
//     HTML serializations are built and checked first. A serialization error
//     writes nothing.
//   * The target directory must exist (it is not created). Every target file
//     must not exist: a pre-existing file is refused before anything is
//     written, so that artifacts of different runs are never mixed, and it is
//     never deleted or overwritten.
//   * Order: CSV, PLY, HTML, manifest.json (when the model carries manifest
//     text; it is validated with the other content before the first write),
//     then result.json. After a registration failure only HTML, the manifest
//     and result.json are published (no CSV and no heatmap exist).
//   * Each file is written with write_file_atomic (io/atomic_file.hpp): a
//     temporary file is renamed onto the destination, so a single file is
//     either absent or complete. This is individual-file atomicity only. The
//     set as a whole is NOT published transactionally and the function is not
//     safe against concurrent writers or against a crash between two files.
//   * result.json is the completion marker: the set is complete if and only
//     if result.json exists in the directory it was published to. A directory
//     holding the other artifacts without result.json is an incomplete set.
//   * On a failure after some files were written, only the files created by
//     THIS call are removed. The result records for every expected artifact
//     whether it was written, failed, was not attempted, was removed, or
//     could not be removed (orphaned). Unrelated and pre-existing files are
//     never touched.

#include <functional>
#include <string>
#include <vector>

#include "core/status.hpp"
#include "report/inspection_report.hpp"

namespace scan_to_cad {

enum class ArtifactState { NotAttempted, Written, Failed, Removed, Orphaned };

struct ArtifactOutcome {
    std::string kind;  // "csv", "ply", "html", "manifest" or "json"
    std::string path;
    ArtifactState state = ArtifactState::NotAttempted;
    std::string message;  // failure or cleanup detail
};

struct PublicationResult {
    // True only if every expected artifact was written, result.json last.
    bool complete = false;
    std::vector<ArtifactOutcome> artifacts;  // in publication order
};

// Signature of write_file_atomic, used for the text artifacts (CSV, HTML,
// JSON); the PLY is always written with the PLY writer. The parameter exists
// so that a test can supply a deterministic failure after earlier files were
// written; it is not a fault-injection framework.
using AtomicWriteFn = std::function<Status(
    const std::string& path, const std::string& label, const std::string& extension,
    const std::function<bool(std::string& chunk)>& next_chunk)>;

[[nodiscard]] const char* artifact_state_name(ArtifactState s);

// `result` is assigned on every return that got as far as a decision about
// files (including failures after partial output). The returned Status
// describes the first error.
[[nodiscard]] Status publish_inspection_artifacts(const std::string& directory,
                                                  const InspectionReportModel& model,
                                                  PublicationResult& result,
                                                  const AtomicWriteFn& writer = AtomicWriteFn());

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_REPORT_INSPECTION_PUBLISH_HPP
