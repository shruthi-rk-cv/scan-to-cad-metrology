#ifndef SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_EXPERIMENTS_HPP
#define SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_EXPERIMENTS_HPP

// Scan-quality experiments (docs/scan_quality_validation.md): controlled
// synthetic characterization of measurement error, defect detection,
// tolerance classification and coverage under varied noise, sampling density,
// outliers and partial observation. Validation code only: it may use the
// simulator and its ground truth; the production inspection code it calls
// receives only the scan, the supplied alignment, the CAD mesh and its own
// records (SPEC §10.4). The alignment is the known true transform, which
// isolates measurement and inspection behaviour from registration error.
//
// The design (66 cells, 5 seeds each) and the qualitative expectations are
// recorded in the document before execution. The inspection parameters below
// are fixed experiment parameters, not production defaults and not a
// manufacturing specification (SPEC §12, §24 D7); nothing is tuned to results.
// The numerical consistency bound B = 100 eps s (SPEC §15.1) is a convention
// of these fixtures; it is not a proven nearest-surface accuracy bound for the
// Float32 candidate selection (SPEC §6.10).

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "adapters/mesh_distance_query.hpp"
#include "cad/mesh_pseudonormals.hpp"
#include "cad/triangle_mesh.hpp"
#include "core/status.hpp"
#include "deviation/signed_deviation.hpp"
#include "validation/deviation_validation.hpp"

namespace scan_to_cad::validation {

// Fixed inspection configuration of every run.
inline constexpr double kExpToleranceMm = 0.25;
inline constexpr double kExpClusterRadiusMm = 1.0;
inline constexpr std::size_t kExpMinRegionPoints = 25;
inline constexpr std::size_t kExpCoverageSamples = 5000;
inline constexpr std::uint64_t kExpCoverageSeed = 7;
inline constexpr double kExpCoverageRadiusMm = 1.0;
inline constexpr std::size_t kExpCoverageMinSupport = 3;
inline constexpr double kExpCoverageMinFraction = 0.95;
// Descriptive localization association rule (not a production parameter).
inline constexpr double kExpMatchFraction = 0.5;
inline constexpr int kSeedsPerCell = 5;  // k = 1..5

struct CellSpec {
    std::string group;  // E P N Z O A C1 C2
    std::string id;     // unique
    DefectKind profile = DefectKind::None;
    double amplitude_mm = 0.0;  // signed
    double support_radius_mm = 0.0;
    std::size_t sample_count = 20000;
    double noise_sigma_mm = 0.0;
    double outlier_fraction = 0.0;
    int view = 0;                  // 0 none; C2 views 1..3
    bool demo_transform = false;   // group A
};

struct SeedSet {
    std::uint64_t sampling = 0, noise = 0, outlier = 0;
};
[[nodiscard]] SeedSet seeds_for(int k);  // k = 1..5

// The 66 cells in fixed order.
[[nodiscard]] std::vector<CellSpec> experiment_cells();
// Number of seeds used by the cell (5 for every cell).
[[nodiscard]] int seeds_of(const CellSpec& cell);
// Analytic prediction (not a guarantee) of the number of noiseless samples
// exceeding the band: top-face density times the exceedance area of the
// continuum defect. Absent without a defect.
[[nodiscard]] std::optional<double> expected_exceedance_count(const CellSpec& cell);
// The ten representative runs of the pilot ("<cell id>:<k>").
[[nodiscard]] std::vector<std::string> pilot_run_ids();

struct Discrepancy {
    std::string run_id, kind;
    std::size_t scan_index = 0;
    std::string role;
    Eigen::Vector3d observed_cad_mm = Eigen::Vector3d::Zero();
    double analytic_signed_distance_mm = 0.0;
    std::optional<double> estimated_unsigned_mm, estimated_signed_mm;
    std::optional<std::size_t> face;
    std::string detail;
};

struct RunRecord {
    std::string run_id;
    std::vector<std::pair<std::string, std::string>> columns;
    std::vector<Discrepancy> discrepancies;  // up to a fixed number per run
    double cpu_seconds = 0.0;                // not part of the deterministic outputs
};

// Immutable per-process state: the CAD mesh, its distance index and mode.
struct ExperimentContext {
    TriangleMesh mesh;
    MeshDistanceIndex index;
    MeshPseudonormals pseudonormals;
    DeviationModeDecision decision;
    [[nodiscard]] Status build(const std::string& cad_path);
};

[[nodiscard]] Status run_experiment(const ExperimentContext& ctx, const CellSpec& cell, int k,
                                    RunRecord& out);

// Deterministic text serializations (no timestamps, paths or timings).
[[nodiscard]] Status serialize_runs_csv(const std::vector<RunRecord>& runs, std::string& out);
[[nodiscard]] std::string serialize_discrepancies_csv(const std::vector<RunRecord>& runs);
[[nodiscard]] std::string serialize_timing_csv(const std::vector<RunRecord>& runs);
[[nodiscard]] Status serialize_experiment_config(const std::vector<CellSpec>& cells,
                                                 const std::string& open3d_version,
                                                 const std::vector<std::string>& selected_runs,
                                                 std::string& out);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_SCAN_QUALITY_EXPERIMENTS_HPP
