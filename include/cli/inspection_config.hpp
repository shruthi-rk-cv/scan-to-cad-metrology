#ifndef SCAN_TO_CAD_CLI_INSPECTION_CONFIG_HPP
#define SCAN_TO_CAD_CLI_INSPECTION_CONFIG_HPP

// Inspection configuration (SPEC §4.3, §8.5, §9.2, §9.4, §12, §17, §18.3).
// The schema is documented in docs/inspection_command.md; `schema_version` 1 is
// the only supported version. The loader validates every field on load:
//   * every required field must be present with its JSON type; a missing or
//     unknown field, a duplicate key and an unsupported schema version are
//     errors that name the field path;
//   * numbers must be finite; counts must be non-negative integers written
//     without sign, fraction or exponent and are range-checked before any
//     conversion; the RANSAC seed must fit in 32 bits;
//   * documented ranges of the project-owned parameters (tolerance, ROI, defect
//     grouping, coverage, heatmap range) are checked here; the ranges of the
//     registration components are validated by the components themselves
//     (AutoRegistrationOutcome::InvalidParameters), and only the ranges their
//     headers or SPEC §8.1 state are repeated here.
//
// No scientific value has a default (SPEC §8.5, §9.4, CLAUDE.md). The only
// optional fields are the ROI (absent: the whole CAD surface is required,
// SPEC §9.4), the CAD unit (absent: mm, SPEC §4.1) and the registration
// settings that SPEC §8.1 and the component headers define as optional, whose
// absence means that the feature is disabled. The scan unit and the scan
// source are always explicit. The numerical coordinate scale of SPEC §8.3 is
// derived from the registration inputs by the workflow and is not
// configurable. `voxel_size_mm` is one field applied to both the preprocessing
// and the global stage.

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>

#include "core/status.hpp"
#include "core/units.hpp"
#include "inspection/defect_regions.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/surface_coverage.hpp"
#include "inspection/tolerance_band.hpp"
#include "registration/auto_registration.hpp"
#include "report/deviation_export.hpp"

namespace scan_to_cad {

inline constexpr std::uint64_t kInspectionConfigSchemaVersion = 1;

// Action when the unit plausibility check triggers (SPEC §17). Absent in the
// configuration means Warn.
enum class UnitMismatchAction { Warn, Abort };

struct InspectionConfig {
    std::string component_id;
    LengthUnit cad_unit = LengthUnit::Millimetre;
    LengthUnit scan_unit = LengthUnit::Millimetre;
    // Declared by the configuration; never inferred from the file format.
    PointSource scan_source = PointSource::Real;
    ToleranceBand band;
    std::optional<InspectionRegion> region;
    DefectGroupingParameters grouping;
    CoverageParameters coverage;
    std::size_t cad_sample_count = 0;
    std::uint64_t cad_sample_seed = 0;
    double heatmap_range_mm = 0.0;
    UnitMismatchAction unit_mismatch_action = UnitMismatchAction::Warn;
    // Optional (SPEC §11.5): diagnostic radius in mm; absent disables the
    // outlier diagnostics. It is not a tolerance (SPEC §12).
    std::optional<double> outlier_radius_mm;
    // coordinate_scale_mm of both Kabsch blocks is 0 here (derived by the workflow).
    registration::AutoRegistrationParameters registration;
};

[[nodiscard]] Status parse_inspection_config(const std::string& json_text, InspectionConfig& out);
// Reads the file (errors name the path) and parses it. `out` is unchanged on error.
[[nodiscard]] Status load_inspection_config(const std::string& path, InspectionConfig& out);

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CLI_INSPECTION_CONFIG_HPP
