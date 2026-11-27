#ifndef SCAN_TO_CAD_VALIDATION_AUTO_REGISTRATION_VALIDATION_HPP
#define SCAN_TO_CAD_VALIDATION_AUTO_REGISTRATION_VALIDATION_HPP

// Validation driver for the integrated global-to-local registration
// (registration/auto_registration.hpp). Validation code only: it uses a
// ground-truth transformation to generate the scan and to evaluate results
// (SPEC §10.4); the pipeline under test receives the two clouds and the
// configuration, never the ground truth. Nothing in the inspection path
// links this library. Observations only: this is not a robustness benchmark
// and asserts no success rate (SPEC §16).

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "core/status.hpp"
#include "registration/auto_registration.hpp"

namespace scan_to_cad::validation {

struct AutoValidationRun {
    char coarse_configuration = 'A';  // 'A' or 'B' (declared in the source)
    registration::LocalRefinementMethod method =
        registration::LocalRefinementMethod::EigenPointToPoint;
    std::uint32_t ransac_seed = 0;

    registration::AutoRegistrationOutcome outcome =
        registration::AutoRegistrationOutcome::InvalidParameters;
    registration::FailedComponent failed_component =
        registration::FailedComponent::Parameters;
    std::string component_outcome;  // outcome of the failing component
    std::string message;

    bool coarse_accepted = false;
    bool icp_converged = false;       // local method outcome Success
    bool accurate_pose = false;       // declared accuracy criteria met
    bool integrated_success = false;  // AutoRegistrationOutcome::Success

    // Coarse (accepted candidates only; the rejected transformation is never
    // evaluated or used). Global evaluation: downsampled scan, 3.0 mm.
    std::optional<double> coarse_fitness;
    std::optional<double> coarse_rmse_mm;
    std::optional<double> coarse_rotation_error_rad;
    std::optional<double> coarse_translation_error_mm;  // origin dependent
    std::optional<double> coarse_displacement_rms_mm;
    std::optional<double> coarse_displacement_max_mm;

    // Final (integrated success only). Evaluation: full-resolution clouds,
    // correspondence distance of the ICP configuration.
    std::size_t iteration_count = 0;
    std::optional<double> final_rotation_error_rad;
    std::optional<double> final_translation_error_mm;  // origin dependent
    std::optional<double> final_displacement_rms_mm;
    std::optional<double> final_displacement_max_mm;
    std::optional<double> final_fitness;
    std::optional<double> final_rmse_mm;
    std::optional<double> plane_residual_rms_mm;  // point-to-plane only

    registration::AutoRegistrationTimes times;
    bool coarse_identical_across_methods = true;  // same config and seed
};

struct AutoValidationReport {
    std::vector<AutoValidationRun> runs;
    std::string summary_text;  // also written to <out_root>/summary.txt
    std::string per_run_csv;   // also written to <out_root>/per_run.csv
};

// Runs the declared validation (configurations, seeds and criteria are fixed
// in the source file) and writes per_run.csv, summary.txt and the PLY
// artifacts under out_root, which must not exist. The returned status
// reports harness failures only; registration failures are observations.
[[nodiscard]] Status run_auto_registration_validation(
    const std::string& cad_path, const std::string& out_root,
    AutoValidationReport& report);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_AUTO_REGISTRATION_VALIDATION_HPP
