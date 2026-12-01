#ifndef SCAN_TO_CAD_VALIDATION_PACKAGE_DEMO_HPP
#define SCAN_TO_CAD_VALIDATION_PACKAGE_DEMO_HPP
// Synthetic semiconductor-package inspection demonstration (docs/package_inspection_demo.md).
//
// The nominal part is an ILLUSTRATIVE moulded package body inspired by PLCC/QFP
// outlines (a rectangular body with one bevelled pin-1 corner). It is a
// simplified synthetic CAD model, not a manufacturer's specification, and the
// bevel is exaggerated so that it is observable at the sampling scale. The
// asymmetric corner removes the exact rotational symmetries of the rectangle;
// it does NOT guarantee correct automatic registration.
//
// Structure (SPEC §10.4)
//   * Part 1 (this header, package_demo_inspection.cpp): the OPERATIONAL
//     inspection. Its entry point takes only the CAD context, the scan cloud
//     and explicitly configured operational parameters. It includes no `sim`
//     header and has no access to ground truth, defect labels or a true
//     alignment. It composes the existing production APIs.
//   * Part 2 (package_demo_scenarios.cpp): the HARNESS. It builds the nominal
//     mesh, generates the scenario scans with the simulator, calls the
//     operational function and, separately, a clearly labelled
//     supplied-alignment REFERENCE inspection, and compares both with the
//     ground truth. Nothing in the inspection path links this code.
//
// All values are illustrative synthetic parameters: not a manufacturing
// specification, not physical scanner behaviour and not a qualification. The
// registration scaling is an exploratory configuration; no automatic
// registration operating envelope has been qualified (docs/registration_evaluation.md).
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "cad/triangle_mesh.hpp"
#include "core/point_cloud.hpp"
#include "core/rigid_transform.hpp"
#include "core/status.hpp"
#include "inspection/defect_regions.hpp"
#include "inspection/inspection_region.hpp"
#include "inspection/surface_coverage.hpp"
#include "registration/auto_registration.hpp"
#include "report/inspection_report.hpp"
#include "validation/scan_quality_experiments.hpp"

namespace scan_to_cad::validation::package_demo {

// ---------------------------------------------------------------------------
// Nominal geometry (millimetres, CAD frame: x in [0,20], y in [0,14], z in [0,4])
// ---------------------------------------------------------------------------
inline constexpr double kLengthMm = 20.0;
inline constexpr double kWidthMm = 14.0;
inline constexpr double kHeightMm = 4.0;
inline constexpr double kBevelLegMm = 4.0;  // vertical edge at (20, 14), legs along -x and -y
inline constexpr double kExpectedVolumeMm3 = 1088.0;  // (20*14 - 4*4/2) * 4
// 2 (272) + (56 + 80 + 40 + 64) + 4 sqrt(2) * 4
inline constexpr double kExpectedAreaMm2 = 806.627416997969522;
inline constexpr std::size_t kVertexCount = 10;
inline constexpr std::size_t kTriangleCount = 16;
inline constexpr const char* kFixtureName = "package_plcc_like_20x14x4.stl";

// Builds the 10-vertex, 16-triangle outward-oriented mesh.
[[nodiscard]] Status build_package_mesh(TriangleMesh& out);
// Deterministic ASCII STL text of build_package_mesh (the committed fixture).
[[nodiscard]] Status serialize_package_stl(std::string& out);

// ---------------------------------------------------------------------------
// Operational configuration (declared before execution)
// ---------------------------------------------------------------------------
inline constexpr double kToleranceMm = 0.10;          // symmetric band
inline constexpr double kNoiseSigmaMm = 0.012;        // tolerance / sigma = 8.33
inline constexpr std::size_t kSampleCount = 36000;    // scan samples and CAD reference samples
inline constexpr double kClusterRadiusMm = 0.375;     // 2.5 x mean spacing
inline constexpr std::size_t kMinRegionPoints = 25;
inline constexpr std::size_t kCoverageSamples = 5000;
inline constexpr std::uint64_t kCoverageSeed = 7;
inline constexpr double kCoverageRadiusMm = 0.375;
inline constexpr std::size_t kCoverageMinSupport = 3;
inline constexpr double kCoverageMinFraction = 0.95;
inline constexpr double kHeatmapRangeMm = 0.20;       // 2 x tolerance; used by every case
inline constexpr double kLengthScale = 0.4;           // thickness 4 mm / 10 mm (exploratory)
inline constexpr std::uint64_t kSamplingSeed = 91001;
inline constexpr std::uint64_t kCadSeed = 91002;
inline constexpr std::uint64_t kNoiseSeed = 91003;
inline constexpr std::uint64_t kOutlierSeed = 91004;
inline constexpr std::uint32_t kRansacSeed = 91007;

// ROI: closed axis-aligned box in the CAD frame, membership by the closest CAD
// correspondence (SPEC §9.4). It excludes the bottom seating surface (z = 0)
// and the sidewall strip below z = 0.5 mm.
inline constexpr double kRoiMinX = -1.0, kRoiMinY = -1.0, kRoiMinZ = 0.5;
inline constexpr double kRoiMaxX = 21.0, kRoiMaxY = 15.0, kRoiMaxZ = 4.5;

// Registration parameters: make_frozen_auto_parameters (trimmed ICP) with the
// PHYSICAL DISTANCE parameters scaled by kLengthScale: voxel size, coarse RMSE
// bound, ICP correspondence distance, final ICP RMSE bound, trimmed
// RMSE-increase tolerance and the translation-from-initial bound. Factors,
// counts, fractions, rotation bounds, numerical thresholds and tolerances are
// kept. `coordinate_scale_mm` is the numerical coordinate scale of SPEC §8.3
// (largest coordinate magnitude of the registration inputs), used by both the
// global and the ICP Kabsch estimators; it is not a physical acceptance distance.
[[nodiscard]] registration::AutoRegistrationParameters make_package_registration_parameters(
    std::uint32_t ransac_seed, double coordinate_scale_mm);

// Registration acceptance policy of the demonstration.
//  * OriginalScaled: make_package_registration_parameters unchanged (coarse
//    inlier RMSE bound 0.6 mm, final bound 0.8 mm); the policy of the first
//    execution of the seven cases (kept for reproduction of those results).
//  * SamplingAwareCandidate: an EXPLORATORY sampling-aware quality criterion,
//    not a universal accuracy guarantee. The coarse inlier RMSE bound is set
//    to the coarse evaluation distance (an inlier RMSE cannot exceed the
//    distance, so the bound cannot reject; the coarse RMSE is still recorded)
//    and the final inlier RMSE bound is
//        B^2 = 1/(pi rho_c) + sigma_n^2 + t^2,   rho_c = N_c / A_cad,
//    with the actual CAD reference sample count N_c and total area A_cad, the
//    configured scanner noise sigma_n and the inspection tolerance t. 1/(pi
//    rho_c) is the expected squared nearest-neighbour distance from a surface
//    point to an independent area-weighted sample of density rho_c; t is the
//    allowance for the shape residual of a genuine defect. RMSE cannot
//    separate shape residual from misregistration in principle (docs/
//    package_inspection_demo.md). B is applied through the existing
//    icp.max_inlier_rmse_mm; no registration algorithm is changed.
enum class RegistrationPolicy { OriginalScaled, SamplingAwareCandidate };
[[nodiscard]] const char* registration_policy_name(RegistrationPolicy p);

// B of the formula above (mm); all arguments finite and positive (sigma >= 0).
[[nodiscard]] double sampling_aware_final_rmse_bound_mm(double reference_sample_count,
                                                        double cad_area_mm2, double noise_sigma_mm,
                                                        double tolerance_mm);

// make_package_registration_parameters with the two bounds of the candidate
// policy applied (the coarse bound to the evaluation distance, icp.max_inlier_rmse_mm
// to `final_rmse_bound_mm`). Everything else is identical.
[[nodiscard]] registration::AutoRegistrationParameters make_candidate_registration_parameters(
    std::uint32_t ransac_seed, double coordinate_scale_mm, double final_rmse_bound_mm);

struct OperationalConfig {
    RegistrationPolicy policy = RegistrationPolicy::OriginalScaled;
    double noise_sigma_mm = kNoiseSigmaMm;  // configured scanner noise (candidate policy)
    std::uint32_t ransac_seed = kRansacSeed;
    std::size_t cad_sample_count = kSampleCount;
    std::uint64_t cad_sample_seed = kCadSeed;
    double tolerance_mm = kToleranceMm;
    std::optional<InspectionRegion> roi;
    DefectGroupingParameters grouping{kClusterRadiusMm, kMinRegionPoints};
    CoverageParameters coverage{kCoverageSamples, kCoverageSeed, kCoverageRadiusMm,
                                kCoverageMinSupport, kCoverageMinFraction};
    double heatmap_range_mm = kHeatmapRangeMm;
    ReportIdentity id;
    ArtifactNames artifacts{"deviations.csv", "heatmap.ply", "report.html", "result.json"};
};

// The declared configuration (ROI set); `scan_id` names the case.
[[nodiscard]] Status make_operational_config(const std::string& scan_id, OperationalConfig& out);

struct OperationalOutcome {
    bool registration_accepted = false;
    registration::AutoRegistrationOutcome outcome =
        registration::AutoRegistrationOutcome::InvalidParameters;
    registration::AutoRegistrationDiagnostics diagnostics;
    std::optional<registration::AutoRegistrationResult> result;  // accepted only
    double coordinate_scale_mm = 0.0;
    RegistrationPolicy policy = RegistrationPolicy::OriginalScaled;
    // Candidate policy: the quantities of B (actual CAD reference samples).
    double final_rmse_bound_mm = 0.0;  // 0 for the original policy (bound 0.8 mm applies)
    double reference_density_per_mm2 = 0.0;
    std::optional<double> coarse_rmse_mm;  // recorded whenever the coarse evaluation ran
    InspectionReportModel model;  // failure model when not accepted
};

// OPERATIONAL inspection. Inputs: the CAD context, the scan cloud and the
// configuration. Automatic FPFH/RANSAC registration, trimmed ICP, deviation,
// tolerance classification, defect grouping, coverage and verdict. A registration
// failure yields a failure report model (verdict null, no measurement); no
// alignment is ever supplied or substituted. A non-OK Status is a harness or
// production-code error, not a registration failure.
[[nodiscard]] Status run_operational_inspection(const ExperimentContext& cad,
                                                const PointCloud& scan,
                                                const OperationalConfig& config,
                                                OperationalOutcome& out);

// Scientific REFERENCE inspection with a SUPPLIED alignment (the validation
// ground truth). Labelled SUPPLIED_ALIGNMENT in every artifact; it is never
// used as the operational result or as a fallback.
[[nodiscard]] Status run_supplied_alignment_reference(const ExperimentContext& cad,
                                                      const PointCloud& scan,
                                                      const RigidTransform& T_supplied,
                                                      const OperationalConfig& config,
                                                      InspectionReportModel& out);

// ---------------------------------------------------------------------------
// Scenarios and harness (ground truth lives here only)
// ---------------------------------------------------------------------------
enum class DefectShape { None, GaussianDent, GaussianBump, FlatRecess };

struct ScenarioSpec {
    char id = 'A';
    std::string name;       // directory name
    std::string condition;  // human-readable injected condition
    DefectShape shape = DefectShape::None;
    Eigen::Vector3d defect_target_cad_mm = Eigen::Vector3d::Zero();
    double amplitude_mm = 0.0;  // signed
    double support_radius_mm = 0.0;
    bool partial_view = false;
    double outlier_fraction = 0.0;
    std::string expectation;  // qualitative prediction, recorded before execution
};

[[nodiscard]] std::vector<ScenarioSpec> package_scenarios();

// T_scan_to_cad_true shared by all cases: rotation 70 deg about (1,2,2)/3,
// translation (6, -4, 3) mm.
[[nodiscard]] Status make_true_alignment(RigidTransform& out);

struct ScenarioTruth {
    RigidTransform T_scan_to_cad_true;
    std::size_t sample_count = 0, visible_count = 0, outlier_count = 0;
    std::optional<double> nominal_facing_area_fraction;
    bool has_defect = false;
    Eigen::Vector3d defect_centre_cad_mm = Eigen::Vector3d::Zero();
    std::string injected;  // description of the injected defect
};

[[nodiscard]] Status generate_scenario_scan(const TriangleMesh& mesh, const ScenarioSpec& spec,
                                            PointCloud& scan, ScenarioTruth& truth);

struct CaseSummary {
    ScenarioSpec spec;
    ScenarioTruth truth;
    OperationalOutcome op;
    InspectionReportModel reference;
    // Ground-truth comparison (validation only).
    std::optional<double> rotation_error_rad, disp_rms_mm, disp_max_mm;
    std::optional<double> loc_err_op_mm, loc_err_ref_mm;
    std::vector<std::pair<std::string, std::string>> columns;  // summary.csv row
};

// Runs one case and publishes below <out_root>/<case name>/: input/ (nominal
// STL, scan_original.ply), operational/ and ground_truth_aligned/.
[[nodiscard]] Status run_package_case(const ExperimentContext& cad, const std::string& cad_path,
                                      const ScenarioSpec& spec, const std::string& out_root,
                                      RegistrationPolicy policy, CaseSummary& out);

// Pose class of the ground-truth comparison (scoring only): ACCURATE (max
// displacement <= 0.5 tolerance, the pose-error budget), DEGRADED (<= 1
// tolerance), TOLERANCE_EXCEEDING (<= 5 tolerances) or GROSS (larger, or the
// bevel on a wrong corner). A pose above one tolerance is metrology-unsuitable
// whether or not it is GROSS.
[[nodiscard]] std::string classify_pose_error(double max_displacement_mm, bool correct_corner);

[[nodiscard]] Status serialize_summary_csv(const std::vector<CaseSummary>& cases, std::string& out);
[[nodiscard]] std::string serialize_summary_markdown(const std::vector<CaseSummary>& cases);
// Deterministic configuration record (no timestamps or paths).
[[nodiscard]] std::string serialize_package_config(const std::string& open3d_version,
                                                   RegistrationPolicy policy);

}  // namespace scan_to_cad::validation::package_demo

#endif  // SCAN_TO_CAD_VALIDATION_PACKAGE_DEMO_HPP
