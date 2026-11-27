#ifndef SCAN_TO_CAD_VALIDATION_BENCHMARK_CASES_HPP
#define SCAN_TO_CAD_VALIDATION_BENCHMARK_CASES_HPP

// Experimental cases of the registration benchmark: specifications, matrix
// construction and deterministic generation (SPEC §10, §14, §16.2, §16.3).
// Validation code only: it uses the simulator and ground truth (SPEC §10.4).
//
// Structural separation of ground truth. A GeneratedCase holds three parts:
//   inputs      RegistrationInputs, the only data a registration call
//               receives: the scan cloud and the CAD target cloud;
//   local_init  the controlled initial transformation of Protocol A, present
//               only for Protocol A (std::nullopt for Protocol B, whose
//               initialisation can only come from an accepted RANSAC result);
//   truth       HarnessTruth, used exclusively by the evaluation code.
//
// Protocols
//   A (LocalOptimizer)     identical clouds and one identical initial pose
//                          T_init = D . T_true for all three ICP methods;
//                          D is a rigid perturbation about the centroid of the
//                          CAD target cloud. No preprocessing or RANSAC.
//   B (AutomaticPipeline)  the integrated pipeline, initialised only by an
//                          accepted RANSAC result.
//
// The noise, outlier, visibility and density settings are synthetic
// stress-test levels; they are not validated industrial scanner
// specifications. Visibility is the simulator's facing-only model: no ray
// casting or occlusion is modelled, so on non-convex geometry (the L-prism)
// front-facing but physically hidden samples are retained.
//
// View directions are defined in the CAD frame, so that the observed side of
// the part does not depend on the sampled pose; the harness rotates them into
// the scan frame (direction_scan = R_cad_to_scan . direction_cad, pointing
// from the scanner towards the surface) because the simulator takes scan-frame
// vectors. Both vectors, the realized visible fraction and the facing-area
// fraction are recorded. No planarity of the visible region is assumed.
//
// Seeds. Every case carries explicit seeds for the streams cad, scan, noise,
// outlier, pose, init and ransac, derived as
//     seed = split_base + 1000 * replicate + stream_id,
// with split_base 90000 (smoke), 10000 (development), 20000 (final) and
// stream_id 1..7 in the order above. The same replicate therefore shares its
// random streams across conditions (paired comparisons).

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
#include "registration/auto_registration.hpp"
#include "sim/scan_simulator.hpp"
#include "validation/benchmark_metrics.hpp"

namespace scan_to_cad::validation {

enum class BenchmarkProtocol { LocalOptimizer, AutomaticPipeline };
enum class BenchmarkSplit { Smoke, Development, Final };
enum class BenchmarkFixture { LPrism, Box };
enum class ViewKind { Disabled, CadOblique, CadAxis };
enum class BenchmarkSet { Smoke, Development, Final };

[[nodiscard]] const char* protocol_name(BenchmarkProtocol p);  // "A_local", "B_pipeline"
[[nodiscard]] const char* split_name(BenchmarkSplit s);
[[nodiscard]] const char* fixture_name(BenchmarkFixture f);
[[nodiscard]] const char* view_kind_name(ViewKind v);
[[nodiscard]] const char* fixture_file_name(BenchmarkFixture f);

// Reference sample count of the fixed-reference accuracy scale.
inline constexpr std::size_t kReferenceSampleCount = 6000;
// Pose sampling bounds: theta_max in radians (full SO(3)), t_max in mm.
inline constexpr double kPoseThetaMaxRad = 3.14159265358979323846;
inline constexpr double kPoseTranslationMaxMm = 50.0;
// Facing tolerance of the visibility model (dimensionless).
inline constexpr double kGrazingTolerance = 0.05;
// Symmetry verification: surface samples and numerical tolerance (mm).
inline constexpr std::size_t kSymmetrySurfaceSamples = 2000;
inline constexpr double kSymmetryToleranceMm = 1e-9;

struct CaseSeeds {
    std::uint64_t cad = 0, scan = 0, noise = 0, outlier = 0, pose = 0, init = 0;
    std::uint32_t ransac = 0;
};
[[nodiscard]] CaseSeeds derive_case_seeds(BenchmarkSplit split, std::uint32_t replicate);

struct CaseSpec {
    std::string case_id;  // unique within a plan
    BenchmarkProtocol protocol = BenchmarkProtocol::LocalOptimizer;
    BenchmarkSplit split = BenchmarkSplit::Smoke;
    BenchmarkFixture fixture = BenchmarkFixture::LPrism;
    std::string condition_id;
    std::uint32_t replicate = 0;
    std::size_t nominal_count = 0;  // scan samples and CAD target samples
    double noise_sigma_mm = 0.0;
    double outlier_fraction = 0.0;
    ViewKind view = ViewKind::Disabled;
    // Protocol A only.
    std::string init_level = "none";
    double init_rotation_rad = 0.0;
    double init_centroid_translation_mm = 0.0;
    CaseSeeds seeds;
};

// Method configuration variant. Empty overrides keep the baseline values.
struct MethodVariant {
    std::string config_id = "baseline";
    std::optional<double> correspondence_distance_mm;
    std::optional<double> icp_max_inlier_rmse_mm;
    std::optional<double> point_to_plane_rmse_increase_tolerance_mm;  // point-to-plane only
    std::optional<double> coarse_max_inlier_rmse_mm;                  // Protocol B only
};

struct RunSpec {
    std::size_t case_index = 0;
    char coarse_config = '-';  // 'A' or 'B' for Protocol B; '-' for Protocol A
    registration::LocalRefinementMethod method =
        registration::LocalRefinementMethod::EigenPointToPoint;
    MethodVariant variant;
};

struct BenchmarkPlan {
    std::vector<CaseSpec> cases;
    std::vector<RunSpec> runs;  // grouped by case, so that a case is generated once
};

// Smoke, development (defined, not executed here) and final matrices.
[[nodiscard]] BenchmarkPlan make_benchmark_plan(BenchmarkSet set);

// Unique case identifiers; unique (case, coarse config, method, variant)
// runs; case indices in range; protocol-consistent fields.
[[nodiscard]] Status check_plan(const BenchmarkPlan& plan);

struct PlanCounts {
    std::size_t cases_a = 0, cases_b = 0, runs_a = 0, runs_b = 0;
};
[[nodiscard]] PlanCounts count_plan(const BenchmarkPlan& plan);

// Keeps the cases whose id contains `substring` and the runs on them.
[[nodiscard]] BenchmarkPlan filter_plan(const BenchmarkPlan& plan, const std::string& substring);

// ---------------------------------------------------------------------------

struct FixtureGeometry {
    BenchmarkFixture fixture = BenchmarkFixture::LPrism;
    TriangleMesh mesh;
    double surface_area_mm2 = 0.0;
    double bbox_diagonal_mm = 0.0;  // L
    SymmetrySet symmetry;           // verified at load time
};

struct FixtureSet {
    FixtureGeometry lprism, box;
    [[nodiscard]] const FixtureGeometry& get(BenchmarkFixture f) const {
        return f == BenchmarkFixture::LPrism ? lprism : box;
    }
};

[[nodiscard]] Status load_fixture(const std::string& cad_dir, BenchmarkFixture fixture,
                                  FixtureGeometry& out);
[[nodiscard]] Status load_fixtures(const std::string& cad_dir, FixtureSet& out);

struct RegistrationInputs {
    PointCloud scan_mm;  // scan frame
    PointCloud cad_mm;   // CAD frame (target)
};

struct InitDescription {
    Eigen::Vector3d rotation_axis = Eigen::Vector3d::UnitX();
    Eigen::Vector3d translation_direction = Eigen::Vector3d::UnitX();
    Eigen::Vector3d target_centroid_mm = Eigen::Vector3d::Zero();
    // Translation of the homogeneous perturbation D = [R_d, c - R_d c + t d]:
    // depends on the coordinate origin, unlike the requested centroid
    // translation t.
    double homogeneous_translation_norm_mm = 0.0;
    double measured_rotation_error_rad = 0.0;          // T_init against T_true
    double measured_centroid_displacement_mm = 0.0;    // |D c - c|
    PoseError disp_whole;                              // T_init against T_true
};

struct HarnessTruth {
    RigidTransform T_scan_to_cad_true;
    // Noise-free evaluation sets, scan frame.
    std::vector<Eigen::Vector3d> eval_whole_part;
    std::vector<Eigen::Vector3d> eval_visible;
    ScannerRealization realization;
    double noise_std_axis_mm[3] = {0.0, 0.0, 0.0};  // realized per-axis sample std
    double noise_vector_rms_mm = 0.0;                // sqrt(mean |noise vector|^2)
    Eigen::Vector3d view_direction_cad = Eigen::Vector3d::Zero();
    Eigen::Vector3d view_direction_scan = Eigen::Vector3d::Zero();
    AccuracyScales scales;
    double kabsch_scale_mm = 0.0;  // max |coordinate| over scan and CAD clouds
    std::optional<InitDescription> init;  // Protocol A
};

struct GeneratedCase {
    RegistrationInputs inputs;
    std::optional<RigidTransform> local_init;  // Protocol A only
    HarnessTruth truth;
    std::string scan_hash, cad_hash, init_hash;  // FNV-1a over the double bits
};

// Deterministic for a given spec and fixture (SPEC §14). Errors only for
// harness failures (invalid specification, simulator failure).
[[nodiscard]] Status generate_case(const FixtureGeometry& fixture, const CaseSpec& spec,
                                   GeneratedCase& out);

// FNV-1a digests, hexadecimal text.
[[nodiscard]] std::string hash_point_cloud(const PointCloud& cloud);
[[nodiscard]] std::string hash_transform(const RigidTransform& T);

}  // namespace scan_to_cad::validation

#endif  // SCAN_TO_CAD_VALIDATION_BENCHMARK_CASES_HPP
