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
//                          T_init = D . T_true for all four ICP methods;
//                          D is a rigid perturbation about the centroid of the
//                          CAD target cloud. No preprocessing or RANSAC.
//   B (AutomaticPipeline)  the integrated pipeline, initialised only by an
//                          accepted RANSAC result.
//
// Every run uses the frozen registration configuration
// (make_frozen_auto_parameters); the sets are:
//   Smoke          a few runs for the regression tests;
//   Nominal        feasibility checkpoint (frozen method, clean inputs);
//   Comparative    the retained ICP methods on matched inputs;
//   Boundary       one-factor screening cells and combined conditions.
//
// The noise, outlier, coverage and density settings are synthetic stress-test
// levels; they are not validated industrial scanner specifications. Coverage
// models are synthetic surface filters, not ray-cast occlusion:
//   CadOblique          the simulator's facing-only model for one view
//                       direction defined in the CAD frame; on non-convex
//                       geometry front-facing but physically hidden samples
//                       are retained;
//   SupportFaceRemoved  the CAD-frame minimum-z face (the face resting on a
//                       support) is removed from the sampled surface at the
//                       same sampling density.
// The realized area-weighted visible fraction of the CAD surface is recorded
// for every case.
//
// Seeds. Every case carries explicit seeds for the streams cad, scan, noise,
// outlier, pose, init and ransac, derived as
//     seed = split_base + 1000 * replicate + stream_id,
// with split_base 90000 (smoke) and 10000 (development) and stream_id 1..7 in
// the order above. The same replicate therefore shares its random streams
// across conditions, methods and fixtures (common random numbers, matched
// inputs). Development replicates 0-4 are the cases on which the registration
// configuration was selected and are not used by the sets below.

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
enum class BenchmarkSplit { Smoke, Development };
enum class BenchmarkFixture { LPrism, Box };
enum class ViewKind { Disabled, CadOblique, SupportFaceRemoved };
enum class BenchmarkSet { Smoke, Nominal, Comparative, Boundary };

[[nodiscard]] const char* protocol_name(BenchmarkProtocol p);  // "A_local", "B_pipeline"
[[nodiscard]] const char* split_name(BenchmarkSplit s);
[[nodiscard]] const char* fixture_name(BenchmarkFixture f);
[[nodiscard]] const char* view_kind_name(ViewKind v);
[[nodiscard]] const char* fixture_file_name(BenchmarkFixture f);

// Reference sample count of the fixed-reference accuracy scale.
inline constexpr std::size_t kReferenceSampleCount = 6000;
// Intended pose range (SPEC §10.2): rotation angle at most theta_max (radians,
// Haar-uniform conditioned on the angle), translation uniform in a box of
// half-width t_max (mm) per axis.
inline constexpr double kIntendedPoseThetaMaxRad = 1.57079632679489661923;  // 90 degrees
inline constexpr double kIntendedPoseTranslationMaxMm = 25.0;
// Facing tolerance of the visibility model (dimensionless).
inline constexpr double kGrazingTolerance = 0.05;
// Symmetry verification: surface samples and numerical tolerance (mm).
inline constexpr std::size_t kSymmetrySurfaceSamples = 2000;
inline constexpr double kSymmetryToleranceMm = 1e-9;
// Tolerance (mm) of the support-face selection in the CAD frame.
inline constexpr double kSupportFaceToleranceMm = 1e-6;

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
    double pose_theta_max_rad = kIntendedPoseThetaMaxRad;
    double pose_t_max_mm = kIntendedPoseTranslationMaxMm;
    // Protocol A only.
    std::string init_level = "none";
    double init_rotation_rad = 0.0;
    double init_centroid_translation_mm = 0.0;
    CaseSeeds seeds;
};

struct RunSpec {
    std::size_t case_index = 0;
    char coarse_config = '-';  // 'A' for Protocol B; '-' for Protocol A
    registration::LocalRefinementMethod method =
        registration::LocalRefinementMethod::EigenTrimmedPointToPoint;
};

struct BenchmarkPlan {
    std::vector<CaseSpec> cases;
    std::vector<RunSpec> runs;  // grouped by case, so that a case is generated once
};

[[nodiscard]] BenchmarkPlan make_benchmark_plan(BenchmarkSet set);

// Unique case identifiers; unique (case, coarse config, method) runs; case
// indices in range; protocol-consistent fields.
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
    // Area-weighted fraction of the CAD surface that the coverage model retains
    // (1 for full coverage). Synthetic surface filtering, not occlusion.
    double coverage_area_fraction = 1.0;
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
