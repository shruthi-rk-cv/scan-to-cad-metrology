cmake_minimum_required(VERSION 3.18)

project(scan-to-cad-metrology LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Open3D REQUIRED)

# Foundational core: header-only, Eigen only (SPEC §3.2, §6.1).
# Eigen is taken from the Open3D installation so that every project target
# and libOpen3D use one Eigen header tree (SPEC §24 D3).
if(NOT TARGET Open3D::3rdparty_eigen3)
    message(FATAL_ERROR
        "Open3D::3rdparty_eigen3 not provided by the Open3D package; "
        "the Open3D-bundled Eigen is required for consistent Eigen headers.")
endif()

add_library(scan_to_cad_core INTERFACE)
target_include_directories(scan_to_cad_core INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(scan_to_cad_core INTERFACE Open3D::3rdparty_eigen3)

# Open3D mesh reader: the only project code that includes Open3D headers
# (SPEC §3.2, §6.10). Open3D include paths are not propagated to consumers.
add_library(scan_to_cad_adapters STATIC
    adapters/mesh_reader.cpp
    adapters/point_cloud_reader.cpp
    adapters/mesh_topology.cpp
    adapters/mesh_distance_query.cpp
    adapters/nearest_neighbor_index.cpp
    adapters/point_cloud_features.cpp
    adapters/global_registration.cpp
    adapters/local_registration.cpp)
target_link_libraries(scan_to_cad_adapters
    PUBLIC scan_to_cad_core
    PRIVATE Open3D::Open3D)

# CAD mesh welding, geometry and validation (SPEC §6.3, §7). Open3D is
# reached only through scan_to_cad_adapters.
add_library(scan_to_cad_cad STATIC
    src/cad/mesh_welding.cpp
    src/cad/mesh_geometry.cpp
    src/cad/mesh_validation.cpp
    src/cad/surface_sampling.cpp
    src/cad/mesh_pseudonormals.cpp)
target_link_libraries(scan_to_cad_cad PUBLIC scan_to_cad_core scan_to_cad_adapters)

# Unsigned point-to-CAD-mesh deviation (SPEC §6.6, §9.1). Open3D is reached
# only through scan_to_cad_adapters; no sim dependency (SPEC §3.2, §10.4).
add_library(scan_to_cad_deviation STATIC
    src/deviation/point_to_mesh_deviation.cpp
    src/deviation/signed_deviation.cpp
    src/deviation/deviation_statistics.cpp)
target_link_libraries(scan_to_cad_deviation PUBLIC scan_to_cad_cad scan_to_cad_core scan_to_cad_adapters)

add_executable(deviation_tests
    tests/deviation/test_mesh_distance_query.cpp
    tests/deviation/test_point_to_mesh_deviation.cpp
    tests/deviation/test_signed_deviation.cpp
    tests/deviation/test_deviation_statistics.cpp)
target_link_libraries(deviation_tests PRIVATE scan_to_cad_deviation GTest::gtest_main)

add_test(NAME deviation_tests COMMAND deviation_tests)
# OMP_NUM_THREADS=1 gives single-thread Open3D execution for this test run
# only (SPEC §14, §24 D10); production thread settings are not changed.
set_tests_properties(deviation_tests PROPERTIES
    LABELS unit
    ENVIRONMENT "OMP_NUM_THREADS=1")

# STL loading (SPEC §6.2).
add_library(scan_to_cad_io STATIC src/io/stl_loader.cpp src/io/ply_writer.cpp
    src/io/atomic_file.cpp src/io/scan_reader.cpp src/io/json_reader.cpp
    src/io/file_hash.cpp)
target_link_libraries(scan_to_cad_io PUBLIC scan_to_cad_core scan_to_cad_adapters scan_to_cad_cad)

# Manufacturing-tolerance band and per-point classification (SPEC §6.7, §9.2,
# §12). Depends on deviation, cad and core only; no sim dependency (SPEC §3.2).
add_library(scan_to_cad_inspection STATIC
    src/inspection/tolerance_band.cpp
    src/inspection/tolerance_classification.cpp
    src/inspection/inspection_region.cpp
    src/inspection/defect_regions.cpp
    src/inspection/surface_coverage.cpp
    src/inspection/inspection_verdict.cpp
    src/inspection/outlier_diagnostics.cpp)
target_link_libraries(scan_to_cad_inspection
    PUBLIC scan_to_cad_deviation scan_to_cad_cad scan_to_cad_core)

# Per-point deviation CSV, colored PLY heatmap, JSON and HTML inspection
# reports and artifact publication (SPEC §6.8, §18). Depends on inspection,
# deviation, io, cad and core only; no sim dependency (SPEC §3.2, §10.4).
# Open3D is not used by this library.
add_library(scan_to_cad_report STATIC
    src/report/deviation_export.cpp
    src/report/deviation_csv.cpp
    src/report/deviation_heatmap.cpp
    src/report/json_writer.cpp
    src/report/inspection_report.cpp
    src/report/inspection_publish.cpp
    src/report/inspection_manifest.cpp)
target_link_libraries(scan_to_cad_report
    PUBLIC scan_to_cad_inspection scan_to_cad_deviation scan_to_cad_io scan_to_cad_cad
           scan_to_cad_core)

# CAD reference-surface workflow and the command-line executable (SPEC §6.9).
# Open3D is reached only through scan_to_cad_adapters.
add_library(scan_to_cad_cli STATIC src/cli/reference_surface.cpp)
target_link_libraries(scan_to_cad_cli PUBLIC scan_to_cad_io scan_to_cad_cad scan_to_cad_core)

add_executable(scan-to-cad-metrology src/main.cpp)
target_link_libraries(scan-to-cad-metrology PRIVATE scan_to_cad_cli)

# Inspection workflow (SPEC §3.1, §6.9): CAD reference loading and the reusable
# registration, deviation, inspection and report chain. It is independent of
# argument parsing; it depends on no `sim` and no validation code and receives
# no ground truth (SPEC §3.2, §10.4). The semiconductor demonstration links it.
add_library(scan_to_cad_inspection_workflow STATIC src/cli/inspection_workflow.cpp)
target_link_libraries(scan_to_cad_inspection_workflow
    PUBLIC scan_to_cad_registration scan_to_cad_report scan_to_cad_inspection
           scan_to_cad_deviation scan_to_cad_io scan_to_cad_cad scan_to_cad_core)

# `inspect` subcommand: configuration loader and command (SPEC §4.3, §6.9).
add_library(scan_to_cad_inspect_cli STATIC
    src/cli/inspection_config.cpp
    src/cli/inspection_provenance.cpp
    src/cli/inspect_command.cpp)
target_link_libraries(scan_to_cad_inspect_cli
    PUBLIC scan_to_cad_inspection_workflow scan_to_cad_io scan_to_cad_report)
target_compile_definitions(scan_to_cad_inspect_cli PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}"
    SCAN_TO_CAD_BUILD_TYPE="$<CONFIG>")
target_link_libraries(scan-to-cad-metrology PRIVATE scan_to_cad_inspect_cli)

# Unit tests (SPEC §15.2, §20). core_tests does not link Open3D.
enable_testing()
# Use the system GoogleTest (SPEC §20). CMAKE_PREFIX_PATH is skipped so the
# GoogleTest copy shipped inside the Open3D prefix is not selected.
find_package(GTest REQUIRED CONFIG NO_CMAKE_PATH NO_CMAKE_ENVIRONMENT_PATH)

add_executable(core_tests
    tests/core/test_status.cpp
    tests/core/test_rigid_transform.cpp
    tests/core/test_point_cloud.cpp
    tests/core/test_units.cpp
    tests/core/test_rng.cpp)
target_link_libraries(core_tests PRIVATE scan_to_cad_core GTest::gtest_main)

add_test(NAME core_tests COMMAND core_tests)
set_tests_properties(core_tests PROPERTIES LABELS unit)

add_executable(cad_tests
    tests/cad/test_mesh_welding.cpp
    tests/cad/test_mesh_geometry.cpp
    tests/cad/test_mesh_validation.cpp
    tests/cad/test_surface_sampling.cpp
    tests/cad/test_closest_point_on_triangle.cpp
    tests/cad/test_mesh_pseudonormals.cpp)
target_link_libraries(cad_tests PRIVATE scan_to_cad_cad GTest::gtest_main)

add_test(NAME cad_tests COMMAND cad_tests)
set_tests_properties(cad_tests PROPERTIES LABELS unit)

add_executable(io_tests tests/io/test_stl_loader.cpp tests/io/test_ply_writer.cpp
    tests/io/test_scan_reader.cpp tests/io/test_json_reader.cpp
    tests/io/test_file_hash.cpp)
target_link_libraries(io_tests PRIVATE scan_to_cad_io GTest::gtest_main)
target_compile_definitions(io_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures")

add_test(NAME io_tests COMMAND io_tests)
set_tests_properties(io_tests PROPERTIES LABELS unit)

add_executable(cli_tests tests/cli/test_reference_surface.cpp
    tests/cli/test_inspection_config.cpp tests/cli/test_inspect_command.cpp
    tests/cli/test_inspection_provenance.cpp)
target_link_libraries(cli_tests PRIVATE scan_to_cad_cli scan_to_cad_inspect_cli GTest::gtest_main)
target_compile_definitions(cli_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures"
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME cli_tests COMMAND cli_tests)
set_tests_properties(cli_tests PROPERTIES LABELS unit)

# Synthetic scan generation (SPEC §6.4, §10). Uses cad sampling; not a
# dependency of registration, deviation, inspection or report (SPEC §3.2).
add_library(scan_to_cad_sim STATIC
    src/sim/scan_simulator.cpp
    src/sim/defect_injection.cpp
    src/sim/transform_sampling.cpp)
target_link_libraries(scan_to_cad_sim PUBLIC scan_to_cad_cad scan_to_cad_core)

add_executable(sim_tests
    tests/sim/test_scan_simulator.cpp
    tests/sim/test_defect_injection.cpp
    tests/sim/test_transform_sampling.cpp)
target_link_libraries(sim_tests PRIVATE scan_to_cad_sim GTest::gtest_main)

add_test(NAME sim_tests COMMAND sim_tests)
set_tests_properties(sim_tests PROPERTIES LABELS unit)

# Synthetic scan generation workflow, ground-truth CSV and simulation manifest
# serialization, and the `simulate` subcommand (SPEC §6.9, §10.3). Kept apart
# from scan_to_cad_cli so that simulator-dependent code is not linked into
# the reference-surface workflow or any future inspection-path target
# (SPEC §3.2, §10.4). The Open3D version comes from the package metadata.
add_library(scan_to_cad_simulate_cli STATIC
    src/cli/simulation_records.cpp
    src/cli/simulate_scan.cpp
    src/cli/simulate_command.cpp)
target_link_libraries(scan_to_cad_simulate_cli
    PUBLIC scan_to_cad_sim scan_to_cad_io scan_to_cad_cad scan_to_cad_core)
target_compile_definitions(scan_to_cad_simulate_cli PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")
target_link_libraries(scan-to-cad-metrology PRIVATE scan_to_cad_simulate_cli)

add_executable(simulate_cli_tests
    tests/cli/test_simulation_records.cpp
    tests/cli/test_simulate_command.cpp
    tests/cli/test_simulate_scan.cpp)
target_link_libraries(simulate_cli_tests PRIVATE scan_to_cad_simulate_cli GTest::gtest_main)
target_compile_definitions(simulate_cli_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures")

add_test(NAME simulate_cli_tests COMMAND simulate_cli_tests)
set_tests_properties(simulate_cli_tests PROPERTIES LABELS "unit;integration")

# Registration: Kabsch/SVD rigid estimation and nearest-neighbour
# correspondences (SPEC §6.5, §8.2, §8.3). Open3D is reached only through
# scan_to_cad_adapters (KD-tree wrapper); no sim dependency (SPEC §3.2, §10.4).
add_library(scan_to_cad_registration STATIC
    src/registration/kabsch.cpp
    src/registration/correspondences.cpp
    src/registration/icp_eigen.cpp
    src/registration/icp_trimmed.cpp
    src/registration/preprocessing.cpp
    src/registration/ransac_global.cpp
    src/registration/icp_open3d.cpp
    src/registration/auto_registration.cpp
    src/registration/registration_status.cpp)
target_link_libraries(scan_to_cad_registration
    PUBLIC scan_to_cad_core scan_to_cad_adapters)

add_executable(registration_tests
    tests/registration/test_kabsch.cpp
    tests/registration/test_nearest_neighbor_index.cpp
    tests/registration/test_correspondences.cpp
    tests/registration/test_icp_eigen.cpp
    tests/registration/test_icp_trimmed.cpp
    tests/registration/test_preprocessing.cpp
    tests/registration/test_ransac_global.cpp
    tests/registration/test_icp_open3d.cpp
    tests/registration/test_cloud_normals.cpp
    tests/registration/test_auto_registration.cpp
    tests/registration/test_registration_status.cpp)
# The preprocessing tests also sample the CAD fixture (cad, io); test code may
# depend on any module (SPEC §3.2).
target_link_libraries(registration_tests PRIVATE
    scan_to_cad_registration scan_to_cad_io scan_to_cad_cad GTest::gtest_main)
# Link libraries of the registration target, recorded for the dependency check
# of the inspection path (SPEC §3.2, §10.4).
get_target_property(SCAN_TO_CAD_REGISTRATION_LIBS scan_to_cad_registration LINK_LIBRARIES)
string(REPLACE ";" "," SCAN_TO_CAD_REGISTRATION_LIBS "${SCAN_TO_CAD_REGISTRATION_LIBS}")
target_compile_definitions(registration_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures"
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    SCAN_TO_CAD_REGISTRATION_LINK_LIBRARIES="${SCAN_TO_CAD_REGISTRATION_LIBS}")

add_test(NAME registration_tests COMMAND registration_tests)
# OMP_NUM_THREADS=1 gives single-thread Open3D execution for this test run
# only (SPEC §14, §24 D10); production thread settings are not changed.
set_tests_properties(registration_tests PROPERTIES
    LABELS unit
    ENVIRONMENT "OMP_NUM_THREADS=1")

# ICP convergence/summary serializers (SPEC §8.2, §14, §17): core and the ICP
# header types only; no sim, no ground truth (SPEC §3.2, §10.4).
add_library(scan_to_cad_validation_export STATIC
    src/validation/icp_export.cpp
    src/validation/validation_helpers.cpp)
target_link_libraries(scan_to_cad_validation_export
    PUBLIC scan_to_cad_core)

# Registration demonstration harness and independent evaluation. Validation
# code: it may depend on sim and ground truth (SPEC §10.4); the estimator it
# calls receives none of it. Nothing in the inspection path links this library.
add_library(scan_to_cad_registration_demo STATIC src/validation/registration_demo.cpp)
target_link_libraries(scan_to_cad_registration_demo
    PUBLIC scan_to_cad_validation_export scan_to_cad_registration scan_to_cad_sim
           scan_to_cad_io scan_to_cad_cad scan_to_cad_core)

add_executable(registration_demo apps/registration_demo.cpp)
target_link_libraries(registration_demo PRIVATE scan_to_cad_registration_demo)

add_executable(validation_tests tests/validation/test_icp_export.cpp)
target_link_libraries(validation_tests PRIVATE scan_to_cad_validation_export GTest::gtest_main)

add_test(NAME validation_tests COMMAND validation_tests)
set_tests_properties(validation_tests PROPERTIES LABELS unit)

add_executable(registration_demo_tests tests/validation/test_registration_demo.cpp)
target_link_libraries(registration_demo_tests PRIVATE
    scan_to_cad_registration_demo GTest::gtest_main)
target_compile_definitions(registration_demo_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures"
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME registration_demo_tests COMMAND registration_demo_tests)
set_tests_properties(registration_demo_tests PROPERTIES LABELS "unit;integration")

# Integrated global-to-local registration validation driver. Validation code:
# it may depend on ground truth (SPEC §10.4); the pipeline it calls receives
# none of it. Nothing in the inspection path links this library.
add_library(scan_to_cad_auto_registration_validation STATIC
    src/validation/auto_registration_validation.cpp)
target_link_libraries(scan_to_cad_auto_registration_validation
    PUBLIC scan_to_cad_validation_export scan_to_cad_registration scan_to_cad_io
           scan_to_cad_cad scan_to_cad_core)

add_executable(auto_registration_validation apps/auto_registration_validation.cpp)
target_link_libraries(auto_registration_validation
    PRIVATE scan_to_cad_auto_registration_validation)

# Registration robustness and comparison benchmark (SPEC §14, §16). Validation
# code: it may depend on sim and on ground truth (SPEC §10.4); the registration
# components it calls receive only the two clouds, the configuration and, for
# the controlled local-optimizer protocol, an explicit initial transformation.
# Nothing in the inspection path links this library.
add_library(scan_to_cad_registration_benchmark STATIC
    src/validation/benchmark_record.cpp
    src/validation/benchmark_metrics.cpp
    src/validation/benchmark_cases.cpp
    src/validation/benchmark_runner.cpp)
target_link_libraries(scan_to_cad_registration_benchmark
    PUBLIC scan_to_cad_validation_export scan_to_cad_registration scan_to_cad_sim
           scan_to_cad_io scan_to_cad_cad scan_to_cad_core)

# The Open3D package version detected at configure time is recorded in the
# benchmark manifest (same mechanism as scan_to_cad_simulate_cli).
target_compile_definitions(scan_to_cad_registration_benchmark PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

add_executable(registration_benchmark apps/registration_benchmark.cpp)
target_link_libraries(registration_benchmark PRIVATE scan_to_cad_registration_benchmark)

add_executable(registration_benchmark_tests tests/validation/test_registration_benchmark.cpp)
target_link_libraries(registration_benchmark_tests PRIVATE
    scan_to_cad_registration_benchmark GTest::gtest_main)
target_compile_definitions(registration_benchmark_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures"
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME registration_benchmark_tests COMMAND registration_benchmark_tests)
# OMP_NUM_THREADS=1 gives single-thread Open3D execution for this test run
# only (SPEC §14, §24 D10); production thread settings are not changed.
set_tests_properties(registration_benchmark_tests PROPERTIES
    LABELS "unit;integration"
    ENVIRONMENT "OMP_NUM_THREADS=1")

# Report tests (SPEC §15.2, §18). The test-only Open3D helper confirms that the
# colored PLY loads in the installed Open3D. It is test code, is not part of the
# production report library, and sits in its own static library so that Open3D
# include paths (which carry a bundled GoogleTest) do not reach the test target.
add_library(report_test_open3d_loader STATIC tests/report/open3d_ply_loader.cpp)
target_include_directories(report_test_open3d_loader PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/report)
target_link_libraries(report_test_open3d_loader
    PUBLIC scan_to_cad_core
    PRIVATE Open3D::Open3D)

add_executable(report_tests
    tests/report/test_deviation_csv.cpp
    tests/report/test_deviation_heatmap.cpp
    tests/report/test_inspection_report.cpp
    tests/report/test_inspection_publish.cpp
    tests/report/test_inspection_manifest.cpp)
target_link_libraries(report_tests PRIVATE
    scan_to_cad_report report_test_open3d_loader GTest::gtest_main)
target_compile_definitions(report_tests PRIVATE
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME report_tests COMMAND report_tests)
# OMP_NUM_THREADS=1 gives single-thread Open3D execution for this test run
# only (SPEC §14, §24 D10); production thread settings are not changed.
set_tests_properties(report_tests PROPERTIES
    LABELS unit
    ENVIRONMENT "OMP_NUM_THREADS=1")

# Inspection tests (SPEC §9.2, §9.4, §9.5, §12, §15.2): tolerance, region,
# defect, coverage and verdict. The fixtures are the header-only report
# fixtures; no report library or Open3D test helper is linked.
add_executable(inspection_tests
    tests/inspection/test_tolerance.cpp
    tests/inspection/test_inspection_region.cpp
    tests/inspection/test_defect_regions.cpp
    tests/inspection/test_surface_coverage.cpp
    tests/inspection/test_inspection_verdict.cpp
    tests/inspection/test_outlier_diagnostics.cpp)
target_link_libraries(inspection_tests PRIVATE scan_to_cad_inspection GTest::gtest_main)
target_compile_definitions(inspection_tests PRIVATE
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME inspection_tests COMMAND inspection_tests)
# OMP_NUM_THREADS=1 gives single-thread Open3D execution for this test run
# only (SPEC §14, §24 D10); production thread settings are not changed.
set_tests_properties(inspection_tests PROPERTIES
    LABELS unit
    ENVIRONMENT "OMP_NUM_THREADS=1")

# Module-boundary and ground-truth separation checks over the production
# sources (SPEC §3.2, §10.4, §12). Reads source text only; links no project
# library.
add_executable(structure_tests tests/structure/test_module_separation.cpp)
target_link_libraries(structure_tests PRIVATE GTest::gtest_main)
target_compile_definitions(structure_tests PRIVATE
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME structure_tests COMMAND structure_tests)
set_tests_properties(structure_tests PROPERTIES LABELS unit)

# Deviation measurement validation (SPEC §10.4, §16.1). Validation code: it
# may depend on sim and ground truth; the deviation and report code it calls
# receives none of it. Nothing in the inspection path links this library.
add_library(scan_to_cad_deviation_validation STATIC
    src/validation/deviation_validation.cpp
    src/validation/inspection_validation.cpp
    src/validation/scan_quality_metrics.cpp
    src/validation/scan_quality_experiments.cpp
    src/validation/registration_metrology_experiments.cpp)
target_link_libraries(scan_to_cad_deviation_validation
    PUBLIC scan_to_cad_report scan_to_cad_deviation scan_to_cad_sim
           scan_to_cad_io scan_to_cad_cad scan_to_cad_core
           scan_to_cad_registration_benchmark scan_to_cad_registration
           scan_to_cad_validation_export)

add_executable(deviation_validation apps/deviation_validation.cpp)
target_link_libraries(deviation_validation PRIVATE scan_to_cad_deviation_validation)
target_compile_definitions(deviation_validation PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

# Controlled inspection validation driver (supplied identity alignment).
add_executable(inspection_validation apps/inspection_validation.cpp)
target_link_libraries(inspection_validation PRIVATE scan_to_cad_deviation_validation)
target_compile_definitions(inspection_validation PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

# Scan-quality experiment driver (supplied true alignment; validation only).
add_executable(scan_quality_experiments apps/scan_quality_experiments.cpp)
target_link_libraries(scan_quality_experiments PRIVATE scan_to_cad_deviation_validation)
target_compile_definitions(scan_quality_experiments PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

# Registration-induced metrology experiment driver (validation only).
add_executable(registration_metrology_experiments apps/registration_metrology_experiments.cpp)
target_link_libraries(registration_metrology_experiments PRIVATE scan_to_cad_deviation_validation)
target_compile_definitions(registration_metrology_experiments PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

# Synthetic semiconductor-package inspection demonstration. The operational
# inspection (package_demo_inspection.cpp) includes no simulator header; the
# harness (package_demo_scenarios.cpp) owns the simulator and the ground truth.
add_library(scan_to_cad_package_demo STATIC
    src/validation/package_demo_inspection.cpp
    src/validation/package_demo_scenarios.cpp)
target_link_libraries(scan_to_cad_package_demo PUBLIC scan_to_cad_deviation_validation
    scan_to_cad_inspection_workflow)

add_executable(package_demo apps/package_demo.cpp)
target_link_libraries(package_demo PRIVATE scan_to_cad_package_demo)
target_compile_definitions(package_demo PRIVATE
    SCAN_TO_CAD_OPEN3D_VERSION="${Open3D_VERSION}")

# Validation-only evaluation of the candidate registration acceptance policy
# (stress tests, independent package runs, fixture regression, production-path check).
add_executable(package_policy_evaluation apps/package_policy_evaluation.cpp)
target_link_libraries(package_policy_evaluation PRIVATE scan_to_cad_package_demo)

add_executable(deviation_validation_tests
    tests/validation/test_deviation_validation.cpp
    tests/validation/test_inspection_validation.cpp
    tests/validation/test_scan_quality_experiments.cpp
    tests/validation/test_registration_metrology_experiments.cpp
    tests/validation/test_package_demo.cpp
    tests/validation/test_inspection_workflow.cpp)
target_link_libraries(deviation_validation_tests PRIVATE
    scan_to_cad_package_demo scan_to_cad_deviation_validation scan_to_cad_inspect_cli
    GTest::gtest_main)
target_compile_definitions(deviation_validation_tests PRIVATE
    SCAN_TO_CAD_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/fixtures"
    SCAN_TO_CAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME deviation_validation_tests COMMAND deviation_validation_tests)
set_tests_properties(deviation_validation_tests PROPERTIES
    LABELS "unit;integration;validation"
    ENVIRONMENT "OMP_NUM_THREADS=1")
