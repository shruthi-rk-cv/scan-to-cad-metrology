cmake_minimum_required(VERSION 3.18)

project(scan-to-cad-metrology LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Open3D REQUIRED)

add_executable(scan-to-cad-metrology src/main.cpp)

target_link_libraries(scan-to-cad-metrology PRIVATE Open3D::Open3D)

# Foundational core: header-only, Eigen only (SPEC §3.2, §6.1).
find_package(Eigen3 REQUIRED NO_MODULE)

add_library(scan_to_cad_core INTERFACE)
target_include_directories(scan_to_cad_core INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(scan_to_cad_core INTERFACE Eigen3::Eigen)

# Unit tests (SPEC §15.2, §20). Open3D is intentionally not linked.
enable_testing()
# Use the system GoogleTest (SPEC §20). CMAKE_PREFIX_PATH is skipped so the
# GoogleTest copy shipped inside the Open3D prefix is not selected.
find_package(GTest REQUIRED CONFIG NO_CMAKE_PATH NO_CMAKE_ENVIRONMENT_PATH)

add_executable(core_tests
    tests/core/test_status.cpp
    tests/core/test_rigid_transform.cpp
    tests/core/test_point_cloud.cpp
    tests/core/test_units.cpp
    tests/core/test_rng.cpp
    tests/core/test_triangle_geometry.cpp)
target_link_libraries(core_tests PRIVATE scan_to_cad_core GTest::gtest_main)

add_test(NAME core_tests COMMAND core_tests)
set_tests_properties(core_tests PROPERTIES LABELS unit)
