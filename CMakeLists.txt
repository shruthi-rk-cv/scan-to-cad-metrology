cmake_minimum_required(VERSION 3.18)

project(scan-to-cad-metrology LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Open3D REQUIRED)

add_executable(scan-to-cad-metrology src/main.cpp)

target_link_libraries(scan-to-cad-metrology PRIVATE Open3D::Open3D)
