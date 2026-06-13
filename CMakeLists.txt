cmake_minimum_required(VERSION 3.20)
project(cavity3d CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(cavity3d src/cavity3d.cpp)

# Aggressive optimisation + native vectorisation for the hot loops.
target_compile_options(cavity3d PRIVATE
  $<$<CONFIG:Release>:-O3 -march=native -funroll-loops>)

# OpenMP (shared-memory parallelism).
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
  target_link_libraries(cavity3d PRIVATE OpenMP::OpenMP_CXX)
endif()
