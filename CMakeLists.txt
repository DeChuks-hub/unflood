cmake_minimum_required(VERSION 3.21)
project(ambaliya LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP COMPONENTS CXX)

# The solver as a plain C++ library, so it can be tested without Python.
add_library(swe2d STATIC cpp/swe2d.cpp)
target_include_directories(swe2d PUBLIC cpp)
set_target_properties(swe2d PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(OpenMP_CXX_FOUND)
  target_link_libraries(swe2d PUBLIC OpenMP::OpenMP_CXX)
endif()
if(MSVC)
  # /fp:precise (no fused multiply-add) keeps every operation identical to numpy's.
  target_compile_options(swe2d PRIVATE /W4 /permissive- /fp:precise)
else()
  # No fused multiply-add contraction, for the same reason.
  target_compile_options(swe2d PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
endif()

if(SKBUILD)
  # Python extension module ambaliya._core (built by scikit-build-core via pip).
  set(PYBIND11_FINDPYTHON ON)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_core MODULE cpp/bindings.cpp)
  target_link_libraries(_core PRIVATE swe2d)
  install(TARGETS _core DESTINATION ambaliya)
endif()

option(AMBALIYA_BUILD_TESTS "Build the C++ unit tests" OFF)
if(AMBALIYA_BUILD_TESTS)
  enable_testing()
  add_executable(test_swe2d cpp/tests/test_swe2d.cpp)
  target_link_libraries(test_swe2d PRIVATE swe2d)
  add_test(NAME test_swe2d COMMAND test_swe2d)
endif()
