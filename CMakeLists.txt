# Build of the NDPP C++ core and its Python bindings.
#
# The core (ndpp/core) is a header-only C++17 library. The Python extension
# module ndpp._core binds it with nanobind. scikit-build-core drives this file
# from `pip install`; it can also be configured directly with CMake for C++
# development.
cmake_minimum_required(VERSION 3.18...3.31)
project(ndpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(NDPP_BUILD_PYTHON "Build the ndpp._core Python extension module" ON)
option(NDPP_BUILD_TESTS "Build the C++ unit tests (Catch2)" OFF)
option(NDPP_COVERAGE "Instrument the C++ code for line coverage (GCC/gcov)" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

#===============================================================================
# Header-only core
#===============================================================================

add_library(ndpp_core INTERFACE)
target_include_directories(ndpp_core INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/ndpp/core>)
target_compile_features(ndpp_core INTERFACE cxx_std_17)

# Coverage instrumentation (tools/coverage.sh): every target that uses the
# core is compiled and linked with gcov's flags, with little optimization so
# that each line is attributed to itself
if(NDPP_COVERAGE)
  if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "NDPP_COVERAGE needs GCC")
  endif()
  # Non-atomic counters: atomic ones (the default with threads) make the
  # OpenMP loops many times slower; a lost increment cannot turn a covered
  # line into an uncovered one
  target_compile_options(ndpp_core INTERFACE
    --coverage -fprofile-update=single -O1 -g)
  target_link_options(ndpp_core INTERFACE --coverage)
endif()

#===============================================================================
# Python bindings
#===============================================================================

if(NDPP_BUILD_PYTHON)
  find_package(Python 3.11 REQUIRED COMPONENTS Interpreter Development.Module)

  # Locate nanobind through the Python package that provides it
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
  find_package(nanobind CONFIG REQUIRED)

  nanobind_add_module(_core NB_STATIC src/bindings.cpp)
  target_link_libraries(_core PRIVATE ndpp_core)

  # OpenMP parallelizes the incoming energy grid of a reaction
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(_core PRIVATE OpenMP::OpenMP_CXX)
  endif()

  # Build the module inside the package directory, so that an in-place
  # editable install (pip install -e . -Ceditable.mode=inplace) can import it
  set_target_properties(_core PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ndpp)

  install(TARGETS _core LIBRARY DESTINATION ndpp)
endif()

#===============================================================================
# C++ unit tests
#===============================================================================

if(NDPP_BUILD_TESTS)
  # Use an installed Catch2 3 if there is one; otherwise fetch it
  find_package(Catch2 3 QUIET)
  if(NOT Catch2_FOUND)
    include(FetchContent)
    FetchContent_Declare(Catch2
      GIT_REPOSITORY https://github.com/catchorg/Catch2.git
      GIT_TAG v3.7.1
      GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(Catch2)
    list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
  endif()

  add_executable(ndpp_tests
    tests/cpp/test_interp.cpp
    tests/cpp/test_optimize.cpp
    tests/cpp/test_special.cpp
    tests/cpp/test_twobody.cpp)
  target_link_libraries(ndpp_tests PRIVATE ndpp_core Catch2::Catch2WithMain)
  target_include_directories(ndpp_tests PRIVATE tests/cpp)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(ndpp_tests PRIVATE -Wall -Wextra -Wpedantic)
  endif()

  include(CTest)
  include(Catch)
  catch_discover_tests(ndpp_tests)
endif()
