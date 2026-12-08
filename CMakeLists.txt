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

#===============================================================================
# Python bindings
#===============================================================================

find_package(Python 3.11 REQUIRED COMPONENTS Interpreter Development.Module)

# Locate nanobind through the Python package that provides it
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_core NB_STATIC src/bindings.cpp)
target_link_libraries(_core PRIVATE ndpp_core)

# Build the module inside the package directory, so that an in-place
# editable install (pip install -e . -Ceditable.mode=inplace) can import it
set_target_properties(_core PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ndpp)

install(TARGETS _core LIBRARY DESTINATION ndpp)
