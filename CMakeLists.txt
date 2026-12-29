cmake_minimum_required(VERSION 3.24)

project(Interpolation
        VERSION 1.2.0
        DESCRIPTION "Header-only C++23 library for one-dimensional interpolation and polynomial arithmetic"
        HOMEPAGE_URL "https://github.com/da380/Interpolation"
        LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR
    "In-source builds are not allowed. Configure into a separate build "
    "directory, for example: cmake -S . -B build. You may need to remove "
    "CMakeCache.txt and CMakeFiles/ first.")
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# ---------------------------------------------------------------------------
# Dependencies
#
# NumericConcepts is the library's only dependency: header-only, and used for
# the Real / Complex / RealOrComplex vocabulary that the public concepts refine.
#
# The revision fetched is a cache variable whose default is a fixed revision
# (a release's tag, or a commit), the one every library of the family names
# for NumericConcepts, so that a build can be made again and does not depend
# on which library declares it first.
# From outside: cmake -DINTERPOLATION_NUMERICCONCEPTS_TAG=<tag or commit>
#
# The package registry is excluded so that this never resolves from an
# unrelated sibling project's build tree, which would make local builds depend
# on directories outside this repository and diverge from CI.
# ---------------------------------------------------------------------------
set(INTERPOLATION_NUMERICCONCEPTS_TAG v1.1.0 CACHE STRING
    "The NumericConcepts revision to fetch if none is installed")
mark_as_advanced(INTERPOLATION_NUMERICCONCEPTS_TAG)

option(INTERPOLATION_INSTALL "Generate the install and export rules" ${PROJECT_IS_TOP_LEVEL})
# A dependency fetched into this build installs itself only if its own switch
# is on; when this library is to be installed, so must it be, or the exported
# package would name one that is not there.
if(INTERPOLATION_INSTALL)
  set(NUMERICCONCEPTS_INSTALL ON CACHE BOOL "Install NumericConcepts alongside Interpolation")
endif()

include(FetchContent)
FetchContent_Declare(
  NumericConcepts
  GIT_REPOSITORY https://github.com/da380/NumericConcepts.git
  GIT_TAG ${INTERPOLATION_NUMERICCONCEPTS_TAG}
  SYSTEM
  FIND_PACKAGE_ARGS NO_CMAKE_PACKAGE_REGISTRY NO_CMAKE_SYSTEM_PACKAGE_REGISTRY)
FetchContent_MakeAvailable(NumericConcepts)
if(NOT TARGET NumericConcepts::NumericConcepts)
  add_library(NumericConcepts::NumericConcepts ALIAS NumericConcepts)
endif()

# ---------------------------------------------------------------------------
# The library
# ---------------------------------------------------------------------------
add_library(Interpolation INTERFACE)
add_library(Interpolation::Interpolation ALIAS Interpolation)

target_compile_features(Interpolation INTERFACE cxx_std_23)

target_link_libraries(Interpolation INTERFACE NumericConcepts::NumericConcepts)

target_include_directories(Interpolation INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# ---------------------------------------------------------------------------
# Install and export, so find_package(Interpolation) works from an install tree
#
# INTERPOLATION_INSTALL (above) is on when this is the top-level project and
# off when it is consumed by another, whose own install would otherwise carry
# this library's files and whose export sets would have to hold
# NumericConcepts.
# ---------------------------------------------------------------------------
if(INTERPOLATION_INSTALL)
  install(TARGETS Interpolation EXPORT InterpolationTargets)

  install(DIRECTORY include/Interpolation
          DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
          FILES_MATCHING PATTERN "*.hpp")

  install(EXPORT InterpolationTargets
          FILE InterpolationTargets.cmake
          NAMESPACE Interpolation::
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Interpolation)

  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/InterpolationConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
    ARCH_INDEPENDENT)

  configure_package_config_file(
    cmake/InterpolationConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/InterpolationConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Interpolation)

  install(FILES
          ${CMAKE_CURRENT_BINARY_DIR}/InterpolationConfig.cmake
          ${CMAKE_CURRENT_BINARY_DIR}/InterpolationConfigVersion.cmake
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Interpolation)
endif()

# ---------------------------------------------------------------------------
# Developer targets, only when this is the top-level project
#
# Every target here is prefixed interpolation_, so that none can collide with a
# target of a project that consumes this one; the programs keep their names.
# ---------------------------------------------------------------------------
if(PROJECT_IS_TOP_LEVEL)
  option(INTERPOLATION_BUILD_EXAMPLES "Build the example programs" ON)
  option(INTERPOLATION_BUILD_TESTS    "Build the test suite" ON)
  option(INTERPOLATION_BUILD_DOCS     "Build the Doxygen API documentation" OFF)
  option(INTERPOLATION_BUILD_BENCHMARKS
         "Build the benchmark harness" OFF)

  option(INTERPOLATION_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

  # Warnings are enabled on our own targets rather than globally, so that
  # FetchContent dependencies are not held to them.
  if(MSVC)
    set(INTERPOLATION_WARNINGS /W4)
    if(INTERPOLATION_WARNINGS_AS_ERRORS)
      list(APPEND INTERPOLATION_WARNINGS /WX)
    endif()
  else()
    set(INTERPOLATION_WARNINGS -Wall -Wextra -Wpedantic)
    if(INTERPOLATION_WARNINGS_AS_ERRORS)
      list(APPEND INTERPOLATION_WARNINGS -Werror)
    endif()
  endif()

  if(INTERPOLATION_BUILD_EXAMPLES)
    add_subdirectory(examples)
  endif()

  if(INTERPOLATION_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
  endif()

  # Off by default and never run in CI: timings on a shared runner are noise.
  if(INTERPOLATION_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
  endif()

  if(INTERPOLATION_BUILD_DOCS)
    find_package(Doxygen REQUIRED)
    set(INTERPOLATION_DOXYGEN_CONFIG ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
    configure_file(docs/Doxyfile.in ${INTERPOLATION_DOXYGEN_CONFIG} @ONLY)
    add_custom_target(interpolation_docs
      COMMAND ${DOXYGEN_EXECUTABLE} ${INTERPOLATION_DOXYGEN_CONFIG}
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
      COMMENT "Generating Interpolation API documentation"
      VERBATIM)
  endif()
endif()
