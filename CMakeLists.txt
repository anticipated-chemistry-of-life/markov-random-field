cmake_minimum_required(VERSION 3.30)

project(
  acol
  VERSION 0.1
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Nothing here uses C++20 modules. Without this, CMake + Ninja run a module
# dependency scan on every .cpp and fail on toolchains that ship no
# clang-scan-deps (the conda-forge clang, for one).
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE
      Release
      CACHE STRING "Build type" FORCE)
endif()

# =============================================================================
# Options
#
# Which sources of information to compile in? These are independent: any
# combination is valid except LOTUS=OFF and SIMPLE_DATA=OFF, which Types.h
# rejects with a static_assert (Y would not be informed by anything).
#
# The pixi tasks drive these with single letters: l -> LOTUS, s -> SIMPLE_DATA, m
# -> USE_MS_DATA (see `pixi task list`).
# =============================================================================

option(LOTUS "Compile in the LOTUS data source" OFF)
option(SIMPLE_DATA "Compile in the simple error model data source" OFF)
option(USE_MS_DATA "Compile in the mass spec data source" OFF)
option(BUILD_TESTING "Configure the acol_unitTests target" ON)

# Which storage backs the field, and which backs the node state, are not options
# here. They are two aliases in src/storages/storage_backend.h, chosen
# independently and edited by hand.

if(NOT LOTUS AND NOT SIMPLE_DATA)
  message(
    FATAL_ERROR
      "No source of data was compiled in: Y could not be informed by anything. Configure with "
      "at least one of -DLOTUS=ON or -DSIMPLE_DATA=ON (or a preset such as 'debug-ls')."
  )
endif()

message(
  STATUS
    "acol data sources: LOTUS=${LOTUS} SIMPLE_DATA=${SIMPLE_DATA} USE_MS_DATA=${USE_MS_DATA}"
)

# A build that profiles the whole run with gperftools' CPU profiler, into
# <out>_profile.prof (src/profiling.h). The `profile-*` presets turn it on.
#
# It adds -g and frame pointers to every target, coretools and stattools
# included, which is why it has to come before FetchContent_MakeAvailable
# below. -g changes no generated code. Frame pointers are what gperftools'
# default unwinder walks; they cost a register, so expect a percent or two
# against the plain release build.
#
# stattools has a PROFILING option of its own. It profiles only its MCMC, into
# profile.prof in the working directory, and links tcmalloc when it finds it,
# which swaps the allocator under the profile. The two would also start the one
# profiler twice, so they are kept apart.
option(ACOL_PROFILING "Profile the whole run with gperftools into <out>_profile.prof" OFF)
if(ACOL_PROFILING)
  if(PROFILING)
    message(FATAL_ERROR "ACOL_PROFILING and stattools' PROFILING both start gperftools' "
                        "profiler; configure with -DPROFILING=OFF.")
  endif()
  find_path(ACOL_GPERFTOOLS_INCLUDE_DIR gperftools/profiler.h REQUIRED)
  find_library(ACOL_GPERFTOOLS_PROFILER profiler REQUIRED)
  add_compile_options(-g -fno-omit-frame-pointer -mno-omit-leaf-frame-pointer)
  message(STATUS "acol profiling the whole run with ${ACOL_GPERFTOOLS_PROFILER}")
endif()

# =============================================================================
# Dependencies
# =============================================================================

include(FetchContent)

# SOURCE_DIR points into the source tree (not the build tree) so that the debug
# and release build directories share a single checkout.
#
# SYSTEM makes the fetched targets hand their include directories to us as
# -isystem. Without it the strict warning set below is applied to the headers of
# armadillo, fmt and friends -- which xmake never did, because it pulls those in
# as packages -- and -Wformat=2 -Werror fails the build inside armadillo_bits.
#
# The two commits are pinned. An upstream change reaches a build only when a
# commit here moves the pin. Move both together, because stattools needs a
# matching coretools.
FetchContent_Declare(
  coretools
  GIT_REPOSITORY https://bitbucket.org/wegmannlab/coretools.git
  GIT_TAG db3a20ec4ca3726f5f4978545cc0038313d0593a
  SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/coretools" SYSTEM)

FetchContent_Declare(
  stattools
  GIT_REPOSITORY https://bitbucket.org/wegmannlab/stattools.git
  GIT_TAG 4f3ad102bf1e6ed22cabeec40e9e52e61aa63595
  SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/stattools" SYSTEM)

FetchContent_MakeAvailable(coretools stattools)

# Header-only helpers used by src/ntfy. Prefer an installed copy (the conda
# environment ships nlohmann_json), otherwise fetch them.
find_package(nlohmann_json 3.11 QUIET)
if(NOT nlohmann_json_FOUND)
  FetchContent_Declare(
    nlohmann_json
    URL https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz
        SYSTEM)
  FetchContent_MakeAvailable(nlohmann_json)
endif()

find_package(stduuid QUIET)
if(NOT stduuid_FOUND)
  set(UUID_BUILD_TESTS
      OFF
      CACHE BOOL "" FORCE)
  set(UUID_SYSTEM_GENERATOR
      OFF
      CACHE BOOL "" FORCE)
  FetchContent_Declare(
    stduuid
    GIT_REPOSITORY https://github.com/mariusbancila/stduuid.git
    GIT_TAG v1.2.3
    SYSTEM)
  FetchContent_MakeAvailable(stduuid)
endif()

# armadillo, fast_float, fmt, zlib and OpenMP are deliberately not searched for
# here: coretools links them PUBLIC, so they reach us through the coretools
# target, exactly as they did through xmake's `{public = true}` packages.
# Where armadillo and fmt come from is coretools' business, and two of its
# options decide it. FETCHARMA=ON (its default) downloads armadillo and builds it
# from coretools/arma; OFF finds an installed one and links it by name. CONDA=ON
# finds an installed fmt instead of downloading it, and turns FETCHARMA off as
# well. The presets in CMakePresets.json set FETCHARMA=OFF and CONDA=ON, so a
# build configured through them uses the pixi environment's armadillo and fmt.
# Either way, looking either up again here would put a second copy on the link
# line next to the one coretools chose.

# src/ntfy/TNtfyNotifier.h builds httplib with CPPHTTPLIB_OPENSSL_SUPPORT.
find_package(OpenSSL REQUIRED)

# =============================================================================
# Sources
# =============================================================================

file(GLOB_RECURSE ACOL_SOURCES CONFIGURE_DEPENDS
     "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
file(GLOB_RECURSE ACOL_HEADERS CONFIGURE_DEPENDS
     "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h")
file(GLOB_RECURSE ACOL_TEST_SOURCES CONFIGURE_DEPENDS
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp")

# -Wreturn-local-addr is GCC-only; clang spells it -Wreturn-stack-address and
# would reject the unknown name under -Werror.
set(ACOL_WARNINGS
    -Wall
    -Wextra
    -Werror
    -Wpedantic
    -Wuninitialized
    -Warray-bounds
    -Wnull-dereference
    -Wdouble-promotion
    -Wformat=2
    -Wundef
    $<$<CXX_COMPILER_ID:GNU>:-Wreturn-local-addr>)

# The runtime search path for the build environment's own libraries.
#
# A binary built here links against the environment's libstdc++, libgomp, libz,
# libopenblas and libarpack, and the system holds older copies of all of them
# under the same sonames. CMake will not write a runtime search path in that
# situation: it warns that it "cannot generate a safe runtime search path" and
# writes none, so the loader takes the system copies and the binary fails to
# start on a distribution whose libstdc++ predates the environment's gcc.
# Conda sets no LD_LIBRARY_PATH either, by design, so running inside the
# environment does not help.
#
# So name the directories outright: the environment's lib, and the compiler's
# own runtime directory beside it, which is where libgomp sits.
#
# Nothing else, and the list is a whitelist on purpose. Most of the compiler's
# implicit link directories are build-time ones. The sysroot holds the glibc
# the compiler links against, so that the binary runs on an older system than
# the one that built it -- put it on a runtime search path and the loader pairs
# the system's ld.so with that libc, which fails as an undefined GLIBC_PRIVATE
# symbol. lib/stubs holds libraries that exist only to satisfy a link. Either
# one on the path is a binary that does not start.
#
# The cost: the environment's absolute path is written into the binary, so
# moving or deleting the environment breaks it, and a binary copied to another
# machine needs those libraries at that path. `-static-libstdc++` is the
# alternative for a binary that travels, and it covers only libstdc++.
set(ACOL_ENV_RPATH_DIRS "")
if(DEFINED ENV{CONDA_PREFIX})
  set(ACOL_ENV_RPATH_DIRS "$ENV{CONDA_PREFIX}/lib")
  foreach(dir IN LISTS CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
    # A prefix test and not a regex: a path may hold characters a regex reads.
    # The trailing slash matters -- it admits the versioned directory under
    # lib/gcc and not lib/gcc itself, which holds no library.
    string(FIND "${dir}" "$ENV{CONDA_PREFIX}/lib/gcc/" position)
    if(position EQUAL 0)
      list(APPEND ACOL_ENV_RPATH_DIRS "${dir}")
    endif()
  endforeach()
  list(REMOVE_DUPLICATES ACOL_ENV_RPATH_DIRS)
  message(STATUS "acol runtime search path: ${ACOL_ENV_RPATH_DIRS}")
endif()

# The commit of this tree, for the start notification. coretools reports its own commit. The
# header is generated at every build and rewritten only when the commit changes.
add_custom_target(
  acol_commit
  COMMAND
    ${CMAKE_COMMAND} "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
    "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/generated/acol_commit.h" -P
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/commit.cmake"
  BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/generated/acol_commit.h"
  VERBATIM)

# Everything src/**.cpp needs, regardless of which binary it ends up in. The
# unit tests recompile src/ rather than linking a shared object library because
# they add CHECK_INTERVALS, which changes the coretools headers the sources are
# compiled against.
function(acol_add_common_sources target)
  target_sources(${target} PRIVATE ${ACOL_SOURCES} ${ACOL_HEADERS})
  target_include_directories(${target}
                             PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src"
                                     "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_dependencies(${target} acol_commit)
  target_link_libraries(
    ${target} PRIVATE coretools stattools OpenSSL::SSL OpenSSL::Crypto
                      nlohmann_json::nlohmann_json stduuid)
  target_compile_features(${target} PRIVATE cxx_std_20)
  set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)

  if(LOTUS)
    target_compile_definitions(${target} PRIVATE USE_LOTUS)
  endif()
  if(SIMPLE_DATA)
    target_compile_definitions(${target} PRIVATE USE_SIMPLE_ERROR_MODEL)
  endif()
  if(USE_MS_DATA)
    target_compile_definitions(${target} PRIVATE USE_MS_DATA)
  endif()

  # httplib reads the trust store from the macOS keychain when built against
  # OpenSSL.
  if(APPLE)
    target_link_libraries(${target} PRIVATE "-framework CoreFoundation"
                                            "-framework Security")
  endif()

  # One flag per directory. The GNU linker takes a colon-separated list here and
  # Apple's takes exactly one path, so the portable spelling is to repeat it.
  foreach(dir IN LISTS ACOL_ENV_RPATH_DIRS)
    target_link_options(${target} PRIVATE "-Wl,-rpath,${dir}")
  endforeach()
endfunction()

# =============================================================================
# Main executable
# =============================================================================

add_executable(${PROJECT_NAME} main.cpp)
acol_add_common_sources(${PROJECT_NAME})
target_compile_definitions(${PROJECT_NAME} PRIVATE DEVTOOLS DEV_LOCATION)
target_compile_options(${PROJECT_NAME} PRIVATE ${ACOL_WARNINGS})
if(ACOL_PROFILING)
  target_compile_definitions(${PROJECT_NAME} PRIVATE ACOL_PROFILING)
  target_include_directories(${PROJECT_NAME} SYSTEM PRIVATE "${ACOL_GPERFTOOLS_INCLUDE_DIR}")
  target_link_libraries(${PROJECT_NAME} PRIVATE "${ACOL_GPERFTOOLS_PROFILER}")
endif()

# =============================================================================
# Storage benchmark
#
# The project's dense storages against armadillo matrices holding the same
# cells; see bench/dense_storage_bench.cpp. EXCLUDE_FROM_ALL: `pixi run bench`
# asks for it. It needs the phylogeny and the headers, not the data sources.
# =============================================================================

add_executable(${PROJECT_NAME}_dense_bench EXCLUDE_FROM_ALL
               bench/dense_storage_bench.cpp src/tree/TPhylogeny.cpp)
target_include_directories(${PROJECT_NAME}_dense_bench
                           PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(${PROJECT_NAME}_dense_bench PRIVATE coretools)
target_compile_options(${PROJECT_NAME}_dense_bench PRIVATE ${ACOL_WARNINGS})
foreach(dir IN LISTS ACOL_ENV_RPATH_DIRS)
  target_link_options(${PROJECT_NAME}_dense_bench PRIVATE "-Wl,-rpath,${dir}")
endforeach()

# =============================================================================
# Unit tests
#
# EXCLUDE_FROM_ALL: `pixi run build` only builds acol, `pixi run test` asks for this
# target explicitly.
# =============================================================================

if(BUILD_TESTING)
  enable_testing()

  set(gtest_force_shared_crt
      ON
      CACHE BOOL "" FORCE)
  set(gtest_disable_pthreads
      ON
      CACHE BOOL "" FORCE)
  set(INSTALL_GTEST
      OFF
      CACHE BOOL "" FORCE)
  FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG main)
  FetchContent_MakeAvailable(googletest)

  add_executable("${PROJECT_NAME}_unitTests" EXCLUDE_FROM_ALL
                 ${ACOL_TEST_SOURCES})
  acol_add_common_sources("${PROJECT_NAME}_unitTests")
  target_include_directories("${PROJECT_NAME}_unitTests"
                             PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests")
  target_link_libraries("${PROJECT_NAME}_unitTests" PRIVATE GTest::gtest_main
                                                            GTest::gmock_main)
  target_compile_definitions(
    "${PROJECT_NAME}_unitTests"
    PRIVATE CHECK_INTERVALS
            ACOL_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/test_data")
  target_compile_options("${PROJECT_NAME}_unitTests" PRIVATE -Wall -Wextra)

  add_test(NAME "${PROJECT_NAME}_unitTests" COMMAND "${PROJECT_NAME}_unitTests")
endif()
