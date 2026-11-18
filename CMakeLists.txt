cmake_minimum_required(VERSION 3.24)
project(freddie-core-tests LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 23)   # the freddie headers need C++23, as in freddie-core
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# The freddie-core source tree under test (its CMake project is built here, as a subproject).
set(FREDDIE_CORE_DIR "" CACHE PATH "freddie-core source tree to test")
if(FREDDIE_CORE_DIR STREQUAL "" OR NOT EXISTS "${FREDDIE_CORE_DIR}/CMakeLists.txt")
  message(FATAL_ERROR "Set -DFREDDIE_CORE_DIR=<path to the freddie-core source tree>")
endif()
add_subdirectory("${FREDDIE_CORE_DIR}" freddie-core)

include(FetchContent)
FetchContent_Declare(doctest
  GIT_REPOSITORY https://github.com/doctest/doctest.git
  GIT_TAG v2.4.11 GIT_SHALLOW ON)
FetchContent_MakeAvailable(doctest)

enable_testing()
add_executable(freddie-tests
  tests/test_main.cpp tests/test_cigar.cpp tests/test_polya.cpp tests/test_block_graph.cpp
  tests/test_canon_matrix.cpp tests/test_ilp.cpp tests/test_parity.cpp tests/test_review_fixes.cpp
  tests/test_compatible_reads.cpp tests/test_keep_supported_sites.cpp tests/test_truncation_coverage.cpp tests/test_resolve_capped.cpp
  tests/test_extend_overhang.cpp tests/test_isoform_cap.cpp tests/test_tags.cpp tests/test_cell_matrix.cpp
  tests/test_putagene_cli.cpp tests/test_molecule_support.cpp tests/test_molecule_matrix.cpp
  tests/test_barcode_celltypes.cpp
  tests/test_junctions.cpp
)
target_link_libraries(freddie-tests PRIVATE freddie doctest::doctest)
# freddie-core sets the run path to its dependency prefix for its own targets only; use the same directory here.
get_filename_component(_hts_dir "${HTSLIB_LIBRARY}" DIRECTORY)
set_target_properties(freddie-tests PROPERTIES BUILD_RPATH "${_hts_dir}")
set(FREDDIE_TEST_DATA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/tests/data" CACHE PATH
  "Directory with fixture.bam(.bai) and fixture.celltypes.tsv; fixture tests are skipped if absent")
target_compile_definitions(freddie-tests PRIVATE FREDDIE_TEST_DATA_DIR="${FREDDIE_TEST_DATA_DIR}")
# The command-line tests run the freddie-core binary built here.
add_dependencies(freddie-tests freddie-core)
target_compile_definitions(freddie-tests PRIVATE FREDDIE_CORE_BIN="$<TARGET_FILE:freddie-core>")
add_test(NAME unit COMMAND freddie-tests)
