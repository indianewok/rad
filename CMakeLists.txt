cmake_minimum_required(VERSION 3.18)
project(rad VERSION 1.0.2 LANGUAGES C CXX)
include(FetchContent)
# --------------------------------------------------------------------------
#language standard
# --------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
function(set_required_build_settings_for_GCC8)
    # Always link with libstdc++fs.a when using GCC 8.
    # Note: This command makes sure that this option comes pretty late on the cmdline.
    link_libraries( "$<$<AND:$<CXX_COMPILER_ID:GNU>,$<VERSION_LESS:$<CXX_COMPILER_VERSION>,9.0>>:-lstdc++fs>" )
endfunction()
set_required_build_settings_for_GCC8()

# --------------------------------------------------------------------------
# OpenMP (auto-detect libomp on macOS via Homebrew or MacPorts)
# --------------------------------------------------------------------------
if(APPLE)
    # Check common Homebrew locations (Apple Silicon + Intel)
    foreach(_omp_prefix
        "/opt/homebrew/opt/libomp"
        "/usr/local/opt/libomp"
        "/opt/local"
    )
        if(EXISTS "${_omp_prefix}" AND NOT OpenMP_FOUND)
            list(APPEND CMAKE_PREFIX_PATH "${_omp_prefix}")
        endif()
    endforeach()
endif()
find_package(OpenMP REQUIRED)

# --------------------------------------------------------------------------
# other dependencies (the policy part is so that it doesn't complain)
# --------------------------------------------------------------------------
find_package(ZLIB REQUIRED)
if(POLICY CMP0167)
    cmake_policy(SET CMP0167 OLD)     
endif()

find_program(PIGZ_EXE NAMES pigz)
if (PIGZ_EXE)
  message(STATUS "Using pigz at: ${PIGZ_EXE}")
else()
  message(STATUS "pigz not found; will fall back to zlib at runtime")
endif()

find_package(Boost REQUIRED COMPONENTS filesystem iostreams)

# --------------------------------------------------------------------------
# third party libraries
# --------------------------------------------------------------------------

# Striped Smith‑Waterman (stand‑alone C code)
add_library(ssw STATIC
    include/ssw/ssw.c
    include/ssw/ssw_cpp.cpp
)

#header file for edlib
add_library(edlib STATIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include/edlib/src/edlib.cpp
)

target_include_directories(ssw PUBLIC include/ssw)
target_include_directories(edlib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include/edlib/include)
# --------------------------------------------------------------------------
# header‑only rad library (collects all include paths & link deps)
# --------------------------------------------------------------------------
file(GLOB_RECURSE RAD_HEADERS CONFIGURE_DEPENDS rad/*.hpp)

add_library(rad_lib INTERFACE)
target_sources(rad_lib INTERFACE ${RAD_HEADERS})
target_compile_definitions(rad_lib INTERFACE HAVE_PIGZ=1 PIGZ_PATH="${PIGZ_EXE}" RAD_SOURCE_DIR="${CMAKE_SOURCE_DIR}" RAD_VERSION="${PROJECT_VERSION}")

target_include_directories(rad_lib INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}
    include                          
    include/kseq
    include/kdepp
    include/edlib
    include/sciplot
    include/parallel_hashmap
    include/csv-parser/single_include
)

target_link_libraries(rad_lib INTERFACE
    OpenMP::OpenMP_CXX
    Boost::filesystem
    Boost::iostreams
    Boost::boost
    ZLIB::ZLIB
    edlib
    ssw
    dl
)

# --------------------------------------------------------------------------
# Executables
# --------------------------------------------------------------------------
add_executable(rad src/main.cpp src/spatial.cpp)
add_executable(rad_config src/config_tools.cpp)
add_executable(generate_whitelist src/whitelist_generator.cpp)
add_executable(discover_layout src/discover_layout.cpp)

# pull in every dependency through rad_lib
target_link_libraries(rad PRIVATE rad_lib)
target_link_libraries(rad_config PRIVATE rad_lib)
target_link_libraries(generate_whitelist PRIVATE rad_lib)
target_link_libraries(discover_layout PRIVATE rad_lib)

include(CTest)
if(BUILD_TESTING)
    add_executable(concat_hmm_boundary_test tests/concat_hmm_boundary_test.cpp)
    target_link_libraries(concat_hmm_boundary_test PRIVATE rad_lib)
    add_test(NAME concat_hmm_boundary COMMAND concat_hmm_boundary_test)
    add_executable(whitelist_loader_test tests/whitelist_loader_test.cpp)
    target_link_libraries(whitelist_loader_test PRIVATE rad_lib)
    add_test(NAME whitelist_loader COMMAND whitelist_loader_test)
    add_executable(concat_hmm_router_test tests/concat_hmm_router_test.cpp)
    target_link_libraries(concat_hmm_router_test PRIVATE rad_lib)
    add_test(NAME concat_hmm_router COMMAND concat_hmm_router_test)
    add_executable(packed_sequence_test tests/packed_sequence_test.cpp)
    target_link_libraries(packed_sequence_test PRIVATE rad_lib)
    add_test(NAME packed_sequence COMMAND packed_sequence_test)
    add_executable(barcode_storage_test tests/barcode_storage_test.cpp)
    target_link_libraries(barcode_storage_test PRIVATE rad_lib)
    add_test(NAME barcode_storage COMMAND barcode_storage_test)
    add_executable(output_stream_test tests/output_stream_test.cpp)
    target_link_libraries(output_stream_test PRIVATE rad_lib)
    add_test(NAME output_stream COMMAND output_stream_test)
    set_tests_properties(output_stream PROPERTIES TIMEOUT 30)
    find_package(Python3 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME bulk_fastq
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/bulk_fastq_test.py
                    $<TARGET_FILE:rad>)
        add_test(NAME stdout_cli
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/stdout_cli_test.py
                    $<TARGET_FILE:rad>)
        set_tests_properties(stdout_cli PROPERTIES TIMEOUT 180
            ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
    endif()
endif()

# Keep the bundled layout resources and their registered kit paths in sync.
# This target is part of the default build so a chemistry-length regression
# (for example, restoring a 10 bp UMI to the 10x 3' v3 layout) fails loudly.
add_custom_target(validate_default_layouts ALL
    COMMAND ${CMAKE_COMMAND}
            -DRAD_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/validate-default-layouts.cmake
    COMMENT "Validating bundled read-layout and kit contracts"
    VERBATIM
)

# --------------------------------------------------------------------------
message(STATUS "Configure-time compiler: ${CMAKE_CXX_COMPILER}")
message(STATUS "C++ flags: ${CMAKE_CXX_FLAGS}")

# --------------------------------------------------------------------------
# Install rules — make `cmake --install` actually install something (the conda
# recipe and any `make install` rely on this; the v0.6.0 bioconda package was
# broken because these were missing and only the bare binary was copied).
# Layout:
#   <prefix>/libexec/rad/rad        the real binary
#   <prefix>/bin/rad                self-locating wrapper (sets RAD_RESOURCES)
#   <prefix>/share/rad/resources/   bundled read_layout/ + wl/
# The wrapper derives its prefix from its own path at runtime and exports
# RAD_RESOURCES (checked first by path_utils::find_resource_root), so the
# install keeps working after conda relocates the environment.
# --------------------------------------------------------------------------
include(GNUInstallDirs)
install(TARGETS rad RUNTIME DESTINATION ${CMAKE_INSTALL_LIBEXECDIR}/rad)
install(PROGRAMS ${CMAKE_SOURCE_DIR}/cmake/rad-wrapper.sh
        DESTINATION ${CMAKE_INSTALL_BINDIR} RENAME rad)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/resources/
        DESTINATION ${CMAKE_INSTALL_DATADIR}/rad/resources)
