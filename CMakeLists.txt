cmake_minimum_required(VERSION 3.16)
project(TWINFALL VERSION 1.0 LANGUAGES C CXX)

# --- Export compile commands for IntelliSense ---
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# --- C++ standard ---
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# --- Build type: Release unless asked otherwise (-DCMAKE_BUILD_TYPE=Debug) ---
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type (Debug or Release)" FORCE)
endif()
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0 -DDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# --- Add Eigen library ---
add_subdirectory(external/eigen)
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)   # restart checkpoints are compressed on several threads

# --- SuiteSparse and OpenBLAS, built by external/build_deps.sh ---
set(DEPS_PREFIX ${PROJECT_SOURCE_DIR}/external/install)
if(NOT EXISTS ${DEPS_PREFIX}/lib/cmake/UMFPACK/UMFPACKConfig.cmake)
    message(FATAL_ERROR "Dependencies not built. Run: ./setup.sh")
endif()
list(PREPEND CMAKE_PREFIX_PATH ${DEPS_PREFIX})
find_package(UMFPACK REQUIRED CONFIG)
find_package(CHOLMOD REQUIRED CONFIG)

# --- Include directories ---
include_directories(
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/quadgrid/include
    ${PROJECT_SOURCE_DIR}/external/json/single_include/nlohmann
    ${PROJECT_SOURCE_DIR}/external/eigen
)

# --- Collect library sources, skipping files with main() ---
set(LIB_DIRS
    ${PROJECT_SOURCE_DIR}/quadgrid/src
)

set(LIB_SOURCES "")
foreach(dir ${LIB_DIRS})
    file(GLOB_RECURSE TMP CONFIGURE_DEPENDS ${dir}/*.cpp)
    foreach(file ${TMP})
        file(READ ${file} CONTENTS)
        if(CONTENTS MATCHES "\\bint\\s+main\\s*\\(")
            message(STATUS "Skipping file with main(): ${file}")
            continue()
        endif()
        list(APPEND LIB_SOURCES ${file})
    endforeach()
endforeach()

# --- Set your main executable ---
set(MAIN_FILE ${PROJECT_SOURCE_DIR}/src/main.cpp)
if(NOT EXISTS ${MAIN_FILE})
    message(FATAL_ERROR "Main file ${MAIN_FILE} does not exist")
endif()

# --- Add solver sources ---
set(SOLVER_SOURCES 
    ${PROJECT_SOURCE_DIR}/src/ElasticityAssembler.cpp
    ${PROJECT_SOURCE_DIR}/src/LinearSolver.cpp
    ${PROJECT_SOURCE_DIR}/src/PhaseFieldAssembler.cpp
    ${PROJECT_SOURCE_DIR}/src/utils.cpp
)

# --- Combine main, solver, and library sources ---
add_executable(${PROJECT_NAME} ${MAIN_FILE} ${SOLVER_SOURCES} ${LIB_SOURCES})

# --- Link Eigen library ---
target_link_libraries(${PROJECT_NAME} PRIVATE Eigen3::Eigen)
target_link_libraries(${PROJECT_NAME} PRIVATE ZLIB::ZLIB)
target_link_libraries(${PROJECT_NAME} PRIVATE Threads::Threads)

target_link_libraries(${PROJECT_NAME} PRIVATE SuiteSparse::UMFPACK SuiteSparse::CHOLMOD)