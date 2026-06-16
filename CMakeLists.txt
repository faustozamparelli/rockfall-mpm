cmake_minimum_required(VERSION 3.16)
project(TWINFALL VERSION 1.0 LANGUAGES CXX)

# --- Export compile commands for IntelliSense ---
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# --- C++ standard ---
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# --- Debug configuration ---
set(CMAKE_BUILD_TYPE Debug)
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0 -DDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# --- Add Eigen library ---
add_subdirectory(external/eigen)
find_package(ZLIB REQUIRED)
find_package(CGAL REQUIRED)
find_package(SuiteSparse REQUIRED)

find_path(SUITESPARSE_INCLUDE_DIR NAMES umfpack.h PATH_SUFFIXES suitesparse)
if (SUITESPARSE_INCLUDE_DIR)
    include_directories(${SUITESPARSE_INCLUDE_DIR})
endif()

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
    ${PROJECT_SOURCE_DIR}/src/BoundaryTracker.cpp
    ${PROJECT_SOURCE_DIR}/src/utils.cpp
)

# --- Combine main, solver, and library sources ---
add_executable(${PROJECT_NAME} ${MAIN_FILE} ${SOLVER_SOURCES} ${LIB_SOURCES})

# --- Link Eigen library ---
target_link_libraries(${PROJECT_NAME} PRIVATE Eigen3::Eigen)
target_link_libraries(${PROJECT_NAME} PRIVATE ZLIB::ZLIB)
target_link_libraries(${PROJECT_NAME} PRIVATE CGAL::CGAL)

if (TARGET SuiteSparse::umfpack)
    target_link_libraries(${PROJECT_NAME} PRIVATE SuiteSparse::umfpack)
else()
    target_link_libraries(${PROJECT_NAME} PRIVATE umfpack amd colamd suitesparseconfig)
endif()

# --- FEM reference executable ---
set(FEM_SOURCES
    ${PROJECT_SOURCE_DIR}/src/main_fem.cpp
    ${PROJECT_SOURCE_DIR}/src/ElasticityAssemblerFEM.cpp
    ${PROJECT_SOURCE_DIR}/src/PhaseFieldAssemblerFEM.cpp
    ${PROJECT_SOURCE_DIR}/src/LinearSolver.cpp
)

add_executable(TWINFALL_FEM ${FEM_SOURCES} ${LIB_SOURCES})

target_link_libraries(TWINFALL_FEM PRIVATE Eigen3::Eigen)
target_link_libraries(TWINFALL_FEM PRIVATE ZLIB::ZLIB)
target_link_libraries(TWINFALL_FEM PRIVATE CGAL::CGAL)

if (TARGET SuiteSparse::umfpack)
    target_link_libraries(TWINFALL_FEM PRIVATE SuiteSparse::umfpack)
else()
    target_link_libraries(TWINFALL_FEM PRIVATE umfpack amd colamd suitesparseconfig)
endif()
