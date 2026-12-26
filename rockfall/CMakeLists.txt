# Builds our code on top of TWINFALL, which stays unchanged in the parent folder.
# Use ./rockfall/build.sh, which chooses the compiler and the flags on every system.
cmake_minimum_required(VERSION 3.16)
project(rockfall LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# The original solver, its library twinfall_core and its test suite
set(TWINFALL_TESTS ON CACHE BOOL "Build the TWINFALL test suite")
enable_testing()
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/.. twinfall)

# Our tests
add_subdirectory(tests)
