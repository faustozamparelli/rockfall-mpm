# Every .cpp file in this folder is part of the tests. "ctest -L rockfall" runs only ours.
include(GoogleTest)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

# Cases of the specification, written before the tests that read them. The coarse grid makes them small.
set(CASES_DIR ${CMAKE_CURRENT_BINARY_DIR}/cases)
foreach(name V1 V2 V3 V3b V4 V5 V6_-2 V6_-1 V6_+1 V6_+2 V7_stick V7_slide V8)
    add_test(NAME make_case.${name}
        COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/scripts/make_case.py
                ${CASES_DIR}/${name} --test ${name} --h 0.05)
    set_tests_properties(make_case.${name} PROPERTIES FIXTURES_SETUP cases LABELS rockfall)
endforeach()

file(GLOB sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
add_executable(rockfall_tests ${sources})
target_link_libraries(rockfall_tests PRIVATE twinfall_core GTest::gtest_main)
target_compile_definitions(rockfall_tests PRIVATE CASES_DIR="${CASES_DIR}")
gtest_discover_tests(rockfall_tests PROPERTIES LABELS rockfall FIXTURES_REQUIRED cases)
