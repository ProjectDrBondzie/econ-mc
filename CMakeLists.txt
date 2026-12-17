cmake_minimum_required(VERSION 3.20)
project(econ_mc LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_library(econ_core STATIC core/mc.cpp)
target_include_directories(econ_core PUBLIC core)

add_executable(econ-mc cli/main.cpp)
target_link_libraries(econ-mc PRIVATE econ_core)

enable_testing()
add_executable(econ-mc-tests tests/test_core.cpp)
target_link_libraries(econ-mc-tests PRIVATE econ_core)
add_test(NAME core_tests COMMAND econ-mc-tests)
