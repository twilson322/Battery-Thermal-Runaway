cmake_minimum_required(VERSION 3.16)
project(battery_thermal_runaway CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(Threads REQUIRED)

add_library(battery src/chemistry.cpp src/pack.cpp src/stack.cpp src/random_pack.cpp
            src/experiments.cpp)
target_include_directories(battery PUBLIC include)
target_compile_options(battery PRIVATE -Wall -Wextra -Wshadow -ffp-contract=off)

add_executable(burn apps/burn.cpp)
target_link_libraries(burn battery)
add_executable(study apps/study.cpp)
target_link_libraries(study battery Threads::Threads)
add_executable(battery_tests tests/battery_tests.cpp)
target_link_libraries(battery_tests battery)

enable_testing()
add_test(NAME battery COMMAND battery_tests WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/..)
