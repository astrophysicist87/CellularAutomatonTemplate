###############################################################
cmake_minimum_required(VERSION 3.4)
project(cellular_automaton VERSION 1.0 LANGUAGES CXX C)

configure_file(include/config.h.in config.h)
include_directories(${PROJECT_BINARY_DIR})

###############################################################
# require C++20
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

###############################################################
# Setup debug build
if(CMAKE_BUILD_TYPE MATCHES Debug)
  message(STATUS "Configuring debug build.")
  set(CMAKE_DEBUG_POSTFIX d)
  # set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ggdb -Wall -Wextra -Wpedantic -Werror") # <- Beware of -Werror when using this line
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ggdb -Wall")
  add_compile_definitions(DEBUG)
endif()

###############################################################
# extra compile-time flags in code
add_compile_definitions( VERBOSE=0 )
add_compile_definitions( BOUNDARY_CONDITIONS="Absorbing" )
add_compile_definitions( SIMULATION_MODE="PERTURBATIONS" )
# add_compile_definitions( SIMULATION_MODE="HISTORIES" )
add_compile_definitions( SAVE_HISTORY )
add_compile_definitions( TRACK_ENTROPY )
add_compile_definitions( TRACK_ACTIVITY )
# add_compile_definitions( TRACK_ACTIVE_SITE_CORRELATIONS )


###############################################################
# include useful compiler/linker flags
if (CMAKE_BUILD_TYPE MATCHES Release )
  message(STATUS "Configuring release build.")
  set(GCC_COVERAGE_COMPILE_FLAGS "-Ofast -s -march=native -mtune=native")
endif()
set(GCC_COVERAGE_LINK_FLAGS    "-lstdc++")
set(CMAKE_CXX_FLAGS         "-g -fopenmp")
set(CMAKE_CXX_FLAGS         "${CMAKE_CXX_FLAGS} ${GCC_COVERAGE_COMPILE_FLAGS}")
set(CMAKE_EXE_LINKER_FLAGS  "${CMAKE_EXE_LINKER_FLAGS} ${GCC_COVERAGE_LINK_FLAGS}")

message(CMAKE_CXX_FLAGS="${CMAKE_CXX_FLAGS}")


###############################################################
# set the default build type to Release
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
  message(CMAKE_BUILD_TYPE="${CMAKE_BUILD_TYPE}")
endif()

###############################################################
# Find dependencies
find_package(GSL COMPONENTS C CXX REQUIRED)
find_package(HDF5 COMPONENTS CXX REQUIRED)

###############################################################
# add include directories
include_directories(include)
include_directories(${GSL_INCLUDE_DIRS})
include_directories(${HDF5_INCLUDE_DIRS})
include_directories(build)

add_subdirectory(src)

add_executable(${PROJECT_NAME} src/main.cpp)
add_executable(test_CA1D src/main_1D_simple.cpp)

target_link_libraries(${PROJECT_NAME} PRIVATE src)
target_link_libraries(test_CA1D PRIVATE src)

install(TARGETS ${PROJECT_NAME} DESTINATION ${CMAKE_SOURCE_DIR})
install(TARGETS test_CA1D DESTINATION ${CMAKE_SOURCE_DIR})

###############################################################
# Generate helper script to clean cmake
add_custom_command(
  OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/clean-cmake.sh
  COMMAND echo '#!/bin/bash
  rm -r CMakeCache.txt  CMakeFiles Makefile  ccake cmake_install.cmake  config.h src' > ${CMAKE_CURRENT_BINARY_DIR}/clean-cmake.sh
)
