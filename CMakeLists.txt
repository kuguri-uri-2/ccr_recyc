cmake_minimum_required(VERSION 3.20)
project(ccr_model LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

file(GLOB_RECURSE core_sources CONFIGURE_DEPENDS
    src/diagnostics/*.cpp src/io/*.cpp src/model/*.cpp
    src/simulation/*.cpp src/solvers/*.cpp)
add_library(ccr_core STATIC ${core_sources})
target_include_directories(ccr_core PUBLIC src)

add_executable(ccr_model src/app/main.cpp)
target_link_libraries(ccr_model PRIVATE ccr_core)
if(MINGW)
    target_link_options(ccr_model PRIVATE -static)
endif()

option(CCR_BUILD_TESTS "Build the existing C++ validation programs" OFF)
if(CCR_BUILD_TESTS)
    file(GLOB test_sources CONFIGURE_DEPENDS tests/*_tests.cpp)
    foreach(source IN LISTS test_sources)
        get_filename_component(test_name "${source}" NAME_WE)
        add_executable(${test_name} "${source}")
        target_link_libraries(${test_name} PRIVATE ccr_core)
    endforeach()
endif()
