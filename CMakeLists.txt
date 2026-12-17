cmake_minimum_required(VERSION 3.20)

project(MiniCalo
    VERSION 0.1.0
    DESCRIPTION "Parallel Monte Carlo simulation of 3D electromagnetic calorimeter showers"
    LANGUAGES C)

# ---------------------------------------------------------------------------
# Language and warning configuration
# ---------------------------------------------------------------------------
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MINICALO_WERROR "Treat compiler warnings as errors" OFF)
option(MINICALO_SANITIZE "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

if(MSVC)
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra -Wpedantic -Wshadow -Wstrict-prototypes)
    if(MINICALO_WERROR)
        add_compile_options(-Werror)
    endif()
endif()

# POSIX.1-2008 is required for clock_gettime(), pthreads and condition
# variables.  Defining the feature-test macro explicitly keeps -std=c11
# strict mode working on glibc.
if(NOT MSVC)
    add_compile_definitions(_POSIX_C_SOURCE=200809L)
endif()

if(MINICALO_SANITIZE)
    if(MSVC)
        message(FATAL_ERROR "MINICALO_SANITIZE is only supported by GCC/Clang")
    endif()
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g)
    add_link_options(-fsanitize=address,undefined)
endif()

# ---------------------------------------------------------------------------
# Main executable
# ---------------------------------------------------------------------------
find_package(Threads REQUIRED)

add_executable(minicalo
    src/main.c
)

target_include_directories(minicalo PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(minicalo PRIVATE Threads::Threads m)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
include(CTest)
if(BUILD_TESTING AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt)
    add_subdirectory(tests)
endif()
