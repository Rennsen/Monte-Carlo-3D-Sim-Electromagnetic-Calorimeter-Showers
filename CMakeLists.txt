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
option(MINICALO_SANITIZE_THREAD "Enable ThreadSanitizer" OFF)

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

if(MINICALO_SANITIZE AND MINICALO_SANITIZE_THREAD)
    message(FATAL_ERROR
        "MINICALO_SANITIZE (ASan+UBSan) and MINICALO_SANITIZE_THREAD (TSan) "
        "cannot be enabled in the same build.")
endif()

if(MINICALO_SANITIZE OR MINICALO_SANITIZE_THREAD)
    if(MSVC)
        message(FATAL_ERROR "Sanitizers are only supported by GCC/Clang")
    endif()
    if(MINICALO_SANITIZE)
        set(MINICALO_SANITIZER_FLAGS "-fsanitize=address,undefined")
        set(MINICALO_SANITIZER_NAME "AddressSanitizer/UBSan")
    else()
        set(MINICALO_SANITIZER_FLAGS "-fsanitize=thread")
        set(MINICALO_SANITIZER_NAME "ThreadSanitizer")
    endif()
    include(CheckCSourceCompiles)
    set(CMAKE_REQUIRED_FLAGS "${MINICALO_SANITIZER_FLAGS}")
    set(CMAKE_REQUIRED_LINK_OPTIONS "${MINICALO_SANITIZER_FLAGS}")
    check_c_source_compiles("int main(void) { return 0; }" MINICALO_HAVE_SANITIZERS)
    unset(CMAKE_REQUIRED_FLAGS)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(NOT MINICALO_HAVE_SANITIZERS)
        message(FATAL_ERROR
            "The ${MINICALO_SANITIZER_NAME} runtime (${MINICALO_SANITIZER_FLAGS}) "
            "is not available for this toolchain. Use the 'debug' preset "
            "locally or run the sanitizer presets on Linux/CI.")
    endif()
    add_compile_options(${MINICALO_SANITIZER_FLAGS} -fno-omit-frame-pointer -g)
    add_link_options(${MINICALO_SANITIZER_FLAGS})
endif()

# ---------------------------------------------------------------------------
# Main executable
# ---------------------------------------------------------------------------
find_package(Threads REQUIRED)

# Reusable core library shared by the simulator, tests, and benchmarks.
add_library(minicalo_core STATIC
    src/rng.c
    src/detector.c
    src/particle.c
    src/physics.c
    src/transport.c
    src/timer.c
    src/config.c
    src/sim.c
    src/sequential.c
    src/io.c
    src/cli.c
    src/static_parallel.c
    src/dynamic_parallel.c
    src/queue.c
)

target_include_directories(minicalo_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(minicalo_core PUBLIC Threads::Threads m)

add_executable(minicalo
    src/main.c
)

target_link_libraries(minicalo PRIVATE minicalo_core)

# Benchmark harness (separate main; links the same core library).
add_executable(minicalo_benchmark
    benchmark/benchmark.c
)

target_link_libraries(minicalo_benchmark PRIVATE minicalo_core)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
include(CTest)
if(BUILD_TESTING AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt)
    add_subdirectory(tests)
endif()
