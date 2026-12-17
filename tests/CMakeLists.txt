add_executable(test_rng test_rng.c)
target_link_libraries(test_rng PRIVATE minicalo_core)
add_test(NAME rng COMMAND test_rng)

add_executable(test_detector test_detector.c)
target_link_libraries(test_detector PRIVATE minicalo_core)
add_test(NAME detector COMMAND test_detector)

add_executable(test_particle test_particle.c)
target_link_libraries(test_particle PRIVATE minicalo_core)
add_test(NAME particle COMMAND test_particle)

add_executable(test_physics test_physics.c)
target_link_libraries(test_physics PRIVATE minicalo_core)
add_test(NAME physics COMMAND test_physics)

add_executable(test_transport test_transport.c)
target_link_libraries(test_transport PRIVATE minicalo_core)
add_test(NAME transport COMMAND test_transport)

add_executable(test_config test_config.c)
target_link_libraries(test_config PRIVATE minicalo_core)
add_test(NAME config COMMAND test_config)

add_executable(test_sequential test_sequential.c)
target_link_libraries(test_sequential PRIVATE minicalo_core)
add_test(NAME sequential COMMAND test_sequential)

add_executable(test_cli test_cli.c)
target_link_libraries(test_cli PRIVATE minicalo_core)
add_test(NAME cli COMMAND test_cli)

add_executable(test_io test_io.c)
target_link_libraries(test_io PRIVATE minicalo_core)
add_test(NAME io COMMAND test_io)

add_executable(test_static_parallel test_static_parallel.c)
target_link_libraries(test_static_parallel PRIVATE minicalo_core)
add_test(NAME static_parallel COMMAND test_static_parallel)

add_executable(test_dynamic_parallel test_dynamic_parallel.c)
target_link_libraries(test_dynamic_parallel PRIVATE minicalo_core)
add_test(NAME dynamic_parallel COMMAND test_dynamic_parallel)

add_executable(test_queue test_queue.c)
target_link_libraries(test_queue PRIVATE minicalo_core)
add_test(NAME queue COMMAND test_queue)

add_test(NAME cli_help COMMAND minicalo --help)
set_tests_properties(cli_help PROPERTIES
    PASS_REGULAR_EXPRESSION "Usage: minicalo")

add_test(NAME cli_smoke COMMAND minicalo
    --events 4 --grid 4,4,8 --voxel 0.5 --x0 1e6 --cb 1e6 --energy 1
    --seed 7 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_smoke_out)
set_tests_properties(cli_smoke PROPERTIES
    PASS_REGULAR_EXPRESSION "conservation error")

add_test(NAME cli_static_smoke COMMAND minicalo
    --mode static --threads 4 --events 8 --grid 8,8,16 --voxel 0.5
    --energy 1.5 --seed 2024 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_static_smoke_out)
set_tests_properties(cli_static_smoke PROPERTIES
    PASS_REGULAR_EXPRESSION "mode: static")

add_test(NAME cli_dynamic_smoke COMMAND minicalo
    --mode dynamic --threads 4 --events 8 --grid 8,8,16 --voxel 0.5
    --energy 1.5 --seed 2024 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_dynamic_smoke_out)
set_tests_properties(cli_dynamic_smoke PROPERTIES
    PASS_REGULAR_EXPRESSION "mode: dynamic")

add_test(NAME e2e_cli
    COMMAND ${CMAKE_COMMAND}
        -DMINICALO=$<TARGET_FILE:minicalo>
        -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/e2e_cli_out
        -P ${CMAKE_CURRENT_SOURCE_DIR}/e2e_cli.cmake)

add_test(NAME benchmark_quick COMMAND minicalo_benchmark
    --quick --reps 1 --warmup 0
    --out ${CMAKE_CURRENT_BINARY_DIR}/benchmark_quick_results.csv
    --worker-busy-out ${CMAKE_CURRENT_BINARY_DIR}/benchmark_quick_workers.csv)
set_tests_properties(benchmark_quick PROPERTIES
    PASS_REGULAR_EXPRESSION "benchmark complete")
