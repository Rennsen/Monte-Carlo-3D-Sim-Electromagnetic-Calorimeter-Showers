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
