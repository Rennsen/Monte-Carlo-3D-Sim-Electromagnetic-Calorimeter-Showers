add_executable(test_rng test_rng.c)
target_link_libraries(test_rng PRIVATE minicalo_core)
add_test(NAME rng COMMAND test_rng)

add_executable(test_detector test_detector.c)
target_link_libraries(test_detector PRIVATE minicalo_core)
add_test(NAME detector COMMAND test_detector)
