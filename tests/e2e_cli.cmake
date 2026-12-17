# End-to-end CLI test for MiniCalo.
#
# Invoked by CTest as:
#   cmake -DMINICALO=<exe> -DWORK_DIR=<scratch dir> -P e2e_cli.cmake
#
# It runs the real executable, checks the human-readable output, validates
# the written summary.json / voxels.csv files, checks that repeated sequential
# runs are byte-identical, and checks that static mode with one worker gives
# exactly the same voxel file as the sequential engine.

if(NOT DEFINED MINICALO OR NOT DEFINED WORK_DIR)
    message(FATAL_ERROR "MINICALO and WORK_DIR must be defined")
endif()

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")

function(run_minicalo expected_rc)
    execute_process(
        COMMAND "${MINICALO}" ${ARGN}
        RESULT_VARIABLE rc
        OUTPUT_VARIABLE out
        ERROR_VARIABLE err)
    if(NOT rc EQUAL expected_rc)
        message(FATAL_ERROR
            "minicalo ${ARGN}\nreturned ${rc}, expected ${expected_rc}\n"
            "stdout:\n${out}\nstderr:\n${err}")
    endif()
    set(LAST_STDOUT "${out}" PARENT_SCOPE)
    set(LAST_STDERR "${err}" PARENT_SCOPE)
endfunction()

function(expect_in haystack needle label)
    string(FIND "${haystack}" "${needle}" pos)
    if(pos EQUAL -1)
        message(FATAL_ERROR
            "${label}: expected to find '${needle}' in:\n${haystack}")
    endif()
endfunction()

function(compare_files_exact a b label)
    execute_process(
        COMMAND "${CMAKE_COMMAND}" -E compare_files "${a}" "${b}"
        RESULT_VARIABLE rc)
    if(NOT rc EQUAL 0)
        message(FATAL_ERROR "${label}: files differ:\n  ${a}\n  ${b}")
    endif()
endfunction()

set(COMMON
    --events 12
    --grid 8,8,16
    --voxel 0.5
    --energy 2.5
    --seed 2024
    --ecut 0.005
    --photon-threshold 0.01)

# --- sequential run twice: deterministic output files ----------------------
run_minicalo(0 ${COMMON} --out "${WORK_DIR}/seq_a")
expect_in("${LAST_STDOUT}" "mode: sequential" "sequential stdout")
expect_in("${LAST_STDOUT}" "conservation error:" "sequential stdout")
expect_in("${LAST_STDOUT}" "wrote " "sequential stdout")

run_minicalo(0 ${COMMON} --out "${WORK_DIR}/seq_b")

foreach(f summary.json voxels.csv)
    if(NOT EXISTS "${WORK_DIR}/seq_a/${f}")
        message(FATAL_ERROR "missing output file seq_a/${f}")
    endif()
endforeach()
# summary.json contains timing values, but the voxel file of repeated runs
# with the same seed must be byte-identical.
compare_files_exact("${WORK_DIR}/seq_a/voxels.csv"
                    "${WORK_DIR}/seq_b/voxels.csv"
                    "sequential determinism (voxels.csv)")

file(READ "${WORK_DIR}/seq_a/summary.json" seq_summary)
foreach(needle
        "\"project\": \"MiniCalo\""
        "\"mode\": \"sequential\""
        "\"events\": 12"
        "\"seed\": 2024"
        "\"threads\": 1"
        "\"workload\": \"homogeneous\""
        "\"deposit_errors\": 0"
        "\"voxels_nonzero\": ")
    expect_in("${seq_summary}" "${needle}" "summary.json")
endforeach()

file(STRINGS "${WORK_DIR}/seq_a/voxels.csv" csv_lines)
list(LENGTH csv_lines n_csv_lines)
if(n_csv_lines LESS 2)
    message(FATAL_ERROR "voxels.csv has no data rows (${n_csv_lines} lines)")
endif()
list(GET csv_lines 0 csv_header)
if(NOT csv_header STREQUAL "i,j,k,x_cm,y_cm,z_cm,edep_gev")
    message(FATAL_ERROR "unexpected voxels.csv header: '${csv_header}'")
endif()
math(EXPR csv_rows "${n_csv_lines} - 1")
expect_in("${seq_summary}" "\"voxels_nonzero\": ${csv_rows}" "row count")

# --- static mode with one worker: identical voxel file ---------------------
run_minicalo(0 ${COMMON} --mode static --threads 1
             --out "${WORK_DIR}/static_p1")
file(READ "${WORK_DIR}/static_p1/summary.json" static1_summary)
expect_in("${static1_summary}" "\"mode\": \"static\"" "static P=1 summary")
expect_in("${static1_summary}" "\"threads\": 1" "static P=1 summary")
expect_in("${static1_summary}" "\"deposit_errors\": 0" "static P=1 summary")
compare_files_exact("${WORK_DIR}/seq_a/voxels.csv"
                    "${WORK_DIR}/static_p1/voxels.csv"
                    "static P=1 vs sequential voxel file")

# --- static mode with several workers, no voxel file -----------------------
run_minicalo(0 ${COMMON} --mode static --threads 4 --no-voxels
             --out "${WORK_DIR}/static_p4")
file(READ "${WORK_DIR}/static_p4/summary.json" static4_summary)
foreach(needle
        "\"mode\": \"static\""
        "\"threads\": 4"
        "\"deposit_errors\": 0"
        "\"voxels_nonzero\": ")
    expect_in("${static4_summary}" "${needle}" "static P=4 summary")
endforeach()
if(EXISTS "${WORK_DIR}/static_p4/voxels.csv")
    message(FATAL_ERROR "--no-voxels still wrote voxels.csv")
endif()

# The static P=4 summary records per-worker metrics for four workers.
string(REGEX MATCH "\"worker_tracks\": \\[[^]]*\\]" tracks_field
       "${static4_summary}")
if(tracks_field STREQUAL "")
    message(FATAL_ERROR "missing worker_tracks in static P=4 summary")
endif()
string(REGEX MATCHALL "[0-9]+" track_values "${tracks_field}")
list(LENGTH track_values n_track_values)
if(NOT n_track_values EQUAL 4)
    message(FATAL_ERROR
        "expected 4 worker_tracks entries, got: ${tracks_field}")
endif()

# --- dynamic mode with several workers, no voxel file ---------------------
run_minicalo(0 ${COMMON} --mode dynamic --threads 4 --no-voxels
             --out "${WORK_DIR}/dynamic_p4")
expect_in("${LAST_STDOUT}" "mode: dynamic" "dynamic stdout")
file(READ "${WORK_DIR}/dynamic_p4/summary.json" dynamic4_summary)
foreach(needle
        "\"mode\": \"dynamic\""
        "\"threads\": 4"
        "\"deposit_errors\": 0"
        "\"voxels_nonzero\": ")
    expect_in("${dynamic4_summary}" "${needle}" "dynamic P=4 summary")
endforeach()
if(EXISTS "${WORK_DIR}/dynamic_p4/voxels.csv")
    message(FATAL_ERROR "--no-voxels still wrote voxels.csv (dynamic)")
endif()

# The dynamic P=4 summary records per-worker metrics for four workers.
string(REGEX MATCH "\"worker_tracks\": \\[[^]]*\\]" dyn_tracks_field
       "${dynamic4_summary}")
if(dyn_tracks_field STREQUAL "")
    message(FATAL_ERROR "missing worker_tracks in dynamic P=4 summary")
endif()
string(REGEX MATCHALL "[0-9]+" dyn_track_values "${dyn_tracks_field}")
list(LENGTH dyn_track_values n_dyn_track_values)
if(NOT n_dyn_track_values EQUAL 4)
    message(FATAL_ERROR
        "expected 4 worker_tracks entries (dynamic), got: ${dyn_tracks_field}")
endif()

# Dynamic scheduling must reproduce the sequential track count exactly.
string(REGEX MATCH "\"tracks_processed\": [0-9]+" seq_tracks
       "${seq_summary}")
string(REGEX MATCH "\"tracks_processed\": [0-9]+" dyn_tracks
       "${dynamic4_summary}")
if(seq_tracks STREQUAL "" OR dyn_tracks STREQUAL "" OR
   NOT seq_tracks STREQUAL dyn_tracks)
    message(FATAL_ERROR
        "dynamic tracks_processed differs from sequential:\n"
        "  sequential: ${seq_tracks}\n  dynamic:    ${dyn_tracks}")
endif()

# --- heterogeneous beam ----------------------------------------------------
run_minicalo(0 --events 6 --energy-min 1 --energy-max 5 --grid 4,4,8
             --voxel 0.5 --seed 9 --no-voxels --out "${WORK_DIR}/het")
file(READ "${WORK_DIR}/het/summary.json" het_summary)
expect_in("${het_summary}" "\"workload\": \"heterogeneous\"" "heterogeneous summary")
expect_in("${het_summary}" "\"beam_energy_gev\": {\"min\": 1, \"max\": 5}"
          "heterogeneous summary")

# --- error paths -----------------------------------------------------------
run_minicalo(2 --threads 0)
expect_in("${LAST_STDERR}" "minicalo:" "invalid threads stderr")
run_minicalo(2 --grid 0,4,4)
expect_in("${LAST_STDERR}" "minicalo:" "invalid grid stderr")
run_minicalo(2 --unknown-option)
expect_in("${LAST_STDERR}" "minicalo:" "unknown option stderr")

message(STATUS "e2e CLI checks passed")
