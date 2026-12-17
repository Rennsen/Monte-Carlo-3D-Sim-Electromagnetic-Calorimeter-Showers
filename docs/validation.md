# Validation Guide

MiniCalo validates the physics kernel, the shared-memory concurrency
primitives, the parallel engines, and the command-line output at four levels:
unit tests, integration/equivalence tests, concurrency stress tests, and
end-to-end CLI tests. All test suites are registered with CTest and run in
Linux CI with Release, Debug, ASan/UBSan, and TSan configurations.

## Running the tests

```sh
# Release (recommended for day-to-day work)
cmake --preset release
cmake --build --preset release
ctest --preset release

# Debug
cmake --preset debug
cmake --build --preset debug
ctest --preset debug

# Sanitizers (Linux; MSYS2 does not ship the runtimes)
cmake --preset asan   && cmake --build --preset asan   && ctest --preset asan
cmake --preset tsan   && cmake --build --preset tsan   && ctest --preset tsan
```

The `asan` and `tsan` presets enable `-Werror` and fail at configure time with
an explanatory message if the sanitizer runtime is missing. On newer Linux
kernels GCC ThreadSanitizer needs lower address-space entropy:

```sh
sudo sysctl -w vm.mmap_rnd_bits=28        # CI uses this
setarch "$(uname -m)" -R ctest --preset tsan   # alternative without sysctl
```

## Test inventory

| CTest name | Source | What it verifies |
|------------|--------|------------------|
| `rng` | `tests/test_rng.c` | Deterministic streams, independent event/particle seeding, `rng_derive_id` uniqueness, uniform/normal/exponential moments |
| `detector` | `tests/test_detector.c` | Contiguous voxel indexing, geometry validation, boundary-distance slab method, local deposition, clamping, reduction, Kahan total |
| `particle` | `tests/test_particle.c` | Species names/parsing, primary direction normalisation, deterministic primary ID |
| `physics` | `tests/test_physics.c` | Interaction-length formulas, pair-production threshold at `2 m_e c^2`, bremsstrahlung and pair energy sharing, angular spread formula and clamp/normalisation |
| `transport` | `tests/test_transport.c` | One-segment kernel: boundary vs. interaction ordering, daughter order and IDs, daughter angle perturbation, below-threshold local deposition, escapes, energy closure |
| `config` | `tests/test_config.c` | Defaults, geometry/physics validation, rejection of malformed or out-of-range configurations |
| `sequential` | `tests/test_sequential.c` | Sequential engine: conservation, accounting closures, repeatability with the same seed, heterogeneous workload, invalid arguments |
| `static_parallel` | `tests/test_static_parallel.c` | Static engine vs. sequential: exact track/interaction counts, energies/maps within tolerance, P=1 bitwise identity, `N < P` contiguous blocks, context reuse, per-worker metrics and imbalance, invalid arguments |
| `dynamic_parallel` | `tests/test_dynamic_parallel.c` | Dynamic engine vs. sequential: exact track/interaction counts for electron and heterogeneous photon beams at P=1/3/4; energies/maps within tolerance; context/result reuse (P=2, 4, 2); `P > N`; below-threshold primaries; invalid arguments and post-rejection recovery; 8-worker 200-event stress with exact counters, conservation `< 1e-10`, and no leaks |
| `queue` | `tests/test_queue.c` | FIFO and wraparound growth, empty queue with in-flight work blocks, child enqueue wakes a waiter, `outstanding == 0` wakes all workers, zero lost/duplicated tasks with 8 workers, branching-tree stress |
| `cli` | `tests/test_cli.c` | Option parsing, defaults, inline and prefix forms, recentring, aliases, invalid values |
| `io` | `tests/test_io.c` | Directory creation (nested/absolute/relative), summary JSON fields and non-finite handling, CSV header/rows |
| `cli_help`, `cli_smoke`, `cli_static_smoke`, `cli_dynamic_smoke` | CTest commands | Help text, sequential, static, and dynamic CLI smoke runs |
| `e2e_cli` | `tests/e2e_cli.cmake` | Runs the real executable: stdout summary, JSON/CSV schema, byte-identical voxel output on repeated runs, static P=1 file identity with sequential, static P=4 worker arrays, dynamic P=4 mode/threads/`deposit_errors`/worker arrays and `--no-voxels`, exact dynamic-vs-sequential `tracks_processed`, heterogeneous beam, error exit codes |
| `benchmark_quick` | `minicalo_benchmark --quick` | Benchmark harness smoke run on a small homogeneous and heterogeneous matrix; writes both CSV files and prints completion summary |

## Assignment validation checklist

The lab report appendix asks for seven checks before benchmarking. Each maps to
tests in this repository:

| # | Check | Evidence |
|---|-------|----------|
| (i) | Particles do not interact outside the detector | `detector` boundary-distance tests; `transport` tests where the boundary is closer than the sampled interaction point (escape path, no interaction) and local-deposit boundary clamping |
| (ii) | Pair production occurs only above threshold | `physics` tests at and around `2 m_e c^2`; `transport` tests on photons below threshold (local absorption) and above threshold (pair children) |
| (iii) | Deposited, escaped, and rest-mass energies balance | `sequential`, `static_parallel`, and `dynamic_parallel` conservation assertions (dynamic requires `< 1e-10`); every CLI run reports absolute and relative conservation error; `e2e_cli` requires `deposit_errors == 0` |
| (iv) | Private maps avoid conflicting writes | Static and dynamic workers write only their own `ctx->maps[k]` and are reduced single-threaded in worker order (`src/static_parallel.c`, `src/dynamic_parallel.c`); verified under ASan and TSan, including multi-worker tests |
| (v) | An empty queue does not terminate workers while tasks remain active | `queue`: `test_blocking_pop_wake_on_child` (empty queue, one in-flight task, worker stays blocked) and `test_bulk_push_wakes_waiters_and_keeps_inflight_task` (four waiters stay alive while the root task is in flight); `dynamic_parallel` completes branching showers that repeatedly empty the queue with exact sequential counters |
| (vi) | Zero outstanding tasks terminates all workers | `queue`: broadcast on `outstanding == 0`; `test_many_workers_no_lost_or_duplicate_tasks` joins 8 workers, and the in-flight test confirms all 4 workers exit after the root task completes; `dynamic_parallel` 8-worker stress and `P > N` tests terminate cleanly |
| (vii) | Fixed seeds reproduce particle histories across scheduling strategies | `static_parallel`: exact all-counter equality vs. sequential, bitwise P=1 identity, deterministic repeats; `dynamic_parallel`: exact all-counter equality vs. sequential at P=1/3/4 for electrons and heterogeneous photons, reuse across P=2/4/2, 8-worker stress; `e2e_cli` identical voxel files for repeated sequential runs, static P=1 identity, and exact dynamic-vs-sequential `tracks_processed` |

## Determinism and tolerances

For a fixed seed, every event is seeded from `(global seed, event_id)` and
every daughter particle from its parent path identifier, so scheduling order
cannot change any particle's random choices. Consequently:

- track counts, interaction counts, and split counts are **exactly equal**
  between the sequential, static, and dynamic engines;
- per-voxel energy maps agree to floating-point summation order
  (`~1e-12` relative in tests) when several workers reduce in worker order or
  dynamic tasks are scheduled in different orders;
- with P=1 the static engine performs the identical additions in the same
  order and matches the sequential map and statistics bitwise; dynamic P=1 uses
  breadth-first queue order instead of the sequential LIFO stack and is
  validated by exact counters plus floating-point tolerance.

## Sanitizer and platform status

| Platform / toolchain | Configuration | Result |
|----------------------|---------------|--------|
| Windows 11, MSYS2 UCRT64 GCC 15.1 | Release, Debug | 18/18 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | `asan` (ASan + UBSan + LSan) | 18/18 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | `tsan` with reduced ASLR (`setarch -R`) | 18/18 tests pass |

Note: MSYS2 currently does not provide the ASan/TSan runtimes. The sanitizer
presets detect this at configure time and fail with a clear message; use the
`debug` preset locally and rely on CI (or a Linux container) for the sanitizer
runs. TSan without reduced ASLR fails at process start on recent kernels with
`unexpected memory mapping`; this is a runtime/kernel interaction, not a test
failure.

## Continuous integration

`.github/workflows/ci.yml` runs on Ubuntu with a matrix of `release`, `debug`,
`asan`, and `tsan` presets:

1. configure and build the preset;
2. lower ASLR entropy for the TSan job (`sudo sysctl -w vm.mmap_rnd_bits=28`);
3. run `ctest --preset <preset>` with sanitizer halt-on-error environment
   variables and leak detection enabled for ASan.
