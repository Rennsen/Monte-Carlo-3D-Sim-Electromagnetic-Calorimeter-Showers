# MiniCalo: Parallel Monte Carlo Simulation of 3D Electromagnetic Calorimeter Showers Using POSIX Threads

**Course:** ESI 2CS SID, 2026–2027  
**Repository:** <https://github.com/Rennsen/Monte-Carlo-3D-Sim-Electromagnetic-Calorimeter-Showers>  
**Status:** final report (half 2 complete).

## Abstract

MiniCalo simulates electromagnetic showers in a segmented three-dimensional
calorimeter using a C11 and POSIX Threads implementation of a simplified
longitudinal shower model. Primary electrons, positrons, or photons are
transported through a homogeneous lead absorber; bremsstrahlung and pair
production create secondary particles with deterministic, particle-private
random streams; below-threshold products are deposited locally, boundary
leaving particles are counted as escaping, and pair rest mass is accounted
for explicitly so that the shower energy budget closes to floating-point
precision. Three execution strategies are compared: a sequential reference,
a static event-level Pthreads engine with contiguous event blocks and private
detector maps, and a dynamic particle-level Pthreads engine using a shared
task queue protected by one mutex and one condition variable with an
outstanding-task counter. This report describes the physics model, software
architecture, concurrency design, validation programme, and the experimental
protocol for measuring execution time, speedup, efficiency, load imbalance,
and queue overhead. The measured results and their interpretation are given in
Sections 6 and 7.

## 1. Introduction

High-energy electromagnetic calorimeters produce stochastic showers whose
particle multiplicity and spatial extent fluctuate strongly from event to
event. Simulating many independent primaries is therefore both
embarrassingly parallel at event level and irregular in per-event cost,
which makes the workload a useful study for thread-level parallelism and
dynamic load balancing. The MiniCalo laboratory project specifies three
implementations sharing one transport kernel: sequential, static event-level
parallel, and dynamic particle-level parallel.

Our contributions are:

- a reusable, deterministic C11 physics and transport core with unit tests
  for each formula and for energy conservation;
- a detector model with contiguous voxel storage, boundary navigation, and
  private per-worker maps;
- a sequential engine, a static event-level Pthreads engine, and a dynamic
  particle-level Pthreads engine sharing one task queue and one transport
  kernel, with per-worker timing and load-imbalance metrics;
- a race-free task-queue primitive with explicit outstanding-task semantics
  and queue-driven termination;
- CLI, JSON/CSV output, end-to-end tests, sanitizer/CI infrastructure, and
  documentation;
- a benchmark harness, representative measurement matrix, reproducible
  analysis script and plots for sequential, static, and dynamic execution;
- a headless 3D shower viewer and this report.

## 2. Physics Model

The full model is documented in `docs/physics_model.md`. In summary, the
detector is a homogeneous box `[0,Lx] × [0,Ly] × [0,Lz]` divided into
`Nx × Ny × Nz` voxels of size `Δx × Δy × Δz` (default `32 × 32 × 64`
voxels of `0.5 cm`, lead with `X0 = 0.5612 cm`, `ρ = 11.35 g/cm³`). Charged
particles carry kinetic energy; photons carry total energy; all energies are
in GeV and lengths in cm.

The next interaction distance for a particle of type τ is sampled as

```
s_int = -λ_τ ln U,   U ~ Uniform(0,1),
λ_e = c_b X0,        λ_γ = 9 X0 / 7,
```

and the step is `s = min(s_int, s_boundary)`. The boundary wins ties: a
particle reaching an exit face is clamped to the box and its remaining
energy is added to `E_escaped`. A particle that interacts undergoes:

- **Bremsstrahlung** (e±): `z ~ U(zmin, zmax)`, `E_γ = z E`,
  `E'_e = (1−z) E`. Trackable products (`E > threshold`) become tasks;
  below-threshold products are deposited locally.
- **Pair production** (photon above `2 m_e c² ≈ 1.022 MeV`):
  `E_avail = E_γ − 2 m_e c²`, `r ~ U(pair_rmin, pair_rmax)`,
  `E_e− = r E_avail`, `E_e+ = (1−r) E_avail`; `2 m_e c²` is recorded in
  `E_rest`.
- **Angular perturbation**: daughter directions are perturbed by two
  Gaussian offsets with
  `σθ(E) = min(σmax, θ0 sqrt(E_ref / max(E, E_cut)))` in an orthonormal
  basis around the parent direction and renormalised.

Tracking thresholds are strict: charged particles are tracked while
`E > E_cut` (default 1 MeV), photons while `E > photon_threshold` (default
10 MeV, constrained to be at least `2 m_e c²`). Below-threshold primaries
and daughters are deposited at their current position. Every deposit is
written only to the worker's private map.

Energy conservation is enforced as

```
E_initial = E_deposited + E_escaped + E_rest,
ε_E = |E_initial − E_deposited − E_escaped − E_rest| / E_initial,
```

with `E_initial` and `E_deposited` computed by compensated (Kahan)
summation. A failed deposit is counted in `deposit_errors` and added to
`E_escaped` so that the balance remains closed while the anomaly remains
visible.

All stochastic choices use a deterministic, non-shared RNG design:
`xoshiro256**` streams seeded via SplitMix64. Each primary event is seeded
from `(global_seed, event_id)`; each daughter gets a path identifier
`rng_derive_id(parent_id, parent_interactions, slot)` and a private stream
seeded from it. Histories are therefore independent of worker assignment and
scheduling order.

## 3. Software Architecture

The implementation is a static core library (`minicalo_core`) linked by the
`minicalo` executable, the test binaries, and the `minicalo_benchmark`
executable. Module boundaries separate concerns cleanly:

| Module | Responsibility |
|--------|----------------|
| `rng` | deterministic streams, path identifiers |
| `particle` | particle state, primary initialisation |
| `detector` | voxel geometry, boundary distance, deposits, map reduction |
| `physics` | interaction lengths, splits, angular spread |
| `transport` | reusable one-segment kernel and energy/statistics accounting |
| `queue` | mutex + condition-variable particle-task queue with `outstanding` |
| `config` | complete validated simulation configuration |
| `sim` | context/result ownership, stack, sequential, static, and dynamic engines |
| `cli`, `io` | command-line parsing, human summary, JSON/CSV output |

`sim_context_t` holds the shared read-only geometry, configuration, physics,
and an array of `n_maps` private detector maps. `sim_result_t` holds the
final reduced map, reduced statistics, energy budget, timing fields, and
per-worker busy-time and track-count arrays. Context and result allocation
are separated from engine execution so benchmarks can reuse them across
repetitions and thread counts, excluding allocation from transport timing.

The sequential engine binds its worker to `res->map`, processes events in
order with a growable LIFO stack, and finalises the result. The static
engine partitions events

```
worker k: [ floor(kN/P), floor((k+1)N/P) )
```

and gives each worker its private map `ctx->maps[k]` and stack. After
`pthread_join`, the main thread reduces private maps and statistics in worker
order and computes per-worker busy times and load imbalance. The dynamic
engine replaces event blocks with a shared queue of particle tasks; its
protocol is summarised in Section 4.2 and detailed in
`docs/parallel_design.md`. Outside the core library, `benchmark/benchmark.c`
drives the three engines over the measurement matrix, `benchmark/analyze.py`
produces the tables and plots, and `visualization/shower_viewer.py` renders
3D energy-deposition maps from `voxels.csv`.

The command-line interface exposes the full configuration: mode, threads,
events, seed, beam species/energy/range, grid and voxel size, entry position
and direction, physics parameters, and output directory. With `--out DIR`
the program writes `summary.json` (configuration, physics, energy budget,
statistics, timing, per-worker metrics, imbalance) and `voxels.csv` (nonzero
voxels with centre coordinates and deposited energy in GeV). All errors are
reported with a `minicalo:` prefix; exit codes are 0 for success, 1 for
runtime/I/O errors, and 2 for invalid usage.

## 4. Parallel Execution and Synchronisation

### 4.1 Static Event-Level Engine

Static scheduling has no synchronisation during transport. Each persistent
worker receives a contiguous block of primary events, owns a private stack
and detector map, and runs the shared `sim_process_event` loop. The main
thread times `pthread_create` separately, waits with `pthread_join`, and then
times the map/statistics reduction separately. Reduction happens in worker
order, so for a fixed `P` and seed the result is reproducible; with `P = 1`
it is bitwise identical to the sequential engine. Empty blocks are permitted
when `P > N`. The load-imbalance indicator is

```
I(P) = max_i T_busy_i / ( (1/P) Σ_i T_busy_i ).
```

### 4.2 Task Queue and Dynamic Particle-Level Engine

The queue (`include/queue.h`) is a growable circular buffer protected by one
mutex and one condition variable. Its `outstanding` counter equals *queued
tasks plus tasks popped but not yet completed*. The protocol is:

1. Seeding with `N` primary tasks adds `N` to `outstanding`.
2. `task_queue_pop` blocks in a `while` loop while the buffer is empty and
   `outstanding > 0`, returns a task when available, and returns 0 (shutdown)
   only when `outstanding == 0`.
3. After `transport_segment` produces `c ∈ {0,1,2}` children, the worker
   calls `task_queue_complete`: in one critical section it retires the
   popped task and appends its children, changing `outstanding` by
   `−1 + c`. It signals waiters when children are added and broadcasts when
   `outstanding` reaches zero.

Consequently an empty queue can never terminate workers while any task is
still in flight — critical because an in-flight shower may still generate
children. Tests cover FIFO/wraparound growth, blocking and wake-up
transitions, no premature termination with an empty buffer and one in-flight
root, multi-worker completion without lost or duplicated tasks, and
branching-tree stress.

The dynamic engine validates arguments like the static engine, creates one
private worker per thread on `ctx->maps[k]`, seeds the queue with
deterministically initialised primary particles, and starts persistent
workers. Each worker pops one particle, calls `transport_segment` *without
holding the mutex*, updates its active-time counter, and completes the task
by enqueuing trackable children. After joining, the main thread reduces maps
and statistics in worker order and adds the primary count once to
`tracks_generated`. Integer counters and particle histories match the
sequential and static engines exactly; floating-point sums may differ in the
last bits because worker assignment and addition order vary. If thread
creation fails part-way, already-created workers drain the seeded queue and
are joined before the queue is destroyed, so no failure path leaks or leaves
threads running.

## 5. Validation

### 5.1 Test programme

The CTest suite has 18 tests in five groups:

- **Unit physics and numerics (6):** RNG determinism and moments, detector
  geometry/boundary/deposit/reduction, particle parsing/initialisation,
  physics formulas and pair threshold, one-segment transport behaviour and
  energy closure, configuration validation.
- **Engine, CLI, and I/O logic (5):** sequential engine
  repeatability/conservation, static-vs-sequential equivalence and P=1
  bitwise identity, dynamic-vs-sequential equivalence, reuse, stress and
  invalid-argument safety, CLI parsing, and I/O file formatting.
- **Concurrency stress (1):** task queue protocol, blocking/wake-up
  semantics, 8-worker no-loss/no-duplication stress, and branching trees; the
  dynamic engine's 8-worker stress run is part of `dynamic_parallel`.
- **End-to-end and smoke (5):** `cli_help`, sequential, static, and dynamic
  CLI smoke runs, plus `e2e_cli`, which runs the real executable and checks
  the output schema, byte-identical repeated `voxels.csv`, static P=1 file
  identity with sequential, static and dynamic P=4 worker metrics, dynamic
  `--no-voxels`, exact dynamic-vs-sequential `tracks_processed`, the
  heterogeneous beam, and error exit codes.
- **Benchmark smoke (1):** `benchmark_quick` runs the harness on a small
  homogeneous and heterogeneous matrix and checks CSV creation and completion.

The dynamic engine tests (`tests/test_dynamic_parallel.c`) cover electron
beams at P = 1, 3, 4; a heterogeneous photon beam at P = 3; context/result
reuse at P = 2, 4, 2; more workers than primaries (N = 2, P = 5); a
below-threshold primary; invalid arguments with recovery; and an 8-worker
200-event stress run. Every equivalence check requires exact equality of all
integer counters with sequential, `deposit_errors == 0`, conservation relative
error below `1e-10`, energy agreement within `1e-12` (relative/absolute), and
per-voxel map agreement within `1e-12 * (1 + |a| + |b|)`.

The lab appendix validation items map to tests as follows:

| Item | Check | Evidence |
|------|-------|----------|
| (i) | No interaction outside the detector | detector boundary tests; transport boundary-wins/escape tests |
| (ii) | Pair production only above threshold | physics threshold tests; transport below/above-threshold photon tests |
| (iii) | Deposited + escaped + rest mass balance | conservation assertions in sequential, static, and dynamic tests and every CLI run |
| (iv) | Private maps avoid conflicting writes | private `ctx->maps[k]` in static and dynamic engines, single-threaded post-join reduction, ASan/TSan runs |
| (v) | Empty queue does not terminate while tasks remain active | queue blocking-pop and in-flight-root tests; dynamic equivalence and 8-worker stress tests |
| (vi) | Zero outstanding terminates all workers | queue broadcast tests and 8-worker join stress; dynamic 8-worker and P > N termination tests |
| (vii) | Fixed seeds reproduce histories across scheduling | exact sequential/static/dynamic counter equality, static P=1 bitwise identity, dynamic P=1/2/3/4/8 counter equality, repeatability, deterministic files |

### 5.2 Toolchain, sanitizer, and CI results

| Platform / toolchain | Configuration | Result |
|----------------------|---------------|--------|
| Windows 11, MSYS2 UCRT64 GCC 15.1 | Release, Debug | 18/18 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | ASan + UBSan + LSan, `-Werror` | 18/18 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | TSan, `-Werror`, ASLR reduced | 18/18 tests pass |

Linux validation exposed and fixed one portability issue (`S_IFDIR` replaced
by POSIX `S_ISDIR` in `io.c`) and one test-only memory leak in
`test_sequential.c`, both caught by ASan. The dynamic engine, task queue, and
benchmark smoke test are clean under ASan/UBSan/LSan and TSan. GitHub Actions
runs the `release`, `debug`, `asan`, and `tsan` presets on every push and pull
request.

## 6. Experimental Setup and Performance Results

### 6.1 Environment and measurement protocol

All measurements were taken on a single machine with a clean Release build:

| Component | Detail |
|-----------|--------|
| CPU | AMD Ryzen 7 7435HS, 8 cores / 16 logical processors (SMT), 3.1 GHz base |
| Memory | 32 GB RAM |
| OS | Windows 11 Home, version 10.0.26300 |
| Compiler / build | MSYS2 UCRT64 GCC 15.1.0, CMake 4.0.3, Ninja, Release preset (`-O3 -DNDEBUG`) |
| Benchmark | `./build/release/minicalo_benchmark --out benchmark/results.csv --worker-busy-out benchmark/worker_busy.csv` |
| Seed / repetitions | seed 12345; 1 warm-up + 3 measured repetitions per (configuration, mode, threads) |
| Analysis | Python 3.10.11, matplotlib 3.10.6, numpy 1.26.4 |

Thread counts up to 8 fit on the 8 physical cores; $P=16$ uses all 16 logical
processors through SMT.

The full Cartesian product of the brief's parameter table is unnecessarily
expensive, so a documented representative matrix covering every parameter
value and every study slice was measured (table below). Each configuration is run
with sequential ($P=1$), static, and dynamic modes at the listed thread counts,
always with the same seed and primary inputs. The configuration set is exactly
the one hard-coded in the benchmark's full (default) matrix.

| Study | Workload | Events | Energy (GeV) | Grid | Threads $P$ |
|-------|----------|--------|--------------|------|-------------|
| Baseline / event scaling | homogeneous | 1,000 | 10 | 32 × 32 × 64 | 2, 4, 6, 8, 16 |
| Event scaling | homogeneous | 5,000 | 10 | 32 × 32 × 64 | 4, 8 |
| Event scaling | homogeneous | 10,000 | 10 | 32 × 32 × 64 | 4, 8 |
| Energy scaling | homogeneous | 1,000 | 1 | 32 × 32 × 64 | 8 |
| Energy scaling | homogeneous | 1,000 | 50 | 32 × 32 × 64 | 8 |
| Grid scaling | homogeneous | 1,000 | 10 | 64 × 64 × 128 | 4, 8 |
| Heterogeneous workload | heterogeneous (log-uniform) | 1,000 | 1–50 | 32 × 32 × 64 | 2, 4, 8, 16 |

For every configuration a sequential reference is measured alongside static
and dynamic runs. The rejected candidate for a pilot, 10,000 events × 50 GeV ×
64 × 64 × 128, is outside the representative slices and was not attempted;
the largest measured configurations are 10,000 events at 10 GeV on
32 × 32 × 64 and 1,000 events at 50 GeV or on 64 × 64 × 128. Sixteen private
maps of 64 × 64 × 128 `double` values occupy 64 MiB plus the reduced map.

### 6.2 Timing and metrics

Wall-clock time uses `clock_gettime(CLOCK_MONOTONIC)`. For each configuration
the benchmark initialises `sim_context_t` with 16 private maps and
`sim_result_t` with worker capacity 16 once, outside all timed calls, and
reuses them for every mode, thread count, warm-up, and measured repetition.
Allocation and CSV file I/O are therefore excluded from engine timings.
`time_total` is the end-to-end engine call from state reset through map
reduction; `time_worker_create` and `time_reduction` are also recorded
separately. Every mode is warmed up once and measured three times; only
measured repetitions enter `benchmark/results.csv`, and tables report the
median with the observed [min, max] range. The benchmark re-verifies on every
repetition that integer counters equal the sequential reference, that
`deposit_errors == 0`, and that the conservation relative error is at most
`1e-9`; any violation aborts the run.

```
S(P) = T_seq / T_par(P),     η(P) = S(P) / P,
throughput_events = N_prim / T_simulation,
throughput_tasks  = K_processed / T_transport,
I(P) = max_i T_busy_i / mean_i T_busy_i.
```

For dynamic workers, `worker_busy[k]` accumulates only the time spent inside
`transport_segment`, excluding queue waits and queue API calls; for static
workers it is the whole worker-loop lifetime. The dynamic
queue/synchronisation overhead proxy is

```
Q(P) = max(0, time_transport - (1/P) Σ_k worker_busy[k]),
```

and is defined as zero for sequential and static runs. It aggregates queue
waiting, mutex/condition-variable contention, queue API work, and start/join
skew around the transport phase. Since `time_total` is the authoritative
metric, `S(P)` and `η(P)` use median `time_total_s`.

### 6.3 Results tables

**Table 1 — Execution time (median [variability]) for 10 GeV homogeneous
electrons on the 32 × 32 × 64 grid (seconds):**

| Events | Threads | Sequential (s) | Static (s) | Dynamic (s) |
|--------|---------|----------------|------------|-------------|
| 1,000 | 2 | 1.204 [1.203, 1.287] | 0.6711 [0.6391, 0.6889] | 2.066 [2.063, 2.143] |
| 1,000 | 4 | 1.204 [1.203, 1.287] | 0.3278 [0.3262, 0.3311] | 2.521 [2.521, 2.521] |
| 1,000 | 8 | 1.204 [1.203, 1.287] | 0.1865 [0.1840, 0.1886] | 3.219 [3.216, 3.256] |
| 1,000 | 16 | 1.204 [1.203, 1.287] | 0.1057 [0.1049, 0.1126] | 3.592 [3.545, 3.628] |
| 5,000 | 4 | 5.978 [5.938, 6.082] | 1.703 [1.634, 1.713] | 12.79 [12.63, 12.94] |
| 5,000 | 8 | 5.978 [5.938, 6.082] | 0.9065 [0.8961, 0.9336] | 15.97 [15.97, 16.07] |
| 10,000 | 8 | 11.91 [11.81, 11.94] | 1.804 [1.756, 1.827] | 31.99 [31.87, 32.08] |

**Table 2 — Speedup S(P) and efficiency η(P):**

| Events | Threads | Static S(P) | Dynamic S(P) | Static η(P) | Dynamic η(P) |
|--------|---------|-------------|--------------|-------------|--------------|
| 1,000 | 2 | 1.794 | 0.583 | 0.897 | 0.291 |
| 1,000 | 4 | 3.672 | 0.477 | 0.918 | 0.119 |
| 1,000 | 8 | 6.455 | 0.374 | 0.807 | 0.047 |
| 1,000 | 16 | 11.390 | 0.335 | 0.712 | 0.021 |
| 5,000 | 8 | 6.594 | 0.374 | 0.824 | 0.047 |
| 10,000 | 8 | 6.602 | 0.372 | 0.825 | 0.047 |

**Table 3 — Load imbalance I(P), queue/synchronisation overhead, and worker
workload summary (dynamic vs static):**

| Config | Mode | I(P) | Queue/sync overhead (s) | Mean busy (s) | Max busy (s) |
|--------|------|------|-------------------------|---------------|--------------|
| hom 1000, 8 threads | static | 1.045 | 0 | 0.1747 | 0.1849 |
| hom 1000, 8 threads | dynamic | 1.009 | 2.943 | 0.2745 | 0.2794 |
| heterogeneous 1000, 16 threads | static | 1.278 | 0 | 0.1157 | 0.1467 |
| heterogeneous 1000, 16 threads | dynamic | 1.015 | 4.108 | 0.1902 | 0.1930 |

**Table 4 — Energy scaling (1/10/50 GeV at fixed events and threads), grid
scaling (32 × 32 × 64 vs 64 × 64 × 128), and homogeneous vs heterogeneous
workloads:**

The full sweep is reported in [`benchmark/summary.md`](../benchmark/summary.md).
At 8 threads, increasing homogeneous energy from 1 to 50 GeV changes static
time from 0.02096 s to 0.9379 s and dynamic time from 0.3101 s to 16.21 s.
Doubling the grid in every dimension from 32 × 32 × 64 to 64 × 64 × 128 gives
static times of 0.3674 s (P=4) and 0.1987 s (P=8), while dynamic times are
2.605 s and 3.247 s. The heterogeneous workload reaches a static imbalance of
1.278 at P=16, compared with 1.015 for dynamic scheduling.

### 6.4 Plots and 3D map

The generated figures are `benchmark/plots/time_vs_threads.png`,
`speedup_vs_threads.png`, `efficiency_vs_threads.png`,
`static_vs_dynamic.png`, and `worker_workload.png`. A representative 3D
detector map is `docs/figures/shower_3d.png`.

## 7. Discussion

The measured result is clear: static event-level scheduling is the faster
strategy for this implementation and workload matrix. On the baseline at P=8,
static execution takes 0.1865 s (6.455× speedup, 80.7% efficiency), whereas
dynamic execution takes 3.219 s (0.374× speedup). Dynamic scheduling does
balance worker transport time well: its baseline imbalance is 1.009 versus
1.045 for static, and on the heterogeneous P=16 case it is 1.015 versus
1.278. That improvement is outweighed by the per-particle queue protocol.
The measured dynamic queue/synchronisation proxy is 2.943 s at baseline P=8
and 4.108 s for the heterogeneous P=16 run.

Increasing event count scales nearly linearly: the sequential baseline rises
from 1.204 s at 1,000 events to 5.978 s at 5,000 and 11.91 s at 10,000.
Static speedups remain stable near 3.5× at P=4 and 6.6× at P=8, while dynamic
overhead grows with the number of particle tasks. The larger grid also costs
more memory traffic and reduction work, but static scheduling still reaches
5.814× at P=8. The 1–50 GeV heterogeneous beam exposes static imbalance, yet
not enough to compensate for dynamic queue overhead in this version.

All modes preserve exact integer counters and zero deposit errors; map and
energy floating-point values are compared within the documented tolerances.
The simplified model omits multiple materials, detailed scattering and
positron annihilation. Future work could use coarser dynamic tasks, work
stealing, parallel reduction, or a hybrid event/particle scheduler to retain
load balancing without paying for one queue transaction per particle.

## 8. Reproducibility

Build and run commands are documented in `README.md`; validation details are
in `docs/validation.md`. All results in this report are reproducible from a
clean checkout using the CMake presets, the pinned seed(s), and the benchmark
command recorded below.

```sh
cmake --preset release && cmake --build --preset release
./build/release/minicalo_benchmark --out benchmark/results.csv \
    --worker-busy-out benchmark/worker_busy.csv
python benchmark/analyze.py
```

The benchmark command uses the default seed 12345, 1 warm-up run, and 3
measured repetitions per (configuration, mode, thread count). It was run on
the host described in Section 6.1 (AMD Ryzen 7 7435HS, 8 cores / 16 logical
processors, 32 GB RAM, Windows 11 Home 10.0.26300, MSYS2 UCRT64 GCC 15.1.0,
CMake 4.0.3, Ninja, Release preset). The checked-in `benchmark/results.csv`
and `benchmark/worker_busy.csv` are the raw measured rows; `benchmark/analyze.py`
regenerates `benchmark/summary.md` and the plots from those files. Re-running
the benchmark reproduces counter values exactly and timings within normal
run-to-run variation. The 3D view is regenerated by:

```sh
./build/release/minicalo --events 50 --energy 2 --grid 16,16,32 --voxel 0.5 \
    --ecut 0.005 --photon-threshold 0.01 --seed 2024 --out runs/sample_view
python visualization/shower_viewer.py runs/sample_view \
    --out docs/figures/shower_3d.png
```

The plots were produced with Python 3.10.11 and matplotlib 3.10.6
(numpy 1.26.4) using the headless `Agg` backend.

## 9. Conclusion

Half 2 completes the dynamic particle-level engine, benchmark harness, analysis
pipeline, viewer, and report. Static event-level scheduling is the practical
winner for the measured homogeneous and heterogeneous cases: it provides up to
11.39× speedup at P=16 on the baseline, while dynamic scheduling demonstrates
excellent balance but is slower because queue synchronisation dominates. The
implementation remains useful as a correctness and design baseline for future
coarser-grained dynamic scheduling experiments.

## References

1. Particle Data Group, *Passage of Particles Through Matter*, Review of
   Particle Physics (2025), <https://pdg.lbl.gov/2025/reviews/rpp2025-rev-passage-particles-matter.pdf>.
2. Geant4 Collaboration, *Geant4 Overview*, <https://www.geant4.org/about/>.
3. Geant4 Collaboration, *Parallelism in Geant4: Multi-threading
   Capabilities*, <https://geant4.web.cern.ch/documentation/pipelines/master/bftd_html/ForToolkitDeveloper/OOAcpp/ParallelismInGeant4.html>.
4. Geant4 Collaboration, *Task-based Geant4 Prototype*, Research and
   Development Task G4RD1, <https://geant4.web.cern.ch/collaboration/working_groups/task_force_rd/g4rd1>.
5. The Open Group, *POSIX.1 — Pthreads and Synchronization Interfaces*,
   <https://pubs.opengroup.org/onlinepubs/9799919799/>.
6. MiniCalo laboratory brief, *Parallel Monte Carlo Simulation of 3D
   Electromagnetic Calorimeter Showers Using POSIX Threads* (course PDF,
   included in the repository).

## Appendix A. Validation Checklist

The lab brief's pre-benchmark checklist and its status:

| # | Requirement | Status / evidence |
|---|-------------|-------------------|
| (i) | Particles do not interact outside the detector | Verified by detector/transport tests and boundary-wins transport logic |
| (ii) | Pair production only above threshold | Verified by physics/transport tests and validated `photon_threshold >= 2 m_e` |
| (iii) | Deposited + escaped + rest mass balance | Verified by tests and every run's conservation report; `deposit_errors == 0` |
| (iv) | Private maps avoid conflicting writes | Static and dynamic private maps and post-join reduction; ASan/TSan clean |
| (v) | Empty queue does not terminate while tasks remain active | Queue tests and dynamic branching/in-flight-task tests |
| (vi) | Zero outstanding terminates all workers | Queue broadcast tests, dynamic 8-worker and P>N stress joins |
| (vii) | Fixed seeds reproduce histories across scheduling | Exact sequential/static/dynamic counter equality, static P=1 identity, repeatable files |

## Appendix B. Implemented Artifacts (half 1)

- `include/` and `src/`: RNG, particle, detector, physics, transport, timer,
  queue, config, simulation/sequential/static engines, CLI, I/O, driver.
- `tests/`: 18 CTest suites including end-to-end CLI and benchmark smoke checks.
- `.github/workflows/ci.yml`: Linux `release`, `debug`, `asan`, `tsan`.
- `benchmark/`: benchmark matrix, raw CSV results, analysis script, summary,
  and five plots; `visualization/` contains the headless 3D viewer.
- `docs/`: architecture, physics model, parallel design, validation guide,
  handoff specification, Markdown report, LaTeX report, and figures.
