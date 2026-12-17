# MiniCalo: Parallel Monte Carlo Simulation of 3D Electromagnetic Calorimeter Showers Using POSIX Threads

**Course:** ESI 2CS SID, 2026–2027  
**Repository:** <https://github.com/Rennsen/Monte-Carlo-3D-Sim-Electromagnetic-Calorimeter-Showers>  
**Status:** half-1 report draft. Sections 1–5, the validation results, and the
experimental protocol are complete. Sections 6–7 contain the measured
performance study and must be filled by half 2 from `benchmark/results.csv`
and its generated tables/plots before submission. [Draft — half 2 to
complete]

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
and queue overhead. [Performance findings: half 2.]

## 1. Introduction

High-energy electromagnetic calorimeters produce stochastic showers whose
particle multiplicity and spatial extent fluctuate strongly from event to
event. Simulating many independent primaries is therefore both
embarrassingly parallel at event level and irregular in per-event cost,
which makes the workload a useful study for thread-level parallelism and
dynamic load balancing. The MiniCalo laboratory project specifies three
implementations sharing one transport kernel: sequential, static event-level
parallel, and dynamic particle-level parallel.

Our contributions for half 1 are:

- a reusable, deterministic C11 physics and transport core with unit tests
  for each formula and for energy conservation;
- a detector model with contiguous voxel storage, boundary navigation, and
  private per-worker maps;
- a sequential engine and a static event-level Pthreads engine with
  per-worker timing and load-imbalance metrics;
- a race-free task-queue primitive with explicit outstanding-task semantics
  for the dynamic engine;
- CLI, JSON/CSV output, end-to-end tests, sanitizer/CI infrastructure, and
  this report draft;
- a concrete handoff specification for the dynamic engine, benchmark harness,
  analysis scripts, 3D viewer, and performance report.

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
`minicalo` executable, the test binaries, and (half 2) the benchmark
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
| `sim` | context/result ownership, stack, sequential and static engines |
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
engine (half 2) replaces event blocks with a shared queue of particle tasks;
its protocol is specified in Section 4 and `docs/HANDOFF.md`.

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

The dynamic engine (half 2) validates arguments like the static engine,
creates one private worker per thread on `ctx->maps[k]`, seeds the queue with
deterministically initialised primary particles, and starts persistent
workers. Each worker pops one particle, calls `transport_segment` *without
holding the mutex*, updates its active-time counter, and completes the task
by enqueuing trackable children. After joining, the main thread reduces maps
and statistics in worker order. Integer counters and particle histories must
match the sequential and static engines exactly; floating-point sums may
differ in the last bits because addition order varies. Full implementation
rules and acceptance tests are in `docs/HANDOFF.md`.

## 5. Validation

### 5.1 Test programme

The CTest suite has 15 tests in four groups:

- **Unit physics and numerics (6):** RNG determinism and moments, detector
  geometry/boundary/deposit/reduction, particle parsing/initialisation,
  physics formulas and pair threshold, one-segment transport behaviour and
  energy closure, configuration validation.
- **Engine and CLI logic (4):** sequential engine repeatability/conservation,
  static-vs-sequential equivalence and P=1 bitwise identity, CLI parsing,
  I/O file formatting.
- **Concurrency stress (1):** task queue protocol, blocking/wake-up
  semantics, 8-worker no-loss/no-duplication stress, branching trees.
- **End-to-end and smoke (4):** `cli_help`, sequential and static smoke runs,
  and `e2e_cli`, which runs the real executable and checks output schema,
  byte-identical repeated `voxels.csv`, static P=1 file identity with
  sequential, static P=4 worker metrics, `--no-voxels`, heterogeneous beam,
  and error exit codes.

The lab appendix validation items map to tests as follows:

| Item | Check | Evidence |
|------|-------|----------|
| (i) | No interaction outside the detector | detector boundary tests; transport boundary-wins/escape tests |
| (ii) | Pair production only above threshold | physics threshold tests; transport below/above-threshold photon tests |
| (iii) | Deposited + escaped + rest mass balance | conservation assertions in sequential/static tests and every CLI run |
| (iv) | Private maps avoid conflicting writes | static private `ctx->maps[k]`, single-threaded post-join reduction, ASan/TSan runs |
| (v) | Empty queue does not terminate while tasks remain active | queue blocking-pop and in-flight-root tests |
| (vi) | Zero outstanding terminates all workers | queue broadcast tests and 8-worker join stress |
| (vii) | Fixed seeds reproduce histories across scheduling | exact static/sequential counter equality, P=1 bitwise identity, repeatability, deterministic files |

Items (v)–(vii) for the dynamic engine must be added by half 2 alongside its
implementation.

### 5.2 Toolchain, sanitizer, and CI results

| Platform / toolchain | Configuration | Result |
|----------------------|---------------|--------|
| Windows 11, MSYS2 UCRT64 GCC 15.1 | Release, Debug | 15/15 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | ASan + UBSan + LSan, `-Werror` | 15/15 tests pass |
| Ubuntu 24.04 container, GCC 13.3 | TSan, `-Werror`, ASLR reduced | 15/15 tests pass |

Linux validation exposed and fixed one portability issue (`S_IFDIR` replaced
by POSIX `S_ISDIR` in `io.c`) and one test-only memory leak in
`test_sequential.c`, both caught by ASan. GitHub Actions runs the `release`,
`debug`, `asan`, and `tsan` presets on every push and pull request.

## 6. Experimental Setup and Performance Results

*[Sections 6.1–6.3 protocol is fixed below; half 2 must replace the
placeholders with measured data from `benchmark/results.csv` and add the
plots/tables described in `docs/HANDOFF.md`.]*

### 6.1 Experimental parameters

| Parameter | Configurations |
|-----------|----------------|
| Primary events | 1,000 / 5,000 / 10,000 |
| Initial energy | 1 / 10 / 50 GeV (homogeneous); heterogeneous 1–50 GeV log-uniform |
| Detector grid | 32 × 32 × 64 and 64 × 64 × 128 voxels (0.5 cm) |
| Thread count | 2 / 4 / 6 / 8 / 16 (and sequential P = 1 reference) |
| Modes | sequential, static, dynamic |
| Seed / material / thresholds | fixed within each comparison and recorded in `results.csv` |

All modes use identical primary inputs, seed, and deterministic particle
streams. A pilot run confirms practical runtime and memory limits (16 maps of
64 × 64 × 128 double precision use about 64 MiB plus the reduced map).

### 6.2 Timing and metrics

Wall-clock time uses `clock_gettime(CLOCK_MONOTONIC)`. Context and result
allocation and file I/O are excluded from the engine timings by reusing
preallocated structures; worker creation is reported separately; map
reduction is included in end-to-end time and also reported separately. Each
configuration is warmed up once and measured with at least three
repetitions; medians and variability (spread or IQR) are reported.

```
S(P) = T_seq / T_par(P),     η(P) = S(P) / P,
throughput_events = N_prim / T_simulation,
throughput_tasks  = K_processed / T_transport,
I(P) = max_i T_busy_i / mean_i T_busy_i.
```

Queue/synchronisation overhead for the dynamic engine is estimated from the
transport phase wall time minus the mean active worker busy time; the exact
formula and its interpretation must be stated in Section 6.3.

### 6.3 Results tables

*[Half 2 to fill from benchmark output. Required tables:]*

**Table 1 — Execution time (median [variability]) for 10 GeV homogeneous
electrons on the 32 × 32 × 64 grid (seconds):**

| Events | Threads | Sequential (s) | Static (s) | Dynamic (s) |
|--------|---------|----------------|------------|-------------|
| 1,000 | 2 | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 4 | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 8 | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 16 | _TBD_ | _TBD_ | _TBD_ |
| 5,000 | 4 | _TBD_ | _TBD_ | _TBD_ |
| 5,000 | 8 | _TBD_ | _TBD_ | _TBD_ |
| 10,000 | 8 | _TBD_ | _TBD_ | _TBD_ |

**Table 2 — Speedup S(P) and efficiency η(P):**

| Events | Threads | Static S(P) | Dynamic S(P) | Static η(P) | Dynamic η(P) |
|--------|---------|-------------|--------------|-------------|--------------|
| 1,000 | 2 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 4 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 8 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |
| 1,000 | 16 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |
| 5,000 | 8 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |
| 10,000 | 8 | _TBD_ | _TBD_ | _TBD_ | _TBD_ |

**Table 3 — Load imbalance I(P), queue/synchronisation overhead, and worker
workload summary (dynamic vs static):**

| Config | Mode | I(P) | Queue/sync overhead (s) | Mean busy (s) | Max busy (s) |
|--------|------|------|-------------------------|---------------|--------------|
| _TBD_ | _TBD_ | _TBD_ | _TBD_ | _TBD_ | _TBD_ |

**Table 4 — Energy scaling (1/10/50 GeV at fixed events and threads), grid
scaling (32 × 32 × 64 vs 64 × 64 × 128), and homogeneous vs heterogeneous
workloads:**

_To be filled from the benchmark sweep, including sequential references for
each configuration._

### 6.4 Plots and 3D map

*[Half 2 to generate and embed:]*

- execution time vs thread count;
- speedup vs thread count with ideal reference;
- parallel efficiency vs thread count;
- static vs dynamic comparison (time/speedup/imbalance);
- worker workload distribution (per-worker busy time/track counts);
- 3D detector energy-deposition map rendered by
  `visualization/shower_viewer.py`.

## 7. Discussion

*[Half 2 to complete using the measured results. Points to address:]*

- irregular shower sizes and their effect on static contiguous-block
  imbalance versus dynamic queue balancing;
- fixed costs: worker creation, queue mutex/condition-variable
  synchronisation and contention, map reduction, memory bandwidth and cache
  footprint as grids grow from 32 × 32 × 64 to 64 × 64 × 128;
- why dynamic scheduling is not expected to beat static in every regime
  (small/homogeneous workloads where queue overhead dominates);
- effect of event count (larger `N` amortises creation/reduction and reduces
  relative variance);
- homogeneous versus heterogeneous beams (variable per-event energy increases
  work irregularity, favouring dynamic scheduling);
- floating-point reproducibility: exact counters, tolerance for map sums;
- limitations of the simplified physics model and potential extensions
  (multiple materials, improved scattering, positron annihilation,
  parallel reduction, work stealing).

## 8. Reproducibility

Build and run commands are documented in `README.md`; validation details are
in `docs/validation.md`. Every result in this report must be reproducible
from a clean checkout using the CMake presets, the pinned seed(s), and the
benchmark command recorded with the tables. Generated CSV/plots are
regenerated by `benchmark/analyze.py` from `benchmark/results.csv` and
`benchmark/worker_busy.csv`; 3D views are regenerated by
`visualization/shower_viewer.py` from `voxels.csv` produced by `minicalo
--out`. [Half 2 to add exact benchmark command and seed(s).]

## 9. Conclusion

*[Half 2 to complete after results.]* Half 1 delivered and validated the
complete single-threaded physics/transport core, sequential engine, static
Pthreads engine, task queue primitive, CLI/I/O, and sanitizer/CI
infrastructure. The deterministic stream design guarantees that the dynamic
engine can reproduce particle histories independent of task scheduling; the
remaining work is to implement and validate that engine, run the benchmark
programme, and interpret the measured scaling.

## References

1. Particle Data Group, *Passage of Particles Through Matter*, Review of
   Particle Physics (2025), <https://pdg.lbl.gov/2025/reviews/rpp2025-rev-passage-particles-matter.pdf>.
2. Geant4 Collaboration, *Geant4 Overview*, <https://www.geant4.org/about/>.
3. Geant4 Collaboration, *Parallelism in Geant4: Multi-threading
   Capabilities*, <https://geant4.web.cern.ch/documentation/pipelines/master/bftd_html/ForToolkitDeveloper/OOAcpp/ParallelismInGeant4.html>.
4. MiniCalo laboratory brief, *Parallel Monte Carlo Simulation of 3D
   Electromagnetic Calorimeter Showers Using POSIX Threads* (course PDF,
   included in the repository).

## Appendix A. Validation Checklist

The lab brief's pre-benchmark checklist and its status:

| # | Requirement | Status / evidence |
|---|-------------|-------------------|
| (i) | Particles do not interact outside the detector | Verified by detector/transport tests and boundary-wins transport logic |
| (ii) | Pair production only above threshold | Verified by physics/transport tests and validated `photon_threshold >= 2 m_e` |
| (iii) | Deposited + escaped + rest mass balance | Verified by tests and every run's conservation report; `deposit_errors == 0` |
| (iv) | Private maps avoid conflicting writes | Static engine private maps and post-join reduction; ASan/TSan clean |
| (v) | Empty queue does not terminate while tasks remain active | Queue tests (blocking pop, in-flight root with empty buffer) |
| (vi) | Zero outstanding terminates all workers | Queue broadcast tests, 8-worker stress join |
| (vii) | Fixed seeds reproduce histories across scheduling | Exact counter equality (static vs sequential), P=1 bitwise identity, repeatable files; dynamic verification to be added by half 2 |

## Appendix B. Implemented Artifacts (half 1)

- `include/` and `src/`: RNG, particle, detector, physics, transport, timer,
  queue, config, simulation/sequential/static engines, CLI, I/O, driver.
- `tests/`: 15 CTest suites including end-to-end CLI checks.
- `.github/workflows/ci.yml`: Linux `release`, `debug`, `asan`, `tsan`.
- `docs/`: architecture, physics model, parallel design, validation guide,
  handoff specification, and this report draft.
