# MiniCalo Architecture

MiniCalo is a C11 + POSIX Threads simulator of 3D electromagnetic calorimeter
showers. The code is organised as a small static core library plus thin
execution drivers, so that the same physics kernel and the same validation
logic run in the sequential, static-parallel, and dynamic-parallel engines.

## Module map

```
include/
  rng.h          deterministic random streams and path identifiers
  particle.h     particle state and primary initialisation
  detector.h     homogeneous voxel calorimeter and boundary navigation
  physics.h      shower physics formulas and sampling
  transport.h    reusable one-segment transport kernel and statistics
  queue.h        thread-safe particle-task queue (mutex + condvar)
  config.h       complete simulation configuration
  sim.h          simulation context/result, stack, engines
  io.h           summary JSON and voxel CSV writers, directory creation
  cli.h          command-line parsing and usage text
  timer.h        monotonic wall-clock timer
  version.h      project name and version string

src/
  rng.c, particle.c, detector.c, physics.c, transport.c, timer.c
  queue.c
  config.c, sim.c
  sequential.c        sequential reference engine
  static_parallel.c   static event-level Pthreads engine
  io.c, cli.c
  main.c              `minicalo` command-line executable
  dynamic_parallel.c  dynamic particle-level Pthreads engine

tests/                CTest unit, equivalence, stress, end-to-end, and
                      benchmark smoke tests
benchmark/            benchmark harness, measured CSV data, analysis script,
                      generated Markdown summary and PNG plots
visualization/        3D shower viewer
docs/                 design documentation, validation, report, handoff
```

`minicalo_core` is a static library containing every source file except
`src/main.c`. The `minicalo` executable, the test binaries, and the
`minicalo_benchmark` executable link against it. Public headers are the
only cross-module interface.

## Data flow

```
CLI arguments ──cli_parse──► sim_config_t + cli_options_t
                                   │
                          sim_context_init
                                   │
        shared read-only geometry + cfg physics + n_maps private maps
                                   │
        ┌──────────────────────────┼───────────────────────────┐
        ▼                          ▼                           ▼
 sim_run_sequential       sim_run_static              sim_run_dynamic
 (one map in result)      (worker k -> ctx->maps[k])  (shared task queue,
        │                          │                   private maps per worker)
        └──────────────┬───────────┘                           │
                       ▼                                       ▼
                sim_result_t (final map, stats, energies, timing, worker metrics)
                       │
             ┌─────────┴──────────┐
             ▼                    ▼
     human stdout summary   summary.json / voxels.csv
```

### Configuration (`config.h`)

`sim_config_t` contains the detector grid (`nx, ny, nz, dx, dy, dz`), the
primary beam (`n_primaries, primary_type, x0,y0,z0, ux0,uy0,uz0`), the
workload model (`energy_min, energy_max, heterogeneous`), the global `seed`,
and a nested validated `physics_config_t`. `sim_config_default` supplies the
lead-calorimeter defaults; `sim_config_validate` enforces positive finite
geometry, at least one primary, a valid primary type, finite entry position
inside the detector, non-zero finite direction, positive energy range, and
valid physics parameters.

A **homogeneous** workload gives every primary `energy_min` energy. A
**heterogeneous** workload samples each event's energy log-uniformly in
`[energy_min, energy_max]` from a hash of `(seed, event_id)`, so initial
energy is known before the simulation and does not consume particle-stream
random numbers.

### RNG (`rng.h`, `src/rng.c`)

- `rng_t` is an `xoshiro256**` state seeded by four SplitMix64 outputs.
- `rng_mix64` is the SplitMix64 finaliser used for domain-separated hashing.
- `rng_seed_event(rng, global_seed, event_id)` seeds primary event streams.
- `rng_seed_particle(rng, global_seed, particle_id)` seeds a daughter from
  its deterministic path identifier.
- `rng_derive_id(parent_id, interaction, slot)` derives a daughter's
  identifier from the parent id, the number of interactions the parent has
  already completed, and the daughter slot (0 or 1).
- `rng_uniform` returns `[0,1)` with 53-bit precision; `rng_normal` uses
  Box-Muller; `rng_exponential` returns `-mean * ln(U)` with `U` clamped away
  from zero.

No mutable RNG state is shared between workers. Every particle carries its
own `rng_t`, so a particle's history depends only on its path and the global
seed, not on which worker processes it.

### Detector (`detector.h`, `src/detector.c`)

A `detector_t` describes a homogeneous box `[0,Lx] x [0,Ly] x [0,Lz]`
divided into `nx*ny*nz` voxels. The contiguous voxel index is
`(i*ny + j)*nz + k`. An optional `energy` pointer holds the
`double[nx*ny*nz]` map; `detector_init_geometry` creates a geometry-only
detector (`energy == NULL`) shared read-only by all workers, while each
worker owns a full `detector_t` allocated with `detector_init` or taken from
`sim_context_t.maps`.

Key operations:

- `detector_voxel_at` maps a position in cm to a voxel; positions on the
  upper faces are clamped to the last voxel, other outside positions fail.
- `detector_deposit` adds GeV at a position, rejecting negative or non-finite
  energy and out-of-bounds positions.
- `detector_boundary_distance` uses the slab method to compute the distance
  to the exit face along a unit direction (0 if already on/outside a face).
- `detector_reduce(dst, src)` performs `dst += src`, requiring identical
  geometry.
- `detector_total` sums a map with Kahan compensated summation.
- `detector_validate_geometry` checks finite positive voxel sizes and
  overflow-safe voxel counts.

### Particle (`particle.h`)

`particle_t` stores position, unit direction, energy (GeV; kinetic for
charged particles, total for photons), deterministic `id`, `event_id`,
`generation`, `interactions` completed so far, `type`, and private RNG.
`particle_init_primary` derives the primary id, seeds its stream from
`(global_seed, event_id)`, normalises the direction, and rejects invalid
inputs. `particle_type_t` distinguishes electron, positron, and photon;
string parsing accepts the CLI aliases `electron|e-`, `positron|e+`,
`photon|gamma`.

### Physics (`physics.h`, `src/physics.c`)

The module implements the formulas in
[`physics_model.md`](physics_model.md): interaction lengths, exponential
step sampling, tracking thresholds, bremsstrahlung/pair energy splits,
energy-dependent angular spread, and direction perturbation about the parent
direction in an orthonormal tangent basis.

### Transport kernel (`transport.h`, `src/transport.c`)

`worker_t` bundles shared geometry, a private detector map, shared physics,
the global seed, and private `sim_stats_t`. `worker_init` validates the
binding. `transport_segment(worker, particle, children, max_children)`
advances one particle until its next interaction, boundary escape, or local
absorption:

1. increments `tracks_processed`;
2. absorbs below-threshold particles locally (`below_threshold++`,
   `deposit_local`);
3. samples `s_interaction` and computes `s_boundary`; moves by the smaller;
4. if `s_boundary <= s_interaction`, clamps to the box and records an escape
   (`escapes++`, `escaped_energy += energy`);
5. for charged particles, samples bremsstrahlung `z`, creates a photon
   daughter if trackable (incrementing `tracks_generated`), continues the
   charged particle with `(1-z)E` and `interactions++`, perturbs daughter
   directions, and deposits below-threshold products locally;
6. for photons, splits above `2 m_e` into `e-` and `e+`, records rest mass,
   creates trackable daughters (slots 0 and 1), and deposits below-threshold
   daughters locally.

Products below threshold can never become children. Every energy flow is
recorded in `sim_stats_t`: local deposits, boundary escapes, and rest mass.
A failed deposit increments `deposit_errors` and adds the energy to
`escaped_energy` so that the energy budget remains closed and the anomaly is
visible.

### Simulation context and result (`sim.h`, `src/sim.c`)

`sim_context_t` owns:

- `cfg`: the validated configuration copy;
- `geometry`: a geometry-only detector (`energy == NULL`) shared read-only;
- `maps`: `n_maps` full private detector maps, one per worker;
- `initial_energy`: Kahan-compensated sum of all primary energies;
- `n_maps`.

`sim_result_t` owns the final reduced `map`, reduced `stats`, energies and
conservation errors, timing fields, and per-worker arrays `worker_busy` and
`worker_tracks` of length `worker_capacity`. `sim_result_init` allocates
with a capacity that may exceed the number of workers used in a particular
run, so a benchmark can initialise at the maximum thread count once and
reuse the result across thread counts. Engines must check `threads` against
worker capacity. Results are finalised through `sim_result_finalize`, which
computes deposited energy from the reduced map and sets conservation errors.

`particle_stack_t` is a growable LIFO stack used by the sequential engine and
by each static worker. `sim_process_event` initialises one primary, counts
it in `tracks_generated`, and repeatedly pops particles, calls
`transport_segment`, and pushes returned children until the stack is empty.

### Execution engines

- **`sim_run_sequential`** (`src/sequential.c`): binds the single worker to
  `res->map`, processes events `0..N-1` in order with a local stack, times
  transport, records `worker_busy[0]` and `worker_tracks[0]`, and finalises
  the result.
- **`sim_run_static`** (`src/static_parallel.c`): allocates one thread and
  one private worker state per requested worker, assigns contiguous event
  blocks `[floor(kN/P), floor((k+1)N/P))`, runs each worker with its own
  stack and map, joins, then reduces maps and statistics in worker order on
  the main thread. Timing is split into thread creation, transport/join, and
  reduction. Per-worker busy times and track counts feed the load-imbalance
  indicator.
- **`sim_run_dynamic`** (`src/dynamic_parallel.c`): validates its arguments
  like the static engine, resets `res->map`, `ctx->maps[0..P-1]`, and the
  result fields, and seeds a shared `task_queue_t` with all deterministically
  constructed primary particles. Persistent workers pop one particle task at a
  time, call `transport_segment` with the queue mutex unlocked, measure their
  active transport time, and pass 0–2 trackable children back through
  `task_queue_complete`. After joining, the main thread reduces maps and
  statistics in worker order and adds the primary count once to
  `tracks_generated`. Integer counters match sequential exactly; per-voxel and
  total energies agree within floating-point summation tolerance.

### Thread-safe task queue (`queue.h`, `src/queue.c`)

`task_queue_t` is a growable circular buffer of `particle_t` tasks protected
by one `pthread_mutex_t` and one `pthread_cond_t`, with an `outstanding`
counter meaning *queued tasks + tasks popped but not yet completed*.

- `task_queue_push_bulk` appends tasks and adds their count to `outstanding`.
- `task_queue_pop` blocks while the buffer is empty and `outstanding > 0`;
  returns 1 with a task, 0 when `outstanding == 0` (shutdown), or -1 on
  error. Condition waits are always inside a loop, as required for POSIX
  condition variables.
- `task_queue_complete` retires the caller's in-flight task and appends its
  0..2 children in one critical section: `outstanding` changes by
  `-1 + n_children`. It signals waiters when children are added and
  broadcasts when `outstanding` reaches zero.

The queue copies particle values; particles carry their own RNG state, so
queue order does not affect any particle's history. An empty queue never
causes premature shutdown while any task is in flight.

### CLI and output (`cli.h`, `src/cli.c`, `io.h`, `src/io.c`, `src/main.c`)

`cli_parse` starts from defaults, accepts `--opt value` and `--opt=value`,
comma-separated triples (and `x` separators for `--grid`), material/mass
thickness conversion (`--x0-mass` with `--density`), beam energy range
options, and rejects non-finite numbers. If `--pos` is omitted, changing the
grid or voxel size recentres the default beam on the front face. `--help`
and `--version` short-circuit before validation.

`main.c` dispatches sequential, static, and dynamic modes. In parallel modes
`sim_context_init` allocates one private map per requested worker. With
`--out DIR` it creates the directory and writes:

- `summary.json`: project/version, mode, events, seed, threads, grid and
  voxel size, detector dimensions, primary state, workload, beam energy
  range, physics parameters, energy budget and conservation error, track and
  interaction counters, timing fields, per-worker busy times and track
  counts, load imbalance, deposit errors, and nonzero voxel count;
- `voxels.csv` (unless `--no-voxels`): header
  `i,j,k,x_cm,y_cm,z_cm,edep_gev`, one row per nonzero voxel in `i,j,k`
  order, coordinates at voxel centres, full double precision.

Errors are reported on stderr prefixed by `minicalo:`; exit codes are 0 on
success, 1 on runtime/I/O failure, and 2 on usage errors.

## Tooling and conventions

- C11, strict prototypes, `_POSIX_C_SOURCE=200809L`; warnings are
  `-Wall -Wextra -Wpedantic -Wshadow -Wstrict-prototypes`, and `-Werror` in
  sanitizer presets.
- CMake presets: `release`, `debug`, `asan`, `tsan`. The sanitizer presets
  probe the toolchain at configure time and fail fast when the runtime is
  unavailable (MSYS2 UCRT64 lacks them).
- CTest: 18 tests covering unit logic, sequential/static/dynamic engine
  equivalence, queue concurrency stress, CLI parsing/IO, an end-to-end CLI
  script, and a quick benchmark smoke run.
- `minicalo_benchmark` (`benchmark/benchmark.c`) reuses preallocated contexts
  and results to measure sequential, static, and dynamic execution over the
  documented parameter matrix without allocation or file I/O inside timed
  regions.
- `benchmark/analyze.py` reads the benchmark CSVs and generates
  `benchmark/summary.md` and plots; `visualization/shower_viewer.py` renders
  3D energy-deposition maps from `voxels.csv`.
- GitHub Actions runs Linux `release`, `debug`, `asan`, and `tsan`.
- `.editorconfig` and `.gitattributes` keep line endings consistent; `runs/`
  and build trees are ignored.
