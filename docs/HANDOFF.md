# Half 2 Handoff Specification

This document is the contract for the second half of the MiniCalo project.
Half 1 (already merged on `main`) provides the deterministic RNG, detector,
physics, transport kernel, sequential engine, static event-level Pthreads
engine, task-queue primitive, CLI/I/O, tests, sanitizers, CI, and design
documentation. Half 2 implements the dynamic particle-level Pthreads engine,
the benchmark harness, analysis and 3D-visualization scripts, the measured
performance study, and the final report.

The repository is <https://github.com/Rennsen/Monte-Carlo-3D-Sim-Electromagnetic-Calorimeter-Showers>
(branch `main`). Work on your own clone/working copy, keep the public
interfaces below stable, and commit and push each feature only after it
builds and all tests pass.

## 0. Current state (end of half 1)

Verified locally and in Linux CI:

- **15/15 CTest suites pass** in Release and Debug on Windows (MSYS2 UCRT64,
  GCC 15.1) and in Release, Debug, ASan+UBSan+LSan, and TSan on Ubuntu 24.04
  (GCC 13.3; `-Werror` in sanitizer builds).
- Sequential and static modes work through the CLI; static mode is
  bitwise-identical to sequential at `P = 1` and counter-identical at any
  `P`, validated by unit/equivalence tests.
- The task queue is implemented, multi-thread tested, TSan-clean, and ready
  for the dynamic engine.
- `--mode dynamic` is parsed by the CLI but currently exits with code 2 and
  the message `mode 'dynamic' is not available in this build yet`
  (`src/main.c`).
- `sim_run_dynamic` is declared in `include/sim.h` but has no
  implementation yet; `src/dynamic_parallel.c` does not exist.
- `docs/report.md` is a half-1 draft with the experimental protocol and
  placeholder tables for performance results.
- `benchmark/` and `visualization/` do not exist yet.

Verify the starting point before changing anything:

```sh
cmake --preset release && cmake --build --preset release && ctest --preset release
cmake --preset debug   && cmake --build --preset debug   && ctest --preset debug
# Linux (or Docker container with build-essential cmake ninja-build):
cmake --preset asan && cmake --build --preset asan && ctest --preset asan
# TSan needs ASLR entropy reduced on recent kernels:
sudo sysctl -w vm.mmap_rnd_bits=28    # or: setarch "$(uname -m)" -R ctest --preset tsan
cmake --preset tsan && cmake --build --preset tsan && ctest --preset tsan
```

Expected baseline: `cli_smoke`, `cli_static_smoke`, `cli_help`, and `e2e_cli`
are CTest tests registered in `tests/CMakeLists.txt`; unit suites are
`rng`, `detector`, `particle`, `physics`, `transport`, `config`, `sequential`,
`static_parallel`, `queue`, `cli`, `io`.

## 1. Ground rules

- **Language/build:** C11, `_POSIX_C_SOURCE=200809L` (already globally
  defined in CMakeLists), POSIX threads, warning-clean under `-Wall -Wextra
  -Wpedantic -Wshadow -Wstrict-prototypes`; sanitizer presets use `-Werror`.
  Everything must compile and pass on Windows MSYS2 (local) and Linux
  (CI/sanitizers).
- **Stable interfaces:** do not rename or change the semantics of existing
  public structs/functions/macros (`particle_t`, `worker_t`, `sim_stats_t`,
  `sim_result_t`, `sim_context_t`, `task_queue_t`, `sim_run_*`, CLI flags,
  JSON keys, CSV columns). Add fields/functions/scripts only additively; if a
  core bug is found, fix it in a separate focused commit with a regression
  test.
- **One transport kernel:** dynamic mode must call
  `transport_segment(...)` unchanged. Do not duplicate physics or RNG logic.
- **Data ownership:** one private map `ctx->maps[k]` and one private
  `worker_t` per worker; shared state only inside `task_queue_t`; reduce maps
  and statistics on the main thread after `pthread_join`.
- **Tests first-class:** every feature gets tests (unit/equivalence/end-to-end
  as appropriate), must pass Release + Debug + ASan/UBSan + TSan, and CI must
  be green before proceeding. Do not commit `build/`, `runs/`,
  `report_text.txt`, or generated temporary files (they are git-ignored).
- **Commit/push discipline:** one feature per commit, each built and tested
  before committing, then `git push origin main`.

### Useful interfaces (read the headers for full docs)

```c
/* include/queue.h */
int task_queue_init(task_queue_t *q, size_t initial_capacity);
void task_queue_destroy(task_queue_t *q);
int task_queue_push_bulk(task_queue_t *q, const particle_t *tasks, size_t n);
int task_queue_push(task_queue_t *q, const particle_t *task);
int task_queue_pop(task_queue_t *q, particle_t *out);      /* 1 task, 0 done, -1 error */
int task_queue_complete(task_queue_t *q, const particle_t *children,
                        size_t n_children);                 /* outstanding += n-1 */
uint64_t task_queue_outstanding(task_queue_t *q);
size_t task_queue_size(task_queue_t *q);

/* include/particle.h */
int particle_init_primary(particle_t *p, particle_type_t type,
                          double x, double y, double z,
                          double ux, double uy, double uz,
                          double energy, uint64_t event_id,
                          uint64_t global_seed);

/* include/transport.h */
int worker_init(worker_t *w, const detector_t *geometry, detector_t *map,
                const physics_config_t *physics, uint64_t global_seed);
size_t transport_segment(worker_t *w, particle_t *p, particle_t *children,
                         size_t max_children);   /* returns 0..2 children */

/* include/sim.h */
int sim_run_dynamic(sim_context_t *ctx, unsigned int threads, sim_result_t *res);
double sim_event_energy(const sim_config_t *cfg, uint64_t event_id);
void sim_result_finalize(const sim_context_t *ctx, sim_result_t *res,
                         const sim_stats_t *stats);
int detector_reduce(detector_t *dst, const detector_t *src);
void sim_stats_add(sim_stats_t *dst, const sim_stats_t *src);
double timer_monotonic(void);
```

Counting contract already implemented by `transport_segment` (do not
duplicate it): it increments `tracks_processed` on entry, increments
`tracks_generated` once for every child it returns, and updates
`interactions`, `brems_count`, `pair_count`, `deposits`, `escapes`,
`below_threshold`, `deposit_errors`, `deposited_energy`, `escaped_energy`,
and `rest_mass_energy`. The only track-generation increment *not* done by
`transport_segment` is for the **primaries** themselves.

---

## 2. Task 1 — Dynamic particle-level Pthreads engine

**Deliverables:** `src/dynamic_parallel.c`, `tests/test_dynamic_parallel.c`,
wiring in `CMakeLists.txt` (add `src/dynamic_parallel.c` to
`minicalo_core`), `tests/CMakeLists.txt` (register `test_dynamic_parallel`),
`src/main.c` dispatch, `tests/e2e_cli.cmake` dynamic checks, README status.

### 2.1 Function contract

`int sim_run_dynamic(sim_context_t *ctx, unsigned int threads, sim_result_t *res)`:

- Validate exactly like `sim_run_static` (`src/static_parallel.c`): non-null
  `ctx`, `res`; `threads >= 1`; `ctx->maps != NULL`; `res->map.energy != NULL`;
  `res->worker_busy != NULL` and `res->worker_tracks != NULL`;
  `threads <= ctx->n_maps`; `threads <= res->worker_capacity`;
  `detector_same_geometry(&res->map, &ctx->geometry)`. Any violation returns
  `-1` without launching threads and without corrupting caller memory.
- On success sets `res->mode = SIM_MODE_DYNAMIC`,
  `res->n_workers = threads`, fills all common result fields via
  `sim_result_finalize`, and returns `0`.
- Must not modify `res->worker_capacity`; engines must support
  `threads < worker_capacity` (benchmark reuses result at max thread count).
- Must leave no leaks on success or failure (ASan/LeakSanitizer clean).

### 2.2 Algorithm

1. **Start timer and reset state.**
   `t_start = timer_monotonic();`
   Clear result scalar fields/arrays the same way `sim_run_static` does
   (reset `res->map`, zero `res->worker_busy[0..worker_capacity)`,
   `res->worker_tracks[0..worker_capacity)`, `res->stats`, etc.), and reset
   `ctx->maps[0..threads-1]` with `detector_reset`.
2. **Allocate per-worker descriptors** (`dyn_worker_t` with `const
   sim_context_t *ctx`, `size_t index`, `task_queue_t *queue`, `worker_t
   worker`, `double busy_time`, `int status`) and `pthread_t ids[threads]`.
   For `k = 0..threads-1` call
   `worker_init(&workers[k].worker, &ctx->geometry, &ctx->maps[k],
   &ctx->cfg.physics, ctx->cfg.seed)`. Note `worker_t` keeps pointers into
   `ctx`; `ctx` outlives the engine call.
3. **Initialise the queue and seed primaries.**
   `task_queue_init(&q, 256)` (or an equivalent initial capacity; the queue
   grows automatically). Allocate space for `n_primaries` primary particles
   if convenient; for `ev = 0 .. n_primaries-1` call:

   ```c
   particle_init_primary(&primaries[ev], cfg->primary_type,
                         cfg->x0, cfg->y0, cfg->z0,
                         cfg->ux0, cfg->uy0, cfg->uz0,
                         sim_event_energy(cfg, (uint64_t)ev),
                         (uint64_t)ev, cfg->seed);
   ```

   (This reproduces sequential/static primaries exactly.) Push all primaries
   with `task_queue_push_bulk(&q, primaries, n_primaries)`. Keep a local
   `sim_stats_t primary_stats` zero-initialised with
   `primary_stats.tracks_generated = (uint64_t)n_primaries`; this is the
   primary contribution to the reduced statistics. Clean up on any failure
   before threads exist.
4. **Create worker threads and time creation.**
   `t_create_start = timer_monotonic();` loop `k = 0..threads-1` calling
   `pthread_create(&ids[k], NULL, dynamic_worker_main, &workers[k])`,
   incrementing `created` on success; stop on first failure.
   `res->time_worker_create = timer_monotonic() - t_create_start;`
   If creation fails after some workers started: do **not** leave them
   running — join all `created` workers (they will drain the already-primed
   queue to completion since all future tasks come from those tasks), destroy
   the queue, free everything, return `-1`. If zero threads were created,
   destroy the queue directly and return `-1`.
5. **Worker loop** (runs with the queue mutex *not* held during transport):

   ```c
   static void *dynamic_worker_main(void *opaque)
   {
       dyn_worker_t *w = (dyn_worker_t *)opaque;
       for (;;) {
           particle_t task;
           particle_t children[TRANSPORT_MAX_CHILDREN];
           size_t n_children;
           int rc = task_queue_pop(w->queue, &task);
           if (rc < 0) { w->status = -1; break; }
           if (rc == 0) break;               /* outstanding == 0: terminate */
           {
               double t0 = timer_monotonic();
               n_children = transport_segment(&w->worker, &task, children,
                                              TRANSPORT_MAX_CHILDREN);
               w->busy_time += timer_monotonic() - t0;
           }
           if (task_queue_complete(w->queue, children, n_children) != 0) {
               w->status = -1;
               break;
           }
       }
       return NULL;
   }
   ```

   Set `w->queue = &q` and `w->status = 0` before creating threads. Each
   worker owns its own stats (in `w->worker.stats`) and its own private map
   (`ctx->maps[k]`); nothing else is written concurrently.
6. **Join and timing.** `t_transport_start = timer_monotonic();` join all
   `created` threads; `res->time_transport = timer_monotonic() -
   t_transport_start;` (mirrors the static engine: worker creation is timed
   separately, and `time_total` is the authoritative end-to-end value).
   If any worker has `status != 0`, destroy queue/free and return `-1`.
7. **Reduction (timed).** `t_reduce_start = timer_monotonic();`
   `detector_reset(&res->map); sim_stats_init(&res->stats);`
   `sim_stats_add(&res->stats, &primary_stats);`
   Loop `k = 0..threads-1` in worker order:
   - `detector_reduce(&res->map, &ctx->maps[k])`
   - `sim_stats_add(&res->stats, &workers[k].worker.stats)`
   - `res->worker_busy[k] = workers[k].busy_time;`
   - `res->worker_tracks[k] = workers[k].worker.stats.tracks_processed;`
   - track `max_busy` and `sum_busy`.
   Compute load imbalance identically to static:
   `mean = sum_busy / threads`; if `mean > 0` then
   `res->load_imbalance = max(max_busy / mean, 1.0)` else `1.0`.
   `res->time_reduction = timer_monotonic() - t_reduce_start;`
   Call `sim_result_finalize(ctx, res, &res->stats);` then set
   `res->mode = SIM_MODE_DYNAMIC; res->n_workers = threads;` and
   `res->time_total = timer_monotonic() - t_start;`.
8. **Cleanup.** `task_queue_destroy(&q)` only after all workers joined; free
   primaries, worker array, thread id array. `task_queue_destroy` and
   `sim_result_free`/`sim_context_free` are tested to be safe as documented.

### 2.3 Accounting checklist (why this matches sequential)

- Primary particle construction uses the same function and arguments as
  `sim_process_event`; therefore primary ids, RNG streams, and energies are
  identical.
- `transport_segment` already counts children in `tracks_generated` and
  updates all interaction/deposit/escape counters. Do **not** add children
  to `tracks_generated` again. Adding `primary_stats.tracks_generated =
  n_primaries` once yields total `tracks_generated == total
  tracks_processed` just like sequential/static.
- Every trackable child returned by `transport_segment` must be passed to
  `task_queue_complete` (all 0..2 of them); passing fewer would drop energy
  and fail conservation/counter tests.
- `task_queue_complete` changes `outstanding` by `-1 + n_children` under the
  mutex. Never call `task_queue_push` for children separately, and never
  modify `outstanding` yourself.
- Histories and integer counters are order-independent; `tracks_processed`,
  `interactions`, `brems_count`, `pair_count`, `deposits`, `escapes`,
  `below_threshold`, `deposit_errors`, and `tracks_generated` must equal
  sequential **exactly** for the same seed/configuration.
- Energies and per-voxel map values agree within floating-point summation
  tolerance (worker assignment and completion order vary); conservation
  relative error must be below `1e-10`, and `deposit_errors` must be 0 in
  tests.
- Dynamic `P=1` is queue FIFO/BFS order and is **not** required to be
  bitwise identical to sequential's LIFO order; integer counters must still
  match exactly and maps/energies must match within tolerance.

### 2.4 CLI dispatch (`src/main.c`)

Delete the early `if (opts.mode == SIM_MODE_DYNAMIC) { ... return 2; }` block
and add a dynamic branch in the engine dispatch:

```c
if (opts.mode == SIM_MODE_SEQUENTIAL) {
    ...
} else if (opts.mode == SIM_MODE_STATIC) {
    ...
} else { /* SIM_MODE_DYNAMIC */
    if (sim_run_dynamic(&ctx, opts.threads, &res) != 0) {
        fprintf(stderr, "minicalo: dynamic parallel simulation failed\n");
        exit_code = 1;
        goto done;
    }
}
```

`main.c` already computes `n_maps = (mode == sequential) ? 1 : threads` and
allocates `ctx`/`res` with `n_maps`, so dynamic gets one private map per
thread automatically. Keep output formatting and exit codes unchanged.

### 2.5 Tests (`tests/test_dynamic_parallel.c` + CTest)

Model the structure on `tests/test_static_parallel.c` (`base_config`,
`verify_static_result`, invalid-argument tests). Add at least:

1. **Sequential equivalence, electron homogeneous**, `threads = 4` and
   `threads = 3` (e.g. 25 primaries, 2 GeV, 16×16×32): exact equality of all
   integer statistic counters and `deposit_errors == 0`; energies within
   `1e-12` relative/absolute tolerance; per-voxel map tolerance
   `1e-12 * (1 + |a| + |b|)`; conservation relative error `< 1e-10`;
   `mode == SIM_MODE_DYNAMIC`, `n_workers == threads`; `worker_capacity >=
   threads`; `time_* >= 0` and `time_total` at least creation/transport/
   reduction; sum of `worker_tracks[0..threads)` equals
   `stats.tracks_processed`; `load_imbalance >= 1` and equals
   `max_busy/mean_busy` (or 1 when mean is zero).
2. **Photon primary + heterogeneous workload**, e.g. `primary_type =
   PARTICLE_PHOTON`, `heterogeneous = 1`, `energy_min = 0.5`,
   `energy_max = 4.0`, `threads = 3`: same equivalence checks, verifying
   log-uniform event energies and pair production paths through the dynamic
   scheduler.
3. **Context and result reuse**: context with 4 maps / result with capacity 4;
   run dynamic with 2 threads, verify; run with 4 threads, verify; run with
   2 threads again, verify counts exact (maps need only tolerance across
   runs because scheduling can change addition order).
4. **More threads than events**: `N = 2`, `threads = 5`; verify equivalence
   and termination; sum of worker tracks matches; do not assert which worker
   got work (any distribution is valid in dynamic mode).
5. **Low-energy / below-threshold primary** (optional but useful): a primary
   whose energy is below threshold deposits locally in the dynamic loop and
   conservation still holds.
6. **Invalid arguments**: mirror the static invalid-argument cases — NULL
   ctx/res, threads 0, threads > `ctx->n_maps`, threads > `worker_capacity`,
   missing `ctx->maps`, mismatched result geometry, zeroed result; after
   rejected calls a valid run still succeeds.
7. **Stress/termination under TSan**: e.g. 200 events with `threads = 8`
   against a small grid, or 1000 events with `threads = 16`, checking exact
   counters vs sequential and no hang/leak. Keep runtime modest for CI.
8. **CLI tests**: add `cli_dynamic_smoke` in `tests/CMakeLists.txt`, e.g.
   `minicalo --mode dynamic --threads 4 --events 8 --grid 8,8,16 --voxel 0.5
   --energy 1.5 --seed 2024 --out ...` with
   `PASS_REGULAR_EXPRESSION "mode: dynamic"`. Extend `tests/e2e_cli.cmake`
   with a dynamic run (`--mode dynamic --threads 4` and the same COMMON
   args), checking `"mode": "dynamic"`, `"threads": 4`,
   `"deposit_errors": 0`, four `worker_tracks` entries, and `--no-voxels`
   behavior. You can also compare the sequential and dynamic
   `tracks_processed` numbers by regex if desired, but exact counter
   equivalence is already asserted in the C test.

Acceptance for Task 1: all new and existing tests pass in Release and Debug
locally and ASan/UBSan + TSan on Linux; `minicalo --mode dynamic --threads P ...`
prints a dynamic summary and writes `summary.json` with `"mode": "dynamic"`
and `"threads": P`.

---

## 3. Task 2 — Benchmark harness

**Deliverables:** `benchmark/benchmark.c` (plus any helper headers),
`benchmark/results.csv`, `benchmark/worker_busy.csv`, CMake target wiring,
and README benchmark instructions.

### 3.1 Build wiring

Add a separate executable linking `minicalo_core` (do not mix its `main`
with `src/main.c`):

```cmake
add_executable(minicalo_benchmark benchmark/benchmark.c)
target_link_libraries(minicalo_benchmark PRIVATE minicalo_core)
```

Optionally place benchmark source in `benchmark/` and register no CTest by
default; you may add a small `--quick` smoke test if runtime stays tiny.
Compile warning-clean so ASan/TSan CI builds succeed (the target builds by
default in every preset; do not require modern-only extensions beyond C11 +
POSIX.1-2008).

### 3.2 Measurement protocol

- Use `timer_monotonic()` (`clock_gettime(CLOCK_MONOTONIC)`) from
  `timer.h`; engines already report `time_total`, `time_transport`,
  `time_worker_create`, `time_reduction`, `worker_busy[]`, `worker_tracks[]`,
  `load_imbalance`, `stats.tracks_processed`, energies, and conservation
  error in `sim_result_t`.
- **Exclude allocation/IO from timing:** for each configuration
  `(workload, events, energy range, grid, seed)`, initialise `sim_context_t`
  with `n_maps = max_threads` (16) and `sim_result_t` with
  `n_workers = max_threads` **once**, outside all timed calls; reuse them
  for every repetition and thread count. Do not write files inside timed
  regions; buffer or write CSV after each run outside engine timing.
- **Warm-up + repetitions:** run each `(config, mode, threads)` once as
  warm-up and discard its timing; then run `reps` measured repetitions
  (default at least 3; allow `--reps`/`--warmup` flags). Record only
  measured repetitions in CSV (not warm-up); include `repetition` 0..reps-1.
- **Modes:** `sequential` (threads=1, `sim_run_sequential`), `static`
  (`sim_run_static`), `dynamic` (`sim_run_dynamic`). Use the same seed for
  all modes of a configuration.
- **Correctness guard:** for each configuration, keep the sequential run's
  `stats.tracks_processed` and require every static/dynamic run to have
  identical `tracks_processed`, `deposit_errors == 0`, and
  `conservation_relative_error <= 1e-9`; fail loudly (non-zero exit) or print
  a clear error if violated. Because dynamic scheduling is nondeterministic
  in float addition order, do not require bitwise map equality.
- **Derived per-run fields:** compute
  `worker_busy_mean_s = sum(busy[0..threads))/threads`,
  `worker_busy_max_s = max(...)`, `worker_busy_min_s = min(...)`;
  `queue_overhead_s` is `0` for sequential/static and
  `max(0, time_transport_s - worker_busy_mean_s)` for dynamic (document this
  proxy in README/report). Record `load_imbalance` from the engine.

### 3.3 Matrix

The project brief specifies: events 1,000 / 5,000 / 10,000; energies 1 / 10
/ 50 GeV; grids 32×32×64 and 64×64×128 (0.5 cm voxels); threads
2 / 4 / 6 / 8 / 16; homogeneous and heterogeneous workloads. A full
Cartesian product across all dimensions × modes × repetitions is
unnecessarily large. Run and record a documented, representative matrix
covering every parameter and the report's tables, at minimum:

1. **Thread scaling (homogeneous):** 1,000 events, 10 GeV, 32×32×64,
   sequential + static + dynamic at `P = 2, 4, 8, 16` (include `P = 6` too if
   time allows).
2. **Event scaling:** 5,000 and 10,000 events, 10 GeV, 32×32×64, sequential
   + static + dynamic at `P = 4` and `P = 8` (at least `P = 8` for 10,000;
   table rows in the brief use 1,000/{2,4,8,16}, 5,000/{4,8},
   10,000/{8}).
3. **Energy scaling:** 1 GeV and 50 GeV, 1,000 events, 32×32×64, `P = 8`
   static + dynamic and a sequential reference for each energy (add `P = 4`
   if useful).
4. **Grid scaling:** 64×64×128, 1,000 events, 10 GeV, sequential + static +
   dynamic at `P = 4` and `P = 8` (watch memory ≈64 MiB for 16 private maps
   plus the reduced map).
5. **Heterogeneous workload:** 1,000 events with `EnergyMin = 1`,
   `EnergyMax = 50`, `--heterogeneous` equivalent (`heterogeneous = 1`),
   32×32×64, sequential + static + dynamic at `P = 2, 4, 8, 16`, same seed.

A pilot run is required to confirm practical runtime for the largest
configuration (10,000 events × 50 GeV × 64×64×128 if attempted); it is fine
to reduce repetitions for very expensive configurations as long as the report
states the protocol truthfully. Record the exact command, seed(s), and
hardware/OS/compiler in README/report. The checked-in `results.csv` should
come from a clean Release build (`build/release/minicalo_benchmark`).

### 3.4 CSV schemas

`benchmark/results.csv` — one row per measured repetition:

```
run_id,workload,events,energy_min_gev,energy_max_gev,grid,threads,mode,seed,repetition,time_total_s,time_transport_s,time_worker_create_s,time_reduction_s,tracks_processed,initial_energy_gev,deposited_energy_gev,escaped_energy_gev,rest_mass_energy_gev,conservation_relative_error,deposit_errors,load_imbalance,worker_busy_mean_s,worker_busy_max_s,worker_busy_min_s,queue_overhead_s
```

- `workload`: `homogeneous` or `heterogeneous`;
- `grid`: e.g. `32x32x64` or `64x64x128`;
- `mode`: `sequential`, `static`, or `dynamic`;
- `run_id`: unique integer/string per measured run (use it to join with
  `worker_busy.csv`);
- numbers printed with sufficient precision (`%.12g` or more; timings in
  seconds).

`benchmark/worker_busy.csv` — per-worker metrics for every measured run (or
at least the runs used in the workload plot):

```
run_id,workload,events,energy_min_gev,energy_max_gev,grid,threads,mode,worker,busy_s,tracks
```

`run_id` in both files identifies the same measured run; worker indices are
`0..threads-1`.

### 3.5 Benchmark CLI (suggested)

Provide `--out PATH` (default `benchmark/results.csv`), `--worker-busy-out
PATH` (default sibling `worker_busy.csv`), `--reps N` (default 3),
`--warmup N` (default 1), `--seed S` (default 12345), a way to run a quick
smoke (`--quick` or explicit filters) and a default "full matrix" mode that
reproduces the submitted `results.csv`. Print progress per configuration to
stdout/stderr (not inside engine timing) and a final summary. Exit non-zero
on simulation/allocation/verification failures.

---

## 4. Task 3 — Analysis script (`benchmark/analyze.py`)

**Deliverables:** `benchmark/analyze.py`, generated `benchmark/summary.md`,
and plots in `benchmark/plots/` (PNG).

Requirements:

- Python 3, standard library only for reading `results.csv` (`csv`,
  `statistics`, `argparse`, `pathlib`, etc.); `matplotlib` is needed only
  when plotting (handle `ImportError` with a clear message, or require it
  and document `pip install matplotlib`). Use a non-interactive backend
  (`matplotlib.use("Agg")`) for headless environments.
- CLI: `python benchmark/analyze.py [--results benchmark/results.csv]
  [--worker-busy benchmark/worker_busy.csv] [--out benchmark/summary.md]
  [--plots-dir benchmark/plots] [--no-plots]`.
- Validate required columns; report missing/corrupt data clearly.
- Group measured repetitions and compute **median** and a **variability**
  measure (e.g. min/max or interquartile range; state which in
  `summary.md`). Never mix warm-up rows (there should be none in CSV).
- Compute speedup and efficiency against the sequential median for the
  matching configuration `(workload, events, energy_min_gev, energy_max_gev,
  grid, seed)`:
  `S(P) = T_seq / T_par(P)`, `eta(P) = S(P) / P`, using **end-to-end**
  `time_total_s` as the primary metric (also optionally report
  transport-only speedup). Throughput: `events / time_total` (primary-event
  throughput) and `tracks_processed / time_transport` (task throughput).
- Report load imbalance and the dynamic queue/low-overhead proxy.
- Emit Markdown tables in `summary.md` at least for:
  1. execution times (median + variability) for sequential/static/dynamic by
     events and threads;
  2. static vs dynamic speedup and efficiency;
  3. event, energy, grid, and workload scaling slices present in the CSV;
  4. load imbalance and queue overhead / worker busy means.
- Generate plots (PNG) in `--plots-dir`, e.g.:
  `time_vs_threads.png`, `speedup_vs_threads.png`,
  `efficiency_vs_threads.png`, `static_vs_dynamic.png`,
  `worker_workload.png` (per-worker busy times/tracks from
  `worker_busy.csv`). Plot with labeled axes, units, legends, titles, and
  ideal-speedup reference where appropriate. If multiple configurations are
  present, select/aggregate the main baseline clearly (e.g. 1,000 events,
  10 GeV, 32×32×64, homogeneous) and mention the selection in
  `summary.md`.
- Verify the script runs from the repository root on the committed CSV and
  reproduces `summary.md` and plots.

---

## 5. Task 4 — 3D shower viewer (`visualization/shower_viewer.py`)

**Deliverables:** `visualization/shower_viewer.py`, a rendered example
figure (e.g. `docs/figures/shower_3d.png`) and usage notes in README/report.

Requirements:

- Python 3 + matplotlib (numpy is a matplotlib dependency; handle missing
  matplotlib with a clear stderr message and non-zero exit).
- Input: path to `voxels.csv`, or a run directory containing `voxels.csv`
  (and optionally `summary.json`). Read columns
  `i,j,k,x_cm,y_cm,z_cm,edep_gev` (match the writer in `src/io.c`); skip
  zero-energy rows; handle malformed CSV/empty data with a helpful error.
- Render a 3D visualization (matplotlib `Axes3D` scatter, or voxels if
  practical) of energy deposition with:
  - axes labeled `x [cm]`, `y [cm]`, `z [cm]` with sensible limits from the
    voxel coordinates (or detector dimensions from `summary.json` when a
    directory/adjacent summary is given);
  - color mapped to `edep_gev` (logarithmic or power norm optional/flag;
    colorbar labeled with energy in GeV);
  - informative title (events/energy/mode from `summary.json` when
    available, otherwise filename);
  - non-interactive save to `--out` PNG (default e.g. `shower_3d.png`) with
    `--elev`/`--azim` view angles, `--min-energy` threshold, and optional
    `--log` flag; print the written path.
- Must work headlessly (`Agg` backend) and on a sample run generated by:
  ```sh
  ./build/release/minicalo --events 50 --energy 2 --grid 16,16,32 --voxel 0.5 \
      --ecut 0.005 --photon-threshold 0.01 --seed 2024 --out runs/sample_view
  python visualization/shower_viewer.py runs/sample_view --out docs/figures/shower_3d.png
  ```
- Include the rendered PNG in `docs/report.md` and note the exact command in
  the README.

---

## 6. Task 5 — Final report, validation, and README

**Deliverables:** updated `docs/report.md`, `docs/validation.md`,
`README.md`, and optional small updates to `docs/architecture.md` /
`docs/parallel_design.md` if implementation details differ.

1. **`docs/report.md`:**
   - Fill Section 6 tables (time, speedup, efficiency, imbalance/queue
     overhead, scaling, workload comparison) with actual medians and
     variability from `benchmark/summary.md`; embed/link the plots and 3D
     figure (e.g. `![Speedup vs threads](benchmark/plots/speedup_vs_threads.png)`
     or copy to `docs/figures/`).
   - Fill Section 7 discussion with interpretation grounded in the measured
     data: irregular shower sizes and block imbalance; queue contention and
     synchronisation overhead; worker creation/reduction costs; memory
     bandwidth and map footprint on 64×64×128; regimes where static beats
     dynamic and vice versa; event-count dependence; homogeneous vs
     heterogeneous workloads; reproducibility/float summation caveat;
     limitations and extensions.
   - Update the Abstract, Section 9 Conclusion, remove draft placeholders
     and `[Draft — half 2 to complete]` once done; record hardware, OS,
     compiler, seed(s), repetitions, and exact benchmark command; add the
     3D map figure and required plots; ensure reference citations match the
     lab brief.
2. **`docs/validation.md`:** add dynamic tests to the inventory table,
   add the dynamic verification of checklist items (v)–(vii) (exact counter
   equivalence, termination/stress, TSan), update test counts/results, and
   keep sanitizer/CI instructions accurate.
3. **`README.md`:** check off dynamic engine, benchmark harness, analysis,
   viewer, and report; show runnable examples for dynamic mode, benchmark,
   `analyze.py`, and `shower_viewer.py`; update the module/repository layout
   to reflect actual files; keep the team-split and handoff links accurate
   (or simplify the status once both halves are complete).
4. Keep `docs/validation.md` and CI green after all changes; no generated
   large artifacts beyond required CSVs/PNGs/summary. `benchmark/results.csv`,
   `benchmark/worker_busy.csv`, `benchmark/summary.md`, plots, and report
   figures should be committed with the feature that creates them.

---

## 7. Suggested commit sequence

Commit and push after each line only when its builds/tests pass:

1. `feat(dynamic): particle-level Pthreads engine with shared task queue`
   (`src/dynamic_parallel.c`, `tests/test_dynamic_parallel.c`, CMake wiring,
   `main.c` dispatch, e2e/smoke updates, README status).
2. `feat(benchmark): timing harness for sequential, static and dynamic modes`
   (`benchmark/benchmark.c`, CMake target, README usage, initial
   `benchmark/results.csv` + `benchmark/worker_busy.csv` if ready).
3. `feat(benchmark): analysis tables and performance plots` (`benchmark/analyze.py`,
   generated `benchmark/summary.md`, `benchmark/plots/`).
4. `feat(viz): 3D shower viewer from voxel CSV` (`visualization/shower_viewer.py`,
   `docs/figures/shower_3d.png`, README usage).
5. `docs(report): benchmark results, discussion and final report`
   (`docs/report.md`, `docs/validation.md`, README final checkboxes).
6. Any follow-up fixes as focused commits with regression tests.

(Labels are suggestions; keep each commit self-contained and green.)

## 8. Acceptance checklist (definition of done for half 2)

- [ ] `src/dynamic_parallel.c` implements `sim_run_dynamic` using
      `task_queue_t` and `transport_segment`; no queue mutex held during
      transport; primary accounting and worker-order reduction match the
      specification above.
- [ ] `minicalo --mode dynamic --threads P ...` works end to end, writes
      `summary.json` with `"mode": "dynamic"` and correct per-worker arrays,
      and exits cleanly; `--threads 1` and `--threads > events` work.
- [ ] Dynamic tests verify exact integer counter equality with sequential
      for homogeneous electron beams and heterogeneous photon beams, energy/
      map tolerance, conservation `< 1e-10`, invalid-argument safety,
      context/result reuse at reduced thread counts, and a multi-worker
      stress run.
- [ ] All tests pass in Release and Debug on Windows; all tests pass in
      ASan/UBSan and TSan on Linux (CI green), with no leaks in tests or
      engines and no data races under TSan.
- [ ] `benchmark/benchmark.c` builds under every CMake preset, reuses
      allocated context/result, times with `CLOCK_MONOTONIC`, performs
      warm-up + repeated measurements, verifies counter equality/
      conservation, and writes `benchmark/results.csv` and
      `benchmark/worker_busy.csv` with the schemas above.
- [ ] Committed benchmark data covers the required parameter matrix slices
      (events, energies, grids, threads, homogeneous + heterogeneous),
      sequential baseline included, exact command and environment recorded.
- [ ] `benchmark/analyze.py` regenerates tables (median/variability,
      speedup, efficiency, imbalance, queue overhead, scaling) and plots from
      the CSVs using Python 3; output reproducible on a clean checkout.
- [ ] `visualization/shower_viewer.py` reads `voxels.csv` (file or directory)
      and writes a labeled 3D energy-deposition PNG headlessly; example
      figure committed/included in the report.
- [ ] `docs/report.md` has complete tables, embedded/linked plots and 3D
      map, grounded discussion, hardware/method/reproducibility details, and
      no remaining draft placeholders; `docs/validation.md` and `README.md`
      are up to date; README examples all run.
- [ ] No untracked/generated junk committed; final CI is green on `main`.

## 9. Pitfalls and troubleshooting

- **Linux portability:** MSYS2 is more permissive than glibc with
  `_POSIX_C_SOURCE=200809L` (half 1 hit `S_IFDIR`; use POSIX macros such as
  `S_ISDIR`). Always run the Linux `asan`/`tsan` presets (or an Ubuntu Docker
  container) before pushing.
- **TSan ASLR:** GCC TSan aborts with `unexpected memory mapping` on newer
  kernels unless ASLR entropy is reduced (`sudo sysctl -w vm.mmap_rnd_bits=28`
  on CI/host, or `setarch "$(uname -m)" -R ctest --preset tsan`; in an
  unprivileged Docker container run with `--security-opt seccomp=unconfined`
  so `setarch -R` is permitted). This is environmental, not a code race.
- **Queue usage:** create the queue, prime it with primaries (which sets
  `outstanding = N`), then create workers. If `pthread_create` fails after
  some workers started, join the created workers — they will drain the
  primed queue; only then destroy the queue. Never access `task_queue_t`
  fields directly or hold its mutex during `transport_segment`.
- **Double counting:** do not increment `tracks_generated` for children
  returned by `transport_segment`; add only the primary count once.
- **Queue completion failure:** `task_queue_complete` retires the task even
  if buffer growth fails, so on a `-1` from it set failure status and stop;
  do not retry the same task.
- **Result reuse:** engines must reset their own maps (`res->map`,
  `ctx->maps[0..threads-1]`) and zero worker array entries; support
  `threads < worker_capacity`; do not assume `res->n_workers == capacity`.
- **Timing:** keep allocation/IO out of timed engine calls; `time_total` is
  the end-to-end metric used for speedup. Worker creation and reduction are
  reported separately. Dynamic worker busy time should accumulate only
  around `transport_segment`, not around blocking `task_queue_pop`.
- **Tests and ASan:** free every result/context/queue/stats allocation on
  all paths, including error paths and tests; join every thread before
  destroying its queue/worker data; tests with deliberate failures still
  need all earlier allocations freed.
- **Float reproducibility:** never assert bitwise map equality for parallel
  dynamic runs (P > 1) or across different worker counts; assert exact
  integer counters and tolerance-based energies/maps. Only static P=1 is
  bitwise sequential. `e2e_cli.cmake` currently compares static P=1 vs
  sequential voxel files byte-for-byte; keep that intact.
- **Runtime of full sweeps:** pilot the largest configuration first. If the
  full Cartesian matrix is too slow, reduce to the documented representative
  slices in Section 3.3 and state the exact selection/repetitions in the
  report; do not silently drop the sequential baseline or low/high energy
  and grid cases.
- **Python plotting in headless environments:** set `matplotlib.use("Agg")`
  before importing `pyplot`; never call `plt.show()`; close figures and print
  the saved path. Document `pip install matplotlib` in README.
