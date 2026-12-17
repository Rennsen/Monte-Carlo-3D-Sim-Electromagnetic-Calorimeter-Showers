# Parallel Design

MiniCalo compares three execution strategies that share the same physics
kernel and the same particle initialisation:

1. **Sequential** (`sim_run_sequential`): reference engine, one event at a
   time with a local particle stack and the result map.
2. **Static event-level Pthreads** (`sim_run_static`): events are split into
   contiguous blocks, each persistent worker processes its block with a
   private map and stack, and the main thread reduces private maps after
   `pthread_join`.
3. **Dynamic particle-level Pthreads** (`sim_run_dynamic`, half 2): a shared
   task queue with a mutex, condition variable, and outstanding-task counter
   distributes individual particles; workers transport one segment per task
   and enqueue trackable children.

## Data ownership

| Data | Owner / access | Synchronisation |
|------|----------------|-----------------|
| `ctx->cfg`, `ctx->cfg.physics` | shared read-only | none needed |
| `ctx->geometry` (`detector_t` with `energy == NULL`) | shared read-only | none needed |
| `ctx->maps[k]` | worker `k` only during transport | none; reduced after join |
| `worker_t` / `sim_stats_t` | worker `k` only | none; read after join |
| particle RNG state | carried inside each `particle_t` task | none; tasks are moved/copied, not shared |
| `task_queue_t` | shared by all dynamic workers | one mutex + one condition variable |
| `res->map` | main thread only | written during initial reset and sequential mode; reduced after join in parallel modes |
| `res->worker_busy[]`, `res->worker_tracks[]` | worker `k` writes slot `k`; main reads after join | pthread_join establishes happens-before |
| result timing/mode fields | main thread | after join |

Voxel updates happen only in the worker's private map
`ctx->maps[k]` (`detector_deposit`), so no lock is taken on the scoring path.
The final deposition is the worker-order reduction

```
res.map = sum_{k=0}^{P-1} ctx->maps[k]
```

performed single-threaded after all workers have joined, which is race-free
and deterministic for a fixed worker count and seed (though the floating-point
addition order can differ from the sequential run's order).

## Determinism

- Every primary is seeded from `(global_seed, event_id)`.
- Every daughter is seeded from a derived path identifier built from
  `(parent_id, parent_interactions, slot)`.
- No particle reads or writes another particle's RNG; no shared RNG exists.
- Consequently the **set of particle histories**, and all integer counters
  (`tracks_generated`, `tracks_processed`, `interactions`, `brems_count`,
  `pair_count`, `deposits`, `escapes`, `below_threshold`, `deposit_errors`),
  are identical across sequential, static, and dynamic engines for the same
  seed and configuration.
- Floating-point map sums can differ in the last bits because the order of
  additions depends on worker assignment and scheduling. Static tests compare
  per-voxel energies with a tight tolerance and require exact counter
  equality; P=1 static is bitwise identical to sequential because it performs
  the same operations in the same order.
- Static P=1 matches sequential bitwise. Dynamic P=1 is not required to be
  bitwise identical to sequential because its BFS-style queue order differs
  from the sequential LIFO stack order; the histories and counters must still
  match and energies must agree within floating-point tolerance.

## Static event-level engine

For `N` primary events and `P` workers, worker `k` (`0 <= k < P`) receives
the contiguous block

```
[ floor(k*N/P), floor((k+1)*N/P) )
```

computed in 64-bit integer arithmetic. If `P > N`, some workers have empty
blocks and process zero tracks, which is allowed and tested.

Implementation sequence in `src/static_parallel.c`:

1. Validate arguments: non-null `ctx`/`res`, `threads >= 1`,
   `ctx->maps != NULL`, `res->map.energy != NULL`, worker arrays non-null,
   `threads <= ctx->n_maps`, `threads <= res->worker_capacity`, and matching
   result geometry.
2. Clear the result fields/maps (`res->map` and the first `threads` private
   maps), initialise per-worker arrays up to capacity to zero.
3. Allocate worker descriptors and `pthread_t` ids; for each worker call
   `worker_init` with the shared geometry, its private map `ctx->maps[k]`,
   the shared physics, and the global seed, and initialise its private
   particle stack.
4. Create all worker threads (`pthread_create`) while timing the creation
   loop. Each thread executes `static_worker_main`: it loops over its event
   range calling `sim_process_event(&worker, &stack, cfg, event_id)`, records
   `busy_time = timer_monotonic() - start`, and exits. A failure sets the
   worker's private `status`.
5. Join every created thread while timing the transport phase
   (`time_transport`). Worker creation (`time_worker_create`) is measured
   only around the creation loop.
6. Check every worker's status. On success, reset `res->map` and
   `res->stats`, then for `k = 0..threads-1` call
   `detector_reduce(&res->map, &ctx->maps[k])` and
   `sim_stats_add(&res->stats, &workers[k].worker.stats)`, copy busy times
   and track counts into the result arrays, and time this reduction phase
   (`time_reduction`).
7. Compute load imbalance from the configured worker busy times:
   `I = max(busy) / mean(busy)`, clamped to be at least 1, or 1.0 if the mean
   is zero. Call `sim_result_finalize`, set `mode = SIM_MODE_STATIC` and
   `n_workers = threads`, and record `time_total` from before the reset to
   after the reduction.
8. Free stacks, thread ids, and worker descriptors.

Rejected calls return -1 without launching threads. The static engine does
not use the task queue; each worker runs independently until its contiguous
event block is finished.

## Task queue protocol

`include/queue.h` / `src/queue.c` provides the concurrency primitive for the
dynamic engine:

- State: circular buffer of `particle_t` (`items`, `capacity`, `head`,
  `count`), `outstanding` (`uint64_t`), `waiters`, one `pthread_mutex_t`, one
  `pthread_cond_t`.
- `outstanding = queued tasks + tasks popped but not yet completed`.
- `task_queue_push_bulk(q, tasks, n)` (and `task_queue_push` for one task)
  appends tasks in FIFO order, increments `outstanding += n`, and signals up
  to `n` waiting workers. `n == 0` is a no-op.
- `task_queue_pop(q, &task)` locks the mutex and loops:
  - if `count > 0`, removes the oldest task, returns 1 (the task is now in
    flight; `outstanding` is unchanged);
  - else if `outstanding == 0`, returns 0 (shutdown);
  - else waits on the condition variable in a `while` loop (inside the
    mutex), incrementing/decrementing `waiters`.
- `task_queue_complete(q, children, n_children)` retires one in-flight task
  and appends its `n_children` children in a single mutex-protected step:
  `outstanding -= 1` then `outstanding += n_children`. It broadcasts when
  `outstanding` becomes zero, otherwise signals for each added child. It
  returns -1 on invalid input or zero outstanding; on buffer growth failure
  the task is still retired and no children are added (fatal for the run).
- The queue automatically grows its circular buffer (doubling, with overflow
  checks). Allocation failure during growth leaves the queue valid and the
  operation reports failure.

The critical invariant: **an empty buffer does not mean termination**.
Workers may only exit when `outstanding == 0`, which can only happen after
all queued and in-flight tasks have been completed. A worker waking from
`pthread_cond_wait` always rechecks both conditions under the mutex.

Why `outstanding` cannot be replaced by a queue-size check: between popping a
task and completing it, the buffer can be empty while that task is still
being transported and may still generate up to two children. If a worker
exited on empty buffer, those children would be lost or remaining workers
could deadlock.

## Dynamic particle-level engine (half 2)

The dynamic engine lives in `src/dynamic_parallel.c` and implements

```c
int sim_run_dynamic(sim_context_t *ctx, unsigned int threads, sim_result_t *res);
```

It reuses `task_queue_t` and `transport_segment` unchanged. The complete
implementation recipe, accounting rules, timing conventions, and test
requirements are in [`HANDOFF.md`](HANDOFF.md). In summary:

- Validate arguments exactly like the static engine, reset maps/result
  fields, initialise one private `worker_t` per thread with `ctx->maps[k]`.
- Create the `threads` primary particles with `particle_init_primary` and
  `sim_event_energy(cfg, ev)` and push them all into a `task_queue_t` before
  creating worker threads; count the primaries once in
  `tracks_generated`.
- Create `threads` POSIX threads running a loop: `task_queue_pop`; on 0 exit
  cleanly; otherwise call
  `transport_segment(&worker, &task, children, TRANSPORT_MAX_CHILDREN)` and
  call `task_queue_complete(&q, children, n_children)`; accumulate active
  transport time into the worker's `busy_time`.
- Join all threads, verify their status, reduce private maps and statistics
  in worker order, add the primary-count contribution, compute
  `worker_busy`/`worker_tracks` and load imbalance, finalise, and fill the
  `SIM_MODE_DYNAMIC` timing fields.
- `transport_segment` already updates `tracks_processed`, `interactions`,
  `brems_count`, `pair_count`, `deposits`, `escapes`, `below_threshold`,
  `deposit_errors`, and `tracks_generated` for *children*. The dynamic
  engine must not increment those counters again for children; it only adds
  the primary count for primaries it creates.

The dynamic engine must hold the queue mutex only inside the queue API; the
transport call runs with the mutex unlocked, which is the entire point of the
design.

## Timing and metrics

`sim_result_t` records monotonic wall-clock times from
`clock_gettime(CLOCK_MONOTONIC)` (`src/timer.c`):

- `time_worker_create`: time spent creating worker threads;
- `time_transport`: wall-clock transport phase (for static: from the end of
  thread creation through `pthread_join`; for sequential: the event loop);
- `time_reduction`: private-map and statistics reduction time;
- `time_total`: entire engine call, from reset through reduction
  (initialisation, allocation of maps, and I/O are outside the engine call
  and therefore excluded when a benchmark reuses its allocated context and
  result);
- `worker_busy[k]`: active work time of worker `k`. In static mode this is
  the worker function's elapsed time; in dynamic mode it should accumulate
  only time spent transporting tasks (not queue wait or startup/teardown);
- `worker_tracks[k]`: number of processed tracks for worker `k`;
- `load_imbalance`: `max_k T_busy(k) / mean_k T_busy(k)` (>= 1, 1 if the
  mean is zero).

Reported performance formulas:

```
S(P)      = T_seq / T_par(P)
eta(P)    = S(P) / P
throughput_events = N_prim / T_simulation
throughput_tasks  = K_processed / T_transport
I(P)      = max_i T_busy_i / ( (1/P) * sum_i T_busy_i )
```

`T_seq` and `T_par(P)` should be measured with the same configuration and
seed, using end-to-end simulation time (including reduction, excluding
context/result allocation and file I/O). Worker creation and reduction are
reported separately as well so their contribution can be discussed. Queue
overhead in the dynamic engine can be estimated as
`time_transport - mean(worker_busy)` (wall time in the transport phase not
covered by the average worker's active transport time, capturing idle waits,
contention on queue operations, and start/join skew); whatever definition
the benchmark uses must be stated explicitly in the performance report.

## Race-freedom and sanitizer validation

- Private maps and private worker statistics are never concurrently written
  by two threads.
- Shared read-only geometry/configuration is initialised before
  `pthread_create` and is not modified while workers run.
- The only shared mutable state in the dynamic engine is `task_queue_t`,
  whose mutex protects all fields; condition waits re-check predicates in a
  loop.
- Results are read by the main thread only after `pthread_join`, which
  synchronises with worker completion.
- The test suite is run under ThreadSanitizer on Linux with reduced ASLR
  entropy (`tsan` preset); the queue stress tests and static multi-worker
  tests are intentionally race-free under TSan. The dynamic engine must pass
  the same TSan gate before it is accepted.
