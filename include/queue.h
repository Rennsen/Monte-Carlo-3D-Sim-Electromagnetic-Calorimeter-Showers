#ifndef MINICALO_QUEUE_H
#define MINICALO_QUEUE_H

/*
 * Thread-safe particle-task queue for the dynamic particle-level engine.
 *
 * The queue owns a growable circular buffer of particle_t tasks, one mutex,
 * one condition variable, and an `outstanding` counter:
 *
 *     outstanding = queued tasks + tasks popped but not yet completed.
 *
 * Protocol for each worker:
 *   1. task_queue_pop() blocks while the buffer is empty but outstanding > 0
 *      (tasks are still being processed by other workers); it returns 1 with
 *      a task, or 0 when outstanding == 0 and all work is finished.
 *   2. After transporting one particle segment, the worker calls
 *      task_queue_complete() with the 0..N new trackable children.  This
 *      atomically retires the popped task and enqueues its children, i.e.
 *      outstanding changes by (-1 + n_children), then wakes waiters.
 *
 * An empty buffer alone never terminates workers while tasks are in flight;
 * termination is broadcast only when outstanding reaches zero.  Loading a
 * task does not change outstanding; only complete() decrements it.
 *
 * The queue copies particle_t values.  Particles carry their own RNG state
 * and deterministic path identifier, so queue order between workers does not
 * change any particle's history.
 *
 * All functions are safe for concurrent use by multiple threads except
 * task_queue_init() and task_queue_destroy(), which must be called from one
 * thread when no other thread uses the queue.
 */

#include <pthread.h>
#include <stddef.h>
#include <stdint.h>

#include "particle.h"

typedef struct {
    particle_t *items;  /* circular buffer of capacity entries */
    size_t capacity;
    size_t head;        /* index of the oldest queued task */
    size_t count;       /* number of tasks currently buffered */
    size_t waiters;     /* threads currently blocked in task_queue_pop */
    uint64_t outstanding;
    int initialized;
    pthread_mutex_t mutex;
    pthread_cond_t cond;
} task_queue_t;

/*
 * Initialize an empty queue.  initial_capacity == 0 selects a default (64).
 * Returns 0 on success, -1 on invalid argument or allocation/init failure.
 */
int task_queue_init(task_queue_t *q, size_t initial_capacity);

/* Release queue storage and synchronisation objects.  No thread may be using
 * the queue.  Safe on NULL or an already-destroyed queue. */
void task_queue_destroy(task_queue_t *q);

/*
 * Atomically append `n` tasks (FIFO order) and add n to outstanding.
 * n == 0 is a no-op (tasks may be NULL).  Returns 0 on success, -1 on invalid
 * arguments, counter overflow, or allocation failure (the queue is unchanged
 * on failure).  Waiting workers are signalled when tasks are added.
 */
int task_queue_push_bulk(task_queue_t *q, const particle_t *tasks, size_t n);

/* Convenience wrapper for pushing one task. */
int task_queue_push(task_queue_t *q, const particle_t *task);

/*
 * Pop the oldest queued task into *out.
 * Returns:
 *   1  a task was dequeued (caller must eventually call complete for it);
 *   0  outstanding == 0: all work is finished; caller should exit;
 *  -1  invalid argument, uninitialized queue, or wait error.
 * Blocks while no task is queued but task(s) are still outstanding.
 */
int task_queue_pop(task_queue_t *q, particle_t *out);

/*
 * Retire the caller's popped task and enqueue `n_children` new tasks.
 * `children` may be NULL only when n_children == 0.
 * outstanding changes by (-1 + n_children).  Signals waiting workers when
 * children are added, and broadcasts when outstanding reaches zero.
 *
 * On allocation failure while growing the buffer the popped task is still
 * retired (outstanding decremented by one) but no children are enqueued and
 * -1 is returned; the caller should treat this as a fatal error.  Returns -1
 * without changing state for invalid arguments or when outstanding == 0.
 */
int task_queue_complete(task_queue_t *q, const particle_t *children,
                        size_t n_children);

/* Thread-safe snapshots for tests, progress logging, and benchmarks. */
uint64_t task_queue_outstanding(task_queue_t *q);
size_t task_queue_size(task_queue_t *q);
size_t task_queue_capacity(task_queue_t *q);

#endif /* MINICALO_QUEUE_H */
