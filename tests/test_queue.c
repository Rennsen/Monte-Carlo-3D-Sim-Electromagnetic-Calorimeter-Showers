#include "queue.h"

#include <math.h>
#include <stdatomic.h>
#include <string.h>

#include "timer.h"
#include "test_util.h"

static particle_t make_task(uint64_t id, double energy)
{
    particle_t p;

    memset(&p, 0, sizeof(p));
    p.id = id;
    p.event_id = id;
    p.energy = energy;
    p.type = PARTICLE_ELECTRON;
    p.uz = 1.0;
    return p;
}

static void spin_delay(double seconds)
{
    double start = timer_monotonic();

    while (timer_monotonic() - start < seconds) {
        /* busy wait: short test delay */
    }
}

static int test_init_errors_and_noop(void)
{
    task_queue_t q;
    particle_t p = make_task(1, 1.0);
    particle_t out;

    memset(&q, 0, sizeof(q));
    TEST_ASSERT(task_queue_init(NULL, 4) == -1);
    TEST_ASSERT(task_queue_outstanding(NULL) == 0);
    TEST_ASSERT(task_queue_size(NULL) == 0);
    TEST_ASSERT(task_queue_capacity(NULL) == 0);

    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_capacity(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == -1);
    TEST_ASSERT(task_queue_push(&q, &p) == -1);
    TEST_ASSERT(task_queue_push_bulk(&q, &p, 1) == -1);
    TEST_ASSERT(task_queue_complete(&q, NULL, 0) == -1);
    task_queue_destroy(&q); /* safe on non-initialized struct */
    task_queue_destroy(NULL);

    TEST_ASSERT(task_queue_init(&q, 0) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_capacity(&q) >= 1);
    TEST_ASSERT(task_queue_capacity(&q) == 64);

    /* Empty queue with outstanding == 0 terminates immediately. */
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);

    TEST_ASSERT(task_queue_pop(NULL, &out) == -1);
    TEST_ASSERT(task_queue_pop(&q, NULL) == -1);
    TEST_ASSERT(task_queue_push_bulk(&q, NULL, 0) == 0);
    TEST_ASSERT(task_queue_push_bulk(&q, NULL, 1) == -1);
    TEST_ASSERT(task_queue_push_bulk(NULL, &p, 1) == -1);
    TEST_ASSERT(task_queue_push(&q, NULL) == -1);
    TEST_ASSERT(task_queue_push_bulk(&q, NULL, 1) == -1);
    TEST_ASSERT(task_queue_complete(&q, NULL, 0) == -1);
    TEST_ASSERT(task_queue_complete(&q, NULL, 1) == -1);
    TEST_ASSERT(task_queue_complete(&q, &p, 1) == -1);
    TEST_ASSERT(task_queue_complete(NULL, NULL, 0) == -1);
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);

    task_queue_destroy(&q);
    TEST_ASSERT(task_queue_push(&q, &p) == -1);
    TEST_ASSERT(task_queue_pop(&q, &out) == -1);
    task_queue_destroy(&q); /* double destroy is safe */
    return 0;
}

static int test_fifo_growth_and_wraparound(void)
{
    task_queue_t q;
    particle_t tasks[100];
    particle_t out;
    particle_t root;
    particle_t kids[2];
    size_t i;

    TEST_ASSERT(task_queue_init(&q, 2) == 0);
    TEST_ASSERT(task_queue_capacity(&q) == 2);

    for (i = 0; i < 100; ++i) {
        tasks[i] = make_task(i, (double)(i + 1));
    }
    TEST_ASSERT(task_queue_push_bulk(&q, tasks, 100) == 0);
    TEST_ASSERT(task_queue_size(&q) == 100);
    TEST_ASSERT(task_queue_outstanding(&q) == 100);
    TEST_ASSERT(task_queue_capacity(&q) >= 100);

    /* Pop everything without completing: FIFO order, outstanding unchanged. */
    for (i = 0; i < 100; ++i) {
        TEST_ASSERT(task_queue_pop(&q, &out) == 1);
        TEST_ASSERT(out.id == i);
        TEST_ASSERT(out.energy == (double)(i + 1));
        TEST_ASSERT(task_queue_size(&q) == 99 - i);
        TEST_ASSERT(task_queue_outstanding(&q) == 100);
    }
    TEST_ASSERT(task_queue_size(&q) == 0);

    /* Complete all 100 tasks one by one. */
    for (i = 0; i < 100; ++i) {
        TEST_ASSERT(task_queue_complete(&q, NULL, 0) == 0);
        TEST_ASSERT(task_queue_outstanding(&q) == 99 - i);
    }
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);

    /* Push again after head advanced: buffer writes wrap around the end. */
    for (i = 0; i < 90; ++i) {
        tasks[i] = make_task(100 + i, (double)i);
    }
    TEST_ASSERT(task_queue_push_bulk(&q, tasks, 90) == 0);
    TEST_ASSERT(task_queue_size(&q) == 90);
    TEST_ASSERT(task_queue_outstanding(&q) == 90);
    for (i = 0; i < 90; ++i) {
        TEST_ASSERT(task_queue_pop(&q, &out) == 1);
        TEST_ASSERT(out.id == 100 + i);
        TEST_ASSERT(out.energy == (double)i);
        TEST_ASSERT(task_queue_complete(&q, NULL, 0) == 0);
        TEST_ASSERT(task_queue_outstanding(&q) == 89 - i);
    }
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);

    /* Single task, then branch into two children. */
    root = make_task(7, 8.0);
    TEST_ASSERT(task_queue_push(&q, &root) == 0);
    TEST_ASSERT(task_queue_size(&q) == 1);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);
    TEST_ASSERT(task_queue_pop(&q, &out) == 1);
    TEST_ASSERT(out.id == 7 && out.energy == 8.0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);

    /* Invalid child pointer is rejected without changing outstanding. */
    TEST_ASSERT(task_queue_complete(&q, NULL, 1) == -1);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);

    kids[0] = make_task(70, 5.0);
    kids[1] = make_task(71, 3.0);
    TEST_ASSERT(task_queue_complete(&q, kids, 2) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 2);
    TEST_ASSERT(task_queue_size(&q) == 2);
    TEST_ASSERT(task_queue_pop(&q, &out) == 1);
    TEST_ASSERT(out.id == 70 && out.energy == 5.0);
    TEST_ASSERT(task_queue_complete(&q, NULL, 0) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);
    TEST_ASSERT(task_queue_size(&q) == 1);
    TEST_ASSERT(task_queue_pop(&q, &out) == 1);
    TEST_ASSERT(out.id == 71 && out.energy == 3.0);
    TEST_ASSERT(task_queue_complete(&q, NULL, 0) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);

    task_queue_destroy(&q);
    return 0;
}

typedef struct {
    task_queue_t *q;
    atomic_int popped;
    atomic_int finished;
    atomic_int error;
    particle_t got;
} blocking_ctx_t;

static void *blocking_worker(void *opaque)
{
    blocking_ctx_t *c = (blocking_ctx_t *)opaque;
    particle_t p;
    int rc = task_queue_pop(c->q, &p);

    if (rc < 0) {
        atomic_store(&c->error, 1);
        return NULL;
    }
    if (rc == 0) {
        atomic_store(&c->finished, 1);
        return NULL;
    }
    c->got = p;
    atomic_store(&c->popped, 1);
    if (task_queue_complete(c->q, NULL, 0) != 0) {
        atomic_store(&c->error, 1);
    }
    rc = task_queue_pop(c->q, &p);
    if (rc != 0) {
        atomic_store(&c->error, 1);
    }
    atomic_store(&c->finished, 1);
    return NULL;
}

static int test_blocking_pop_wake_on_child(void)
{
    task_queue_t q;
    blocking_ctx_t c;
    pthread_t tid;
    particle_t root = make_task(1, 1.0);
    particle_t child = make_task(2, 0.5);
    particle_t out;

    TEST_ASSERT(task_queue_init(&q, 4) == 0);
    TEST_ASSERT(task_queue_push(&q, &root) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 1);
    TEST_ASSERT(out.id == 1);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);

    c.q = &q;
    atomic_init(&c.popped, 0);
    atomic_init(&c.finished, 0);
    atomic_init(&c.error, 0);
    memset(&c.got, 0, sizeof(c.got));

    TEST_ASSERT(pthread_create(&tid, NULL, blocking_worker, &c) == 0);
    spin_delay(0.05);
    /* Queue is empty but one task is in flight: worker must still block. */
    TEST_ASSERT(atomic_load(&c.popped) == 0);
    TEST_ASSERT(atomic_load(&c.finished) == 0);

    /* Completing the in-flight task with one child wakes the worker. */
    TEST_ASSERT(task_queue_complete(&q, &child, 1) == 0);
    TEST_ASSERT(pthread_join(tid, NULL) == 0);

    TEST_ASSERT(atomic_load(&c.error) == 0);
    TEST_ASSERT(atomic_load(&c.popped) == 1);
    TEST_ASSERT(atomic_load(&c.finished) == 1);
    TEST_ASSERT(c.got.id == 2);
    TEST_ASSERT_NEAR(c.got.energy, 0.5, 0.0);
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);

    task_queue_destroy(&q);
    return 0;
}

#define POOL_TASKS 64U
#define POOL_WORKERS 8U

typedef struct {
    task_queue_t *q;
    atomic_int *seen;
    atomic_int processed;
    atomic_int errors;
    atomic_int done;
} pool_ctx_t;

static void *pool_worker(void *opaque)
{
    pool_ctx_t *c = (pool_ctx_t *)opaque;

    for (;;) {
        particle_t p;
        int rc = task_queue_pop(c->q, &p);

        if (rc < 0) {
            atomic_fetch_add(&c->errors, 1);
            break;
        }
        if (rc == 0) {
            atomic_fetch_add(&c->done, 1);
            break;
        }
        if (p.id < POOL_TASKS) {
            if (atomic_fetch_add(&c->seen[p.id], 1) != 0) {
                atomic_fetch_add(&c->errors, 1);
            }
        } else {
            atomic_fetch_add(&c->errors, 1);
        }
        atomic_fetch_add(&c->processed, 1);
        if (task_queue_complete(c->q, NULL, 0) != 0) {
            atomic_fetch_add(&c->errors, 1);
        }
    }
    return NULL;
}

static int test_many_workers_no_lost_or_duplicate_tasks(void)
{
    unsigned int round;

    for (round = 0; round < 5; ++round) {
        task_queue_t q;
        pool_ctx_t c;
        pthread_t tids[POOL_WORKERS];
        atomic_int seen[POOL_TASKS];
        particle_t tasks[POOL_TASKS];
        particle_t out;
        size_t i;
        unsigned int k;

        for (i = 0; i < POOL_TASKS; ++i) {
            atomic_init(&seen[i], 0);
            tasks[i] = make_task(i, (double)(i + 1));
        }
        TEST_ASSERT(task_queue_init(&q, 3) == 0); /* forces growth */
        TEST_ASSERT(task_queue_push_bulk(&q, tasks, POOL_TASKS) == 0);

        c.q = &q;
        c.seen = seen;
        atomic_init(&c.processed, 0);
        atomic_init(&c.errors, 0);
        atomic_init(&c.done, 0);

        for (k = 0; k < POOL_WORKERS; ++k) {
            TEST_ASSERT(pthread_create(&tids[k], NULL, pool_worker, &c) == 0);
        }
        for (k = 0; k < POOL_WORKERS; ++k) {
            TEST_ASSERT(pthread_join(tids[k], NULL) == 0);
        }

        TEST_ASSERT(atomic_load(&c.processed) == POOL_TASKS);
        TEST_ASSERT(atomic_load(&c.errors) == 0);
        TEST_ASSERT(atomic_load(&c.done) == POOL_WORKERS);
        for (i = 0; i < POOL_TASKS; ++i) {
            TEST_ASSERT(atomic_load(&seen[i]) == 1);
        }
        TEST_ASSERT(task_queue_outstanding(&q) == 0);
        TEST_ASSERT(task_queue_size(&q) == 0);
        TEST_ASSERT(task_queue_pop(&q, &out) == 0);
        task_queue_destroy(&q);
    }
    return 0;
}

typedef struct {
    task_queue_t *q;
    atomic_int processed;
    atomic_int exited;
    atomic_int errors;
} fan_ctx_t;

static void *fan_worker(void *opaque)
{
    fan_ctx_t *c = (fan_ctx_t *)opaque;

    for (;;) {
        particle_t p;
        int rc = task_queue_pop(c->q, &p);

        if (rc < 0) {
            atomic_fetch_add(&c->errors, 1);
            break;
        }
        if (rc == 0) {
            atomic_fetch_add(&c->exited, 1);
            break;
        }
        atomic_fetch_add(&c->processed, 1);
        if (task_queue_complete(c->q, NULL, 0) != 0) {
            atomic_fetch_add(&c->errors, 1);
        }
    }
    return NULL;
}

static int test_bulk_push_wakes_waiters_and_keeps_inflight_task(void)
{
    task_queue_t q;
    fan_ctx_t c;
    pthread_t tids[4];
    particle_t root = make_task(1000, 1.0);
    particle_t extra[4];
    particle_t out;
    double deadline;
    unsigned int k;

    TEST_ASSERT(task_queue_init(&q, 2) == 0);
    TEST_ASSERT(task_queue_push(&q, &root) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 1); /* keep root in flight */

    c.q = &q;
    atomic_init(&c.processed, 0);
    atomic_init(&c.exited, 0);
    atomic_init(&c.errors, 0);

    for (k = 0; k < 4; ++k) {
        TEST_ASSERT(pthread_create(&tids[k], NULL, fan_worker, &c) == 0);
    }
    spin_delay(0.05); /* let all four workers block on empty queue */

    for (k = 0; k < 4; ++k) {
        extra[k] = make_task(2000 + k, (double)(k + 1));
    }
    TEST_ASSERT(task_queue_push_bulk(&q, extra, 4) == 0);

    /* Workers run concurrently with this thread, so wait until all four
     * extra tasks have been retired and only the in-flight root remains. */
    deadline = timer_monotonic() + 5.0;
    while ((atomic_load(&c.processed) < 4 ||
            task_queue_outstanding(&q) != 1 ||
            task_queue_size(&q) != 0) &&
           timer_monotonic() < deadline) {
        spin_delay(0.002);
    }
    TEST_ASSERT(atomic_load(&c.processed) == 4);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);
    TEST_ASSERT(task_queue_size(&q) == 0);
    spin_delay(0.05);

    /* The original task is still in flight, so nobody may terminate. */
    TEST_ASSERT(atomic_load(&c.exited) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 1);
    TEST_ASSERT(task_queue_size(&q) == 0);

    /* Retiring the original task broadcasts termination to every worker. */
    TEST_ASSERT(task_queue_complete(&q, NULL, 0) == 0);
    for (k = 0; k < 4; ++k) {
        TEST_ASSERT(pthread_join(tids[k], NULL) == 0);
    }
    TEST_ASSERT(atomic_load(&c.processed) == 4);
    TEST_ASSERT(atomic_load(&c.exited) == 4);
    TEST_ASSERT(atomic_load(&c.errors) == 0);
    TEST_ASSERT(task_queue_outstanding(&q) == 0);
    TEST_ASSERT(task_queue_size(&q) == 0);
    TEST_ASSERT(task_queue_pop(&q, &out) == 0);
    task_queue_destroy(&q);
    return 0;
}

#define TREE_ROOTS 4
#define TREE_DEPTH 6U
#define TREE_WORKERS 8U

typedef struct {
    task_queue_t *q;
    atomic_int depth_counts[TREE_DEPTH + 1U];
    atomic_int leaf_energy_sum;
    atomic_int errors;
    atomic_int done;
} tree_ctx_t;

static void *tree_worker(void *opaque)
{
    tree_ctx_t *c = (tree_ctx_t *)opaque;

    for (;;) {
        particle_t p;
        int rc = task_queue_pop(c->q, &p);

        if (rc < 0) {
            atomic_fetch_add(&c->errors, 1);
            break;
        }
        if (rc == 0) {
            atomic_fetch_add(&c->done, 1);
            break;
        }
        if (p.generation > TREE_DEPTH) {
            atomic_fetch_add(&c->errors, 1);
            if (task_queue_complete(c->q, NULL, 0) != 0) {
                atomic_fetch_add(&c->errors, 1);
            }
            continue;
        }
        atomic_fetch_add(&c->depth_counts[p.generation], 1);
        if (p.generation < TREE_DEPTH) {
            particle_t kids[2];
            int s;

            for (s = 0; s < 2; ++s) {
                memset(&kids[s], 0, sizeof(kids[s]));
                kids[s].id = rng_derive_id(p.id, p.generation, (uint32_t)s);
                kids[s].event_id = p.event_id;
                kids[s].generation = p.generation + 1U;
                kids[s].type = p.type;
                kids[s].energy = p.energy * 0.5;
                kids[s].uz = 1.0;
            }
            if (task_queue_complete(c->q, kids, 2) != 0) {
                atomic_fetch_add(&c->errors, 1);
            }
        } else {
            atomic_fetch_add(&c->leaf_energy_sum, (int)p.energy);
            if (task_queue_complete(c->q, NULL, 0) != 0) {
                atomic_fetch_add(&c->errors, 1);
            }
        }
    }
    return NULL;
}

static int test_branching_tree_stress(void)
{
    unsigned int round;

    for (round = 0; round < 3; ++round) {
        task_queue_t q;
        tree_ctx_t c;
        pthread_t tids[TREE_WORKERS];
        particle_t roots[TREE_ROOTS];
        particle_t out;
        size_t i;
        unsigned int k;
        unsigned int d;

        TEST_ASSERT(task_queue_init(&q, 1) == 0); /* growth every level */
        for (i = 0; i < TREE_ROOTS; ++i) {
            roots[i] = make_task(rng_mix64(0xABCD1234ULL ^ (uint64_t)i),
                                 (double)(1U << TREE_DEPTH));
            roots[i].event_id = i;
            roots[i].generation = 0;
        }
        TEST_ASSERT(task_queue_push_bulk(&q, roots, TREE_ROOTS) == 0);

        c.q = &q;
        for (d = 0; d <= TREE_DEPTH; ++d) {
            atomic_init(&c.depth_counts[d], 0);
        }
        atomic_init(&c.leaf_energy_sum, 0);
        atomic_init(&c.errors, 0);
        atomic_init(&c.done, 0);

        for (k = 0; k < TREE_WORKERS; ++k) {
            TEST_ASSERT(pthread_create(&tids[k], NULL, tree_worker, &c) == 0);
        }
        for (k = 0; k < TREE_WORKERS; ++k) {
            TEST_ASSERT(pthread_join(tids[k], NULL) == 0);
        }

        TEST_ASSERT(atomic_load(&c.errors) == 0);
        TEST_ASSERT(atomic_load(&c.done) == TREE_WORKERS);
        for (d = 0; d <= TREE_DEPTH; ++d) {
            TEST_ASSERT(atomic_load(&c.depth_counts[d]) ==
                        (TREE_ROOTS << d));
        }
        TEST_ASSERT(atomic_load(&c.leaf_energy_sum) ==
                    (TREE_ROOTS << TREE_DEPTH));
        TEST_ASSERT(task_queue_outstanding(&q) == 0);
        TEST_ASSERT(task_queue_size(&q) == 0);
        TEST_ASSERT(task_queue_pop(&q, &out) == 0);
        task_queue_destroy(&q);
    }
    return 0;
}

int main(void)
{
    TEST_RUN(test_init_errors_and_noop);
    TEST_RUN(test_fifo_growth_and_wraparound);
    TEST_RUN(test_blocking_pop_wake_on_child);
    TEST_RUN(test_many_workers_no_lost_or_duplicate_tasks);
    TEST_RUN(test_bulk_push_wakes_waiters_and_keeps_inflight_task);
    TEST_RUN(test_branching_tree_stress);

    printf("all queue tests passed\n");
    return 0;
}
