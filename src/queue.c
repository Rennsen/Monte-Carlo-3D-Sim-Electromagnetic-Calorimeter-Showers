#include "queue.h"

#include <stdlib.h>
#include <string.h>

#define QUEUE_DEFAULT_CAPACITY 64U

static int queue_grow_locked(task_queue_t *q, size_t needed)
{
    size_t new_capacity;
    size_t i;
    particle_t *new_items;

    if (needed <= q->capacity) {
        return 0;
    }
    if (needed > SIZE_MAX / sizeof(particle_t)) {
        return -1;
    }

    new_capacity = q->capacity;
    while (new_capacity < needed) {
        if (new_capacity > SIZE_MAX / 2U) {
            new_capacity = needed;
            break;
        }
        new_capacity *= 2U;
    }
    if (new_capacity > SIZE_MAX / sizeof(particle_t)) {
        new_capacity = needed;
    }

    new_items = (particle_t *)malloc(new_capacity * sizeof(particle_t));
    if (new_items == NULL) {
        return -1;
    }
    for (i = 0; i < q->count; ++i) {
        new_items[i] = q->items[(q->head + i) % q->capacity];
    }
    free(q->items);
    q->items = new_items;
    q->capacity = new_capacity;
    q->head = 0;
    return 0;
}

/* Caller guarantees capacity >= count + n and n > 0. */
static void queue_enqueue_locked(task_queue_t *q, const particle_t *tasks,
                                 size_t n)
{
    size_t tail = (q->head + q->count) % q->capacity;
    size_t first = q->capacity - tail;

    if (first > n) {
        first = n;
    }
    if (first > 0) {
        memcpy(&q->items[tail], tasks, first * sizeof(particle_t));
    }
    if (n > first) {
        memcpy(&q->items[0], tasks + first,
               (n - first) * sizeof(particle_t));
    }
    q->count += n;
}

/*
 * Wake blocked workers after a state change under the mutex.
 * `finished` means outstanding reached zero: wake everyone so that they can
 * observe termination.  Otherwise wake at most `added` waiters (one per new
 * task) without signalling when nobody is waiting.
 */
static void queue_wake_locked(task_queue_t *q, size_t added, int finished)
{
    size_t wakes;
    size_t i;

    if (q->waiters == 0) {
        return;
    }
    if (finished) {
        pthread_cond_broadcast(&q->cond);
        return;
    }
    if (added == 0) {
        return;
    }
    wakes = (added < q->waiters) ? added : q->waiters;
    for (i = 0; i < wakes; ++i) {
        pthread_cond_signal(&q->cond);
    }
}

int task_queue_init(task_queue_t *q, size_t initial_capacity)
{
    if (q == NULL) {
        return -1;
    }
    memset(q, 0, sizeof(*q));
    if (initial_capacity == 0) {
        initial_capacity = QUEUE_DEFAULT_CAPACITY;
    }
    if (initial_capacity > SIZE_MAX / sizeof(particle_t)) {
        return -1;
    }
    q->items = (particle_t *)malloc(initial_capacity * sizeof(particle_t));
    if (q->items == NULL) {
        return -1;
    }
    if (pthread_mutex_init(&q->mutex, NULL) != 0) {
        free(q->items);
        memset(q, 0, sizeof(*q));
        return -1;
    }
    if (pthread_cond_init(&q->cond, NULL) != 0) {
        pthread_mutex_destroy(&q->mutex);
        free(q->items);
        memset(q, 0, sizeof(*q));
        return -1;
    }
    q->capacity = initial_capacity;
    q->initialized = 1;
    return 0;
}

void task_queue_destroy(task_queue_t *q)
{
    if (q == NULL) {
        return;
    }
    if (!q->initialized) {
        memset(q, 0, sizeof(*q));
        return;
    }
    pthread_cond_destroy(&q->cond);
    pthread_mutex_destroy(&q->mutex);
    free(q->items);
    memset(q, 0, sizeof(*q));
}

int task_queue_push_bulk(task_queue_t *q, const particle_t *tasks, size_t n)
{
    if (q == NULL || !q->initialized) {
        return -1;
    }
    if (n == 0) {
        return 0;
    }
    if (tasks == NULL) {
        return -1;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return -1;
    }
    if (n > SIZE_MAX - q->count ||
        (uint64_t)n > UINT64_MAX - q->outstanding ||
        queue_grow_locked(q, q->count + n) != 0) {
        pthread_mutex_unlock(&q->mutex);
        return -1;
    }
    queue_enqueue_locked(q, tasks, n);
    q->outstanding += (uint64_t)n;
    queue_wake_locked(q, n, 0);
    pthread_mutex_unlock(&q->mutex);
    return 0;
}

int task_queue_push(task_queue_t *q, const particle_t *task)
{
    if (task == NULL) {
        return -1;
    }
    return task_queue_push_bulk(q, task, 1);
}

int task_queue_pop(task_queue_t *q, particle_t *out)
{
    int result;

    if (q == NULL || out == NULL || !q->initialized) {
        return -1;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return -1;
    }

    for (;;) {
        if (q->count > 0) {
            *out = q->items[q->head];
            q->head = (q->head + 1U) % q->capacity;
            q->count--;
            result = 1;
            break;
        }
        if (q->outstanding == 0) {
            result = 0;
            break;
        }
        q->waiters++;
        {
            int rc = pthread_cond_wait(&q->cond, &q->mutex);
            q->waiters--;
            if (rc != 0) {
                pthread_mutex_unlock(&q->mutex);
                return -1;
            }
        }
    }

    pthread_mutex_unlock(&q->mutex);
    return result;
}

int task_queue_complete(task_queue_t *q, const particle_t *children,
                        size_t n_children)
{
    int failed = 0;
    size_t added = 0;

    if (q == NULL || !q->initialized) {
        return -1;
    }
    if (n_children > 0 && children == NULL) {
        return -1;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return -1;
    }
    if (q->outstanding == 0) {
        pthread_mutex_unlock(&q->mutex);
        return -1;
    }

    /* Retire the popped task first, then attach its children. */
    q->outstanding--;
    if (n_children > 0) {
        if (n_children > SIZE_MAX - q->count ||
            (uint64_t)n_children > UINT64_MAX - q->outstanding ||
            queue_grow_locked(q, q->count + n_children) != 0) {
            failed = 1;
        } else {
            queue_enqueue_locked(q, children, n_children);
            q->outstanding += (uint64_t)n_children;
            added = n_children;
        }
    }

    if (q->outstanding == 0) {
        queue_wake_locked(q, 0, 1);
    } else {
        queue_wake_locked(q, added, 0);
    }
    pthread_mutex_unlock(&q->mutex);
    return failed ? -1 : 0;
}

uint64_t task_queue_outstanding(task_queue_t *q)
{
    uint64_t value;

    if (q == NULL || !q->initialized) {
        return 0;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return 0;
    }
    value = q->outstanding;
    pthread_mutex_unlock(&q->mutex);
    return value;
}

size_t task_queue_size(task_queue_t *q)
{
    size_t value;

    if (q == NULL || !q->initialized) {
        return 0;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return 0;
    }
    value = q->count;
    pthread_mutex_unlock(&q->mutex);
    return value;
}

size_t task_queue_capacity(task_queue_t *q)
{
    size_t value;

    if (q == NULL || !q->initialized) {
        return 0;
    }
    if (pthread_mutex_lock(&q->mutex) != 0) {
        return 0;
    }
    value = q->capacity;
    pthread_mutex_unlock(&q->mutex);
    return value;
}
