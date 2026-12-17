/*
 * Dynamic particle-level parallel engine.
 *
 * All primary particles are inserted into a shared task queue.  A fixed set
 * of Pthread workers repeatedly pops one particle task, transports exactly
 * one segment with the shared transport kernel, and returns the 0..2
 * trackable children to the queue.  A task_queue_t (one mutex, one condition
 * variable, and an outstanding-task counter meaning queued + in-flight) makes
 * an empty queue safe: workers only terminate when outstanding == 0, i.e.
 * after every primary, secondary, and in-flight segment has completed.
 *
 * Each worker owns a private detector map (ctx->maps[k]) and private
 * statistics; the single mutex is held only inside the task-queue API, never
 * during transport.  Since every particle carries its own deterministic RNG
 * state, the multiset of particle histories is independent of scheduling
 * order: all integer counters match the sequential engine exactly, while
 * floating-point map sums may differ in their last bits because worker
 * assignment and accumulation order vary.  Private maps and statistics are
 * reduced in worker order by the main thread after all workers have joined.
 */

#include "sim.h"

#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>

#include "queue.h"
#include "timer.h"

typedef struct {
    task_queue_t *queue;
    worker_t worker;
    double busy_time;
    int status;
} dynamic_worker_t;

static void *dynamic_worker_main(void *opaque)
{
    dynamic_worker_t *w = (dynamic_worker_t *)opaque;

    for (;;) {
        particle_t task;
        particle_t children[TRANSPORT_MAX_CHILDREN];
        size_t n_children;
        int rc = task_queue_pop(w->queue, &task);

        if (rc < 0) {
            w->status = -1;
            break;
        }
        if (rc == 0) {
            break; /* outstanding == 0: all work is finished */
        }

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

int sim_run_dynamic(sim_context_t *ctx, unsigned int threads, sim_result_t *res)
{
    dynamic_worker_t *workers = NULL;
    pthread_t *ids = NULL;
    particle_t *primaries = NULL;
    task_queue_t queue;
    size_t n_primaries;
    unsigned int created = 0;
    unsigned int k;
    int failed = 0;
    double t_start;
    double t_create_start;
    double t_create_end;
    double t_transport_start;
    double t_transport_end;
    double t_reduce_start;
    double t_reduce_end;
    double t_end;

    if (ctx == NULL || res == NULL || threads == 0) {
        return -1;
    }
    if (ctx->maps == NULL || res->map.energy == NULL) {
        return -1;
    }
    if (res->worker_busy == NULL || res->worker_tracks == NULL) {
        return -1;
    }
    if ((size_t)threads > ctx->n_maps ||
        (size_t)threads > res->worker_capacity) {
        return -1;
    }
    if (!detector_same_geometry(&res->map, &ctx->geometry)) {
        return -1;
    }

    t_start = timer_monotonic();

    res->mode = SIM_MODE_DYNAMIC;
    res->n_workers = (size_t)threads;
    res->n_primaries = ctx->cfg.n_primaries;
    res->seed = ctx->cfg.seed;
    res->initial_energy = ctx->initial_energy;
    res->deposited_energy = 0.0;
    res->escaped_energy = 0.0;
    res->rest_mass_energy = 0.0;
    res->conservation_error = 0.0;
    res->conservation_relative_error = 0.0;
    res->time_total = 0.0;
    res->time_transport = 0.0;
    res->time_worker_create = 0.0;
    res->time_reduction = 0.0;
    res->load_imbalance = 1.0;
    res->deposit_errors = 0;
    sim_stats_init(&res->stats);
    for (k = 0; k < res->worker_capacity; ++k) {
        res->worker_busy[k] = 0.0;
        res->worker_tracks[k] = 0;
    }
    detector_reset(&res->map);
    for (k = 0; k < threads; ++k) {
        detector_reset(&ctx->maps[k]);
    }

    n_primaries = ctx->cfg.n_primaries;
    if (n_primaries == 0 || n_primaries > SIZE_MAX / sizeof(particle_t)) {
        return -1;
    }

    workers = (dynamic_worker_t *)calloc(threads, sizeof(*workers));
    ids = (pthread_t *)calloc(threads, sizeof(*ids));
    if (workers == NULL || ids == NULL) {
        free(workers);
        free(ids);
        return -1;
    }

    for (k = 0; k < threads; ++k) {
        if (worker_init(&workers[k].worker, &ctx->geometry, &ctx->maps[k],
                        &ctx->cfg.physics, ctx->cfg.seed) != 0) {
            free(ids);
            free(workers);
            return -1;
        }
        workers[k].queue = NULL;
        workers[k].busy_time = 0.0;
        workers[k].status = 0;
    }

    if (task_queue_init(&queue, 256) != 0) {
        free(ids);
        free(workers);
        return -1;
    }

    primaries = (particle_t *)malloc(n_primaries * sizeof(*primaries));
    if (primaries == NULL) {
        task_queue_destroy(&queue);
        free(ids);
        free(workers);
        return -1;
    }
    {
        uint64_t ev;
        for (ev = 0; ev < (uint64_t)n_primaries; ++ev) {
            const double energy = sim_event_energy(&ctx->cfg, ev);
            if (particle_init_primary(&primaries[ev], ctx->cfg.primary_type,
                                      ctx->cfg.x0, ctx->cfg.y0, ctx->cfg.z0,
                                      ctx->cfg.ux0, ctx->cfg.uy0, ctx->cfg.uz0,
                                      energy, ev, ctx->cfg.seed) != 0) {
                free(primaries);
                task_queue_destroy(&queue);
                free(ids);
                free(workers);
                return -1;
            }
        }
    }
    if (task_queue_push_bulk(&queue, primaries, n_primaries) != 0) {
        free(primaries);
        task_queue_destroy(&queue);
        free(ids);
        free(workers);
        return -1;
    }
    free(primaries);
    primaries = NULL;

    for (k = 0; k < threads; ++k) {
        workers[k].queue = &queue;
    }

    t_create_start = timer_monotonic();
    for (k = 0; k < threads; ++k) {
        if (pthread_create(&ids[k], NULL, dynamic_worker_main, &workers[k]) !=
            0) {
            failed = 1;
            break;
        }
        ++created;
    }
    t_create_end = timer_monotonic();
    res->time_worker_create = t_create_end - t_create_start;

    /*
     * Even when thread creation failed part-way, the workers that were
     * created can drain the already-seeded queue to completion; join them
     * before destroying the queue or worker state.
     */
    t_transport_start = timer_monotonic();
    for (k = 0; k < created; ++k) {
        if (pthread_join(ids[k], NULL) != 0) {
            failed = 1;
        }
    }
    t_transport_end = timer_monotonic();
    res->time_transport = t_transport_end - t_transport_start;

    if (!failed) {
        for (k = 0; k < threads; ++k) {
            if (workers[k].status != 0) {
                failed = 1;
                break;
            }
        }
    }

    if (!failed) {
        sim_stats_t primary_stats;
        double max_busy = 0.0;
        double sum_busy = 0.0;

        sim_stats_init(&primary_stats);
        primary_stats.tracks_generated = (uint64_t)n_primaries;

        t_reduce_start = timer_monotonic();
        detector_reset(&res->map);
        sim_stats_init(&res->stats);
        sim_stats_add(&res->stats, &primary_stats);
        for (k = 0; k < threads; ++k) {
            const double busy = workers[k].busy_time;

            if (detector_reduce(&res->map, &ctx->maps[k]) != 0) {
                failed = 1;
                break;
            }
            sim_stats_add(&res->stats, &workers[k].worker.stats);
            res->worker_busy[k] = busy;
            res->worker_tracks[k] = workers[k].worker.stats.tracks_processed;
            if (busy > max_busy) {
                max_busy = busy;
            }
            sum_busy += busy;
        }
        if (!failed) {
            const double mean_busy = sum_busy / (double)threads;
            if (mean_busy > 0.0) {
                const double imbalance = max_busy / mean_busy;
                res->load_imbalance = (imbalance >= 1.0) ? imbalance : 1.0;
            } else {
                res->load_imbalance = 1.0;
            }
            sim_result_finalize(ctx, res, &res->stats);
            res->mode = SIM_MODE_DYNAMIC;
            res->n_workers = (size_t)threads;
        }
        t_reduce_end = timer_monotonic();
        res->time_reduction = t_reduce_end - t_reduce_start;
        t_end = timer_monotonic();
        if (!failed) {
            res->time_total = t_end - t_start;
        }
    }

    task_queue_destroy(&queue);
    free(primaries);
    free(ids);
    free(workers);
    return failed ? -1 : 0;
}
