/*
 * Static event-level parallel engine.
 *
 * Events are partitioned into contiguous blocks
 *
 *     worker k: [floor(k*N/P), floor((k+1)*N/P))
 *
 * for k = 0 .. P-1.  Each worker owns a private detector map, a private
 * particle stack, and private statistics; geometry and configuration are
 * shared read-only.  After all workers join, the main thread reduces the
 * private maps in worker order and finalises the common result fields.
 *
 * Every event is seeded only from (global seed, event id) and every daughter
 * particle from its parent path identifier, so the outcome per event is
 * identical to the sequential run; only the floating-point addition order of
 * per-voxel deposits (and hence the last bits of summed energies) may differ.
 */

#include "sim.h"

#include <math.h>
#include <pthread.h>
#include <stdlib.h>

#include "timer.h"

typedef struct {
    const sim_context_t *ctx;
    size_t index;
    uint64_t start_event;
    uint64_t end_event;
    worker_t worker;
    particle_stack_t stack;
    double busy_time;
    int status;
} static_worker_t;

static void event_range(size_t n_primaries, unsigned int threads, unsigned int k,
                        uint64_t *start, uint64_t *end)
{
    uint64_t n = (uint64_t)n_primaries;
    uint64_t p = (uint64_t)threads;
    uint64_t kk = (uint64_t)k;

    *start = (n * kk) / p;
    *end = (n * (kk + 1ULL)) / p;
}

static void *static_worker_main(void *opaque)
{
    static_worker_t *arg = (static_worker_t *)opaque;
    const sim_config_t *cfg = &arg->ctx->cfg;
    uint64_t ev;
    double t0 = timer_monotonic();

    for (ev = arg->start_event; ev < arg->end_event; ++ev) {
        if (sim_process_event(&arg->worker, &arg->stack, cfg, ev) != 0) {
            arg->status = -1;
            break;
        }
    }
    arg->busy_time = timer_monotonic() - t0;
    return NULL;
}

int sim_run_static(sim_context_t *ctx, unsigned int threads, sim_result_t *res)
{
    static_worker_t *workers = NULL;
    pthread_t *ids = NULL;
    unsigned int created = 0;
    unsigned int k;
    double t_start;
    double t_end;
    double t_create_start;
    double t_create_end;
    double t_transport_start;
    double t_join;
    double t_reduce_start;
    double t_reduce_end;
    int failed = 0;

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

    res->mode = SIM_MODE_STATIC;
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

    workers = (static_worker_t *)calloc(threads, sizeof(*workers));
    ids = (pthread_t *)calloc(threads, sizeof(*ids));
    if (workers == NULL || ids == NULL) {
        free(workers);
        free(ids);
        return -1;
    }

    for (k = 0; k < threads; ++k) {
        workers[k].ctx = ctx;
        workers[k].index = (size_t)k;
        event_range(ctx->cfg.n_primaries, threads, k,
                    &workers[k].start_event, &workers[k].end_event);
        if (worker_init(&workers[k].worker, &ctx->geometry, &ctx->maps[k],
                        &ctx->cfg.physics, ctx->cfg.seed) != 0 ||
            particle_stack_init(&workers[k].stack, 256) != 0) {
            failed = 1;
            break;
        }
    }

    if (!failed) {
        t_create_start = timer_monotonic();
        for (k = 0; k < threads; ++k) {
            if (pthread_create(&ids[k], NULL, static_worker_main,
                               &workers[k]) != 0) {
                failed = 1;
                break;
            }
            ++created;
        }
        t_create_end = timer_monotonic();
        res->time_worker_create = t_create_end - t_create_start;

        t_transport_start = timer_monotonic();
        for (k = 0; k < created; ++k) {
            if (pthread_join(ids[k], NULL) != 0) {
                failed = 1;
            }
        }
        t_join = timer_monotonic();
        res->time_transport = t_join - t_transport_start;

        if (!failed) {
            for (k = 0; k < threads; ++k) {
                if (workers[k].status != 0) {
                    failed = 1;
                    break;
                }
            }
        }
    }

    if (!failed) {
        double max_busy = 0.0;
        double sum_busy = 0.0;

        t_reduce_start = timer_monotonic();
        detector_reset(&res->map);
        sim_stats_init(&res->stats);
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
            res->mode = SIM_MODE_STATIC;
            res->n_workers = (size_t)threads;
        }
        t_reduce_end = timer_monotonic();
        res->time_reduction = t_reduce_end - t_reduce_start;
        t_end = timer_monotonic();
        if (!failed) {
            res->time_total = t_end - t_start;
        }
    }

    for (k = 0; k < threads; ++k) {
        particle_stack_free(&workers[k].stack);
    }
    free(ids);
    free(workers);

    return failed ? -1 : 0;
}
