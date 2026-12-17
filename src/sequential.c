#include "sim.h"

#include "timer.h"

int sim_run_sequential(sim_context_t *ctx, sim_result_t *res)
{
    worker_t worker;
    particle_stack_t stack;
    double t_start;
    double t_transport_start;
    double t_transport_end;
    double t_end;
    uint64_t event_id;

    if (ctx == NULL || res == NULL) {
        return -1;
    }
    if (ctx->maps == NULL || ctx->n_maps == 0) {
        return -1;
    }
    if (res->map.energy == NULL || res->worker_busy == NULL ||
        res->worker_tracks == NULL) {
        return -1;
    }
    if (!detector_same_geometry(&res->map, &ctx->geometry)) {
        return -1;
    }
    if (res->worker_capacity < 1) {
        return -1;
    }

    t_start = timer_monotonic();

    detector_reset(&res->map);
    sim_stats_init(&res->stats);
    res->mode = SIM_MODE_SEQUENTIAL;
    res->n_workers = 1;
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
    res->worker_busy[0] = 0.0;
    res->worker_tracks[0] = 0;
    res->load_imbalance = 1.0;
    res->deposit_errors = 0;

    if (worker_init(&worker, &ctx->geometry, &res->map, &ctx->cfg.physics,
                    ctx->cfg.seed) != 0) {
        return -1;
    }
    if (particle_stack_init(&stack, 256) != 0) {
        return -1;
    }

    t_transport_start = timer_monotonic();
    for (event_id = 0; event_id < (uint64_t)ctx->cfg.n_primaries;
         ++event_id) {
        if (sim_process_event(&worker, &stack, &ctx->cfg, event_id) != 0) {
            particle_stack_free(&stack);
            return -1;
        }
    }
    t_transport_end = timer_monotonic();
    particle_stack_free(&stack);

    res->time_transport = t_transport_end - t_transport_start;
    res->time_worker_create = 0.0;
    res->time_reduction = 0.0;
    res->worker_busy[0] = res->time_transport;
    res->worker_tracks[0] = worker.stats.tracks_processed;
    res->load_imbalance = 1.0;

    sim_result_finalize(ctx, res, &worker.stats);
    res->mode = SIM_MODE_SEQUENTIAL;
    res->n_workers = 1;

    t_end = timer_monotonic();
    res->time_total = t_end - t_start;
    return 0;
}
