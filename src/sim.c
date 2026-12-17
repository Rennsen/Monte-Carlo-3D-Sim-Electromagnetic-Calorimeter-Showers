#include "sim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rng.h"

const char *sim_mode_name(sim_mode_t mode)
{
    switch (mode) {
    case SIM_MODE_SEQUENTIAL:
        return "sequential";
    case SIM_MODE_STATIC:
        return "static";
    case SIM_MODE_DYNAMIC:
        return "dynamic";
    default:
        return "unknown";
    }
}

int sim_mode_from_string(const char *name, sim_mode_t *out)
{
    if (name == NULL || out == NULL) {
        return -1;
    }
    if (strcmp(name, "sequential") == 0 || strcmp(name, "seq") == 0) {
        *out = SIM_MODE_SEQUENTIAL;
        return 0;
    }
    if (strcmp(name, "static") == 0) {
        *out = SIM_MODE_STATIC;
        return 0;
    }
    if (strcmp(name, "dynamic") == 0) {
        *out = SIM_MODE_DYNAMIC;
        return 0;
    }
    return -1;
}

double sim_event_energy(const sim_config_t *cfg, uint64_t event_id)
{
    const uint64_t energy_domain = 0xE1E2E3E4E5E6E7E8ULL;
    uint64_t hash;
    double u;
    double log_min;
    double log_max;
    double energy;

    if (cfg == NULL) {
        return 0.0;
    }
    if (!cfg->heterogeneous || !(cfg->energy_min > 0.0) ||
        !(cfg->energy_max > cfg->energy_min)) {
        return cfg->energy_min;
    }

    hash = rng_mix64(cfg->seed ^ rng_mix64(event_id ^ energy_domain));
    u = (double)(hash >> 11) * 0x1.0p-53;
    log_min = log(cfg->energy_min);
    log_max = log(cfg->energy_max);
    energy = exp(log_min + u * (log_max - log_min));

    if (energy < cfg->energy_min) {
        energy = cfg->energy_min;
    } else if (energy > cfg->energy_max) {
        energy = cfg->energy_max;
    }
    return energy;
}

int sim_context_init(sim_context_t *ctx, const sim_config_t *cfg,
                     size_t n_maps)
{
    char err[256];
    size_t i;
    uint64_t ev;
    double sum = 0.0;
    double compensation = 0.0;

    if (ctx == NULL || cfg == NULL || n_maps == 0) {
        return -1;
    }
    err[0] = '\0';
    if (sim_config_validate(cfg, err, sizeof(err)) != 0) {
        return -1;
    }

    memset(ctx, 0, sizeof(*ctx));
    ctx->cfg = *cfg;

    if (detector_init_geometry(&ctx->geometry, cfg->nx, cfg->ny, cfg->nz,
                               cfg->dx, cfg->dy, cfg->dz) != 0) {
        return -1;
    }

    ctx->maps = (detector_t *)calloc(n_maps, sizeof(detector_t));
    if (ctx->maps == NULL) {
        detector_free(&ctx->geometry);
        return -1;
    }

    for (i = 0; i < n_maps; ++i) {
        if (detector_init(&ctx->maps[i], cfg->nx, cfg->ny, cfg->nz, cfg->dx,
                          cfg->dy, cfg->dz) != 0) {
            size_t j;
            for (j = 0; j < i; ++j) {
                detector_free(&ctx->maps[j]);
            }
            free(ctx->maps);
            ctx->maps = NULL;
            detector_free(&ctx->geometry);
            return -1;
        }
    }
    ctx->n_maps = n_maps;

    for (ev = 0; ev < (uint64_t)cfg->n_primaries; ++ev) {
        double y = sim_event_energy(cfg, ev) - compensation;
        double t = sum + y;
        compensation = (t - sum) - y;
        sum = t;
    }
    ctx->initial_energy = sum;
    return 0;
}

void sim_context_free(sim_context_t *ctx)
{
    size_t i;

    if (ctx == NULL) {
        return;
    }
    if (ctx->maps != NULL) {
        for (i = 0; i < ctx->n_maps; ++i) {
            detector_free(&ctx->maps[i]);
        }
        free(ctx->maps);
    }
    detector_free(&ctx->geometry);
    memset(ctx, 0, sizeof(*ctx));
}

void sim_context_reset_maps(sim_context_t *ctx)
{
    size_t i;

    if (ctx == NULL) {
        return;
    }
    for (i = 0; i < ctx->n_maps; ++i) {
        detector_reset(&ctx->maps[i]);
    }
}

int sim_result_init(sim_result_t *res, const sim_context_t *ctx,
                    size_t n_workers)
{
    if (res == NULL || ctx == NULL || n_workers == 0) {
        return -1;
    }
    memset(res, 0, sizeof(*res));

    if (detector_init(&res->map, ctx->cfg.nx, ctx->cfg.ny, ctx->cfg.nz,
                      ctx->cfg.dx, ctx->cfg.dy, ctx->cfg.dz) != 0) {
        return -1;
    }
    res->worker_busy = (double *)calloc(n_workers, sizeof(double));
    res->worker_tracks = (uint64_t *)calloc(n_workers, sizeof(uint64_t));
    if (res->worker_busy == NULL || res->worker_tracks == NULL) {
        free(res->worker_busy);
        free(res->worker_tracks);
        detector_free(&res->map);
        memset(res, 0, sizeof(*res));
        return -1;
    }
    res->worker_capacity = n_workers;
    res->n_workers = n_workers;
    return 0;
}

void sim_result_free(sim_result_t *res)
{
    if (res == NULL) {
        return;
    }
    detector_free(&res->map);
    free(res->worker_busy);
    free(res->worker_tracks);
    memset(res, 0, sizeof(*res));
}

void sim_result_finalize(const sim_context_t *ctx, sim_result_t *res,
                         const sim_stats_t *stats)
{
    if (ctx == NULL || res == NULL || stats == NULL) {
        return;
    }

    res->stats = *stats;
    res->n_primaries = ctx->cfg.n_primaries;
    res->seed = ctx->cfg.seed;
    res->initial_energy = ctx->initial_energy;
    res->deposited_energy = detector_total(&res->map);
    res->escaped_energy = stats->escaped_energy;
    res->rest_mass_energy = stats->rest_mass_energy;
    res->conservation_error =
        fabs(res->initial_energy - res->deposited_energy -
             res->escaped_energy - res->rest_mass_energy);
    res->conservation_relative_error =
        (res->initial_energy > 0.0)
            ? res->conservation_error / res->initial_energy
            : res->conservation_error;
    res->deposit_errors = stats->deposit_errors;
}

int particle_stack_init(particle_stack_t *stack, size_t capacity)
{
    if (stack == NULL) {
        return -1;
    }
    stack->items = NULL;
    stack->count = 0;
    stack->capacity = 0;
    if (capacity == 0) {
        capacity = 64;
    }
    if (capacity > SIZE_MAX / sizeof(particle_t)) {
        return -1;
    }
    stack->items = (particle_t *)malloc(capacity * sizeof(particle_t));
    if (stack->items == NULL) {
        return -1;
    }
    stack->capacity = capacity;
    return 0;
}

void particle_stack_free(particle_stack_t *stack)
{
    if (stack == NULL) {
        return;
    }
    free(stack->items);
    stack->items = NULL;
    stack->count = 0;
    stack->capacity = 0;
}

static int particle_stack_push(particle_stack_t *stack, const particle_t *p)
{
    if (stack->count == stack->capacity) {
        size_t new_capacity =
            (stack->capacity > 0) ? stack->capacity * 2 : 64;
        particle_t *items;

        if (new_capacity < stack->capacity ||
            new_capacity > SIZE_MAX / sizeof(particle_t)) {
            return -1;
        }
        items = (particle_t *)realloc(stack->items,
                                      new_capacity * sizeof(particle_t));
        if (items == NULL) {
            return -1;
        }
        stack->items = items;
        stack->capacity = new_capacity;
    }
    stack->items[stack->count++] = *p;
    return 0;
}

int sim_process_event(worker_t *w, particle_stack_t *stack,
                      const sim_config_t *cfg, uint64_t event_id)
{
    particle_t primary;

    if (w == NULL || stack == NULL || cfg == NULL) {
        return -1;
    }

    if (particle_init_primary(&primary, cfg->primary_type, cfg->x0, cfg->y0,
                              cfg->z0, cfg->ux0, cfg->uy0, cfg->uz0,
                              sim_event_energy(cfg, event_id), event_id,
                              cfg->seed) != 0) {
        return -1;
    }

    stack->count = 0;
    if (particle_stack_push(stack, &primary) != 0) {
        return -1;
    }
    w->stats.tracks_generated++;

    while (stack->count > 0) {
        particle_t p = stack->items[--stack->count];
        particle_t children[TRANSPORT_MAX_CHILDREN];
        size_t n_children =
            transport_segment(w, &p, children, TRANSPORT_MAX_CHILDREN);
        size_t i;

        for (i = 0; i < n_children; ++i) {
            if (particle_stack_push(stack, &children[i]) != 0) {
                return -1;
            }
        }
    }
    return 0;
}
