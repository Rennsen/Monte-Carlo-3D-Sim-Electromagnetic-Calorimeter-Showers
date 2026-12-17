#ifndef MINICALO_SIM_H
#define MINICALO_SIM_H

/*
 * Simulation context, result container, and shared event-processing
 * helpers.
 *
 * Context ownership:
 *   - `geometry` is a geometry-only detector shared read-only by workers;
 *   - `maps` is an array of `n_maps` private energy maps (one per worker);
 *   - `cfg` is the validated simulation configuration.
 *
 * Result ownership:
 *   - `map` is the final reduced detector map;
 *   - `worker_busy` and `worker_tracks` hold per-worker metrics.
 *
 * The benchmark harness can initialize a context with the maximum worker
 * count once and reuse its maps across modes and thread counts, so map
 * allocation is excluded from transport timing.
 */

#include <stddef.h>
#include <stdint.h>

#include "config.h"
#include "detector.h"
#include "transport.h"

typedef enum {
    SIM_MODE_SEQUENTIAL = 0,
    SIM_MODE_STATIC = 1,
    SIM_MODE_DYNAMIC = 2
} sim_mode_t;

const char *sim_mode_name(sim_mode_t mode);
int sim_mode_from_string(const char *name, sim_mode_t *out);

typedef struct {
    sim_config_t cfg;
    detector_t geometry; /* geometry-only, shared read-only */
    detector_t *maps;    /* n_maps private full maps */
    size_t n_maps;
    double initial_energy; /* compensated sum of all primary energies (GeV) */
} sim_context_t;

typedef struct {
    particle_t *items;
    size_t count;
    size_t capacity;
} particle_stack_t;

typedef struct {
    sim_mode_t mode;
    size_t n_workers;
    size_t n_primaries;
    uint64_t seed;

    detector_t map;      /* reduced deposited-energy map (GeV) */
    sim_stats_t stats;   /* reduced statistics */

    double initial_energy;
    double deposited_energy;
    double escaped_energy;
    double rest_mass_energy;
    double conservation_error;          /* |Einit - Edep - Eesc - Erest| */
    double conservation_relative_error; /* error / Einit */

    double time_total;         /* seconds, reset + creation + transport + reduce */
    double time_transport;     /* seconds, event/task transport only */
    double time_worker_create; /* seconds, pthread_create phase */
    double time_reduction;     /* seconds, private-map reduction */

    double *worker_busy;     /* worker_capacity entries (seconds) */
    uint64_t *worker_tracks; /* worker_capacity entries (processed tracks) */
    size_t worker_capacity;  /* allocated length of worker_busy/worker_tracks */
    double load_imbalance;   /* max busy / mean busy (>= 1) */

    uint64_t deposit_errors;
} sim_result_t;

/*
 * Deterministic primary energy for an event.
 * Homogeneous workloads return energy_min; heterogeneous workloads sample
 * log-uniformly in [energy_min, energy_max] from (seed, event_id).
 */
double sim_event_energy(const sim_config_t *cfg, uint64_t event_id);

/* Allocate geometry and n_maps private maps.  n_maps >= 1. */
int sim_context_init(sim_context_t *ctx, const sim_config_t *cfg,
                     size_t n_maps);
void sim_context_free(sim_context_t *ctx);
void sim_context_reset_maps(sim_context_t *ctx);

/* Allocate the reduced map and per-worker arrays (n_workers >= 1). */
int sim_result_init(sim_result_t *res, const sim_context_t *ctx,
                    size_t n_workers);
void sim_result_free(sim_result_t *res);

/*
 * Fill the common result fields from the reduced map and reduced stats.
 * Engines call this after reducing into `res->map`; it sets statistics,
 * energies, conservation error and deposit_errors, but does not touch
 * timing, mode, worker arrays or load_imbalance.
 */
void sim_result_finalize(const sim_context_t *ctx, sim_result_t *res,
                         const sim_stats_t *stats);

/* Growable LIFO stack of particle tasks (used by sequential and static). */
int particle_stack_init(particle_stack_t *stack, size_t capacity);
void particle_stack_free(particle_stack_t *stack);

/*
 * Simulate one complete primary shower using a local particle stack.
 * Shared by the sequential engine and every static worker.  The primary
 * is counted in `w->stats.tracks_generated`.  Returns 0 on success, -1 on
 * allocation/initialization failure.
 */
int sim_process_event(worker_t *w, particle_stack_t *stack,
                      const sim_config_t *cfg, uint64_t event_id);

/* Execution engines. */
int sim_run_sequential(sim_context_t *ctx, sim_result_t *res);

/* Static event-level Pthreads engine (implemented in src/static_parallel.c). */
int sim_run_static(sim_context_t *ctx, unsigned int threads, sim_result_t *res);

/* Dynamic particle-level Pthreads engine (src/dynamic_parallel.c). */
int sim_run_dynamic(sim_context_t *ctx, unsigned int threads,
                    sim_result_t *res);

#endif /* MINICALO_SIM_H */
