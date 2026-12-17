#ifndef MINICALO_TRANSPORT_H
#define MINICALO_TRANSPORT_H

/*
 * Reusable Monte Carlo transport kernel.
 *
 * `transport_segment` advances one particle from its current position to its
 * next interaction, boundary exit, or local absorption.  It is the single
 * physics kernel shared by the sequential, static-parallel, and
 * dynamic-parallel engines:
 *
 *   - sequential: pop a particle from a local stack, call transport_segment,
 *     push the returned children;
 *   - static parallel: the same loop inside each worker's event block;
 *   - dynamic parallel: pop a particle task from the shared queue, call
 *     transport_segment, enqueue the returned children.
 *
 * A worker owns a private detector map and its own statistics.  Geometry is
 * shared read-only.  Every particle carries its private RNG state, so the
 * outcome of a segment depends only on the particle, not on the worker or
 * on scheduling order.
 */

#include <stddef.h>
#include <stdint.h>

#include "detector.h"
#include "particle.h"
#include "physics.h"

#define TRANSPORT_MAX_CHILDREN 2

typedef struct {
    uint64_t tracks_generated; /* primaries (added by driver) + pushed daughters */
    uint64_t tracks_processed; /* transport_segment calls */
    uint64_t interactions;     /* bremsstrahlung + pair production */
    uint64_t brems_count;
    uint64_t pair_count;
    uint64_t deposits;         /* local energy-deposit operations */
    uint64_t escapes;          /* boundary escapes */
    uint64_t below_threshold;  /* particles absorbed at entry (energy <= threshold) */
    uint64_t deposit_errors;   /* out-of-bounds / invalid deposit attempts */
    double deposited_energy;   /* GeV deposited locally (via detector_deposit) */
    double escaped_energy;     /* GeV escaped through the boundary */
    double rest_mass_energy;   /* GeV converted to e-/e+ rest mass */
} sim_stats_t;

void sim_stats_init(sim_stats_t *stats);
void sim_stats_add(sim_stats_t *dst, const sim_stats_t *src);

typedef struct {
    const detector_t *geometry; /* shared read-only geometry (may be map itself) */
    detector_t *map;            /* private energy map, same geometry as above */
    const physics_config_t *physics;
    uint64_t global_seed;
    sim_stats_t stats;
} worker_t;

/* Bind a worker to shared geometry, a private allocated map, and validated
 * physics parameters.  Returns 0 on success, -1 on invalid arguments. */
int worker_init(worker_t *w, const detector_t *geometry, detector_t *map,
                const physics_config_t *physics, uint64_t global_seed);

/*
 * Transport one particle segment.
 *
 * On return, `p` holds the updated state (consumed; callers should not reuse
 * it as a live particle), and `children[0..return-1]` holds the new trackable
 * particles produced by the interaction, in deterministic order:
 *
 *   bremsstrahlung: children[0] = photon (slot 0, if trackable),
 *                   children[1] = continuing charged particle (if trackable);
 *   pair production: children[0] = e- (slot 0), children[1] = e+ (slot 1),
 *                    each included only if its kinetic energy is trackable.
 *
 * Products below threshold are deposited locally at the interaction point.
 * `max_children` must be at least TRANSPORT_MAX_CHILDREN.
 */
size_t transport_segment(worker_t *w, particle_t *p, particle_t *children,
                         size_t max_children);

#endif /* MINICALO_TRANSPORT_H */
