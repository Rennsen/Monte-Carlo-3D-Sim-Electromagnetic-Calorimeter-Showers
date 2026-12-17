#ifndef MINICALO_RNG_H
#define MINICALO_RNG_H

/*
 * Deterministic pseudo-random number generation for MiniCalo.
 *
 * The simulator never shares a mutable generator between workers.  Every
 * primary event and every daughter particle owns a private xoshiro256**
 * stream seeded from a 64-bit path identifier.  The path identifier is
 * derived from the parent identifier, the parent's interaction index, and
 * the daughter slot (0 or 1).  Histories therefore do not depend on which
 * worker processes them or on the order in which tasks are scheduled.
 *
 * The generator is not cryptographically secure; it is a fast Monte Carlo
 * generator with a 2^256 - 1 period.
 */

#include <stdint.h>

typedef struct {
    uint64_t state[4];
} rng_t;

/* SplitMix64 finalizer.  Bijective 64-bit mixing function. */
uint64_t rng_mix64(uint64_t x);

/* Seed a xoshiro256** stream from a single 64-bit value. */
void rng_seed(rng_t *rng, uint64_t seed);

/* Seed the private stream of a primary event. */
void rng_seed_event(rng_t *rng, uint64_t global_seed, uint64_t event_id);

/* Seed the private stream of a particle from its deterministic path id. */
void rng_seed_particle(rng_t *rng, uint64_t global_seed, uint64_t particle_id);

/*
 * Derive the deterministic identifier of a daughter particle.
 *
 * parent_id   identifier of the interacting particle
 * interaction number of interactions already completed by the parent
 * slot        0 or 1, selecting the daughter within the interaction
 *
 * The result is independent of scheduling order.  Collisions are possible
 * in principle (64-bit hash space) but negligible for the track counts
 * supported by this simulator.
 */
uint64_t rng_derive_id(uint64_t parent_id, uint32_t interaction, uint32_t slot);

/* Next raw 64-bit output (xoshiro256**). */
uint64_t rng_next_u64(rng_t *rng);

/* Uniform double in [0, 1) with 53 bits of precision. */
double rng_uniform(rng_t *rng);

/* Uniform double in [lo, hi).  Precondition: lo < hi. */
double rng_uniform_range(rng_t *rng, double lo, double hi);

/* Standard normal deviate N(0, 1) via the Box-Muller transform. */
double rng_normal(rng_t *rng);

/*
 * Exponential deviate with the supplied mean (rate = 1/mean).
 * Returns a strictly positive value.  Precondition: mean > 0.
 */
double rng_exponential(rng_t *rng, double mean);

#endif /* MINICALO_RNG_H */
