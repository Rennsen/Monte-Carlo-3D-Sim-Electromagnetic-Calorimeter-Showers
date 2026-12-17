#ifndef MINICALO_PARTICLE_H
#define MINICALO_PARTICLE_H

/*
 * Particle state carried by the transport kernel.
 *
 * Positions are in cm, energies are in GeV.  For charged particles
 * (electron/positron) `energy` is kinetic energy; for photons it is the
 * photon energy.  Every particle owns its private RNG stream, so a particle
 * can be transported independently of every other particle.
 *
 * `id` is a deterministic path identifier derived from the parent id, the
 * parent's interaction index, and the daughter slot (see rng_derive_id).
 * It is never allocated from a shared counter, which keeps histories
 * reproducible across scheduling strategies.
 */

#include <stdint.h>

#include "rng.h"

typedef enum {
    PARTICLE_ELECTRON = 0,
    PARTICLE_POSITRON = 1,
    PARTICLE_PHOTON = 2
} particle_type_t;

typedef struct {
    double x;
    double y;
    double z;
    double ux;
    double uy;
    double uz;
    double energy;       /* GeV (kinetic for e-/e+, total for photons) */
    uint64_t id;         /* deterministic path identifier */
    uint64_t event_id;   /* primary event index */
    uint32_t generation; /* shower generation (0 for primaries) */
    uint32_t interactions; /* interactions completed by this particle */
    particle_type_t type;
    rng_t rng;           /* private random stream */
} particle_t;

const char *particle_type_name(particle_type_t type);

/* Returns 1 for electrons and positrons, 0 otherwise. */
int particle_is_charged(particle_type_t type);

/* Returns 1 for photons, 0 otherwise. */
int particle_is_photon(particle_type_t type);

/* Parse "electron"/"e-", "positron"/"e+", "photon"/"gamma".
 * Returns 0 on success, -1 on an unknown name. */
int particle_type_from_string(const char *name, particle_type_t *out);

/* Normalize (ux, uy, uz) in place.  Returns 0 on success, -1 if the
 * direction is zero or not finite (the direction is left unchanged). */
int particle_normalize_direction(particle_t *p);

/*
 * Initialize a primary particle for event `event_id`.
 *
 * The path identifier is derived from the event id and the private RNG
 * stream is seeded from (global_seed, event_id).  The direction is
 * normalized.  Returns 0 on success, -1 on invalid type, non-finite input,
 * negative energy, or a zero/invalid direction.
 */
int particle_init_primary(particle_t *p, particle_type_t type, double x,
                          double y, double z, double ux, double uy, double uz,
                          double energy, uint64_t event_id,
                          uint64_t global_seed);

#endif /* MINICALO_PARTICLE_H */
