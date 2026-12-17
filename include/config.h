#ifndef MINICALO_CONFIG_H
#define MINICALO_CONFIG_H

/*
 * Complete simulation configuration: detector geometry, primary beam,
 * workload model, RNG seed, and physics parameters.
 *
 * Energies are in GeV and lengths in cm.  The primary direction does not
 * have to be normalized; it only has to be finite and non-zero.  It is
 * normalized when each primary particle is created.
 */

#include <stddef.h>
#include <stdint.h>

#include "particle.h"
#include "physics.h"

typedef struct {
    /* Detector grid */
    size_t nx;
    size_t ny;
    size_t nz;
    double dx;
    double dy;
    double dz;

    /* Primary beam */
    size_t n_primaries;
    particle_type_t primary_type;
    double x0;
    double y0;
    double z0;
    double ux0;
    double uy0;
    double uz0;

    /*
     * Workload energy model.
     *   heterogeneous == 0: every primary has energy_min (energy_max is
     *                       ignored and normally equals energy_min);
     *   heterogeneous != 0: energies are sampled log-uniformly in
     *                       [energy_min, energy_max] deterministically from
     *                       (seed, event_id).
     */
    double energy_min;
    double energy_max;
    int heterogeneous;

    uint64_t seed;
    physics_config_t physics;
} sim_config_t;

/* Populate defaults: lead calorimeter 32 x 32 x 64 voxels of 0.5 cm,
 * 1000 electrons of 10 GeV entering the centre of the front face. */
void sim_config_default(sim_config_t *cfg);

/* Validate the complete configuration.  Returns 0 if valid, -1 otherwise;
 * when `err` is non-NULL a human-readable reason is written to `err`. */
int sim_config_validate(const sim_config_t *cfg, char *err, size_t errlen);

#endif /* MINICALO_CONFIG_H */
