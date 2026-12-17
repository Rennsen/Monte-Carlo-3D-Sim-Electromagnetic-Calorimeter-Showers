#include "config.h"

#include <math.h>
#include <stdio.h>

#include "detector.h"

void sim_config_default(sim_config_t *cfg)
{
    if (cfg == NULL) {
        return;
    }

    cfg->nx = 32;
    cfg->ny = 32;
    cfg->nz = 64;
    cfg->dx = 0.5;
    cfg->dy = 0.5;
    cfg->dz = 0.5;

    cfg->n_primaries = 1000;
    cfg->primary_type = PARTICLE_ELECTRON;
    cfg->x0 = 0.5 * (double)cfg->nx * cfg->dx;
    cfg->y0 = 0.5 * (double)cfg->ny * cfg->dy;
    cfg->z0 = 0.0;
    cfg->ux0 = 0.0;
    cfg->uy0 = 0.0;
    cfg->uz0 = 1.0;

    cfg->energy_min = 10.0;
    cfg->energy_max = 10.0;
    cfg->heterogeneous = 0;

    cfg->seed = 12345;
    physics_config_default(&cfg->physics);
}

static int config_error(char *err, size_t errlen, const char *message)
{
    if (err != NULL && errlen > 0) {
        snprintf(err, errlen, "%s", message);
    }
    return -1;
}

int sim_config_validate(const sim_config_t *cfg, char *err, size_t errlen)
{
    detector_t geometry;
    size_t i;
    size_t j;
    size_t k;
    double dir_norm_sq;

    if (cfg == NULL) {
        return config_error(err, errlen, "null simulation configuration");
    }

    if (!detector_validate_geometry(cfg->nx, cfg->ny, cfg->nz, cfg->dx,
                                    cfg->dy, cfg->dz)) {
        return config_error(
            err, errlen,
            "invalid detector geometry (positive finite sizes, no overflow)");
    }

    if (cfg->n_primaries == 0) {
        return config_error(err, errlen, "n_primaries must be > 0");
    }

    if (cfg->primary_type != PARTICLE_ELECTRON &&
        cfg->primary_type != PARTICLE_POSITRON &&
        cfg->primary_type != PARTICLE_PHOTON) {
        return config_error(err, errlen, "invalid primary particle type");
    }

    if (!isfinite(cfg->x0) || !isfinite(cfg->y0) || !isfinite(cfg->z0)) {
        return config_error(err, errlen,
                            "primary position must be finite");
    }

    if (detector_init_geometry(&geometry, cfg->nx, cfg->ny, cfg->nz, cfg->dx,
                               cfg->dy, cfg->dz) != 0) {
        return config_error(err, errlen, "invalid detector geometry");
    }
    if (detector_voxel_at(&geometry, cfg->x0, cfg->y0, cfg->z0, &i, &j, &k) !=
        0) {
        detector_free(&geometry);
        return config_error(err, errlen,
                            "primary position lies outside the detector");
    }
    detector_free(&geometry);

    dir_norm_sq = cfg->ux0 * cfg->ux0 + cfg->uy0 * cfg->uy0 +
                  cfg->uz0 * cfg->uz0;
    if (!isfinite(cfg->ux0) || !isfinite(cfg->uy0) || !isfinite(cfg->uz0) ||
        !(dir_norm_sq > 0.0) || !isfinite(dir_norm_sq)) {
        return config_error(err, errlen,
                            "primary direction must be finite and non-zero");
    }

    if (!isfinite(cfg->energy_min) || !(cfg->energy_min > 0.0)) {
        return config_error(err, errlen,
                            "energy_min must be finite and > 0");
    }
    if (!isfinite(cfg->energy_max) || cfg->energy_max < cfg->energy_min) {
        return config_error(err, errlen,
                            "energy_max must be finite and >= energy_min");
    }

    {
        char physics_err[160];
        physics_err[0] = '\0';
        if (physics_config_validate(&cfg->physics, physics_err,
                                    sizeof(physics_err)) != 0) {
            if (err != NULL && errlen > 0) {
                snprintf(err, errlen, "physics: %s", physics_err);
            }
            return -1;
        }
    }

    return 0;
}
