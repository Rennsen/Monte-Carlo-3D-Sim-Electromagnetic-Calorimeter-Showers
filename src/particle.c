#include "particle.h"

#include <math.h>
#include <string.h>

const char *particle_type_name(particle_type_t type)
{
    switch (type) {
    case PARTICLE_ELECTRON:
        return "electron";
    case PARTICLE_POSITRON:
        return "positron";
    case PARTICLE_PHOTON:
        return "photon";
    default:
        return "unknown";
    }
}

int particle_is_charged(particle_type_t type)
{
    return type == PARTICLE_ELECTRON || type == PARTICLE_POSITRON;
}

int particle_is_photon(particle_type_t type)
{
    return type == PARTICLE_PHOTON;
}

int particle_type_from_string(const char *name, particle_type_t *out)
{
    if (name == NULL || out == NULL) {
        return -1;
    }
    if (strcmp(name, "electron") == 0 || strcmp(name, "e-") == 0) {
        *out = PARTICLE_ELECTRON;
        return 0;
    }
    if (strcmp(name, "positron") == 0 || strcmp(name, "e+") == 0) {
        *out = PARTICLE_POSITRON;
        return 0;
    }
    if (strcmp(name, "photon") == 0 || strcmp(name, "gamma") == 0) {
        *out = PARTICLE_PHOTON;
        return 0;
    }
    return -1;
}

int particle_normalize_direction(particle_t *p)
{
    double norm;

    if (p == NULL) {
        return -1;
    }
    if (!isfinite(p->ux) || !isfinite(p->uy) || !isfinite(p->uz)) {
        return -1;
    }
    norm = sqrt(p->ux * p->ux + p->uy * p->uy + p->uz * p->uz);
    if (!(norm > 0.0) || !isfinite(norm)) {
        return -1;
    }
    p->ux /= norm;
    p->uy /= norm;
    p->uz /= norm;
    return 0;
}
