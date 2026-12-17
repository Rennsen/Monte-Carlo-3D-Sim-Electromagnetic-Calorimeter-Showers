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

int particle_init_primary(particle_t *p, particle_type_t type, double x,
                          double y, double z, double ux, double uy, double uz,
                          double energy, uint64_t event_id,
                          uint64_t global_seed)
{
    const uint64_t primary_domain = 0x5072696D61727931ULL;

    if (p == NULL) {
        return -1;
    }
    if (type != PARTICLE_ELECTRON && type != PARTICLE_POSITRON &&
        type != PARTICLE_PHOTON) {
        return -1;
    }
    if (!isfinite(x) || !isfinite(y) || !isfinite(z) || !isfinite(ux) ||
        !isfinite(uy) || !isfinite(uz) || !isfinite(energy) || energy < 0.0) {
        return -1;
    }

    memset(p, 0, sizeof(*p));
    p->x = x;
    p->y = y;
    p->z = z;
    p->ux = ux;
    p->uy = uy;
    p->uz = uz;
    p->energy = energy;
    p->id = rng_mix64(event_id ^ primary_domain);
    p->event_id = event_id;
    p->generation = 0;
    p->interactions = 0;
    p->type = type;
    rng_seed_event(&p->rng, global_seed, event_id);

    if (particle_normalize_direction(p) != 0) {
        return -1;
    }
    return 0;
}
