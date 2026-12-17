#include "transport.h"

#include <math.h>
#include <string.h>

void sim_stats_init(sim_stats_t *stats)
{
    if (stats != NULL) {
        memset(stats, 0, sizeof(*stats));
    }
}

void sim_stats_add(sim_stats_t *dst, const sim_stats_t *src)
{
    if (dst == NULL || src == NULL) {
        return;
    }
    dst->tracks_generated += src->tracks_generated;
    dst->tracks_processed += src->tracks_processed;
    dst->interactions += src->interactions;
    dst->brems_count += src->brems_count;
    dst->pair_count += src->pair_count;
    dst->deposits += src->deposits;
    dst->escapes += src->escapes;
    dst->below_threshold += src->below_threshold;
    dst->deposit_errors += src->deposit_errors;
    dst->deposited_energy += src->deposited_energy;
    dst->escaped_energy += src->escaped_energy;
    dst->rest_mass_energy += src->rest_mass_energy;
}

int worker_init(worker_t *w, const detector_t *geometry, detector_t *map,
                const physics_config_t *physics, uint64_t global_seed)
{
    if (w == NULL || geometry == NULL || map == NULL || physics == NULL) {
        return -1;
    }
    if (map->energy == NULL) {
        return -1;
    }
    if (!detector_same_geometry(geometry, map)) {
        return -1;
    }
    if (physics_config_validate(physics, NULL, 0) != 0) {
        return -1;
    }

    w->geometry = geometry;
    w->map = map;
    w->physics = physics;
    w->global_seed = global_seed;
    sim_stats_init(&w->stats);
    return 0;
}

static double clamp_coord(double value, double low, double high)
{
    if (value < low) {
        return low;
    }
    if (value > high) {
        return high;
    }
    return value;
}

/*
 * Deposit locally at the particle's current position.
 *
 * A failed deposit (which should be impossible for a particle inside the
 * detector) is counted both in `deposit_errors` and in `escaped_energy` so
 * that the energy balance remains closed while the anomaly stays visible.
 */
static void deposit_local(worker_t *w, const particle_t *p, double energy)
{
    if (!isfinite(energy) || energy < 0.0) {
        w->stats.deposit_errors++;
        return;
    }
    if (energy == 0.0) {
        return;
    }
    if (detector_deposit(w->map, p->x, p->y, p->z, energy) == 0) {
        w->stats.deposits++;
        w->stats.deposited_energy += energy;
    } else {
        w->stats.deposit_errors++;
        w->stats.escaped_energy += energy;
    }
}

/*
 * Construct a daughter particle from its parent at the current interaction
 * point.  The identifier and private RNG stream are derived from the parent
 * id, the parent's current interaction index, and the daughter slot.
 */
static particle_t make_daughter(const worker_t *w, const particle_t *parent,
                                particle_type_t type, double energy,
                                uint32_t slot)
{
    particle_t daughter;

    memset(&daughter, 0, sizeof(daughter));
    daughter.x = parent->x;
    daughter.y = parent->y;
    daughter.z = parent->z;
    daughter.ux = parent->ux;
    daughter.uy = parent->uy;
    daughter.uz = parent->uz;
    daughter.energy = energy;
    daughter.id = rng_derive_id(parent->id, parent->interactions, slot);
    daughter.event_id = parent->event_id;
    daughter.generation = parent->generation + 1U;
    daughter.interactions = 0;
    daughter.type = type;
    rng_seed_particle(&daughter.rng, w->global_seed, daughter.id);

    if (physics_is_trackable(w->physics, type, energy)) {
        physics_perturb_direction(&daughter.rng, w->physics, energy,
                                  &daughter.ux, &daughter.uy, &daughter.uz);
    }
    return daughter;
}

size_t transport_segment(worker_t *w, particle_t *p, particle_t *children,
                         size_t max_children)
{
    double s_interaction;
    double s_boundary;
    double step;
    size_t n_children = 0;

    if (w == NULL || p == NULL || children == NULL ||
        max_children < TRANSPORT_MAX_CHILDREN) {
        return 0;
    }

    w->stats.tracks_processed++;

    /* Locally absorb particles that enter below their tracking threshold. */
    if (!physics_is_trackable(w->physics, p->type, p->energy)) {
        w->stats.below_threshold++;
        deposit_local(w, p, p->energy);
        return 0;
    }

    s_interaction =
        physics_sample_distance(&p->rng, w->physics, p->type);
    s_boundary = detector_boundary_distance(w->geometry, p->x, p->y, p->z,
                                            p->ux, p->uy, p->uz);
    step = (s_boundary < s_interaction) ? s_boundary : s_interaction;

    p->x += step * p->ux;
    p->y += step * p->uy;
    p->z += step * p->uz;

    /* The boundary wins ties, matching the report's `s_bound <= s_int` rule. */
    if (s_boundary <= s_interaction) {
        p->x = clamp_coord(p->x, 0.0, w->geometry->lx);
        p->y = clamp_coord(p->y, 0.0, w->geometry->ly);
        p->z = clamp_coord(p->z, 0.0, w->geometry->lz);
        w->stats.escapes++;
        w->stats.escaped_energy += p->energy;
        return 0;
    }

    if (particle_is_charged(p->type)) {
        double z = physics_sample_brems_fraction(&p->rng, w->physics);
        double e_photon;
        double e_electron;

        physics_brems_split(p->energy, z, &e_photon, &e_electron);
        w->stats.interactions++;
        w->stats.brems_count++;

        /* Photon daughter: derive it from the parent before updating the
         * parent's interaction counter. */
        if (physics_is_trackable(w->physics, PARTICLE_PHOTON, e_photon)) {
            children[n_children++] =
                make_daughter(w, p, PARTICLE_PHOTON, e_photon, 0U);
            w->stats.tracks_generated++;
        } else {
            deposit_local(w, p, e_photon);
        }

        /* Continuing charged particle keeps its identifier and RNG stream. */
        p->energy = e_electron;
        p->interactions++;
        if (physics_is_trackable(w->physics, p->type, p->energy)) {
            physics_perturb_direction(&p->rng, w->physics, p->energy, &p->ux,
                                      &p->uy, &p->uz);
            children[n_children++] = *p;
            w->stats.tracks_generated++;
        } else {
            deposit_local(w, p, p->energy);
        }
        return n_children;
    }

    /* Photon: pair production above 2 m_e. */
    {
        const double threshold = physics_pair_threshold(w->physics);
        particle_type_t types[2] = {PARTICLE_ELECTRON, PARTICLE_POSITRON};
        double energies[2];
        double r;
        double rest;
        size_t i;

        if (!(p->energy > threshold)) {
            /* Defensive: validated configurations guarantee that trackable
             * photons exceed the pair threshold. */
            deposit_local(w, p, p->energy);
            return 0;
        }

        r = physics_sample_pair_sharing(&p->rng, w->physics);
        physics_pair_split(w->physics, p->energy, r, &energies[0],
                           &energies[1], &rest);
        w->stats.interactions++;
        w->stats.pair_count++;
        w->stats.rest_mass_energy += rest;

        for (i = 0; i < 2; ++i) {
            if (physics_is_trackable(w->physics, types[i], energies[i])) {
                children[n_children++] =
                    make_daughter(w, p, types[i], energies[i], (uint32_t)i);
                w->stats.tracks_generated++;
            } else {
                deposit_local(w, p, energies[i]);
            }
        }
        return n_children;
    }
}
