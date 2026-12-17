#include "transport.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static int same_particle(const particle_t *a, const particle_t *b)
{
    return a->x == b->x && a->y == b->y && a->z == b->z && a->ux == b->ux &&
           a->uy == b->uy && a->uz == b->uz && a->energy == b->energy &&
           a->id == b->id && a->event_id == b->event_id &&
           a->generation == b->generation &&
           a->interactions == b->interactions && a->type == b->type &&
           a->rng.state[0] == b->rng.state[0] &&
           a->rng.state[1] == b->rng.state[1] &&
           a->rng.state[2] == b->rng.state[2] &&
           a->rng.state[3] == b->rng.state[3];
}

static int setup_case(detector_t *geom, detector_t *map, physics_config_t *pc)
{
    physics_config_default(pc);
    if (detector_init_geometry(geom, 10, 10, 10, 1.0, 1.0, 1.0) != 0) {
        return -1;
    }
    if (detector_init(map, 10, 10, 10, 1.0, 1.0, 1.0) != 0) {
        detector_free(geom);
        return -1;
    }
    return 0;
}

static void teardown_case(detector_t *geom, detector_t *map)
{
    detector_free(geom);
    detector_free(map);
}

static double energy_balance(const worker_t *w, const particle_t *p,
                             const particle_t *children, size_t n_children)
{
    double sum = w->stats.deposited_energy + w->stats.escaped_energy +
                 w->stats.rest_mass_energy;
    size_t i;

    (void)p;
    for (i = 0; i < n_children; ++i) {
        sum += children[i].energy;
    }
    return sum;
}

static int test_below_threshold_deposit(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    size_t i;
    size_t j;
    size_t k;
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 1234) == 0);
    TEST_ASSERT(detector_voxel_at(&geom, 5.5, 5.5, 5.5, &i, &j, &k) == 0);

    /* Electron below Ecut. */
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 0.0005, 7, 1234) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.tracks_processed == 1);
    TEST_ASSERT(w.stats.tracks_generated == 0);
    TEST_ASSERT(w.stats.below_threshold == 1);
    TEST_ASSERT(w.stats.deposits == 1);
    TEST_ASSERT(w.stats.interactions == 0);
    TEST_ASSERT(w.stats.escapes == 0);
    TEST_ASSERT(w.stats.deposit_errors == 0);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.0005, 0.0);
    TEST_ASSERT_NEAR(w.stats.escaped_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(detector_total(&map), 0.0005, 0.0);
    TEST_ASSERT_NEAR(map.energy[detector_index(&map, i, j, k)], 0.0005, 0.0);

    /* Photon below photon_threshold. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 1234) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_PHOTON, 5.5, 5.5, 5.5, 0.0,
                                      0.0, 1.0, 0.005, 7, 1234) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.below_threshold == 1);
    TEST_ASSERT(w.stats.deposits == 1);
    TEST_ASSERT_NEAR(detector_total(&map), 0.005, 0.0);

    /* Positron below Ecut. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 1234) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_POSITRON, 5.5, 5.5, 5.5, 0.0,
                                      0.0, 1.0, 0.0009, 7, 1234) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.below_threshold == 1);
    TEST_ASSERT_NEAR(detector_total(&map), 0.0009, 0.0);

    teardown_case(&geom, &map);
    return 0;
}

static int test_boundary_escape(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    pc.radiation_length = 1e9; /* effectively no interaction in the box */
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 99) == 0);

    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      1.0, 0.0, 0.0, 1.0, 1, 99) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.tracks_processed == 1);
    TEST_ASSERT(w.stats.escapes == 1);
    TEST_ASSERT(w.stats.interactions == 0);
    TEST_ASSERT(w.stats.deposits == 0);
    TEST_ASSERT_NEAR(w.stats.escaped_energy, 1.0, 0.0);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(detector_total(&map), 0.0, 0.0);
    TEST_ASSERT_NEAR(p.x, 10.0, 0.0);
    TEST_ASSERT_NEAR(p.y, 5.5, 0.0);
    TEST_ASSERT_NEAR(p.z, 5.5, 0.0);

    /* Photon escapes as well. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 99) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_PHOTON, 5.5, 5.5, 5.5, 0.0,
                                      1.0, 0.0, 2.0, 2, 99) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.escapes == 1);
    TEST_ASSERT_NEAR(w.stats.escaped_energy, 2.0, 0.0);
    TEST_ASSERT_NEAR(p.y, 10.0, 0.0);

    /* On the exit face moving outward: immediate escape at distance zero. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 99) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 10.0, 5.5, 5.5,
                                      1.0, 0.0, 0.0, 1.0, 3, 99) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.escapes == 1);
    TEST_ASSERT_NEAR(p.x, 10.0, 0.0);

    teardown_case(&geom, &map);
    return 0;
}

static int test_bremsstrahlung_trackable(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    uint64_t parent_id;
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    pc.radiation_length = 1e-6;
    pc.zmin = 0.3;
    pc.zmax = 0.3000001;
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 12345) == 0);

    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 10.0, 3, 12345) == 0);
    parent_id = p.id;
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);

    TEST_ASSERT(n == 2);
    TEST_ASSERT(w.stats.tracks_processed == 1);
    TEST_ASSERT(w.stats.tracks_generated == 2);
    TEST_ASSERT(w.stats.interactions == 1);
    TEST_ASSERT(w.stats.brems_count == 1);
    TEST_ASSERT(w.stats.pair_count == 0);
    TEST_ASSERT(w.stats.deposits == 0);
    TEST_ASSERT(w.stats.escapes == 0);
    TEST_ASSERT(w.stats.deposit_errors == 0);
    TEST_ASSERT_NEAR(w.stats.rest_mass_energy, 0.0, 0.0);

    /* Photon daughter. */
    TEST_ASSERT(children[0].type == PARTICLE_PHOTON);
    TEST_ASSERT_NEAR(children[0].energy, 3.0, 2e-6);
    TEST_ASSERT(children[0].id == rng_derive_id(parent_id, 0, 0));
    TEST_ASSERT(children[0].generation == 1);
    TEST_ASSERT(children[0].interactions == 0);
    TEST_ASSERT(children[0].event_id == 3);
    TEST_ASSERT_NEAR(children[0].x, p.x, 0.0);
    TEST_ASSERT_NEAR(children[0].y, p.y, 0.0);
    TEST_ASSERT_NEAR(children[0].z, p.z, 0.0);

    /* Continuing electron keeps its id, increments its interaction count. */
    TEST_ASSERT(children[1].type == PARTICLE_ELECTRON);
    TEST_ASSERT_NEAR(children[1].energy, 7.0, 2e-6);
    TEST_ASSERT(children[1].id == parent_id);
    TEST_ASSERT(children[1].generation == 0);
    TEST_ASSERT(children[1].interactions == 1);
    TEST_ASSERT(same_particle(&children[1], &p));
    TEST_ASSERT_NEAR(p.energy, 7.0, 2e-6);

    /* Both directions remain unit vectors. */
    TEST_ASSERT_NEAR(sqrt(children[0].ux * children[0].ux +
                          children[0].uy * children[0].uy +
                          children[0].uz * children[0].uz),
                     1.0, 1e-12);
    TEST_ASSERT_NEAR(sqrt(children[1].ux * children[1].ux +
                          children[1].uy * children[1].uy +
                          children[1].uz * children[1].uz),
                     1.0, 1e-12);

    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 10.0, 1e-12);

    teardown_case(&geom, &map);

    /* Determinism: a fresh run with the same inputs matches field-by-field. */
    {
        detector_t geom2;
        detector_t map2;
        physics_config_t pc2;
        worker_t w2;
        particle_t p2;
        particle_t children2[TRANSPORT_MAX_CHILDREN];
        size_t n2;

        TEST_ASSERT(setup_case(&geom2, &map2, &pc2) == 0);
        pc2.radiation_length = 1e-6;
        pc2.zmin = 0.3;
        pc2.zmax = 0.3000001;
        TEST_ASSERT(worker_init(&w2, &geom2, &map2, &pc2, 12345) == 0);
        TEST_ASSERT(particle_init_primary(&p2, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                          0.0, 0.0, 1.0, 10.0, 3, 12345) == 0);
        n2 = transport_segment(&w2, &p2, children2, TRANSPORT_MAX_CHILDREN);
        TEST_ASSERT(n2 == n);
        TEST_ASSERT(same_particle(&children[0], &children2[0]));
        TEST_ASSERT(same_particle(&children[1], &children2[1]));
        TEST_ASSERT(same_particle(&p, &p2));
        TEST_ASSERT(memcmp(&w.stats, &w2.stats, sizeof(w.stats)) == 0);
        teardown_case(&geom2, &map2);
    }
    return 0;
}

static int test_bremsstrahlung_below_threshold(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    pc.radiation_length = 1e-6;
    pc.zmin = 0.3;
    pc.zmax = 0.3000001;

    /* Photon below threshold, electron above Ecut: one child + one deposit. */
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 555) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 0.0015, 1, 555) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 1);
    TEST_ASSERT(children[0].type == PARTICLE_ELECTRON);
    TEST_ASSERT_NEAR(children[0].energy, 0.00105, 1e-8);
    TEST_ASSERT(children[0].interactions == 1);
    TEST_ASSERT(w.stats.tracks_generated == 1);
    TEST_ASSERT(w.stats.deposits == 1);
    TEST_ASSERT(w.stats.interactions == 1);
    TEST_ASSERT(w.stats.brems_count == 1);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.00045, 1e-8);
    TEST_ASSERT_NEAR(detector_total(&map), w.stats.deposited_energy, 1e-15);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 0.0015, 1e-12);

    /* Both products below threshold: two deposits, no children. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 555) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 0.0012, 2, 555) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.tracks_generated == 0);
    TEST_ASSERT(w.stats.deposits == 2);
    TEST_ASSERT(w.stats.interactions == 1);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.0012, 1e-12);
    TEST_ASSERT_NEAR(detector_total(&map), 0.0012, 1e-12);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 0.0012, 1e-12);

    /* Electron below Ecut, photon above a lowered photon threshold. */
    detector_reset(&map);
    pc.zmin = 0.9;
    pc.zmax = 0.9000001;
    pc.photon_threshold = 0.002;
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 556) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 0.01, 3, 556) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 1);
    TEST_ASSERT(children[0].type == PARTICLE_PHOTON);
    TEST_ASSERT_NEAR(children[0].energy, 0.009, 1e-8);
    TEST_ASSERT(w.stats.tracks_generated == 1);
    TEST_ASSERT(w.stats.deposits == 1);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.001, 1e-8);
    TEST_ASSERT_NEAR(detector_total(&map), w.stats.deposited_energy, 1e-15);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 0.01, 1e-12);

    teardown_case(&geom, &map);
    return 0;
}

static int test_positron_bremsstrahlung(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    pc.radiation_length = 1e-6;
    pc.zmin = 0.3;
    pc.zmax = 0.3000001;
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 12345) == 0);
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_POSITRON, 5.5, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 10.0, 3, 12345) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 2);
    TEST_ASSERT(children[0].type == PARTICLE_PHOTON);
    TEST_ASSERT(children[1].type == PARTICLE_POSITRON);
    TEST_ASSERT(w.stats.brems_count == 1);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 10.0, 1e-12);
    teardown_case(&geom, &map);
    return 0;
}

static int test_pair_production(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    particle_t first_children[TRANSPORT_MAX_CHILDREN];
    sim_stats_t first_stats;
    uint64_t parent_id;
    double available;
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    pc.radiation_length = 1e-6;
    pc.pair_rmin = 0.25;
    pc.pair_rmax = 0.2500001;
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 777) == 0);

    TEST_ASSERT(particle_init_primary(&p, PARTICLE_PHOTON, 5.5, 5.5, 5.5, 0.0,
                                      0.0, 1.0, 10.0, 4, 777) == 0);
    parent_id = p.id;
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    available = 10.0 - 2.0 * pc.electron_mass;

    TEST_ASSERT(n == 2);
    TEST_ASSERT(w.stats.tracks_processed == 1);
    TEST_ASSERT(w.stats.tracks_generated == 2);
    TEST_ASSERT(w.stats.interactions == 1);
    TEST_ASSERT(w.stats.pair_count == 1);
    TEST_ASSERT(w.stats.brems_count == 0);
    TEST_ASSERT(w.stats.deposits == 0);
    TEST_ASSERT(w.stats.escapes == 0);
    TEST_ASSERT_NEAR(w.stats.rest_mass_energy, 2.0 * pc.electron_mass, 1e-15);

    TEST_ASSERT(children[0].type == PARTICLE_ELECTRON);
    TEST_ASSERT(children[1].type == PARTICLE_POSITRON);
    TEST_ASSERT_NEAR(children[0].energy, 0.25 * available, 2e-6);
    TEST_ASSERT_NEAR(children[1].energy, 0.75 * available, 2e-6);
    TEST_ASSERT(children[0].id == rng_derive_id(parent_id, 0, 0));
    TEST_ASSERT(children[1].id == rng_derive_id(parent_id, 0, 1));
    TEST_ASSERT(children[0].generation == 1);
    TEST_ASSERT(children[1].generation == 1);
    TEST_ASSERT(children[0].interactions == 0);
    TEST_ASSERT(children[1].interactions == 0);
    TEST_ASSERT(children[0].event_id == 4);
    TEST_ASSERT(children[1].event_id == 4);
    TEST_ASSERT(children[0].id != children[1].id);
    TEST_ASSERT_NEAR(sqrt(children[0].ux * children[0].ux +
                          children[0].uy * children[0].uy +
                          children[0].uz * children[0].uz),
                     1.0, 1e-12);
    TEST_ASSERT_NEAR(sqrt(children[1].ux * children[1].ux +
                          children[1].uy * children[1].uy +
                          children[1].uz * children[1].uz),
                     1.0, 1e-12);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n), 10.0, 1e-12);
    first_children[0] = children[0];
    first_children[1] = children[1];
    first_stats = w.stats;

    /* One daughter below Ecut (lower photon threshold so the photon is
     * trackable). */
    detector_reset(&map);
    pc.photon_threshold = 2.0 * pc.electron_mass;
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 777) == 0);
    TEST_ASSERT(particle_init_primary(
                    &p, PARTICLE_PHOTON, 5.5, 5.5, 5.5, 0.0, 0.0, 1.0,
                    2.0 * pc.electron_mass + 0.0015, 5, 777) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 1);
    TEST_ASSERT(children[0].type == PARTICLE_POSITRON);
    TEST_ASSERT_NEAR(children[0].energy, 0.001125, 1e-9);
    TEST_ASSERT(w.stats.tracks_generated == 1);
    TEST_ASSERT(w.stats.deposits == 1);
    TEST_ASSERT(w.stats.pair_count == 1);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.000375, 1e-9);
    TEST_ASSERT_NEAR(w.stats.rest_mass_energy, 2.0 * pc.electron_mass, 1e-15);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n),
                     2.0 * pc.electron_mass + 0.0015, 1e-12);

    /* Both daughters below Ecut. */
    detector_reset(&map);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 777) == 0);
    TEST_ASSERT(particle_init_primary(
                    &p, PARTICLE_PHOTON, 5.5, 5.5, 5.5, 0.0, 0.0, 1.0,
                    2.0 * pc.electron_mass + 0.0005, 6, 777) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.tracks_generated == 0);
    TEST_ASSERT(w.stats.deposits == 2);
    TEST_ASSERT(w.stats.pair_count == 1);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.0005, 1e-9);
    TEST_ASSERT_NEAR(w.stats.rest_mass_energy, 2.0 * pc.electron_mass, 1e-15);
    TEST_ASSERT_NEAR(energy_balance(&w, &p, children, n),
                     2.0 * pc.electron_mass + 0.0005, 1e-12);

    teardown_case(&geom, &map);

    /* Determinism of the full two-daughter case. */
    {
        detector_t geom2;
        detector_t map2;
        physics_config_t pc2;
        worker_t w2;
        particle_t p2;
        particle_t children2[TRANSPORT_MAX_CHILDREN];
        size_t n2;

        TEST_ASSERT(setup_case(&geom2, &map2, &pc2) == 0);
        pc2.radiation_length = 1e-6;
        pc2.pair_rmin = 0.25;
        pc2.pair_rmax = 0.2500001;
        TEST_ASSERT(worker_init(&w2, &geom2, &map2, &pc2, 777) == 0);
        TEST_ASSERT(particle_init_primary(&p2, PARTICLE_PHOTON, 5.5, 5.5, 5.5,
                                          0.0, 0.0, 1.0, 10.0, 4, 777) == 0);
        n2 = transport_segment(&w2, &p2, children2, TRANSPORT_MAX_CHILDREN);
        TEST_ASSERT(n2 == 2);
        TEST_ASSERT(same_particle(&first_children[0], &children2[0]));
        TEST_ASSERT(same_particle(&first_children[1], &children2[1]));
        TEST_ASSERT(memcmp(&first_stats, &w2.stats, sizeof(first_stats)) == 0);
        teardown_case(&geom2, &map2);
    }
    return 0;
}

static int test_deposit_error(void)
{
    detector_t geom;
    detector_t map;
    physics_config_t pc;
    worker_t w;
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    size_t n;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 1) == 0);
    /* Outside the box and below threshold: deposit must fail and be flagged. */
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, -1.0, 5.5, 5.5,
                                      0.0, 0.0, 1.0, 0.0005, 0, 1) == 0);
    n = transport_segment(&w, &p, children, TRANSPORT_MAX_CHILDREN);
    TEST_ASSERT(n == 0);
    TEST_ASSERT(w.stats.below_threshold == 1);
    TEST_ASSERT(w.stats.deposit_errors == 1);
    TEST_ASSERT(w.stats.deposits == 0);
    TEST_ASSERT_NEAR(w.stats.deposited_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(w.stats.escaped_energy, 0.0005, 0.0);
    TEST_ASSERT_NEAR(detector_total(&map), 0.0, 0.0);
    teardown_case(&geom, &map);
    return 0;
}

static int test_worker_init_validation(void)
{
    detector_t geom;
    detector_t map;
    detector_t geom_only;
    detector_t small;
    physics_config_t pc;
    worker_t w;

    TEST_ASSERT(setup_case(&geom, &map, &pc) == 0);
    TEST_ASSERT(detector_init_geometry(&geom_only, 10, 10, 10, 1.0, 1.0, 1.0) ==
                0);
    TEST_ASSERT(detector_init(&small, 5, 5, 5, 1.0, 1.0, 1.0) == 0);

    TEST_ASSERT(worker_init(NULL, &geom, &map, &pc, 1) == -1);
    TEST_ASSERT(worker_init(&w, &geom, &geom_only, &pc, 1) == -1);
    TEST_ASSERT(worker_init(&w, &geom, &small, &pc, 1) == -1);
    TEST_ASSERT(worker_init(&w, &geom, &map, NULL, 1) == -1);

    {
        physics_config_t bad = pc;
        bad.ecut = 0.0;
        TEST_ASSERT(worker_init(&w, &geom, &map, &bad, 1) == -1);
    }

    TEST_ASSERT(worker_init(&w, &geom, &map, &pc, 1) == 0);
    TEST_ASSERT(w.stats.tracks_processed == 0);
    TEST_ASSERT(w.stats.deposited_energy == 0.0);

    detector_free(&geom_only);
    detector_free(&small);
    teardown_case(&geom, &map);
    return 0;
}

static int test_null_arguments(void)
{
    particle_t p;
    particle_t children[TRANSPORT_MAX_CHILDREN];
    worker_t w;

    memset(&w, 0, sizeof(w));
    TEST_ASSERT(particle_init_primary(&p, PARTICLE_ELECTRON, 0, 0, 0, 0, 0, 1,
                                      1.0, 0, 0) == 0);
    TEST_ASSERT(transport_segment(NULL, &p, children,
                                  TRANSPORT_MAX_CHILDREN) == 0);
    TEST_ASSERT(transport_segment(&w, NULL, children,
                                  TRANSPORT_MAX_CHILDREN) == 0);
    TEST_ASSERT(transport_segment(&w, &p, NULL, TRANSPORT_MAX_CHILDREN) == 0);
    TEST_ASSERT(transport_segment(&w, &p, children, 1) == 0);
    return 0;
}

int main(void)
{
    TEST_RUN(test_below_threshold_deposit);
    TEST_RUN(test_boundary_escape);
    TEST_RUN(test_bremsstrahlung_trackable);
    TEST_RUN(test_bremsstrahlung_below_threshold);
    TEST_RUN(test_positron_bremsstrahlung);
    TEST_RUN(test_pair_production);
    TEST_RUN(test_deposit_error);
    TEST_RUN(test_worker_init_validation);
    TEST_RUN(test_null_arguments);

    printf("all transport tests passed\n");
    return 0;
}
