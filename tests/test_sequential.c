#include "sim.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static void quiet_config(sim_config_t *cfg, size_t nx, size_t ny, size_t nz,
                         double size)
{
    sim_config_default(cfg);
    cfg->nx = nx;
    cfg->ny = ny;
    cfg->nz = nz;
    cfg->dx = size;
    cfg->dy = size;
    cfg->dz = size;
    cfg->x0 = 0.5 * (double)nx * size;
    cfg->y0 = 0.5 * (double)ny * size;
    cfg->z0 = 0.0;
    cfg->ux0 = 0.0;
    cfg->uy0 = 0.0;
    cfg->uz0 = 1.0;
}

static int maps_equal(const detector_t *a, const detector_t *b)
{
    size_t count = a->nx * a->ny * a->nz;

    return a->nx == b->nx && a->ny == b->ny && a->nz == b->nz &&
           memcmp(a->energy, b->energy, count * sizeof(double)) == 0;
}

static int test_free_streaming_escape(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;

    quiet_config(&cfg, 4, 4, 8, 0.5);
    cfg.n_primaries = 25;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;
    cfg.seed = 4242;
    cfg.physics.radiation_length = 1e6;
    cfg.physics.brems_length_factor = 1e6;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 2) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 2) == 0);
    TEST_ASSERT(res.worker_capacity == 2);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(res.mode == SIM_MODE_SEQUENTIAL);
    TEST_ASSERT(res.n_workers == 1);
    TEST_ASSERT(res.worker_capacity == 2);
    TEST_ASSERT(res.n_primaries == 25);
    TEST_ASSERT(res.seed == 4242);

    TEST_ASSERT(res.stats.tracks_generated == 25);
    TEST_ASSERT(res.stats.tracks_processed == 25);
    TEST_ASSERT(res.stats.interactions == 0);
    TEST_ASSERT(res.stats.brems_count == 0);
    TEST_ASSERT(res.stats.pair_count == 0);
    TEST_ASSERT(res.stats.deposits == 0);
    TEST_ASSERT(res.stats.escapes == 25);
    TEST_ASSERT(res.stats.below_threshold == 0);
    TEST_ASSERT(res.stats.deposit_errors == 0);
    TEST_ASSERT(res.deposit_errors == 0);

    TEST_ASSERT_NEAR(res.initial_energy, 25.0, 1e-12);
    TEST_ASSERT_NEAR(res.deposited_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.escaped_energy, 25.0, 1e-12);
    TEST_ASSERT_NEAR(res.rest_mass_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.conservation_error, 0.0, 1e-12);
    TEST_ASSERT_NEAR(res.conservation_relative_error, 0.0, 1e-15);
    TEST_ASSERT_NEAR(detector_total(&res.map), 0.0, 0.0);

    TEST_ASSERT(res.time_transport >= 0.0);
    TEST_ASSERT(res.time_total >= res.time_transport);
    TEST_ASSERT_NEAR(res.time_worker_create, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.time_reduction, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.worker_busy[0], res.time_transport, 0.0);
    TEST_ASSERT(res.worker_tracks[0] == 25);
    TEST_ASSERT(res.worker_tracks[1] == 0);
    TEST_ASSERT_NEAR(res.load_imbalance, 1.0, 0.0);

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_local_deposition_of_below_threshold_primaries(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    size_t i;
    size_t j;
    size_t k;

    quiet_config(&cfg, 4, 4, 8, 0.5);
    cfg.n_primaries = 6;
    cfg.energy_min = 0.0005; /* below Ecut = 0.001 GeV */
    cfg.energy_max = 0.0005;
    cfg.seed = 7;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(res.stats.tracks_generated == 6);
    TEST_ASSERT(res.stats.tracks_processed == 6);
    TEST_ASSERT(res.stats.below_threshold == 6);
    TEST_ASSERT(res.stats.deposits == 6);
    TEST_ASSERT(res.stats.interactions == 0);
    TEST_ASSERT(res.stats.escapes == 0);
    TEST_ASSERT(res.stats.deposit_errors == 0);

    TEST_ASSERT(detector_voxel_at(&res.map, cfg.x0, cfg.y0, cfg.z0, &i, &j,
                                  &k) == 0);
    TEST_ASSERT_NEAR(res.map.energy[detector_index(&res.map, i, j, k)], 0.003,
                     1e-15);
    TEST_ASSERT_NEAR(res.deposited_energy, 0.003, 1e-15);
    TEST_ASSERT_NEAR(res.escaped_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.rest_mass_energy, 0.0, 0.0);
    TEST_ASSERT_NEAR(res.conservation_error, 0.0, 1e-15);

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_shower_conservation_and_accounting(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;

    quiet_config(&cfg, 16, 16, 32, 0.5);
    cfg.n_primaries = 12;
    cfg.energy_min = 2.0;
    cfg.energy_max = 2.0;
    cfg.seed = 2024;
    cfg.physics.ecut = 0.005;
    cfg.physics.photon_threshold = 0.01;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(res.deposit_errors == 0);
    TEST_ASSERT(res.stats.deposit_errors == 0);
    TEST_ASSERT_NEAR(res.initial_energy, 24.0, 1e-12);
    TEST_ASSERT(res.stats.tracks_generated == res.stats.tracks_processed);
    TEST_ASSERT(res.stats.tracks_processed > 12);
    TEST_ASSERT(res.stats.interactions > 0);
    TEST_ASSERT(res.stats.brems_count > 0);
    TEST_ASSERT(res.stats.pair_count > 0);
    TEST_ASSERT(res.stats.interactions ==
                res.stats.brems_count + res.stats.pair_count);
    TEST_ASSERT(res.stats.escapes + res.stats.below_threshold <=
                res.stats.tracks_processed);
    TEST_ASSERT(res.stats.rest_mass_energy > 0.0);
    TEST_ASSERT(res.deposited_energy > 0.0);
    TEST_ASSERT(res.escaped_energy >= 0.0);
    TEST_ASSERT(res.deposited_energy + res.escaped_energy <= 24.0 + 1e-9);

    TEST_ASSERT(res.conservation_error < 1e-9);
    TEST_ASSERT(res.conservation_relative_error < 1e-10);
    TEST_ASSERT_NEAR(res.deposited_energy + res.escaped_energy +
                         res.rest_mass_energy,
                     res.initial_energy, 1e-9);
    TEST_ASSERT_NEAR(detector_total(&res.map), res.deposited_energy, 1e-12);
    TEST_ASSERT(res.worker_tracks[0] == res.stats.tracks_processed);
    TEST_ASSERT_NEAR(res.worker_busy[0], res.time_transport, 0.0);
    TEST_ASSERT_NEAR(res.load_imbalance, 1.0, 0.0);

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_photon_primary_shower(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;

    quiet_config(&cfg, 16, 16, 32, 0.5);
    cfg.primary_type = PARTICLE_PHOTON;
    cfg.n_primaries = 8;
    cfg.energy_min = 3.0;
    cfg.energy_max = 3.0;
    cfg.seed = 99;
    cfg.physics.ecut = 0.005;
    cfg.physics.photon_threshold = 0.01;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(res.deposit_errors == 0);
    TEST_ASSERT(res.stats.tracks_processed > 8);
    TEST_ASSERT(res.stats.pair_count > 0);
    TEST_ASSERT(res.conservation_relative_error < 1e-10);
    TEST_ASSERT(res.stats.rest_mass_energy > 0.0);
    TEST_ASSERT_NEAR(res.initial_energy, 24.0, 1e-12);

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_repeatability_and_seed_sensitivity(void)
{
    sim_config_t cfg;
    sim_context_t ctx1;
    sim_context_t ctx2;
    sim_result_t res1;
    sim_result_t res2;

    quiet_config(&cfg, 12, 12, 24, 0.5);
    cfg.n_primaries = 6;
    cfg.energy_min = 1.5;
    cfg.energy_max = 1.5;
    cfg.seed = 31415;
    cfg.physics.ecut = 0.005;
    cfg.physics.photon_threshold = 0.01;

    TEST_ASSERT(sim_context_init(&ctx1, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res1, &ctx1, 1) == 0);
    TEST_ASSERT(sim_result_init(&res2, &ctx1, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx1, &res1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx1, &res2) == 0);

    /* Same context and result reused: bitwise identical outcome. */
    TEST_ASSERT(maps_equal(&res1.map, &res2.map));
    TEST_ASSERT(memcmp(&res1.stats, &res2.stats, sizeof(res1.stats)) == 0);
    TEST_ASSERT(res1.conservation_error == res2.conservation_error);
    TEST_ASSERT(res1.deposited_energy == res2.deposited_energy);
    sim_result_free(&res2); /* reused below for a different seed */

    /* Fresh context with the same seed: still bitwise identical. */
    {
        sim_result_t res3;
        TEST_ASSERT(sim_context_init(&ctx2, &cfg, 1) == 0);
        TEST_ASSERT(sim_result_init(&res3, &ctx2, 1) == 0);
        TEST_ASSERT(sim_run_sequential(&ctx2, &res3) == 0);
        TEST_ASSERT(maps_equal(&res1.map, &res3.map));
        TEST_ASSERT(memcmp(&res1.stats, &res3.stats, sizeof(res1.stats)) == 0);
        sim_result_free(&res3);
        sim_context_free(&ctx2);
    }

    /* A different seed changes the shower (stats and/or map). */
    cfg.seed = 31416;
    TEST_ASSERT(sim_context_init(&ctx2, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res2, &ctx2, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx2, &res2) == 0);
    TEST_ASSERT(memcmp(&res1.stats, &res2.stats, sizeof(res1.stats)) != 0 ||
                !maps_equal(&res1.map, &res2.map));
    TEST_ASSERT(res2.conservation_relative_error < 1e-10);

    sim_result_free(&res2);
    sim_result_free(&res1);
    sim_context_free(&ctx2);
    sim_context_free(&ctx1);
    return 0;
}

static int test_heterogeneous_workload(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    double expected = 0.0;
    uint64_t ev;

    quiet_config(&cfg, 16, 16, 32, 0.5);
    cfg.n_primaries = 10;
    cfg.energy_min = 0.5;
    cfg.energy_max = 5.0;
    cfg.heterogeneous = 1;
    cfg.seed = 2718;
    cfg.physics.ecut = 0.005;
    cfg.physics.photon_threshold = 0.01;

    for (ev = 0; ev < cfg.n_primaries; ++ev) {
        expected += sim_event_energy(&cfg, ev);
    }

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT_NEAR(ctx.initial_energy, expected, 1e-9);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(res.deposit_errors == 0);
    TEST_ASSERT_NEAR(res.initial_energy, expected, 1e-9);
    TEST_ASSERT(res.conservation_relative_error < 1e-10);
    TEST_ASSERT(res.stats.tracks_processed > 10);

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_invalid_arguments(void)
{
    sim_config_t cfg;
    sim_config_t cfg_small;
    sim_context_t ctx;
    sim_context_t ctx_small;
    sim_result_t res;
    sim_result_t res_small;
    sim_result_t empty;
    detector_t *saved_maps;

    quiet_config(&cfg, 8, 8, 16, 0.5);
    cfg.n_primaries = 2;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);

    TEST_ASSERT(sim_run_sequential(NULL, &res) == -1);
    TEST_ASSERT(sim_run_sequential(&ctx, NULL) == -1);

    memset(&empty, 0, sizeof(empty));
    TEST_ASSERT(sim_run_sequential(&ctx, &empty) == -1);

    /* Result with a different geometry. */
    quiet_config(&cfg_small, 4, 4, 4, 0.5);
    cfg_small.n_primaries = 2;
    cfg_small.energy_min = 1.0;
    cfg_small.energy_max = 1.0;
    TEST_ASSERT(sim_context_init(&ctx_small, &cfg_small, 1) == 0);
    TEST_ASSERT(sim_result_init(&res_small, &ctx_small, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res_small) == -1);
    sim_result_free(&res_small);

    /* Result allocated without any worker slots. */
    memset(&res_small, 0, sizeof(res_small));
    TEST_ASSERT(detector_init(&res_small.map, cfg.nx, cfg.ny, cfg.nz, cfg.dx,
                              cfg.dy, cfg.dz) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res_small) == -1);
    detector_free(&res_small.map);

    /* Context without private maps. */
    saved_maps = ctx.maps;
    ctx.maps = NULL;
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == -1);
    ctx.maps = saved_maps;
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    sim_result_free(&res);
    sim_context_free(&ctx_small);
    sim_context_free(&ctx);
    return 0;
}

int main(void)
{
    TEST_RUN(test_free_streaming_escape);
    TEST_RUN(test_local_deposition_of_below_threshold_primaries);
    TEST_RUN(test_shower_conservation_and_accounting);
    TEST_RUN(test_photon_primary_shower);
    TEST_RUN(test_repeatability_and_seed_sensitivity);
    TEST_RUN(test_heterogeneous_workload);
    TEST_RUN(test_invalid_arguments);

    printf("all sequential tests passed\n");
    return 0;
}
