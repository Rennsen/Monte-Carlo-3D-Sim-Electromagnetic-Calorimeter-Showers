#include "sim.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "test_util.h"

static void base_config(sim_config_t *cfg)
{
    sim_config_default(cfg);
    cfg->nx = 16;
    cfg->ny = 16;
    cfg->nz = 32;
    cfg->dx = 0.5;
    cfg->dy = 0.5;
    cfg->dz = 0.5;
    cfg->x0 = 4.0;
    cfg->y0 = 4.0;
    cfg->z0 = 0.0;
    cfg->n_primaries = 25;
    cfg->energy_min = 2.0;
    cfg->energy_max = 2.0;
    cfg->seed = 2024;
    cfg->physics.ecut = 0.005;
    cfg->physics.photon_threshold = 0.01;
}

static int stats_counts_equal(const sim_stats_t *a, const sim_stats_t *b)
{
    return a->tracks_generated == b->tracks_generated &&
           a->tracks_processed == b->tracks_processed &&
           a->interactions == b->interactions &&
           a->brems_count == b->brems_count &&
           a->pair_count == b->pair_count && a->deposits == b->deposits &&
           a->escapes == b->escapes &&
           a->below_threshold == b->below_threshold &&
           a->deposit_errors == b->deposit_errors;
}

static int near_tol(double a, double b, double rel, double abs_tol)
{
    return fabs(a - b) <= abs_tol + rel * fmax(fabs(a), fabs(b));
}

static int verify_static_result(const sim_config_t *cfg, unsigned int threads,
                                const sim_result_t *seq,
                                const sim_result_t *par)
{
    size_t n_voxels;
    size_t idx;
    size_t k;
    uint64_t sum_tracks = 0;
    double max_busy = 0.0;
    double sum_busy = 0.0;

    TEST_ASSERT(par->mode == SIM_MODE_STATIC);
    TEST_ASSERT(par->n_workers == (size_t)threads);
    TEST_ASSERT(par->worker_capacity >= (size_t)threads);
    TEST_ASSERT(par->n_primaries == cfg->n_primaries);
    TEST_ASSERT(par->seed == cfg->seed);
    TEST_ASSERT(par->deposit_errors == 0);
    TEST_ASSERT(par->stats.deposit_errors == 0);
    TEST_ASSERT(stats_counts_equal(&seq->stats, &par->stats));

    TEST_ASSERT_NEAR(par->initial_energy, seq->initial_energy, 0.0);
    TEST_ASSERT(near_tol(par->deposited_energy, seq->deposited_energy, 1e-12,
                         1e-12));
    TEST_ASSERT(near_tol(par->escaped_energy, seq->escaped_energy, 1e-12,
                         1e-12));
    TEST_ASSERT(near_tol(par->rest_mass_energy, seq->rest_mass_energy, 1e-12,
                         1e-12));
    TEST_ASSERT(par->stats.tracks_generated == par->stats.tracks_processed);
    TEST_ASSERT(par->stats.interactions ==
                par->stats.brems_count + par->stats.pair_count);
    TEST_ASSERT(par->conservation_error <=
                1e-10 * par->initial_energy + 1e-12);
    TEST_ASSERT(par->conservation_relative_error <= 1e-10);
    TEST_ASSERT_NEAR(par->deposited_energy, detector_total(&par->map), 1e-12);

    n_voxels = detector_voxel_count(&seq->map);
    TEST_ASSERT(n_voxels == detector_voxel_count(&par->map));
    TEST_ASSERT(detector_same_geometry(&seq->map, &par->map));
    for (idx = 0; idx < n_voxels; ++idx) {
        double a = seq->map.energy[idx];
        double b = par->map.energy[idx];
        TEST_ASSERT(fabs(a - b) <= 1e-12 * (1.0 + fabs(a) + fabs(b)));
    }

    TEST_ASSERT(par->time_worker_create >= 0.0);
    TEST_ASSERT(par->time_transport >= 0.0);
    TEST_ASSERT(par->time_reduction >= 0.0);
    TEST_ASSERT(par->time_total + 1e-12 >= par->time_worker_create);
    TEST_ASSERT(par->time_total + 1e-12 >= par->time_transport);
    TEST_ASSERT(par->time_total + 1e-12 >= par->time_reduction);

    for (k = 0; k < (size_t)threads; ++k) {
        uint64_t start =
            ((uint64_t)k * (uint64_t)cfg->n_primaries) / (uint64_t)threads;
        uint64_t end = ((uint64_t)(k + 1U) * (uint64_t)cfg->n_primaries) /
                       (uint64_t)threads;

        TEST_ASSERT(isfinite(par->worker_busy[k]));
        TEST_ASSERT(par->worker_busy[k] >= 0.0);
        TEST_ASSERT(isfinite(par->worker_busy[k]));
        if (end > start) {
            TEST_ASSERT(par->worker_tracks[k] > 0);
        } else {
            TEST_ASSERT(par->worker_tracks[k] == 0);
        }
        sum_tracks += par->worker_tracks[k];
        if (par->worker_busy[k] > max_busy) {
            max_busy = par->worker_busy[k];
        }
        sum_busy += par->worker_busy[k];
    }
    TEST_ASSERT(sum_tracks == par->stats.tracks_processed);

    {
        double mean_busy = sum_busy / (double)threads;
        if (mean_busy > 0.0) {
            double expected = max_busy / mean_busy;
            if (expected < 1.0) {
                expected = 1.0;
            }
            TEST_ASSERT(isfinite(par->load_imbalance));
            TEST_ASSERT(par->load_imbalance >= 1.0);
            TEST_ASSERT(near_tol(par->load_imbalance, expected, 1e-12, 1e-12));
        } else {
            TEST_ASSERT(par->load_imbalance == 1.0);
        }
    }
    return 0;
}

static int run_and_compare(const sim_config_t *cfg, unsigned int threads)
{
    sim_context_t seq_ctx;
    sim_context_t par_ctx;
    sim_result_t seq_res;
    sim_result_t par_res;

    TEST_ASSERT(sim_context_init(&seq_ctx, cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&seq_res, &seq_ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&seq_ctx, &seq_res) == 0);

    TEST_ASSERT(sim_context_init(&par_ctx, cfg, threads) == 0);
    TEST_ASSERT(sim_result_init(&par_res, &par_ctx, threads) == 0);
    TEST_ASSERT(sim_run_static(&par_ctx, threads, &par_res) == 0);

    TEST_ASSERT(verify_static_result(cfg, threads, &seq_res, &par_res) == 0);

    sim_result_free(&par_res);
    sim_context_free(&par_ctx);
    sim_result_free(&seq_res);
    sim_context_free(&seq_ctx);
    return 0;
}

static int test_equivalence_electron_beam(void)
{
    sim_config_t cfg;

    base_config(&cfg);
    TEST_ASSERT(run_and_compare(&cfg, 4) == 0);
    TEST_ASSERT(run_and_compare(&cfg, 3) == 0);
    return 0;
}

static int test_equivalence_photon_heterogeneous(void)
{
    sim_config_t cfg;

    base_config(&cfg);
    cfg.primary_type = PARTICLE_PHOTON;
    cfg.heterogeneous = 1;
    cfg.energy_min = 0.5;
    cfg.energy_max = 4.0;
    cfg.n_primaries = 12;
    cfg.seed = 99;
    TEST_ASSERT(run_and_compare(&cfg, 3) == 0);
    return 0;
}

static int test_p1_bitwise_identity(void)
{
    sim_config_t cfg;
    sim_context_t seq_ctx;
    sim_context_t par_ctx;
    sim_result_t seq_res;
    sim_result_t par_res;
    size_t bytes;

    base_config(&cfg);
    cfg.nx = 8;
    cfg.ny = 8;
    cfg.nz = 16;
    cfg.x0 = 2.0;
    cfg.y0 = 2.0;
    cfg.n_primaries = 8;
    cfg.energy_min = 1.5;
    cfg.energy_max = 1.5;
    cfg.seed = 314;

    TEST_ASSERT(sim_context_init(&seq_ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&seq_res, &seq_ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&seq_ctx, &seq_res) == 0);

    TEST_ASSERT(sim_context_init(&par_ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&par_res, &par_ctx, 1) == 0);
    TEST_ASSERT(sim_run_static(&par_ctx, 1, &par_res) == 0);

    bytes = detector_voxel_count(&seq_res.map) * sizeof(double);
    TEST_ASSERT(memcmp(seq_res.map.energy, par_res.map.energy, bytes) == 0);
    TEST_ASSERT(memcmp(&seq_res.stats, &par_res.stats,
                       sizeof(seq_res.stats)) == 0);
    TEST_ASSERT(par_res.initial_energy == seq_res.initial_energy);
    TEST_ASSERT(par_res.deposited_energy == seq_res.deposited_energy);
    TEST_ASSERT(par_res.escaped_energy == seq_res.escaped_energy);
    TEST_ASSERT(par_res.rest_mass_energy == seq_res.rest_mass_energy);
    TEST_ASSERT(par_res.conservation_error == seq_res.conservation_error);
    TEST_ASSERT(par_res.mode == SIM_MODE_STATIC);
    TEST_ASSERT(par_res.n_workers == 1);
    TEST_ASSERT_NEAR(par_res.load_imbalance, 1.0, 0.0);
    TEST_ASSERT(par_res.worker_tracks[0] == par_res.stats.tracks_processed);
    TEST_ASSERT(par_res.worker_busy[0] >= 0.0);
    TEST_ASSERT(par_res.time_worker_create >= 0.0);
    TEST_ASSERT(par_res.time_reduction >= 0.0);
    TEST_ASSERT(par_res.time_total + 1e-12 >= par_res.time_transport);

    sim_result_free(&par_res);
    sim_context_free(&par_ctx);
    sim_result_free(&seq_res);
    sim_context_free(&seq_ctx);
    return 0;
}

static int test_threads_exceed_events(void)
{
    sim_config_t cfg;
    sim_context_t seq_ctx;
    sim_context_t par_ctx;
    sim_result_t seq_res;
    sim_result_t par_res;

    base_config(&cfg);
    cfg.nx = 8;
    cfg.ny = 8;
    cfg.nz = 16;
    cfg.x0 = 2.0;
    cfg.y0 = 2.0;
    cfg.n_primaries = 2;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;
    cfg.seed = 5;

    TEST_ASSERT(sim_context_init(&seq_ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&seq_res, &seq_ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&seq_ctx, &seq_res) == 0);

    TEST_ASSERT(sim_context_init(&par_ctx, &cfg, 5) == 0);
    TEST_ASSERT(sim_result_init(&par_res, &par_ctx, 5) == 0);
    TEST_ASSERT(sim_run_static(&par_ctx, 5, &par_res) == 0);

    TEST_ASSERT(verify_static_result(&cfg, 5, &seq_res, &par_res) == 0);

    /* N=2, P=5: [floor(2k/5), floor(2(k+1)/5)) gives nonempty blocks only
     * for k=2 (event 0) and k=4 (event 1). */
    TEST_ASSERT(par_res.worker_tracks[0] == 0);
    TEST_ASSERT(par_res.worker_tracks[1] == 0);
    TEST_ASSERT(par_res.worker_tracks[2] > 0);
    TEST_ASSERT(par_res.worker_tracks[3] == 0);
    TEST_ASSERT(par_res.worker_tracks[4] > 0);

    sim_result_free(&par_res);
    sim_context_free(&par_ctx);
    sim_result_free(&seq_res);
    sim_context_free(&seq_ctx);
    return 0;
}

static int test_repeatability_and_context_reuse(void)
{
    sim_config_t cfg;
    sim_context_t seq_ctx;
    sim_context_t par_ctx;
    sim_result_t seq_res;
    sim_result_t par_res;
    size_t n_voxels;
    size_t bytes;
    double *saved_map;
    sim_stats_t saved_stats;

    base_config(&cfg);
    cfg.nx = 16;
    cfg.ny = 16;
    cfg.nz = 16;
    cfg.n_primaries = 12;
    cfg.seed = 77;

    TEST_ASSERT(sim_context_init(&seq_ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&seq_res, &seq_ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&seq_ctx, &seq_res) == 0);

    n_voxels = detector_voxel_count(&seq_res.map);
    bytes = n_voxels * sizeof(double);
    saved_map = (double *)malloc(bytes);
    TEST_ASSERT(saved_map != NULL);

    TEST_ASSERT(sim_context_init(&par_ctx, &cfg, 4) == 0);
    TEST_ASSERT(sim_result_init(&par_res, &par_ctx, 4) == 0);

    /* First run with 2 workers. */
    TEST_ASSERT(sim_run_static(&par_ctx, 2, &par_res) == 0);
    TEST_ASSERT(verify_static_result(&cfg, 2, &seq_res, &par_res) == 0);
    memcpy(saved_map, par_res.map.energy, bytes);
    saved_stats = par_res.stats;

    /* Reuse the same context/result with 4 workers. */
    TEST_ASSERT(sim_run_static(&par_ctx, 4, &par_res) == 0);
    TEST_ASSERT(par_res.n_workers == 4);
    TEST_ASSERT(verify_static_result(&cfg, 4, &seq_res, &par_res) == 0);

    /* Back to 2 workers: deterministic, bitwise identical to the first run. */
    TEST_ASSERT(sim_run_static(&par_ctx, 2, &par_res) == 0);
    TEST_ASSERT(par_res.n_workers == 2);
    TEST_ASSERT(memcmp(saved_map, par_res.map.energy, bytes) == 0);
    TEST_ASSERT(memcmp(&saved_stats, &par_res.stats, sizeof(saved_stats)) == 0);
    TEST_ASSERT(verify_static_result(&cfg, 2, &seq_res, &par_res) == 0);

    free(saved_map);
    sim_result_free(&par_res);
    sim_context_free(&par_ctx);
    sim_result_free(&seq_res);
    sim_context_free(&seq_ctx);
    return 0;
}

static int test_invalid_arguments(void)
{
    sim_config_t cfg;
    sim_config_t cfg_small;
    sim_context_t ctx;
    sim_context_t ctx_big;
    sim_context_t ctx_small;
    sim_result_t res;
    sim_result_t res_big;
    sim_result_t res_small;
    sim_result_t res_geo;
    sim_result_t empty;
    detector_t *saved_maps;

    base_config(&cfg);
    cfg.nx = 8;
    cfg.ny = 8;
    cfg.nz = 16;
    cfg.x0 = 2.0;
    cfg.y0 = 2.0;
    cfg.n_primaries = 4;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 2) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 2) == 0);

    TEST_ASSERT(sim_run_static(NULL, 1, &res) == -1);
    TEST_ASSERT(sim_run_static(&ctx, 1, NULL) == -1);
    TEST_ASSERT(sim_run_static(&ctx, 0, &res) == -1);
    TEST_ASSERT(sim_run_static(&ctx, 3, &res) == -1);

    memset(&empty, 0, sizeof(empty));
    TEST_ASSERT(sim_run_static(&ctx, 1, &empty) == -1);

    TEST_ASSERT(sim_context_init(&ctx_big, &cfg, 4) == 0);
    TEST_ASSERT(sim_result_init(&res_small, &ctx_big, 2) == 0);
    TEST_ASSERT(sim_run_static(&ctx_big, 3, &res_small) == -1);
    sim_result_free(&res_small);

    TEST_ASSERT(sim_result_init(&res_big, &ctx_big, 4) == 0);
    saved_maps = ctx.maps;
    ctx.maps = NULL;
    TEST_ASSERT(sim_run_static(&ctx, 1, &res) == -1);
    ctx.maps = saved_maps;

    /* Mismatched result geometry. */
    cfg_small = cfg;
    cfg_small.nx = 4;
    cfg_small.ny = 4;
    cfg_small.nz = 8;
    TEST_ASSERT(sim_context_init(&ctx_small, &cfg_small, 1) == 0);
    TEST_ASSERT(sim_result_init(&res_geo, &ctx_small, 1) == 0);
    TEST_ASSERT(sim_run_static(&ctx_big, 1, &res_geo) == -1);
    sim_result_free(&res_geo);
    sim_context_free(&ctx_small);

    /* Valid run on the larger context after the rejected calls. */
    TEST_ASSERT(sim_run_static(&ctx_big, 4, &res_big) == 0);
    TEST_ASSERT(res_big.mode == SIM_MODE_STATIC);
    TEST_ASSERT(res_big.n_workers == 4);
    TEST_ASSERT(res_big.stats.tracks_processed >= 4);
    TEST_ASSERT(res_big.conservation_relative_error <= 1e-10);

    sim_result_free(&res_big);
    sim_context_free(&ctx_big);
    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

int main(void)
{
    TEST_RUN(test_equivalence_electron_beam);
    TEST_RUN(test_equivalence_photon_heterogeneous);
    TEST_RUN(test_p1_bitwise_identity);
    TEST_RUN(test_threads_exceed_events);
    TEST_RUN(test_repeatability_and_context_reuse);
    TEST_RUN(test_invalid_arguments);

    printf("all static parallel tests passed\n");
    return 0;
}
