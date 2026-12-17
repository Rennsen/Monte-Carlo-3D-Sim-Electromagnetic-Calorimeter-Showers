#include "config.h"
#include "sim.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static int test_default_valid(void)
{
    sim_config_t cfg;
    char err[160];

    memset(err, 0, sizeof(err));
    sim_config_default(&cfg);
    TEST_ASSERT(sim_config_validate(&cfg, err, sizeof(err)) == 0);
    TEST_ASSERT(err[0] == '\0');

    TEST_ASSERT(cfg.nx == 32);
    TEST_ASSERT(cfg.ny == 32);
    TEST_ASSERT(cfg.nz == 64);
    TEST_ASSERT_NEAR(cfg.dx, 0.5, 0.0);
    TEST_ASSERT_NEAR(cfg.dy, 0.5, 0.0);
    TEST_ASSERT_NEAR(cfg.dz, 0.5, 0.0);
    TEST_ASSERT(cfg.n_primaries == 1000);
    TEST_ASSERT(cfg.primary_type == PARTICLE_ELECTRON);
    TEST_ASSERT_NEAR(cfg.x0, 8.0, 0.0);
    TEST_ASSERT_NEAR(cfg.y0, 8.0, 0.0);
    TEST_ASSERT_NEAR(cfg.z0, 0.0, 0.0);
    TEST_ASSERT_NEAR(cfg.ux0, 0.0, 0.0);
    TEST_ASSERT_NEAR(cfg.uy0, 0.0, 0.0);
    TEST_ASSERT_NEAR(cfg.uz0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.energy_min, 10.0, 0.0);
    TEST_ASSERT_NEAR(cfg.energy_max, 10.0, 0.0);
    TEST_ASSERT(cfg.heterogeneous == 0);
    TEST_ASSERT(cfg.seed == 12345);
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);
    return 0;
}

static int test_invalid_configs(void)
{
    sim_config_t cfg;
    char err[160];

    TEST_ASSERT(sim_config_validate(NULL, err, sizeof(err)) == -1);

#define EXPECT_INVALID(stmt)                                                   \
    do {                                                                       \
        sim_config_default(&cfg);                                              \
        stmt;                                                                  \
        err[0] = '\0';                                                         \
        TEST_ASSERT(sim_config_validate(&cfg, err, sizeof(err)) == -1);        \
        TEST_ASSERT(err[0] != '\0');                                           \
    } while (0)

    EXPECT_INVALID(cfg.nx = 0);
    EXPECT_INVALID(cfg.ny = 0);
    EXPECT_INVALID(cfg.nz = 0);
    EXPECT_INVALID(cfg.dx = 0.0);
    EXPECT_INVALID(cfg.dy = -1.0);
    EXPECT_INVALID(cfg.dz = NAN);
    EXPECT_INVALID(cfg.n_primaries = 0);
    EXPECT_INVALID(cfg.primary_type = (particle_type_t)99);
    EXPECT_INVALID(cfg.x0 = -0.1);
    EXPECT_INVALID(cfg.y0 = 16.1);
    EXPECT_INVALID(cfg.z0 = 32.1);
    EXPECT_INVALID(cfg.x0 = NAN);
    EXPECT_INVALID(cfg.ux0 = 0.0; cfg.uy0 = 0.0; cfg.uz0 = 0.0);
    EXPECT_INVALID(cfg.uz0 = NAN);
    EXPECT_INVALID(cfg.energy_min = 0.0);
    EXPECT_INVALID(cfg.energy_min = -1.0);
    EXPECT_INVALID(cfg.energy_min = NAN);
    EXPECT_INVALID(cfg.energy_max = 5.0);
    EXPECT_INVALID(cfg.energy_max = NAN);
    EXPECT_INVALID(cfg.physics.ecut = 0.0);
    EXPECT_INVALID(cfg.physics.zmin = 0.9; cfg.physics.zmax = 0.1);

#undef EXPECT_INVALID

    /* Error path without a message buffer. */
    sim_config_default(&cfg);
    cfg.n_primaries = 0;
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == -1);

    /* Valid boundary cases. */
    sim_config_default(&cfg);
    cfg.x0 = 0.0;
    cfg.y0 = 0.0;
    cfg.z0 = 0.0;
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);

    sim_config_default(&cfg);
    cfg.x0 = 16.0;
    cfg.y0 = 16.0;
    cfg.z0 = 32.0;
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);

    sim_config_default(&cfg);
    cfg.ux0 = 3.0;
    cfg.uy0 = 4.0;
    cfg.uz0 = 0.0; /* non-unit but valid: normalized on creation */
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);

    sim_config_default(&cfg);
    cfg.heterogeneous = 1;
    cfg.energy_min = 1.0;
    cfg.energy_max = 50.0;
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);

    sim_config_default(&cfg);
    cfg.physics.photon_threshold = 2.0 * cfg.physics.electron_mass;
    TEST_ASSERT(sim_config_validate(&cfg, NULL, 0) == 0);

    return 0;
}

static int test_mode_helpers(void)
{
    sim_mode_t mode;

    TEST_ASSERT(strcmp(sim_mode_name(SIM_MODE_SEQUENTIAL), "sequential") == 0);
    TEST_ASSERT(strcmp(sim_mode_name(SIM_MODE_STATIC), "static") == 0);
    TEST_ASSERT(strcmp(sim_mode_name(SIM_MODE_DYNAMIC), "dynamic") == 0);
    TEST_ASSERT(strcmp(sim_mode_name((sim_mode_t)99), "unknown") == 0);

    TEST_ASSERT(sim_mode_from_string("sequential", &mode) == 0);
    TEST_ASSERT(mode == SIM_MODE_SEQUENTIAL);
    TEST_ASSERT(sim_mode_from_string("seq", &mode) == 0);
    TEST_ASSERT(mode == SIM_MODE_SEQUENTIAL);
    TEST_ASSERT(sim_mode_from_string("static", &mode) == 0);
    TEST_ASSERT(mode == SIM_MODE_STATIC);
    TEST_ASSERT(sim_mode_from_string("dynamic", &mode) == 0);
    TEST_ASSERT(mode == SIM_MODE_DYNAMIC);
    TEST_ASSERT(sim_mode_from_string("bogus", &mode) == -1);
    TEST_ASSERT(sim_mode_from_string(NULL, &mode) == -1);
    TEST_ASSERT(sim_mode_from_string("static", NULL) == -1);
    return 0;
}

static int test_event_energy(void)
{
    sim_config_t cfg;
    uint64_t ev;
    double min_e = 1e300;
    double max_e = -1e300;
    int different = 0;

    sim_config_default(&cfg);
    TEST_ASSERT_NEAR(sim_event_energy(&cfg, 0), 10.0, 0.0);
    TEST_ASSERT_NEAR(sim_event_energy(&cfg, 999), 10.0, 0.0);
    TEST_ASSERT_NEAR(sim_event_energy(NULL, 0), 0.0, 0.0);

    cfg.heterogeneous = 1;
    cfg.energy_min = 1.0;
    cfg.energy_max = 50.0;
    cfg.seed = 777;
    for (ev = 0; ev < 2000; ++ev) {
        double e = sim_event_energy(&cfg, ev);
        TEST_ASSERT(isfinite(e));
        TEST_ASSERT(e >= 1.0 && e <= 50.0);
        if (e < min_e) {
            min_e = e;
        }
        if (e > max_e) {
            max_e = e;
        }
    }
    TEST_ASSERT(min_e < 2.0);
    TEST_ASSERT(max_e > 25.0);
    TEST_ASSERT_NEAR(sim_event_energy(&cfg, 42), sim_event_energy(&cfg, 42),
                     0.0);
    TEST_ASSERT(sim_event_energy(&cfg, 42) != sim_event_energy(&cfg, 43));

    /* A different seed changes the energy sequence. */
    {
        sim_config_t cfg2 = cfg;
        cfg2.seed = 778;
        for (ev = 0; ev < 100; ++ev) {
            if (sim_event_energy(&cfg, ev) != sim_event_energy(&cfg2, ev)) {
                different = 1;
                break;
            }
        }
        TEST_ASSERT(different);
    }

    /* Heterogeneous with equal bounds falls back to the fixed energy. */
    cfg.energy_max = cfg.energy_min;
    TEST_ASSERT_NEAR(sim_event_energy(&cfg, 0), 1.0, 0.0);
    return 0;
}

static int test_stack_helpers(void)
{
    particle_stack_t stack;

    TEST_ASSERT(particle_stack_init(NULL, 1) == -1);
    TEST_ASSERT(particle_stack_init(&stack, 0) == 0);
    TEST_ASSERT(stack.items != NULL);
    TEST_ASSERT(stack.capacity >= 1);
    TEST_ASSERT(stack.count == 0);
    particle_stack_free(&stack);
    TEST_ASSERT(stack.items == NULL);
    TEST_ASSERT(stack.capacity == 0);
    particle_stack_free(NULL);
    return 0;
}

static int test_context_and_result(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    size_t i;
    uint64_t ev;
    double expected_initial = 0.0;

    sim_config_default(&cfg);
    cfg.nx = 8;
    cfg.ny = 8;
    cfg.nz = 16;
    cfg.dx = 1.0;
    cfg.dy = 1.0;
    cfg.dz = 1.0;
    cfg.x0 = 4.0;
    cfg.y0 = 4.0;
    cfg.z0 = 0.0;
    cfg.n_primaries = 10;
    cfg.heterogeneous = 1;
    cfg.energy_min = 1.0;
    cfg.energy_max = 50.0;
    cfg.seed = 123;
    for (ev = 0; ev < (uint64_t)cfg.n_primaries; ++ev) {
        expected_initial += sim_event_energy(&cfg, ev);
    }

    TEST_ASSERT(sim_context_init(NULL, &cfg, 1) == -1);
    TEST_ASSERT(sim_context_init(&ctx, NULL, 1) == -1);
    TEST_ASSERT(sim_context_init(&ctx, &cfg, 0) == -1);
    TEST_ASSERT(sim_context_init(&ctx, &cfg, 3) == 0);
    TEST_ASSERT(ctx.geometry.energy == NULL);
    TEST_ASSERT(ctx.geometry.lx == 8.0);
    TEST_ASSERT(ctx.geometry.ly == 8.0);
    TEST_ASSERT(ctx.geometry.lz == 16.0);
    TEST_ASSERT(ctx.n_maps == 3);
    TEST_ASSERT(ctx.maps != NULL);
    for (i = 0; i < 3; ++i) {
        TEST_ASSERT(ctx.maps[i].energy != NULL);
        TEST_ASSERT(detector_same_geometry(&ctx.maps[i], &ctx.geometry));
        TEST_ASSERT_NEAR(detector_total(&ctx.maps[i]), 0.0, 0.0);
    }
    TEST_ASSERT_NEAR(ctx.initial_energy, expected_initial, 1e-9);

    TEST_ASSERT(detector_deposit(&ctx.maps[1], 1.0, 1.0, 1.0, 2.0) == 0);
    sim_context_reset_maps(&ctx);
    TEST_ASSERT_NEAR(detector_total(&ctx.maps[1]), 0.0, 0.0);

    TEST_ASSERT(sim_result_init(NULL, &ctx, 1) == -1);
    TEST_ASSERT(sim_result_init(&res, NULL, 1) == -1);
    TEST_ASSERT(sim_result_init(&res, &ctx, 0) == -1);
    TEST_ASSERT(sim_result_init(&res, &ctx, 4) == 0);
    TEST_ASSERT(res.map.energy != NULL);
    TEST_ASSERT(detector_same_geometry(&res.map, &ctx.geometry));
    TEST_ASSERT(res.worker_busy != NULL);
    TEST_ASSERT(res.worker_tracks != NULL);
    TEST_ASSERT(res.worker_capacity == 4);
    TEST_ASSERT(res.n_workers == 4);
    TEST_ASSERT_NEAR(res.worker_busy[0], 0.0, 0.0);
    TEST_ASSERT(res.worker_tracks[0] == 0);
    sim_result_free(&res);
    TEST_ASSERT(res.map.energy == NULL);
    TEST_ASSERT(res.worker_busy == NULL);

    sim_context_free(&ctx);
    TEST_ASSERT(ctx.geometry.nx == 0);
    TEST_ASSERT(ctx.maps == NULL);
    sim_context_free(NULL);
    sim_result_free(NULL);

    /* Invalid configuration is rejected by context init. */
    sim_config_default(&cfg);
    cfg.n_primaries = 0;
    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == -1);
    return 0;
}

int main(void)
{
    TEST_RUN(test_default_valid);
    TEST_RUN(test_invalid_configs);
    TEST_RUN(test_mode_helpers);
    TEST_RUN(test_event_energy);
    TEST_RUN(test_stack_helpers);
    TEST_RUN(test_context_and_result);

    printf("all config/sim tests passed\n");
    return 0;
}
