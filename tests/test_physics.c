#include "physics.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static void default_physics(physics_config_t *pc)
{
    physics_config_default(pc);
}

static int test_defaults_valid(void)
{
    physics_config_t pc;
    char err[128];

    memset(err, 0, sizeof(err));
    physics_config_default(&pc);
    TEST_ASSERT(physics_config_validate(&pc, err, sizeof(err)) == 0);
    TEST_ASSERT(err[0] == '\0');
    TEST_ASSERT_NEAR(pc.radiation_length, 0.5612, 0.0);
    TEST_ASSERT_NEAR(pc.density, 11.35, 0.0);
    TEST_ASSERT(pc.photon_threshold >= physics_pair_threshold(&pc));
    TEST_ASSERT_NEAR(physics_pair_threshold(&pc),
                     2.0 * MINICALO_ELECTRON_MASS_GEV, 0.0);
    TEST_ASSERT_NEAR(physics_pair_threshold(&pc), 0.0010219979, 1e-12);
    return 0;
}

static int test_invalid_configs(void)
{
    physics_config_t pc;
    char err[128];

    TEST_ASSERT(physics_config_validate(NULL, err, sizeof(err)) == -1);

#define EXPECT_INVALID(stmt)                                                   \
    do {                                                                       \
        physics_config_default(&pc);                                           \
        stmt;                                                                  \
        err[0] = '\0';                                                         \
        TEST_ASSERT(physics_config_validate(&pc, err, sizeof(err)) == -1);     \
        TEST_ASSERT(err[0] != '\0');                                           \
    } while (0)

    EXPECT_INVALID(pc.radiation_length = 0.0);
    EXPECT_INVALID(pc.radiation_length = -1.0);
    EXPECT_INVALID(pc.radiation_length = NAN);
    EXPECT_INVALID(pc.density = 0.0);
    EXPECT_INVALID(pc.density = -2.0);
    EXPECT_INVALID(pc.brems_length_factor = 0.0);
    EXPECT_INVALID(pc.brems_length_factor = -1.0);
    EXPECT_INVALID(pc.ecut = 0.0);
    EXPECT_INVALID(pc.ecut = -0.001);
    EXPECT_INVALID(pc.ecut = NAN);
    EXPECT_INVALID(pc.electron_mass = 0.0);
    EXPECT_INVALID(pc.electron_mass = -0.001);
    EXPECT_INVALID(pc.photon_threshold = 0.0005);
    EXPECT_INVALID(pc.photon_threshold = NAN);
    EXPECT_INVALID(pc.zmin = 0.9; pc.zmax = 0.1);
    EXPECT_INVALID(pc.zmin = -0.1);
    EXPECT_INVALID(pc.zmax = 1.1);
    EXPECT_INVALID(pc.zmin = 0.5; pc.zmax = 0.5);
    EXPECT_INVALID(pc.pair_rmin = 0.9; pc.pair_rmax = 0.1);
    EXPECT_INVALID(pc.pair_rmin = -0.1);
    EXPECT_INVALID(pc.pair_rmax = 1.1);
    EXPECT_INVALID(pc.pair_rmin = 0.5; pc.pair_rmax = 0.5);
    EXPECT_INVALID(pc.theta0 = -0.1);
    EXPECT_INVALID(pc.sigma_max = -0.1);
    EXPECT_INVALID(pc.e_ref = 0.0);
    EXPECT_INVALID(pc.e_ref = -1.0);

#undef EXPECT_INVALID

    /* Boundary cases that must remain valid. */
    physics_config_default(&pc);
    pc.photon_threshold = 2.0 * pc.electron_mass;
    TEST_ASSERT(physics_config_validate(&pc, NULL, 0) == 0);

    physics_config_default(&pc);
    pc.theta0 = 0.0;
    pc.sigma_max = 0.0;
    TEST_ASSERT(physics_config_validate(&pc, NULL, 0) == 0);

    physics_config_default(&pc);
    pc.zmin = 0.0;
    pc.zmax = 1.0;
    pc.pair_rmin = 0.0;
    pc.pair_rmax = 1.0;
    TEST_ASSERT(physics_config_validate(&pc, NULL, 0) == 0);

    return 0;
}

static int test_interaction_lengths(void)
{
    physics_config_t pc;

    default_physics(&pc);
    TEST_ASSERT_NEAR(physics_interaction_length(&pc, PARTICLE_PHOTON),
                     (9.0 / 7.0) * pc.radiation_length, 1e-15);
    TEST_ASSERT_NEAR(physics_interaction_length(&pc, PARTICLE_ELECTRON),
                     pc.radiation_length, 0.0);
    TEST_ASSERT_NEAR(physics_interaction_length(&pc, PARTICLE_POSITRON),
                     pc.radiation_length, 0.0);

    pc.brems_length_factor = 2.5;
    TEST_ASSERT_NEAR(physics_interaction_length(&pc, PARTICLE_ELECTRON),
                     2.5 * pc.radiation_length, 1e-15);
    TEST_ASSERT_NEAR(physics_interaction_length(&pc, PARTICLE_PHOTON),
                     (9.0 / 7.0) * pc.radiation_length, 1e-15);
    return 0;
}

static int test_sample_distance(void)
{
    physics_config_t pc;
    rng_t rng;
    int i;

    default_physics(&pc);
    rng_seed(&rng, 123);

    for (i = 0; i < 100; ++i) {
        rng_t check = rng;
        double u = rng_uniform(&check);
        double lambda =
            physics_interaction_length(&pc, PARTICLE_ELECTRON);
        double expected = -lambda * log(u);
        double actual = physics_sample_distance(&rng, &pc, PARTICLE_ELECTRON);
        TEST_ASSERT(actual > 0.0);
        TEST_ASSERT_NEAR(actual, expected, 1e-12 * expected);
        rng = check;
    }

    rng_seed(&rng, 456);
    for (i = 0; i < 100; ++i) {
        rng_t check = rng;
        double u = rng_uniform(&check);
        double lambda =
            physics_interaction_length(&pc, PARTICLE_PHOTON);
        double expected = -lambda * log(u);
        double actual = physics_sample_distance(&rng, &pc, PARTICLE_PHOTON);
        TEST_ASSERT(actual > 0.0);
        TEST_ASSERT_NEAR(actual, expected, 1e-12 * expected);
        rng = check;
    }
    return 0;
}

static int test_trackable_thresholds(void)
{
    physics_config_t pc;

    default_physics(&pc);
    pc.ecut = 0.001;
    pc.photon_threshold = 0.01;

    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_ELECTRON, 0.001));
    TEST_ASSERT(physics_is_trackable(&pc, PARTICLE_ELECTRON, 0.0010001));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_ELECTRON, 0.0));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_ELECTRON, -1.0));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_ELECTRON, NAN));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_POSITRON, 0.001));
    TEST_ASSERT(physics_is_trackable(&pc, PARTICLE_POSITRON, 0.002));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_PHOTON, 0.01));
    TEST_ASSERT(physics_is_trackable(&pc, PARTICLE_PHOTON, 0.0100001));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_PHOTON, 0.005));
    TEST_ASSERT(!physics_is_trackable(&pc, PARTICLE_PHOTON, NAN));

    pc.photon_threshold = 2.0 * pc.electron_mass;
    TEST_ASSERT(
        !physics_is_trackable(&pc, PARTICLE_PHOTON, 2.0 * pc.electron_mass));
    TEST_ASSERT(physics_is_trackable(&pc, PARTICLE_PHOTON,
                                     2.0 * pc.electron_mass + 1e-9));
    return 0;
}

static int test_sigma_theta(void)
{
    physics_config_t pc;

    default_physics(&pc);
    pc.ecut = 0.01;
    pc.e_ref = 1.0;
    pc.theta0 = 0.1;
    pc.sigma_max = 0.2;

    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 4.0), 0.05, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 1.0), 0.1, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 100.0), 0.01, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 0.25), 0.2, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 0.01), 0.2, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 0.001), 0.2, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 0.0), 0.2, 1e-15);
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, NAN), 0.2, 1e-15);

    pc.sigma_max = 10.0;
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 0.01), 1.0, 1e-15);
    pc.theta0 = 0.0;
    TEST_ASSERT_NEAR(physics_sigma_theta(&pc, 1.0), 0.0, 0.0);
    return 0;
}

static int test_perturb_zero_width(void)
{
    physics_config_t pc;
    rng_t rng;
    rng_t before;
    double ux = 0.6;
    double uy = 0.8;
    double uz = 0.0;

    default_physics(&pc);
    pc.theta0 = 0.0;
    rng_seed(&rng, 7);
    before = rng;
    physics_perturb_direction(&rng, &pc, 1.0, &ux, &uy, &uz);
    TEST_ASSERT_NEAR(ux, 0.6, 0.0);
    TEST_ASSERT_NEAR(uy, 0.8, 0.0);
    TEST_ASSERT_NEAR(uz, 0.0, 0.0);
    TEST_ASSERT(memcmp(&rng, &before, sizeof(rng)) == 0);
    return 0;
}

static int test_perturb_unit_and_deterministic(void)
{
    static const double dirs[5][3] = {
        {0.0, 0.0, 1.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.2672612419124244, 0.5345224838248488, 0.8017837257372732},
        {0.0, 0.0, -1.0},
    };
    physics_config_t pc;
    int d;
    int i;

    default_physics(&pc);
    for (d = 0; d < 5; ++d) {
        rng_t rng_a;
        double ax = dirs[d][0];
        double ay = dirs[d][1];
        double az = dirs[d][2];

        rng_seed(&rng_a, 99 + d);
        for (i = 0; i < 500; ++i) {
            double norm;
            physics_perturb_direction(&rng_a, &pc, 1.0, &ax, &ay, &az);
            norm = sqrt(ax * ax + ay * ay + az * az);
            TEST_ASSERT_NEAR(norm, 1.0, 1e-12);
        }
    }

    /* Same seed and same base direction reproduce the same first draw. */
    {
        rng_t r1;
        rng_t r2;
        double ax = 0.0;
        double ay = 0.0;
        double az = 1.0;
        double bx = 0.0;
        double by = 0.0;
        double bz = 1.0;
        rng_seed(&r1, 2024);
        r2 = r1;
        physics_perturb_direction(&r1, &pc, 2.0, &ax, &ay, &az);
        physics_perturb_direction(&r2, &pc, 2.0, &bx, &by, &bz);
        TEST_ASSERT(ax == bx);
        TEST_ASSERT(ay == by);
        TEST_ASSERT(az == bz);
    }
    return 0;
}

static int test_perturb_spread(void)
{
    physics_config_t pc;
    rng_t rng;
    const int n = 20000;
    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_lat_sq = 0.0;
    double sigma;
    int i;

    default_physics(&pc);
    pc.theta0 = 0.1;
    pc.sigma_max = 1.0;
    pc.e_ref = 1.0;
    pc.ecut = 0.01;
    sigma = physics_sigma_theta(&pc, 4.0); /* 0.05 */

    rng_seed(&rng, 314159);
    for (i = 0; i < n; ++i) {
        double ux = 0.0;
        double uy = 0.0;
        double uz = 1.0;
        double norm;
        physics_perturb_direction(&rng, &pc, 4.0, &ux, &uy, &uz);
        norm = sqrt(ux * ux + uy * uy + uz * uz);
        TEST_ASSERT_NEAR(norm, 1.0, 1e-12);
        sum_x += ux;
        sum_y += uy;
        sum_lat_sq += ux * ux + uy * uy;
    }

    TEST_ASSERT_NEAR(sum_x / (double)n, 0.0, 0.003);
    TEST_ASSERT_NEAR(sum_y / (double)n, 0.0, 0.003);
    /* For small angles E[u_x^2 + u_y^2] ~= 2 * sigma^2. */
    TEST_ASSERT_NEAR(sum_lat_sq / (double)n, 2.0 * sigma * sigma,
                     0.15 * 2.0 * sigma * sigma);
    return 0;
}

static int test_sampling_ranges(void)
{
    physics_config_t pc;
    rng_t rng;
    int i;
    double sum_z = 0.0;
    double sum_r = 0.0;

    default_physics(&pc);
    pc.zmin = 0.05;
    pc.zmax = 0.95;
    pc.pair_rmin = 0.1;
    pc.pair_rmax = 0.9;

    rng_seed(&rng, 2718);
    {
        rng_t check = rng;
        double u = rng_uniform(&check);
        double expected = pc.zmin + (pc.zmax - pc.zmin) * u;
        double actual = physics_sample_brems_fraction(&rng, &pc);
        TEST_ASSERT_NEAR(actual, expected, 1e-15);
        TEST_ASSERT(rng.state[0] == check.state[0]);
    }
    {
        rng_t check = rng;
        double u = rng_uniform(&check);
        double expected = pc.pair_rmin + (pc.pair_rmax - pc.pair_rmin) * u;
        double actual = physics_sample_pair_sharing(&rng, &pc);
        TEST_ASSERT_NEAR(actual, expected, 1e-15);
        TEST_ASSERT(rng.state[0] == check.state[0]);
    }

    rng_seed(&rng, 1618);
    for (i = 0; i < 20000; ++i) {
        double z = physics_sample_brems_fraction(&rng, &pc);
        double r = physics_sample_pair_sharing(&rng, &pc);
        TEST_ASSERT(z >= pc.zmin && z < pc.zmax);
        TEST_ASSERT(r >= pc.pair_rmin && r < pc.pair_rmax);
        sum_z += z;
        sum_r += r;
    }
    TEST_ASSERT_NEAR(sum_z / 20000.0, 0.5, 0.02);
    TEST_ASSERT_NEAR(sum_r / 20000.0, 0.5, 0.02);
    return 0;
}

static int test_brems_split(void)
{
    double photon = 0.0;
    double electron = 0.0;

    physics_brems_split(10.0, 0.3, &photon, &electron);
    TEST_ASSERT_NEAR(photon, 3.0, 1e-15);
    TEST_ASSERT_NEAR(electron, 7.0, 1e-15);
    TEST_ASSERT_NEAR(photon + electron, 10.0, 1e-14);

    physics_brems_split(10.0, 0.0, &photon, &electron);
    TEST_ASSERT_NEAR(photon, 0.0, 0.0);
    TEST_ASSERT_NEAR(electron, 10.0, 0.0);

    physics_brems_split(10.0, 1.0, &photon, &electron);
    TEST_ASSERT_NEAR(photon, 10.0, 0.0);
    TEST_ASSERT_NEAR(electron, 0.0, 0.0);

    physics_brems_split(5.0, 0.5, NULL, NULL);
    return 0;
}

static int test_pair_split(void)
{
    physics_config_t pc;
    double electron = 0.0;
    double positron = 0.0;
    double rest = 0.0;
    double available;
    int i;

    default_physics(&pc);
    physics_pair_split(&pc, 10.0, 0.25, &electron, &positron, &rest);
    available = 10.0 - 2.0 * pc.electron_mass;
    TEST_ASSERT_NEAR(rest, 2.0 * pc.electron_mass, 0.0);
    TEST_ASSERT_NEAR(electron, 0.25 * available, 1e-15);
    TEST_ASSERT_NEAR(positron, 0.75 * available, 1e-15);
    TEST_ASSERT_NEAR(electron + positron + rest, 10.0, 1e-14);

    physics_pair_split(&pc, 10.0, 0.1, &electron, &positron, &rest);
    TEST_ASSERT_NEAR(electron + positron + rest, 10.0, 1e-14);

    physics_pair_split(&pc, 10.0, 0.9, &electron, &positron, &rest);
    TEST_ASSERT_NEAR(electron + positron + rest, 10.0, 1e-14);

    /* Just above threshold: almost all energy is rest mass. */
    physics_pair_split(&pc, 2.0 * pc.electron_mass + 1e-6, 0.5, &electron,
                       &positron, &rest);
    TEST_ASSERT_NEAR(electron + positron, 1e-6, 1e-15);
    TEST_ASSERT_NEAR(rest, 2.0 * pc.electron_mass, 1e-15);
    TEST_ASSERT_NEAR(electron + positron + rest,
                     2.0 * pc.electron_mass + 1e-6, 1e-15);

    for (i = 1; i <= 100; ++i) {
        double energy = 0.01 * (double)i;
        double r = 0.1 + 0.8 * (double)(i % 10) / 9.0;
        physics_pair_split(&pc, energy, r, &electron, &positron, &rest);
        TEST_ASSERT_NEAR(electron + positron + rest, energy, 1e-14);
    }

    physics_pair_split(&pc, 10.0, 0.5, NULL, NULL, NULL);
    return 0;
}

int main(void)
{
    TEST_RUN(test_defaults_valid);
    TEST_RUN(test_invalid_configs);
    TEST_RUN(test_interaction_lengths);
    TEST_RUN(test_sample_distance);
    TEST_RUN(test_trackable_thresholds);
    TEST_RUN(test_sigma_theta);
    TEST_RUN(test_perturb_zero_width);
    TEST_RUN(test_perturb_unit_and_deterministic);
    TEST_RUN(test_perturb_spread);
    TEST_RUN(test_sampling_ranges);
    TEST_RUN(test_brems_split);
    TEST_RUN(test_pair_split);

    printf("all physics tests passed\n");
    return 0;
}
