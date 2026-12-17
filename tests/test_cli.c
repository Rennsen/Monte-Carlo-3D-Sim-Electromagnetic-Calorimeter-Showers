#include "cli.h"

#include <math.h>
#include <string.h>

#include "test_util.h"

static int expect_error(int argc, char *argv[])
{
    sim_config_t cfg;
    cli_options_t opts;
    char err[256];

    err[0] = '\0';
    if (cli_parse(argc, argv, &cfg, &opts, err, sizeof(err)) != -1) {
        fprintf(stderr, "expected cli_parse error for: %s\n",
                argc > 1 ? argv[1] : "(none)");
        return 1;
    }
    if (err[0] == '\0') {
        fprintf(stderr, "empty error message for: %s\n",
                argc > 1 ? argv[1] : "(none)");
        return 1;
    }
    return 0;
}

static int test_defaults(void)
{
    char *argv[] = {"minicalo", NULL};
    sim_config_t cfg;
    cli_options_t opts;
    sim_config_t def;

    TEST_ASSERT(cli_parse(1, argv, &cfg, &opts, NULL, 0) == 0);
    sim_config_default(&def);
    TEST_ASSERT(cfg.nx == def.nx && cfg.ny == def.ny && cfg.nz == def.nz);
    TEST_ASSERT(cfg.dx == def.dx && cfg.dy == def.dy && cfg.dz == def.dz);
    TEST_ASSERT(cfg.n_primaries == def.n_primaries);
    TEST_ASSERT(cfg.primary_type == def.primary_type);
    TEST_ASSERT(cfg.x0 == def.x0 && cfg.y0 == def.y0 && cfg.z0 == def.z0);
    TEST_ASSERT(cfg.ux0 == def.ux0 && cfg.uy0 == def.uy0 &&
                cfg.uz0 == def.uz0);
    TEST_ASSERT(cfg.energy_min == def.energy_min &&
                cfg.energy_max == def.energy_max);
    TEST_ASSERT(cfg.heterogeneous == 0);
    TEST_ASSERT(cfg.seed == def.seed);
    TEST_ASSERT(memcmp(&cfg.physics, &def.physics, sizeof(def.physics)) == 0);

    TEST_ASSERT(opts.mode == SIM_MODE_SEQUENTIAL);
    TEST_ASSERT(opts.threads == 1U);
    TEST_ASSERT(opts.out_dir == NULL);
    TEST_ASSERT(opts.write_voxels == 1);
    TEST_ASSERT(opts.show_help == 0);
    TEST_ASSERT(opts.show_version == 0);

    cli_options_default(NULL);
    return 0;
}

static int test_all_options(void)
{
    char *argv[] = {
        "minicalo",
        "--events", "25",
        "--seed", "99",
        "--energy", "7.5",
        "--grid", "8,9,10",
        "--voxel", "0.25",
        "--pos", "1,1.5,1",
        "--dir", "0,1,0",
        "--primary-type", "positron",
        "--mode", "static",
        "--threads", "4",
        "--out", "runs/foo",
        "--no-voxels",
        "--x0", "1.5",
        "--density", "2.0",
        "--cb", "1.2",
        "--ecut", "0.002",
        "--photon-threshold", "0.02",
        "--zmin", "0.1",
        "--zmax", "0.8",
        "--pair-rmin", "0.2",
        "--pair-rmax", "0.7",
        "--theta0", "0.03",
        "--sigma-max", "0.2",
        "--eref", "2.0",
        NULL
    };
    sim_config_t cfg;
    cli_options_t opts;
    int argc = (int)(sizeof(argv) / sizeof(argv[0])) - 1;

    TEST_ASSERT(cli_parse(argc, argv, &cfg, &opts, NULL, 0) == 0);
    TEST_ASSERT(cfg.n_primaries == 25);
    TEST_ASSERT(cfg.seed == 99);
    TEST_ASSERT_NEAR(cfg.energy_min, 7.5, 0.0);
    TEST_ASSERT_NEAR(cfg.energy_max, 7.5, 0.0);
    TEST_ASSERT(cfg.heterogeneous == 0);
    TEST_ASSERT(cfg.nx == 8 && cfg.ny == 9 && cfg.nz == 10);
    TEST_ASSERT_NEAR(cfg.dx, 0.25, 0.0);
    TEST_ASSERT_NEAR(cfg.dy, 0.25, 0.0);
    TEST_ASSERT_NEAR(cfg.dz, 0.25, 0.0);
    TEST_ASSERT_NEAR(cfg.x0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.y0, 1.5, 0.0);
    TEST_ASSERT_NEAR(cfg.z0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.ux0, 0.0, 0.0);
    TEST_ASSERT_NEAR(cfg.uy0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.uz0, 0.0, 0.0);
    TEST_ASSERT(cfg.primary_type == PARTICLE_POSITRON);
    TEST_ASSERT_NEAR(cfg.physics.radiation_length, 1.5, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.density, 2.0, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.brems_length_factor, 1.2, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.ecut, 0.002, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.photon_threshold, 0.02, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.zmin, 0.1, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.zmax, 0.8, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.pair_rmin, 0.2, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.pair_rmax, 0.7, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.theta0, 0.03, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.sigma_max, 0.2, 0.0);
    TEST_ASSERT_NEAR(cfg.physics.e_ref, 2.0, 0.0);

    TEST_ASSERT(opts.mode == SIM_MODE_STATIC);
    TEST_ASSERT(opts.threads == 4U);
    TEST_ASSERT(opts.out_dir != NULL && strcmp(opts.out_dir, "runs/foo") == 0);
    TEST_ASSERT(opts.write_voxels == 0);
    TEST_ASSERT(opts.show_help == 0);
    TEST_ASSERT(opts.show_version == 0);
    return 0;
}

static int test_inline_values_and_aliases(void)
{
    char *argv[] = {
        "minicalo",
        "--events=12",
        "--grid=4x5x6",
        "--voxel=2,1,1.5",
        "--pos=1,1,1",
        "--energy=3.5",
        "--energy-max=3.5",
        "--primary-type=e-",
        "--mode=seq",
        "--x0-mass=6.369",
        "--density=11.35",
        NULL
    };
    sim_config_t cfg;
    cli_options_t opts;
    int argc = (int)(sizeof(argv) / sizeof(argv[0])) - 1;

    TEST_ASSERT(cli_parse(argc, argv, &cfg, &opts, NULL, 0) == 0);
    TEST_ASSERT(cfg.n_primaries == 12);
    TEST_ASSERT(cfg.nx == 4 && cfg.ny == 5 && cfg.nz == 6);
    TEST_ASSERT_NEAR(cfg.dx, 2.0, 0.0);
    TEST_ASSERT_NEAR(cfg.dy, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.dz, 1.5, 0.0);
    TEST_ASSERT_NEAR(cfg.x0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.y0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.z0, 1.0, 0.0);
    TEST_ASSERT_NEAR(cfg.energy_min, 3.5, 0.0);
    TEST_ASSERT_NEAR(cfg.energy_max, 3.5, 0.0);
    TEST_ASSERT(cfg.heterogeneous == 0);
    TEST_ASSERT(cfg.primary_type == PARTICLE_ELECTRON);
    TEST_ASSERT(opts.mode == SIM_MODE_SEQUENTIAL);
    TEST_ASSERT_NEAR(cfg.physics.radiation_length, 6.369 / 11.35, 1e-15);

    /* x separators and gamma alias. */
    {
        char *argv2[] = {"minicalo", "--grid", "8x8x16", "--pos", "2,2,0",
                         "--primary-type", "gamma", "--dir", "0,0,1", NULL};
        sim_config_t cfg2;
        cli_options_t opts2;
        int argc2 = (int)(sizeof(argv2) / sizeof(argv2[0])) - 1;
        TEST_ASSERT(cli_parse(argc2, argv2, &cfg2, &opts2, NULL, 0) == 0);
        TEST_ASSERT(cfg2.nx == 8 && cfg2.ny == 8 && cfg2.nz == 16);
        TEST_ASSERT(cfg2.primary_type == PARTICLE_PHOTON);
        TEST_ASSERT_NEAR(cfg2.x0, 2.0, 0.0);
    }
    return 0;
}

static int test_workload_semantics(void)
{
    sim_config_t cfg;
    cli_options_t opts;

    {
        char *argv[] = {"minicalo", "--energy-min", "1", "--energy-max", "50",
                        NULL};
        TEST_ASSERT(cli_parse(5, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(cfg.heterogeneous == 1);
        TEST_ASSERT_NEAR(cfg.energy_min, 1.0, 0.0);
        TEST_ASSERT_NEAR(cfg.energy_max, 50.0, 0.0);
    }
    {
        char *argv[] = {"minicalo", "--workload", "homogeneous",
                        "--energy-min", "1", "--energy-max", "50", NULL};
        TEST_ASSERT(cli_parse(7, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(cfg.heterogeneous == 0);
        TEST_ASSERT_NEAR(cfg.energy_min, 1.0, 0.0);
        TEST_ASSERT_NEAR(cfg.energy_max, 50.0, 0.0);
    }
    {
        char *argv[] = {"minicalo", "--workload", "heterogeneous",
                        "--energy", "4", NULL};
        TEST_ASSERT(cli_parse(5, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(cfg.heterogeneous == 1);
        TEST_ASSERT_NEAR(cfg.energy_min, 4.0, 0.0);
        TEST_ASSERT_NEAR(cfg.energy_max, 4.0, 0.0);
    }
    {
        /* --energy fixes the beam; later --energy-min/--energy-max re-enable
         * the heterogeneous model because --workload was not forced. */
        char *argv[] = {"minicalo", "--energy", "4", "--energy-min", "1",
                        "--energy-max", "50", NULL};
        TEST_ASSERT(cli_parse(7, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(cfg.heterogeneous == 1);
        TEST_ASSERT_NEAR(cfg.energy_min, 1.0, 0.0);
        TEST_ASSERT_NEAR(cfg.energy_max, 50.0, 0.0);
    }
    {
        char *argv[] = {"minicalo", "--energy", "12", "--x0", "0.9", NULL};
        TEST_ASSERT(cli_parse(5, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(cfg.heterogeneous == 0);
        TEST_ASSERT_NEAR(cfg.energy_min, 12.0, 0.0);
        TEST_ASSERT_NEAR(cfg.energy_max, 12.0, 0.0);
        TEST_ASSERT_NEAR(cfg.physics.radiation_length, 0.9, 0.0);
    }
    {
        /* Changed detector dimensions recentre the default beam position. */
        char *argv[] = {"minicalo", "--grid", "4,6,8", "--voxel", "1,2,3",
                        NULL};
        int argc = (int)(sizeof(argv) / sizeof(argv[0])) - 1;
        TEST_ASSERT(cli_parse(argc, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT_NEAR(cfg.x0, 2.0, 0.0);
        TEST_ASSERT_NEAR(cfg.y0, 6.0, 0.0);
        TEST_ASSERT_NEAR(cfg.z0, 0.0, 0.0);
    }
    return 0;
}

static int test_help_and_version(void)
{
    sim_config_t cfg;
    cli_options_t opts;
    FILE *f;
    char buf[4096];
    size_t n;

    {
        char *argv[] = {"minicalo", "--help", NULL};
        TEST_ASSERT(cli_parse(2, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(opts.show_help == 1);
        TEST_ASSERT(opts.show_version == 0);
    }
    {
        char *argv[] = {"minicalo", "-h", NULL};
        TEST_ASSERT(cli_parse(2, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(opts.show_help == 1);
    }
    {
        char *argv[] = {"minicalo", "--version", NULL};
        TEST_ASSERT(cli_parse(2, argv, &cfg, &opts, NULL, 0) == 0);
        TEST_ASSERT(opts.show_help == 0);
        TEST_ASSERT(opts.show_version == 1);
    }

    cli_usage(NULL);
    f = tmpfile();
    TEST_ASSERT(f != NULL);
    cli_usage(f);
    rewind(f);
    n = fread(buf, 1, sizeof(buf) - 1, f);
    buf[n] = '\0';
    TEST_ASSERT(fclose(f) == 0);
    TEST_ASSERT(strstr(buf, "Usage: minicalo") != NULL);
    TEST_ASSERT(strstr(buf, "--photon-threshold") != NULL);
    TEST_ASSERT(strstr(buf, "--out <dir>") != NULL);
    return 0;
}

static int test_errors(void)
{
    sim_config_t cfg;
    cli_options_t opts;
    char err[256];

#define EXPECT_ERR(...)                                                        \
    do {                                                                       \
        char *argv_[] = {"minicalo", __VA_ARGS__, NULL};                       \
        TEST_ASSERT(expect_error(                                                \
                        (int)(sizeof(argv_) / sizeof(argv_[0]) - 1), argv_) ==    \
                    0);                                                        \
    } while (0)

    EXPECT_ERR("--bogus");
    EXPECT_ERR("file.txt");
    EXPECT_ERR("--events");
    EXPECT_ERR("--events=");
    EXPECT_ERR("--events", "0");
    EXPECT_ERR("--events", "-3");
    EXPECT_ERR("--events", "abc");
    EXPECT_ERR("--events", "12x");
    EXPECT_ERR("--threads", "0");
    EXPECT_ERR("--threads", "1025");
    EXPECT_ERR("--threads", "x");
    EXPECT_ERR("--mode", "bogus");
    EXPECT_ERR("--energy", "0");
    EXPECT_ERR("--energy", "-1");
    EXPECT_ERR("--energy", "nan");
    EXPECT_ERR("--energy", "inf");
    EXPECT_ERR("--energy", "abc");
    EXPECT_ERR("--energy-min", "50", "--energy-max", "1");
    EXPECT_ERR("--energy-min", "1", "--energy-max", "nan");
    EXPECT_ERR("--grid", "0,4,4");
    EXPECT_ERR("--grid", "4,4");
    EXPECT_ERR("--grid", "4,4,4,4");
    EXPECT_ERR("--grid", "a,b,c");
    EXPECT_ERR("--grid", "4;4;4");
    EXPECT_ERR("--voxel", "0");
    EXPECT_ERR("--voxel", "0.5,0.5");
    EXPECT_ERR("--voxel", "-1");
    EXPECT_ERR("--voxel", "0.5,0,0.5");
    EXPECT_ERR("--pos", "20,8,1");
    EXPECT_ERR("--pos", "1,2");
    EXPECT_ERR("--pos", "1x2x3");
    EXPECT_ERR("--pos", "1,2,nan");
    EXPECT_ERR("--dir", "0,0,0");
    EXPECT_ERR("--dir", "1,2");
    EXPECT_ERR("--primary-type", "muon");
    EXPECT_ERR("--workload", "weird");
    EXPECT_ERR("--x0", "0");
    EXPECT_ERR("--x0", "-1");
    EXPECT_ERR("--x0", "0.5", "--x0-mass", "6.0");
    EXPECT_ERR("--x0-mass", "6.0", "--x0", "0.5");
    EXPECT_ERR("--x0-mass", "0");
    EXPECT_ERR("--x0-mass", "6", "--density", "0");
    EXPECT_ERR("--density", "-1");
    EXPECT_ERR("--cb", "0");
    EXPECT_ERR("--ecut", "0");
    EXPECT_ERR("--ecut", "-0.01");
    EXPECT_ERR("--photon-threshold", "0.0005");
    EXPECT_ERR("--zmin", "0.9", "--zmax", "0.1");
    EXPECT_ERR("--zmin", "-0.1");
    EXPECT_ERR("--zmax", "1.5");
    EXPECT_ERR("--pair-rmin", "0.9", "--pair-rmax", "0.1");
    EXPECT_ERR("--pair-rmin", "-0.1");
    EXPECT_ERR("--pair-rmax", "1.2");
    EXPECT_ERR("--theta0", "-0.1");
    EXPECT_ERR("--sigma-max", "-1");
    EXPECT_ERR("--eref", "0");
    EXPECT_ERR("--eref", "-2");
    EXPECT_ERR("--no-voxels=1");
    EXPECT_ERR("--help=1");
    EXPECT_ERR("--version=1");
    EXPECT_ERR("--out");
    EXPECT_ERR("--out=");
    EXPECT_ERR("--aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"
               "aaaaaaaa=1");

#undef EXPECT_ERR

    {
        char *argv[] = {"minicalo", NULL};
        TEST_ASSERT(cli_parse(1, argv, NULL, &opts, err, sizeof(err)) == -1);
        TEST_ASSERT(cli_parse(1, argv, &cfg, NULL, err, sizeof(err)) == -1);
        TEST_ASSERT(cli_parse(0, argv, &cfg, &opts, err, sizeof(err)) == -1);
        TEST_ASSERT(cli_parse(1, NULL, &cfg, &opts, err, sizeof(err)) == -1);
    }
    return 0;
}

int main(void)
{
    TEST_RUN(test_defaults);
    TEST_RUN(test_all_options);
    TEST_RUN(test_inline_values_and_aliases);
    TEST_RUN(test_workload_semantics);
    TEST_RUN(test_help_and_version);
    TEST_RUN(test_errors);

    printf("all cli tests passed\n");
    return 0;
}
