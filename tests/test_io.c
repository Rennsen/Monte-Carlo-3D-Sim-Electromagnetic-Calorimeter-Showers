#include "io.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifdef _WIN32
#include <direct.h>
#define test_rmdir _rmdir
#else
#include <unistd.h>
#define test_rmdir rmdir
#endif

#include "sim.h"
#include "test_util.h"

static int read_text(const char *path, char *buf, size_t size)
{
    FILE *f = fopen(path, "rb");
    size_t n;

    if (f == NULL) {
        return -1;
    }
    n = fread(buf, 1, size - 1, f);
    if (ferror(f)) {
        fclose(f);
        return -1;
    }
    buf[n] = '\0';
    if (fclose(f) != 0) {
        return -1;
    }
    return 0;
}

static int test_ensure_dir(void)
{
    FILE *f;

    remove("test_io_tmp_file");
    TEST_ASSERT(io_ensure_dir(NULL) == -1);
    TEST_ASSERT(io_ensure_dir("") == -1);

    TEST_ASSERT(io_ensure_dir("test_io_tmp_dir/nested/deep") == 0);
    TEST_ASSERT(io_ensure_dir("test_io_tmp_dir/nested/deep") == 0);
    TEST_ASSERT(io_ensure_dir("test_io_tmp_dir") == 0);

    f = fopen("test_io_tmp_dir/nested/deep/probe.txt", "wb");
    TEST_ASSERT(f != NULL);
    fputs("ok", f);
    TEST_ASSERT(fclose(f) == 0);

    /* An existing regular file is not a directory. */
    f = fopen("test_io_tmp_file", "wb");
    TEST_ASSERT(f != NULL);
    fputs("x", f);
    TEST_ASSERT(fclose(f) == 0);
    TEST_ASSERT(io_ensure_dir("test_io_tmp_file") == -1);
    remove("test_io_tmp_file");

    remove("test_io_tmp_dir/nested/deep/probe.txt");
    TEST_ASSERT(test_rmdir("test_io_tmp_dir/nested/deep") == 0);
    TEST_ASSERT(test_rmdir("test_io_tmp_dir/nested") == 0);
    TEST_ASSERT(test_rmdir("test_io_tmp_dir") == 0);
    return 0;
}

static int test_voxels_csv(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    char buf[2048];
    const char *expected =
        "i,j,k,x_cm,y_cm,z_cm,edep_gev\n"
        "0,0,0,0.5,1,1.5,1.25\n"
        "2,2,1,2.5,5,4.5,2.5\n";

    sim_config_default(&cfg);
    cfg.nx = 4;
    cfg.ny = 3;
    cfg.nz = 2;
    cfg.dx = 1.0;
    cfg.dy = 2.0;
    cfg.dz = 3.0;
    cfg.x0 = 2.0;
    cfg.y0 = 3.0;
    cfg.z0 = 1.5;
    cfg.n_primaries = 2;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);

    TEST_ASSERT(io_count_nonzero_voxels(NULL) == 0);
    TEST_ASSERT(io_count_nonzero_voxels(&ctx.geometry) == 0);
    TEST_ASSERT(io_count_nonzero_voxels(&res.map) == 0);

    /* Empty map: header only. */
    TEST_ASSERT(io_write_voxels_csv("test_io_voxels_tmp.csv", &res) == 0);
    TEST_ASSERT(read_text("test_io_voxels_tmp.csv", buf, sizeof(buf)) == 0);
    TEST_ASSERT(strcmp(buf, "i,j,k,x_cm,y_cm,z_cm,edep_gev\n") == 0);

    /* Two deposits: (i=0,j=0,k=0) and (i=2,j=2,k=1) in i,j,k order. */
    TEST_ASSERT(detector_deposit(&res.map, 0.5, 0.5, 0.5, 1.25) == 0);
    TEST_ASSERT(detector_deposit(&res.map, 2.5, 5.5, 4.5, 2.5) == 0);
    TEST_ASSERT(io_count_nonzero_voxels(&res.map) == 2);

    TEST_ASSERT(io_write_voxels_csv("test_io_voxels_tmp.csv", &res) == 0);
    TEST_ASSERT(read_text("test_io_voxels_tmp.csv", buf, sizeof(buf)) == 0);
    TEST_ASSERT(strcmp(buf, expected) == 0);

    TEST_ASSERT(io_write_voxels_csv(NULL, &res) == -1);
    TEST_ASSERT(io_write_voxels_csv("", &res) == -1);
    TEST_ASSERT(io_write_voxels_csv("test_io_voxels_tmp.csv", NULL) == -1);
    TEST_ASSERT(io_write_voxels_csv("test_io_missing_dir_xyz/voxels.csv",
                                    &res) == -1);

    remove("test_io_voxels_tmp.csv");
    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

static int test_summary_json(void)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    char buf[32768];
    char *p;
    size_t len;
    int opens = 0;
    int closes = 0;

    sim_config_default(&cfg);
    cfg.nx = 4;
    cfg.ny = 4;
    cfg.nz = 8;
    cfg.dx = 0.5;
    cfg.dy = 0.5;
    cfg.dz = 0.5;
    cfg.x0 = 1.0;
    cfg.y0 = 1.0;
    cfg.z0 = 0.0;
    cfg.n_primaries = 3;
    cfg.energy_min = 1.0;
    cfg.energy_max = 1.0;
    cfg.seed = 4242;
    cfg.physics.radiation_length = 1e6;
    cfg.physics.brems_length_factor = 1e6;

    TEST_ASSERT(sim_context_init(&ctx, &cfg, 1) == 0);
    TEST_ASSERT(sim_result_init(&res, &ctx, 1) == 0);
    TEST_ASSERT(sim_run_sequential(&ctx, &res) == 0);

    TEST_ASSERT(io_write_summary_json("test_io_summary_tmp.json", &cfg,
                                      &res) == 0);
    TEST_ASSERT(read_text("test_io_summary_tmp.json", buf, sizeof(buf)) == 0);

    TEST_ASSERT(strstr(buf, "\"project\": \"MiniCalo\"") != NULL);
    TEST_ASSERT(strstr(buf, "\"mode\": \"sequential\"") != NULL);
    TEST_ASSERT(strstr(buf, "\"events\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"seed\": 4242") != NULL);
    TEST_ASSERT(strstr(buf, "\"threads\": 1") != NULL);
    TEST_ASSERT(strstr(buf, "\"grid\": {\"nx\": 4, \"ny\": 4, \"nz\": 8}") !=
                NULL);
    TEST_ASSERT(strstr(buf, "\"voxel_cm\": {\"dx\": 0.5, \"dy\": 0.5, "
                              "\"dz\": 0.5}") != NULL);
    TEST_ASSERT(strstr(buf, "\"detector_cm\": {\"lx\": 2, \"ly\": 2, "
                              "\"lz\": 4}") != NULL);
    TEST_ASSERT(strstr(buf, "\"type\": \"electron\"") != NULL);
    TEST_ASSERT(strstr(buf, "\"workload\": \"homogeneous\"") != NULL);
    TEST_ASSERT(strstr(buf, "\"beam_energy_gev\": {\"min\": 1, \"max\": 1}") !=
                NULL);
    TEST_ASSERT(strstr(buf, "\"radiation_length_cm\": 1000000") != NULL);
    TEST_ASSERT(strstr(buf, "\"initial\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"deposited\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"escaped\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"rest_mass\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"conservation_error\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"tracks_generated\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"tracks_processed\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"interactions\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"bremsstrahlung\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"pair_production\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"escapes\": 3") != NULL);
    TEST_ASSERT(strstr(buf, "\"deposit_errors\": 0") != NULL);
    TEST_ASSERT(strstr(buf, "\"worker_tracks\": [3]") != NULL);
    TEST_ASSERT(strstr(buf, "\"load_imbalance\": 1") != NULL);
    TEST_ASSERT(strstr(buf, "\"voxels_nonzero\": 0") != NULL);

    len = strlen(buf);
    TEST_ASSERT(len >= 2 && strcmp(buf + len - 2, "}\n") == 0);
    for (p = buf; *p != '\0'; ++p) {
        if (*p == '{') {
            ++opens;
        } else if (*p == '}') {
            ++closes;
        }
    }
    TEST_ASSERT(opens == closes && opens >= 8);

    TEST_ASSERT(io_write_summary_json(NULL, &cfg, &res) == -1);
    TEST_ASSERT(io_write_summary_json("", &cfg, &res) == -1);
    TEST_ASSERT(io_write_summary_json("test_io_summary_tmp.json", NULL,
                                      &res) == -1);
    TEST_ASSERT(io_write_summary_json("test_io_summary_tmp.json", &cfg,
                                      NULL) == -1);
    TEST_ASSERT(io_write_summary_json("test_io_missing_dir_xyz/summary.json",
                                      &cfg, &res) == -1);

    remove("test_io_summary_tmp.json");
    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

int main(void)
{
    TEST_RUN(test_ensure_dir);
    TEST_RUN(test_voxels_csv);
    TEST_RUN(test_summary_json);

    printf("all io tests passed\n");
    return 0;
}
