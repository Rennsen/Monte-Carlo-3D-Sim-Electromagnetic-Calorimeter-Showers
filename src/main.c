/*
 * MiniCalo -- parallel Monte Carlo simulation of 3D electromagnetic
 * calorimeter showers using POSIX threads.
 *
 * Command-line driver: parses options into a simulation configuration,
 * runs the selected execution engine, prints a human-readable summary,
 * and optionally writes summary.json / voxels.csv.
 */

#include <inttypes.h>
#include <stdio.h>
#include <string.h>

#include "cli.h"
#include "config.h"
#include "io.h"
#include "sim.h"
#include "version.h"

static void print_run_summary(const sim_config_t *cfg, const sim_result_t *res)
{
    printf("%s %s\n", MINICALO_PROJECT, MINICALO_VERSION);
    printf("mode: %s (%zu worker%s), events: %zu, seed: %" PRIu64 "\n",
           sim_mode_name(res->mode), res->n_workers,
           res->n_workers == 1 ? "" : "s", res->n_primaries, res->seed);
    printf("grid: %zux%zux%zu voxels of %.9gx%.9gx%.9g cm "
           "(detector %.9gx%.9gx%.9g cm)\n",
           cfg->nx, cfg->ny, cfg->nz, cfg->dx, cfg->dy, cfg->dz,
           (double)cfg->nx * cfg->dx, (double)cfg->ny * cfg->dy,
           (double)cfg->nz * cfg->dz);
    printf("beam: %s, %s, %s", particle_type_name(cfg->primary_type),
           cfg->heterogeneous ? "heterogeneous" : "homogeneous",
           "E in GeV");
    if (cfg->heterogeneous) {
        printf(" = [%.9g, %.9g] log-uniform\n", cfg->energy_min,
               cfg->energy_max);
    } else {
        printf(" = %.9g\n", cfg->energy_min);
    }
    printf("physics: X0=%.9g cm, density=%.9g g/cm3, c_b=%.9g, "
           "Ecut=%.9g GeV, photon threshold=%.9g GeV\n",
           cfg->physics.radiation_length, cfg->physics.density,
           cfg->physics.brems_length_factor, cfg->physics.ecut,
           cfg->physics.photon_threshold);
    printf("energy [GeV]: initial=%.12g deposited=%.12g escaped=%.12g "
           "rest_mass=%.12g\n",
           res->initial_energy, res->deposited_energy, res->escaped_energy,
           res->rest_mass_energy);
    printf("conservation error: %.12g (relative %.12g)\n",
           res->conservation_error, res->conservation_relative_error);
    printf("tracks: generated=%" PRIu64 " processed=%" PRIu64
           " interactions=%" PRIu64 " (brems=%" PRIu64 " pair=%" PRIu64 ")\n",
           res->stats.tracks_generated, res->stats.tracks_processed,
           res->stats.interactions, res->stats.brems_count,
           res->stats.pair_count);
    printf("closures: deposits=%" PRIu64 " escapes=%" PRIu64
           " below_threshold=%" PRIu64 " deposit_errors=%" PRIu64 "\n",
           res->stats.deposits, res->stats.escapes,
           res->stats.below_threshold, res->stats.deposit_errors);
    printf("timing [s]: total=%.9g transport=%.9g worker_create=%.9g "
           "reduction=%.9g\n",
           res->time_total, res->time_transport, res->time_worker_create,
           res->time_reduction);
    printf("load imbalance: %.9g, nonzero voxels: %zu\n", res->load_imbalance,
           io_count_nonzero_voxels(&res->map));
}

int main(int argc, char **argv)
{
    sim_config_t cfg;
    cli_options_t opts;
    char err[256];
    sim_context_t ctx;
    sim_result_t res;
    size_t n_maps = 1;
    int exit_code = 0;

    if (cli_parse(argc, argv, &cfg, &opts, err, sizeof(err)) != 0) {
        fprintf(stderr, "minicalo: %s\n", err);
        fprintf(stderr, "Try 'minicalo --help' for usage.\n");
        return 2;
    }
    if (opts.show_help) {
        cli_usage(stdout);
        return 0;
    }
    if (opts.show_version) {
        printf("%s %s\n", MINICALO_PROJECT, MINICALO_VERSION);
        return 0;
    }

    n_maps = (opts.mode == SIM_MODE_SEQUENTIAL) ? 1 : (size_t)opts.threads;

    if (sim_context_init(&ctx, &cfg, n_maps) != 0) {
        fprintf(stderr,
                "minicalo: failed to initialize simulation context\n");
        return 1;
    }
    if (sim_result_init(&res, &ctx, n_maps) != 0) {
        fprintf(stderr, "minicalo: failed to allocate result buffers\n");
        sim_context_free(&ctx);
        return 1;
    }

    if (opts.mode == SIM_MODE_SEQUENTIAL) {
        if (sim_run_sequential(&ctx, &res) != 0) {
            fprintf(stderr, "minicalo: sequential simulation failed\n");
            exit_code = 1;
            goto done;
        }
    } else if (opts.mode == SIM_MODE_STATIC) {
        if (sim_run_static(&ctx, opts.threads, &res) != 0) {
            fprintf(stderr, "minicalo: static parallel simulation failed\n");
            exit_code = 1;
            goto done;
        }
    } else {
        if (sim_run_dynamic(&ctx, opts.threads, &res) != 0) {
            fprintf(stderr, "minicalo: dynamic parallel simulation failed\n");
            exit_code = 1;
            goto done;
        }
    }

    print_run_summary(&cfg, &res);

    if (opts.out_dir != NULL) {
        char summary_path[4096];
        char voxels_path[4096];
        int n1;
        int n2;

        if (io_ensure_dir(opts.out_dir) != 0) {
            fprintf(stderr, "minicalo: cannot create output directory '%s'\n",
                    opts.out_dir);
            exit_code = 1;
            goto done;
        }
        n1 = snprintf(summary_path, sizeof(summary_path), "%s/summary.json",
                      opts.out_dir);
        n2 = snprintf(voxels_path, sizeof(voxels_path), "%s/voxels.csv",
                      opts.out_dir);
        if (n1 < 0 || (size_t)n1 >= sizeof(summary_path) || n2 < 0 ||
            (size_t)n2 >= sizeof(voxels_path)) {
            fprintf(stderr, "minicalo: output path is too long\n");
            exit_code = 1;
            goto done;
        }

        if (io_write_summary_json(summary_path, &cfg, &res) != 0) {
            fprintf(stderr, "minicalo: failed to write '%s'\n", summary_path);
            exit_code = 1;
            goto done;
        }
        printf("wrote %s\n", summary_path);

        if (opts.write_voxels) {
            if (io_write_voxels_csv(voxels_path, &res) != 0) {
                fprintf(stderr, "minicalo: failed to write '%s'\n",
                        voxels_path);
                exit_code = 1;
                goto done;
            }
            printf("wrote %s\n", voxels_path);
        }
    }

done:
    sim_result_free(&res);
    sim_context_free(&ctx);
    return exit_code;
}
