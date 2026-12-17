#ifndef MINICALO_CLI_H
#define MINICALO_CLI_H

/*
 * Command-line parsing for the `minicalo` executable.
 *
 * `cli_parse` starts from sim_config_default() and cli_options_default(),
 * applies the arguments, resolves derived settings (for example
 * --x0-mass / --density and the implicit heterogeneous workload), and
 * validates the final configuration.  It never allocates or mutates
 * argument strings; pointers stored in `opts` refer into `argv`.
 */

#include <stddef.h>
#include <stdio.h>

#include "config.h"
#include "sim.h"

#define CLI_MAX_THREADS 1024U

typedef struct {
    sim_mode_t mode;
    unsigned int threads;
    const char *out_dir; /* NULL: write no files */
    int write_voxels;    /* 1 unless --no-voxels */
    int show_help;
    int show_version;
} cli_options_t;

void cli_options_default(cli_options_t *opts);

/* Returns 0 on success (including --help / --version, see opts), -1 on a
 * parse or configuration error with a message written to `err`. */
int cli_parse(int argc, char **argv, sim_config_t *cfg, cli_options_t *opts,
              char *err, size_t errlen);

void cli_usage(FILE *out);

#endif /* MINICALO_CLI_H */
