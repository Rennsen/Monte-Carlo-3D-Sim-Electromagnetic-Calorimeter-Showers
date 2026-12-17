#ifndef MINICALO_IO_H
#define MINICALO_IO_H

/*
 * Result writers used by the CLI and by analysis tools.
 *
 *   summary.json  machine-readable run summary: configuration, physics
 *                 parameters, energy budget, statistics, timing, and
 *                 per-worker metrics;
 *   voxels.csv    nonzero voxels, one row per voxel:
 *                 i,j,k,x_cm,y_cm,z_cm,edep_gev
 *                 (x_cm etc. are voxel centres).
 *
 * Numbers are written with "%.17g" so files round-trip doubles exactly.
 */

#include <stddef.h>

#include "config.h"
#include "detector.h"
#include "sim.h"

/* Create `path` and missing parent directories (like mkdir -p).
 * Returns 0 on success (including when the directory already exists),
 * -1 on empty/invalid path or filesystem error. */
int io_ensure_dir(const char *path);

/* Number of voxels with nonzero deposited energy. */
size_t io_count_nonzero_voxels(const detector_t *det);

/* Write the run summary JSON.  Returns 0 on success, -1 on error. */
int io_write_summary_json(const char *path, const sim_config_t *cfg,
                          const sim_result_t *res);

/* Write nonzero voxels as CSV.  Returns 0 on success, -1 on error. */
int io_write_voxels_csv(const char *path, const sim_result_t *res);

#endif /* MINICALO_IO_H */
