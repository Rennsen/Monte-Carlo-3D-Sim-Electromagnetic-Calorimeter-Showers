#include "io.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#ifdef _WIN32
#include <direct.h>
#include <sys/stat.h>
#define io_mkdir(path) _mkdir(path)
#else
#include <sys/stat.h>
#include <sys/types.h>
#define io_mkdir(path) mkdir((path), 0755)
#endif

#include "version.h"

static int io_is_directory(const char *path)
{
    struct stat st;

    if (stat(path, &st) != 0) {
        return 0;
    }
    return (st.st_mode & S_IFDIR) != 0;
}

int io_ensure_dir(const char *path)
{
    char buf[4096];
    size_t len;
    size_t i;

    if (path == NULL || path[0] == '\0') {
        return -1;
    }
    len = strlen(path);
    if (len >= sizeof(buf)) {
        return -1;
    }
    memcpy(buf, path, len + 1);

    while (len > 1 && (buf[len - 1] == '/' || buf[len - 1] == '\\')) {
        buf[--len] = '\0';
    }

    for (i = 1; i < len; ++i) {
        if (buf[i] == '/' || buf[i] == '\\') {
            char saved;
            if (i == 2 && buf[1] == ':') {
                continue; /* Windows drive prefix, e.g. "C:/dir" */
            }
            saved = buf[i];
            buf[i] = '\0';
            if (io_mkdir(buf) != 0 &&
                (errno != EEXIST || !io_is_directory(buf))) {
                return -1;
            }
            buf[i] = saved;
        }
    }
    if (io_mkdir(buf) != 0 && (errno != EEXIST || !io_is_directory(buf))) {
        return -1;
    }
    return 0;
}

size_t io_count_nonzero_voxels(const detector_t *det)
{
    size_t count = 0;
    size_t n;
    size_t idx;

    if (det == NULL || det->energy == NULL) {
        return 0;
    }
    n = det->nx * det->ny * det->nz;
    for (idx = 0; idx < n; ++idx) {
        if (det->energy[idx] != 0.0) {
            ++count;
        }
    }
    return count;
}

static void json_double(FILE *f, double value)
{
    if (isfinite(value)) {
        fprintf(f, "%.17g", value);
    } else {
        fputs("null", f);
    }
}

int io_write_summary_json(const char *path, const sim_config_t *cfg,
                          const sim_result_t *res)
{
    FILE *f;
    size_t nz;
    size_t w;
    int bad;

    if (path == NULL || path[0] == '\0' || cfg == NULL || res == NULL ||
        res->map.energy == NULL || res->worker_busy == NULL ||
        res->worker_tracks == NULL) {
        return -1;
    }

    f = fopen(path, "wb");
    if (f == NULL) {
        return -1;
    }

    nz = io_count_nonzero_voxels(&res->map);

    fprintf(f, "{\n");
    fprintf(f, "  \"project\": \"%s\",\n", MINICALO_PROJECT);
    fprintf(f, "  \"version\": \"%s\",\n", MINICALO_VERSION);
    fprintf(f, "  \"mode\": \"%s\",\n", sim_mode_name(res->mode));
    fprintf(f, "  \"events\": %zu,\n", res->n_primaries);
    fprintf(f, "  \"seed\": %" PRIu64 ",\n", res->seed);
    fprintf(f, "  \"threads\": %zu,\n", res->n_workers);

    fprintf(f, "  \"grid\": {\"nx\": %zu, \"ny\": %zu, \"nz\": %zu},\n",
            cfg->nx, cfg->ny, cfg->nz);
    fprintf(f, "  \"voxel_cm\": {\"dx\": ");
    json_double(f, cfg->dx);
    fputs(", \"dy\": ", f);
    json_double(f, cfg->dy);
    fputs(", \"dz\": ", f);
    json_double(f, cfg->dz);
    fputs("},\n", f);
    fprintf(f, "  \"detector_cm\": {\"lx\": ");
    json_double(f, (double)cfg->nx * cfg->dx);
    fputs(", \"ly\": ", f);
    json_double(f, (double)cfg->ny * cfg->dy);
    fputs(", \"lz\": ", f);
    json_double(f, (double)cfg->nz * cfg->dz);
    fputs("},\n", f);

    fprintf(f, "  \"primary\": {\"type\": \"%s\", \"x\": ",
            particle_type_name(cfg->primary_type));
    json_double(f, cfg->x0);
    fputs(", \"y\": ", f);
    json_double(f, cfg->y0);
    fputs(", \"z\": ", f);
    json_double(f, cfg->z0);
    fputs(", \"ux\": ", f);
    json_double(f, cfg->ux0);
    fputs(", \"uy\": ", f);
    json_double(f, cfg->uy0);
    fputs(", \"uz\": ", f);
    json_double(f, cfg->uz0);
    fputs("},\n", f);

    fprintf(f, "  \"workload\": \"%s\",\n",
            cfg->heterogeneous ? "heterogeneous" : "homogeneous");
    fputs("  \"beam_energy_gev\": {\"min\": ", f);
    json_double(f, cfg->energy_min);
    fputs(", \"max\": ", f);
    json_double(f, cfg->energy_max);
    fputs("},\n", f);

    fputs("  \"physics\": {\n", f);
    fputs("    \"radiation_length_cm\": ", f);
    json_double(f, cfg->physics.radiation_length);
    fputs(",\n    \"density_g_cm3\": ", f);
    json_double(f, cfg->physics.density);
    fputs(",\n    \"brems_length_factor\": ", f);
    json_double(f, cfg->physics.brems_length_factor);
    fputs(",\n    \"ecut_gev\": ", f);
    json_double(f, cfg->physics.ecut);
    fputs(",\n    \"photon_threshold_gev\": ", f);
    json_double(f, cfg->physics.photon_threshold);
    fputs(",\n    \"zmin\": ", f);
    json_double(f, cfg->physics.zmin);
    fputs(",\n    \"zmax\": ", f);
    json_double(f, cfg->physics.zmax);
    fputs(",\n    \"pair_rmin\": ", f);
    json_double(f, cfg->physics.pair_rmin);
    fputs(",\n    \"pair_rmax\": ", f);
    json_double(f, cfg->physics.pair_rmax);
    fputs(",\n    \"theta0_rad\": ", f);
    json_double(f, cfg->physics.theta0);
    fputs(",\n    \"sigma_max_rad\": ", f);
    json_double(f, cfg->physics.sigma_max);
    fputs(",\n    \"e_ref_gev\": ", f);
    json_double(f, cfg->physics.e_ref);
    fputs(",\n    \"electron_mass_gev\": ", f);
    json_double(f, cfg->physics.electron_mass);
    fputs("\n  },\n", f);

    fputs("  \"energy_budget_gev\": {\n", f);
    fputs("    \"initial\": ", f);
    json_double(f, res->initial_energy);
    fputs(",\n    \"deposited\": ", f);
    json_double(f, res->deposited_energy);
    fputs(",\n    \"escaped\": ", f);
    json_double(f, res->escaped_energy);
    fputs(",\n    \"rest_mass\": ", f);
    json_double(f, res->rest_mass_energy);
    fputs(",\n    \"conservation_error\": ", f);
    json_double(f, res->conservation_error);
    fputs(",\n    \"conservation_relative_error\": ", f);
    json_double(f, res->conservation_relative_error);
    fputs("\n  },\n", f);

    fputs("  \"stats\": {\n", f);
    fprintf(f, "    \"tracks_generated\": %" PRIu64 ",\n",
            res->stats.tracks_generated);
    fprintf(f, "    \"tracks_processed\": %" PRIu64 ",\n",
            res->stats.tracks_processed);
    fprintf(f, "    \"interactions\": %" PRIu64 ",\n",
            res->stats.interactions);
    fprintf(f, "    \"bremsstrahlung\": %" PRIu64 ",\n",
            res->stats.brems_count);
    fprintf(f, "    \"pair_production\": %" PRIu64 ",\n",
            res->stats.pair_count);
    fprintf(f, "    \"deposits\": %" PRIu64 ",\n", res->stats.deposits);
    fprintf(f, "    \"escapes\": %" PRIu64 ",\n", res->stats.escapes);
    fprintf(f, "    \"below_threshold\": %" PRIu64 ",\n",
            res->stats.below_threshold);
    fprintf(f, "    \"deposit_errors\": %" PRIu64 "\n",
            res->stats.deposit_errors);
    fputs("  },\n", f);

    fputs("  \"timing_s\": {\"total\": ", f);
    json_double(f, res->time_total);
    fputs(", \"transport\": ", f);
    json_double(f, res->time_transport);
    fputs(", \"worker_create\": ", f);
    json_double(f, res->time_worker_create);
    fputs(", \"reduction\": ", f);
    json_double(f, res->time_reduction);
    fputs("},\n", f);

    fputs("  \"worker_busy_s\": [", f);
    for (w = 0; w < res->n_workers && w < res->worker_capacity; ++w) {
        if (w > 0) {
            fputs(", ", f);
        }
        json_double(f, res->worker_busy[w]);
    }
    fputs("],\n", f);

    fputs("  \"worker_tracks\": [", f);
    for (w = 0; w < res->n_workers && w < res->worker_capacity; ++w) {
        fprintf(f, "%s%" PRIu64, (w > 0) ? ", " : "",
                res->worker_tracks[w]);
    }
    fputs("],\n", f);

    fputs("  \"load_imbalance\": ", f);
    json_double(f, res->load_imbalance);
    fputs(",\n", f);
    fprintf(f, "  \"deposit_errors\": %" PRIu64 ",\n", res->deposit_errors);
    fprintf(f, "  \"voxels_nonzero\": %zu\n", nz);
    fputs("}\n", f);

    bad = ferror(f);
    if (fclose(f) != 0) {
        bad = 1;
    }
    return bad ? -1 : 0;
}

int io_write_voxels_csv(const char *path, const sim_result_t *res)
{
    FILE *f;
    size_t i;
    size_t j;
    size_t k;
    int bad;

    if (path == NULL || path[0] == '\0' || res == NULL ||
        res->map.energy == NULL) {
        return -1;
    }

    f = fopen(path, "wb");
    if (f == NULL) {
        return -1;
    }

    fputs("i,j,k,x_cm,y_cm,z_cm,edep_gev\n", f);
    for (i = 0; i < res->map.nx; ++i) {
        for (j = 0; j < res->map.ny; ++j) {
            for (k = 0; k < res->map.nz; ++k) {
                double e = res->map.energy[detector_index(&res->map, i, j, k)];
                if (e == 0.0) {
                    continue;
                }
                fprintf(f, "%zu,%zu,%zu,", i, j, k);
                json_double(f, ((double)i + 0.5) * res->map.dx);
                fputc(',', f);
                json_double(f, ((double)j + 0.5) * res->map.dy);
                fputc(',', f);
                json_double(f, ((double)k + 0.5) * res->map.dz);
                fputc(',', f);
                json_double(f, e);
                fputc('\n', f);
            }
        }
    }

    bad = ferror(f);
    if (fclose(f) != 0) {
        bad = 1;
    }
    return bad ? -1 : 0;
}
