#include "cli.h"

#include <errno.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "particle.h"

void cli_options_default(cli_options_t *opts)
{
    if (opts == NULL) {
        return;
    }
    memset(opts, 0, sizeof(*opts));
    opts->mode = SIM_MODE_SEQUENTIAL;
    opts->threads = 1U;
    opts->out_dir = NULL;
    opts->write_voxels = 1;
}

void cli_usage(FILE *out)
{
    if (out == NULL) {
        return;
    }
    fputs(
        "Usage: minicalo [options]\n"
        "\n"
        "Execution:\n"
        "  --mode <sequential|static|dynamic>  execution engine (default: sequential)\n"
        "  --threads <P>                       worker count for parallel modes (default: 1)\n"
        "  --events <N>                        number of primary events (default: 1000)\n"
        "  --seed <S>                          global RNG seed (default: 12345)\n"
        "\n"
        "Detector:\n"
        "  --grid <nx,ny,nz>                   voxel counts (default: 32,32,64;\n"
        "                                      'x' separators also accepted)\n"
        "  --voxel <d|dx,dy,dz>                voxel edge length(s) in cm (default: 0.5)\n"
        "  --pos <x,y,z>                       primary entry position in cm\n"
        "                                      (default: centre of front face,\n"
        "                                      recalculated for the chosen grid)\n"
        "  --dir <ux,uy,uz>                    primary direction, normalized\n"
        "                                      (default: 0,0,1)\n"
        "\n"
        "Beam:\n"
        "  --primary-type <electron|positron|photon>  primary type (default: electron)\n"
        "  --energy <E>                        fixed primary energy in GeV (default: 10)\n"
        "  --energy-min <E> --energy-max <E>   log-uniform heterogeneous beam in GeV\n"
        "                                      (implies --workload heterogeneous)\n"
        "  --workload <homogeneous|heterogeneous>  force the workload model\n"
        "\n"
        "Physics:\n"
        "  --x0 <cm>                           radiation length X0 in cm\n"
        "                                      (default: lead, 0.5612 cm)\n"
        "  --x0-mass <g/cm2>                   radiation length as mass thickness\n"
        "                                      (converted with --density)\n"
        "  --density <g/cm3>                   material density (default: 11.35)\n"
        "  --cb <factor>                       charged interaction factor c_b (default: 1.0)\n"
        "  --ecut <GeV>                        charged tracking threshold (default: 0.001)\n"
        "  --photon-threshold <GeV>            photon tracking threshold (default: 0.01)\n"
        "  --zmin <f> --zmax <f>               bremsstrahlung energy fraction range\n"
        "                                      (default: 0.05 .. 0.95)\n"
        "  --pair-rmin <f> --pair-rmax <f>     pair energy-sharing range (default: 0.1 .. 0.9)\n"
        "  --theta0 <rad> --sigma-max <rad>    angular spread parameters\n"
        "  --eref <GeV>                        (defaults: 0.05, 0.25, 1.0)\n"
        "\n"
        "Output:\n"
        "  --out <dir>                         write <dir>/summary.json and <dir>/voxels.csv\n"
        "  --no-voxels                         omit voxels.csv when --out is given\n"
        "  --help, -h                          show this help\n"
        "  --version                           print version and exit\n"
        "\n"
        "Triples use commas: --pos 8,8,0.  --grid also accepts 'x' (32x32x64).\n",
        out);
}

static int cli_error(char *err, size_t errlen, const char *fmt, ...)
{
    if (err != NULL && errlen > 0) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(err, errlen, fmt, ap);
        va_end(ap);
    }
    return -1;
}

static int parse_double_strict(const char *text, double *out)
{
    char *end = NULL;
    double value;

    if (text == NULL || text[0] == '\0') {
        return -1;
    }
    errno = 0;
    value = strtod(text, &end);
    if (errno == ERANGE || end == text || *end != '\0' || !isfinite(value)) {
        return -1;
    }
    *out = value;
    return 0;
}

static int parse_u64_strict(const char *text, uint64_t *out)
{
    char *end = NULL;
    unsigned long long value;

    if (text == NULL || text[0] == '\0' || text[0] == '-' || text[0] == '+') {
        return -1;
    }
    errno = 0;
    value = strtoull(text, &end, 10);
    if (errno == ERANGE || end == text || *end != '\0') {
        return -1;
    }
    *out = (uint64_t)value;
    return 0;
}

static int u64_fits_size(uint64_t value)
{
#if SIZE_MAX < UINT64_MAX
    return value <= (uint64_t)SIZE_MAX;
#else
    (void)value;
    return 1;
#endif
}

static int parse_double_list(const char *text, double out[3], int allow_single)
{
    const char *p = text;
    double v[3];
    int i;

    if (text == NULL || text[0] == '\0') {
        return -1;
    }
    for (i = 0; i < 3; ++i) {
        char *end = NULL;
        if (i > 0) {
            if (*p != ',') {
                return -1;
            }
            ++p;
        }
        errno = 0;
        v[i] = strtod(p, &end);
        if (errno == ERANGE || end == p || !isfinite(v[i])) {
            return -1;
        }
        p = end;
        if (allow_single && i == 0 && *p == '\0') {
            out[0] = v[0];
            out[1] = v[0];
            out[2] = v[0];
            return 0;
        }
    }
    if (*p != '\0') {
        return -1;
    }
    out[0] = v[0];
    out[1] = v[1];
    out[2] = v[2];
    return 0;
}

static int parse_u64_triple(const char *text, uint64_t out[3])
{
    const char *p = text;
    uint64_t v[3];
    int i;

    if (text == NULL || text[0] == '\0') {
        return -1;
    }
    for (i = 0; i < 3; ++i) {
        char *end = NULL;
        unsigned long long value;
        if (i > 0) {
            if (*p != ',' && *p != 'x' && *p != 'X') {
                return -1;
            }
            ++p;
        }
        if (*p == '-' || *p == '+' || *p == '\0') {
            return -1;
        }
        errno = 0;
        value = strtoull(p, &end, 10);
        if (errno == ERANGE || end == p) {
            return -1;
        }
        v[i] = (uint64_t)value;
        p = end;
    }
    if (*p != '\0') {
        return -1;
    }
    out[0] = v[0];
    out[1] = v[1];
    out[2] = v[2];
    return 0;
}

static int take_value(int argc, char **argv, int *index, const char *name,
                      const char *inline_val, const char **out, char *err,
                      size_t errlen)
{
    if (inline_val != NULL) {
        if (inline_val[0] == '\0') {
            return cli_error(err, errlen, "option '%s' requires a value", name);
        }
        *out = inline_val;
        return 0;
    }
    if (*index + 1 >= argc) {
        return cli_error(err, errlen, "option '%s' requires a value", name);
    }
    ++*index;
    *out = argv[*index];
    return 0;
}

int cli_parse(int argc, char **argv, sim_config_t *cfg, cli_options_t *opts,
              char *err, size_t errlen)
{
    int i;
    int workload_explicit = 0;
    int pos_explicit = 0;
    int have_x0 = 0;
    int have_x0_mass = 0;
    double x0_mass = 0.0;
    char val_err[200];

    if (err != NULL && errlen > 0) {
        err[0] = '\0';
    }
    if (cfg == NULL || opts == NULL || argc < 1 || argv == NULL) {
        return cli_error(err, errlen, "invalid argument to command-line parser");
    }

    sim_config_default(cfg);
    cli_options_default(opts);

    for (i = 1; i < argc; ++i) {
        const char *arg = argv[i];
        const char *name = arg;
        const char *inline_val = NULL;
        char namebuf[64];

        if (arg == NULL || arg[0] != '-') {
            return cli_error(err, errlen, "unexpected argument '%s'",
                             arg != NULL ? arg : "(null)");
        }
        if (strcmp(arg, "-h") == 0) {
            opts->show_help = 1;
            continue;
        }
        if (arg[1] == '-') {
            const char *eq = strchr(arg, '=');
            if (eq != NULL) {
                size_t nlen = (size_t)(eq - arg);
                if (nlen >= sizeof(namebuf)) {
                    return cli_error(err, errlen, "option name too long");
                }
                memcpy(namebuf, arg, nlen);
                namebuf[nlen] = '\0';
                name = namebuf;
                inline_val = eq + 1;
            }
        }

#define NEED_VALUE(dest)                                                       \
    do {                                                                       \
        if (take_value(argc, argv, &i, name, inline_val, &(dest), err,         \
                       errlen) != 0) {                                         \
            return -1;                                                         \
        }                                                                      \
    } while (0)

#define NO_VALUE()                                                             \
    do {                                                                       \
        if (inline_val != NULL) {                                              \
            return cli_error(err, errlen,                                      \
                             "option '%s' does not take a value", name);       \
        }                                                                      \
    } while (0)

#define INVALID_VALUE()                                                        \
    return cli_error(err, errlen, "invalid value '%s' for option '%s'",        \
                     value, name)

        if (strcmp(name, "--help") == 0) {
            NO_VALUE();
            opts->show_help = 1;
        } else if (strcmp(name, "--version") == 0) {
            NO_VALUE();
            opts->show_version = 1;
        } else if (strcmp(name, "--mode") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (sim_mode_from_string(value, &opts->mode) != 0) {
                return cli_error(err, errlen,
                                 "invalid mode '%s' (expected sequential, "
                                 "static, or dynamic)",
                                 value);
            }
        } else if (strcmp(name, "--threads") == 0) {
            const char *value = NULL;
            uint64_t v = 0;
            NEED_VALUE(value);
            if (parse_u64_strict(value, &v) != 0 || v < 1 ||
                v > (uint64_t)CLI_MAX_THREADS) {
                return cli_error(err, errlen,
                                 "invalid thread count '%s' (expected 1..%u)",
                                 value, CLI_MAX_THREADS);
            }
            opts->threads = (unsigned int)v;
        } else if (strcmp(name, "--events") == 0) {
            const char *value = NULL;
            uint64_t v = 0;
            NEED_VALUE(value);
            if (parse_u64_strict(value, &v) != 0 || v == 0 ||
                !u64_fits_size(v)) {
                return cli_error(err, errlen, "invalid event count '%s'",
                                 value);
            }
            cfg->n_primaries = (size_t)v;
        } else if (strcmp(name, "--seed") == 0) {
            const char *value = NULL;
            uint64_t v = 0;
            NEED_VALUE(value);
            if (parse_u64_strict(value, &v) != 0) {
                return cli_error(err, errlen, "invalid seed '%s'", value);
            }
            cfg->seed = v;
        } else if (strcmp(name, "--energy") == 0) {
            const char *value = NULL;
            double v = 0.0;
            NEED_VALUE(value);
            if (parse_double_strict(value, &v) != 0) {
                return cli_error(err, errlen,
                                 "invalid energy '%s' (expected a finite "
                                 "number in GeV)",
                                 value);
            }
            cfg->energy_min = v;
            cfg->energy_max = v;
            if (!workload_explicit) {
                cfg->heterogeneous = 0;
            }
        } else if (strcmp(name, "--energy-min") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->energy_min) != 0) {
                return cli_error(err, errlen,
                                 "invalid minimum energy '%s'", value);
            }
        } else if (strcmp(name, "--energy-max") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->energy_max) != 0) {
                return cli_error(err, errlen,
                                 "invalid maximum energy '%s'", value);
            }
        } else if (strcmp(name, "--workload") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (strcmp(value, "homogeneous") == 0) {
                cfg->heterogeneous = 0;
            } else if (strcmp(value, "heterogeneous") == 0) {
                cfg->heterogeneous = 1;
            } else {
                return cli_error(err, errlen,
                                 "invalid workload '%s' (expected homogeneous "
                                 "or heterogeneous)",
                                 value);
            }
            workload_explicit = 1;
        } else if (strcmp(name, "--grid") == 0) {
            const char *value = NULL;
            uint64_t dims[3];
            NEED_VALUE(value);
            if (parse_u64_triple(value, dims) != 0 || dims[0] == 0 ||
                dims[1] == 0 || dims[2] == 0 || !u64_fits_size(dims[0]) ||
                !u64_fits_size(dims[1]) || !u64_fits_size(dims[2])) {
                return cli_error(err, errlen,
                                 "invalid grid '%s' (expected nx,ny,nz)", value);
            }
            cfg->nx = (size_t)dims[0];
            cfg->ny = (size_t)dims[1];
            cfg->nz = (size_t)dims[2];
        } else if (strcmp(name, "--voxel") == 0) {
            const char *value = NULL;
            double v[3];
            NEED_VALUE(value);
            if (parse_double_list(value, v, 1) != 0) {
                return cli_error(err, errlen,
                                 "invalid voxel size '%s' (expected d or "
                                 "dx,dy,dz in cm)",
                                 value);
            }
            cfg->dx = v[0];
            cfg->dy = v[1];
            cfg->dz = v[2];
        } else if (strcmp(name, "--pos") == 0) {
            const char *value = NULL;
            double v[3];
            NEED_VALUE(value);
            if (parse_double_list(value, v, 0) != 0) {
                return cli_error(err, errlen,
                                 "invalid position '%s' (expected x,y,z)",
                                 value);
            }
            cfg->x0 = v[0];
            cfg->y0 = v[1];
            cfg->z0 = v[2];
            pos_explicit = 1;
        } else if (strcmp(name, "--dir") == 0) {
            const char *value = NULL;
            double v[3];
            NEED_VALUE(value);
            if (parse_double_list(value, v, 0) != 0) {
                return cli_error(err, errlen,
                                 "invalid direction '%s' (expected ux,uy,uz)",
                                 value);
            }
            cfg->ux0 = v[0];
            cfg->uy0 = v[1];
            cfg->uz0 = v[2];
        } else if (strcmp(name, "--primary-type") == 0) {
            const char *value = NULL;
            particle_type_t type;
            NEED_VALUE(value);
            if (particle_type_from_string(value, &type) != 0) {
                return cli_error(err, errlen,
                                 "invalid primary type '%s' (expected "
                                 "electron, positron, or photon)",
                                 value);
            }
            cfg->primary_type = type;
        } else if (strcmp(name, "--x0") == 0) {
            const char *value = NULL;
            double v = 0.0;
            NEED_VALUE(value);
            if (parse_double_strict(value, &v) != 0) {
                INVALID_VALUE();
            }
            cfg->physics.radiation_length = v;
            have_x0 = 1;
        } else if (strcmp(name, "--x0-mass") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &x0_mass) != 0) {
                INVALID_VALUE();
            }
            have_x0_mass = 1;
        } else if (strcmp(name, "--density") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.density) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--cb") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value,
                                    &cfg->physics.brems_length_factor) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--ecut") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.ecut) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--photon-threshold") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value,
                                    &cfg->physics.photon_threshold) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--zmin") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.zmin) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--zmax") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.zmax) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--pair-rmin") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.pair_rmin) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--pair-rmax") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.pair_rmax) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--theta0") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.theta0) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--sigma-max") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.sigma_max) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--eref") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            if (parse_double_strict(value, &cfg->physics.e_ref) != 0) {
                INVALID_VALUE();
            }
        } else if (strcmp(name, "--out") == 0) {
            const char *value = NULL;
            NEED_VALUE(value);
            opts->out_dir = value;
        } else if (strcmp(name, "--no-voxels") == 0) {
            NO_VALUE();
            opts->write_voxels = 0;
        } else {
            return cli_error(err, errlen, "unknown option '%s'", name);
        }

#undef NEED_VALUE
#undef NO_VALUE
#undef INVALID_VALUE
    }

    if (opts->show_help || opts->show_version) {
        return 0;
    }

    if (!pos_explicit) {
        /* Keep the default beam at the centre of the front face even when
         * --grid or --voxel changed the detector dimensions. */
        cfg->x0 = 0.5 * (double)cfg->nx * cfg->dx;
        cfg->y0 = 0.5 * (double)cfg->ny * cfg->dy;
        cfg->z0 = 0.0;
    }

    if (have_x0 && have_x0_mass) {
        return cli_error(err, errlen,
                         "specify only one of --x0 and --x0-mass");
    }
    if (have_x0_mass) {
        if (!(x0_mass > 0.0)) {
            return cli_error(err, errlen, "--x0-mass must be > 0");
        }
        if (!(cfg->physics.density > 0.0)) {
            return cli_error(err, errlen,
                             "--density must be > 0 when using --x0-mass");
        }
        cfg->physics.radiation_length = x0_mass / cfg->physics.density;
        if (!isfinite(cfg->physics.radiation_length) ||
            !(cfg->physics.radiation_length > 0.0)) {
            return cli_error(
                err, errlen,
                "invalid radiation length derived from --x0-mass/--density");
        }
    }

    if (!workload_explicit && cfg->energy_min != cfg->energy_max) {
        cfg->heterogeneous = 1;
    }

    if (sim_config_validate(cfg, val_err, sizeof(val_err)) != 0) {
        return cli_error(err, errlen, "%s", val_err);
    }
    return 0;
}
