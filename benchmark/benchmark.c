/*
 * MiniCalo benchmark harness.
 *
 * Measures sequential, static-parallel, and dynamic-parallel execution over
 * a representative matrix of event counts, beam energies, detector grids,
 * thread counts, and workload models.  For every configuration a context
 * with the maximum worker count (16) and a matching result are allocated
 * once, outside all timed regions, and reused for every mode, thread count,
 * warm-up, and measured repetition.  Timing therefore covers only engine
 * execution as reported by sim_result_t (reset, worker creation, transport,
 * and reduction); CSV output happens after the timed call.
 *
 * Every configuration starts with the sequential reference.  Static and
 * dynamic runs must reproduce all integer particle/interaction counters
 * exactly, report zero deposit errors, and close the energy budget within
 * 1e-9 relative error, otherwise the benchmark aborts with a non-zero exit
 * status.
 */

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "config.h"
#include "sim.h"
#include "timer.h"

#define BENCH_MAX_THREADS 16U

typedef struct {
    int heterogeneous;
    size_t events;
    double energy_min;
    double energy_max;
    size_t nx;
    size_t ny;
    size_t nz;
    double voxel;
    size_t threads[5];
    size_t n_threads;
} bench_case_t;

/* Full matrix: documented representative slices of the lab parameter space. */
static const bench_case_t BENCH_FULL_CASES[] = {
    /* Thread scaling: 1,000 events, 10 GeV, 32x32x64, homogeneous. */
    {0, 1000, 10.0, 10.0, 32, 32, 64, 0.5, {2, 4, 6, 8, 16}, 5},
    /* Event scaling: 5,000 and 10,000 events, 10 GeV, 32x32x64. */
    {0, 5000, 10.0, 10.0, 32, 32, 64, 0.5, {4, 8}, 2},
    {0, 10000, 10.0, 10.0, 32, 32, 64, 0.5, {4, 8}, 2},
    /* Energy scaling: 1 and 50 GeV, 1,000 events, 32x32x64, P = 8. */
    {0, 1000, 1.0, 1.0, 32, 32, 64, 0.5, {8}, 1},
    {0, 1000, 50.0, 50.0, 32, 32, 64, 0.5, {8}, 1},
    /* Grid scaling: 64x64x128, 1,000 events, 10 GeV. */
    {0, 1000, 10.0, 10.0, 64, 64, 128, 0.5, {4, 8}, 2},
    /* Heterogeneous workload: 1,000 events log-uniform in [1, 50] GeV. */
    {1, 1000, 1.0, 50.0, 32, 32, 64, 0.5, {2, 4, 8, 16}, 4},
};

/* Fast smoke matrix used by CTest and for quick sanity checks. */
static const bench_case_t BENCH_QUICK_CASES[] = {
    {0, 24, 1.0, 1.0, 8, 8, 16, 0.5, {2, 4}, 2},
    {1, 16, 0.5, 3.0, 8, 8, 16, 0.5, {2, 4}, 2},
};

typedef struct {
    const char *out_path;
    const char *busy_path;
    char derived_busy_path[4096];
    uint64_t reps;
    uint64_t warmup;
    uint64_t seed;
    int quick;
    int show_help;
    int out_set;
    int busy_set;
} bench_options_t;

static void print_usage(FILE *stream)
{
    fprintf(stream,
            "Usage: minicalo_benchmark [options]\n"
            "\n"
            "Runs the MiniCalo benchmark matrix and writes one row per measured\n"
            "repetition to CSV.  Context/result allocation and file I/O are outside\n"
            "timed regions; every (configuration, mode, threads) is warmed up and\n"
            "then measured for --reps repetitions.\n"
            "\n"
            "Options:\n"
            "  --out PATH               results CSV (default benchmark/results.csv)\n"
            "  --worker-busy-out PATH   per-worker CSV (default: worker_busy.csv in\n"
            "                           the same directory as --out)\n"
            "  --reps N                 measured repetitions (default 3, N >= 1)\n"
            "  --warmup N               discarded warm-up runs (default 1)\n"
            "  --seed S                 global RNG seed (default 12345)\n"
            "  --quick                  small fast matrix for smoke tests\n"
            "  --help                   show this help and exit\n");
}

static int parse_u64(const char *text, uint64_t *out)
{
    char *end = NULL;
    unsigned long long value;

    if (text == NULL || *text == '\0' || *text == '-') {
        return -1;
    }
    errno = 0;
    value = strtoull(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0') {
        return -1;
    }
    *out = (uint64_t)value;
    return 0;
}

/* Accept both "--name=value" and "--name value". */
static int option_value(int argc, char **argv, int *index, const char *name,
                        const char **value)
{
    const char *arg = argv[*index];
    size_t name_len = strlen(name);

    if (strncmp(arg, name, name_len) != 0) {
        return 0;
    }
    if (arg[name_len] == '=') {
        *value = arg + name_len + 1;
        return 1;
    }
    if (arg[name_len] == '\0') {
        if (*index + 1 >= argc) {
            return -1;
        }
        *index += 1;
        *value = argv[*index];
        return 1;
    }
    return 0;
}

static int derive_busy_path(const char *out_path, char *buffer, size_t buflen)
{
    const char *last_sep = NULL;
    const char *cursor;
    const char *base = "worker_busy.csv";
    size_t prefix_len;
    size_t base_len = strlen(base);

    for (cursor = out_path; *cursor != '\0'; ++cursor) {
        if (*cursor == '/' || *cursor == '\\') {
            last_sep = cursor;
        }
    }
    prefix_len = (last_sep != NULL) ? (size_t)(last_sep - out_path + 1) : 0;
    if (prefix_len + base_len + 1 > buflen) {
        return -1;
    }
    if (prefix_len > 0) {
        memcpy(buffer, out_path, prefix_len);
    }
    memcpy(buffer + prefix_len, base, base_len + 1);
    return 0;
}

static int parse_options(int argc, char **argv, bench_options_t *opts)
{
    int i;

    memset(opts, 0, sizeof(*opts));
    opts->out_path = "benchmark/results.csv";
    opts->reps = 3;
    opts->warmup = 1;
    opts->seed = 12345;

    for (i = 1; i < argc; ++i) {
        const char *value = NULL;
        int matched;

        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            opts->show_help = 1;
            return 0;
        }
        if (strcmp(argv[i], "--quick") == 0) {
            opts->quick = 1;
            continue;
        }

        matched = option_value(argc, argv, &i, "--out", &value);
        if (matched != 0) {
            if (matched < 0) {
                return -1;
            }
            opts->out_path = value;
            opts->out_set = 1;
            continue;
        }
        matched = option_value(argc, argv, &i, "--worker-busy-out", &value);
        if (matched != 0) {
            if (matched < 0) {
                return -1;
            }
            opts->busy_path = value;
            opts->busy_set = 1;
            continue;
        }
        matched = option_value(argc, argv, &i, "--reps", &value);
        if (matched != 0) {
            if (matched < 0 || parse_u64(value, &opts->reps) != 0 ||
                opts->reps == 0 || opts->reps > 1000000U) {
                return -1;
            }
            continue;
        }
        matched = option_value(argc, argv, &i, "--warmup", &value);
        if (matched != 0) {
            if (matched < 0 || parse_u64(value, &opts->warmup) != 0 ||
                opts->warmup > 1000000U) {
                return -1;
            }
            continue;
        }
        matched = option_value(argc, argv, &i, "--seed", &value);
        if (matched != 0) {
            if (matched < 0 || parse_u64(value, &opts->seed) != 0) {
                return -1;
            }
            continue;
        }

        fprintf(stderr, "minicalo_benchmark: unknown or invalid option '%s'\n",
                argv[i]);
        return -1;
    }

    if (!opts->busy_set) {
        if (derive_busy_path(opts->out_path, opts->derived_busy_path,
                             sizeof(opts->derived_busy_path)) != 0) {
            return -1;
        }
        opts->busy_path = opts->derived_busy_path;
    }
    return 0;
}

static int integer_stats_equal(const sim_stats_t *a, const sim_stats_t *b)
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

static int close_energy(double a, double b, double tolerance)
{
    return fabs(a - b) <= tolerance * (1.0 + fabs(a) + fabs(b));
}

typedef struct {
    int valid;
    sim_stats_t stats;
    double initial_energy;
    double deposited_energy;
    double escaped_energy;
    double rest_mass_energy;
} bench_reference_t;

/*
 * Check invariants and (once the sequential reference exists) exact counter
 * equality and energy agreement within floating-point summation tolerance.
 */
static int verify_result(const char *case_label, const char *mode, size_t threads,
                         const sim_result_t *res, bench_reference_t *ref)
{
    size_t k;
    double track_sum = 0.0;

    if (res->deposit_errors != 0 || res->stats.deposit_errors != 0) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: deposit_errors = %" PRIu64
                "\n",
                case_label, mode, threads, res->deposit_errors);
        return -1;
    }
    if (!(res->conservation_relative_error <= 1e-9)) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: conservation relative "
                "error %.17g\n",
                case_label, mode, threads, res->conservation_relative_error);
        return -1;
    }
    if (res->stats.tracks_generated != res->stats.tracks_processed) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: tracks generated %" PRIu64
                " != processed %" PRIu64 "\n",
                case_label, mode, threads, res->stats.tracks_generated,
                res->stats.tracks_processed);
        return -1;
    }
    if (res->stats.interactions !=
        res->stats.brems_count + res->stats.pair_count) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: interaction accounting\n",
                case_label, mode, threads);
        return -1;
    }
    for (k = 0; k < threads; ++k) {
        if (!isfinite(res->worker_busy[k]) || res->worker_busy[k] < 0.0 ||
            !isfinite(res->load_imbalance) || res->load_imbalance < 1.0) {
            fprintf(stderr,
                    "verification failed [%s %s P=%zu]: worker metrics\n",
                    case_label, mode, threads);
            return -1;
        }
        track_sum += (double)res->worker_tracks[k];
    }
    if ((uint64_t)track_sum != res->stats.tracks_processed) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: worker track sum %" PRIu64
                " != %" PRIu64 "\n",
                case_label, mode, threads, (uint64_t)track_sum,
                res->stats.tracks_processed);
        return -1;
    }

    if (!ref->valid) {
        ref->valid = 1;
        ref->stats = res->stats;
        ref->initial_energy = res->initial_energy;
        ref->deposited_energy = res->deposited_energy;
        ref->escaped_energy = res->escaped_energy;
        ref->rest_mass_energy = res->rest_mass_energy;
        return 0;
    }

    if (!integer_stats_equal(&ref->stats, &res->stats)) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: counters differ from "
                "sequential reference\n",
                case_label, mode, threads);
        fprintf(stderr,
                "  tracks_processed: ref %" PRIu64 " got %" PRIu64 "\n",
                ref->stats.tracks_processed, res->stats.tracks_processed);
        fprintf(stderr,
                "  interactions: ref %" PRIu64 " got %" PRIu64 "\n",
                ref->stats.interactions, res->stats.interactions);
        return -1;
    }
    if (res->initial_energy != ref->initial_energy) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: initial energy differs\n",
                case_label, mode, threads);
        return -1;
    }
    if (!close_energy(res->deposited_energy, ref->deposited_energy, 1e-9) ||
        !close_energy(res->escaped_energy, ref->escaped_energy, 1e-9) ||
        !close_energy(res->rest_mass_energy, ref->rest_mass_energy, 1e-9)) {
        fprintf(stderr,
                "verification failed [%s %s P=%zu]: energy accounting differs "
                "from sequential reference\n",
                case_label, mode, threads);
        return -1;
    }
    return 0;
}

static int dispatch_engine(sim_mode_t mode, size_t threads,
                           sim_context_t *ctx, sim_result_t *res)
{
    switch (mode) {
    case SIM_MODE_SEQUENTIAL:
        return sim_run_sequential(ctx, res);
    case SIM_MODE_STATIC:
        return sim_run_static(ctx, (unsigned int)threads, res);
    case SIM_MODE_DYNAMIC:
        return sim_run_dynamic(ctx, (unsigned int)threads, res);
    default:
        return -1;
    }
}

static void sort_doubles(double *values, size_t n)
{
    size_t i;

    for (i = 1; i < n; ++i) {
        double key = values[i];
        size_t j = i;
        while (j > 0 && values[j - 1] > key) {
            values[j] = values[j - 1];
            --j;
        }
        values[j] = key;
    }
}

static double median_of(double *values, size_t n)
{
    sort_doubles(values, n);
    if (n % 2 == 1) {
        return values[n / 2];
    }
    return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

static int print_result_row(FILE *out, uint64_t run_id,
                            const bench_case_t *bench, const char *grid,
                            const char *mode, size_t threads, uint64_t seed,
                            uint64_t repetition, const sim_result_t *res)
{
    double sum_busy = 0.0;
    double max_busy = 0.0;
    double min_busy = 0.0;
    size_t k;
    double mean_busy;
    double queue_overhead;

    for (k = 0; k < threads; ++k) {
        double busy = res->worker_busy[k];
        sum_busy += busy;
        if (k == 0 || busy > max_busy) {
            max_busy = busy;
        }
        if (k == 0 || busy < min_busy) {
            min_busy = busy;
        }
    }
    mean_busy = sum_busy / (double)threads;
    queue_overhead = 0.0;
    if (res->mode == SIM_MODE_DYNAMIC) {
        double diff = res->time_transport - mean_busy;
        queue_overhead = (diff > 0.0) ? diff : 0.0;
    }

    if (fprintf(out,
                "%" PRIu64 ",%s,%zu,%.15g,%.15g,%s,%zu,%s,%" PRIu64
                ",%" PRIu64
                ",%.15g,%.15g,%.15g,%.15g,"
                "%" PRIu64 ",%.15g,%.15g,%.15g,%.15g,%.15g,%" PRIu64
                ",%.15g,%.15g,%.15g,%.15g,%.15g\n",
                run_id, bench->heterogeneous ? "heterogeneous" : "homogeneous",
                bench->events, bench->energy_min, bench->energy_max, grid,
                threads, mode, seed, repetition, res->time_total,
                res->time_transport, res->time_worker_create,
                res->time_reduction, res->stats.tracks_processed,
                res->initial_energy, res->deposited_energy,
                res->escaped_energy, res->rest_mass_energy,
                res->conservation_relative_error, res->deposit_errors,
                res->load_imbalance, mean_busy, max_busy, min_busy,
                queue_overhead) < 0) {
        return -1;
    }
    return 0;
}

static int print_worker_rows(FILE *busy_out, uint64_t run_id,
                             const bench_case_t *bench, const char *grid,
                             const char *mode, size_t threads,
                             const sim_result_t *res)
{
    size_t k;

    for (k = 0; k < threads; ++k) {
        if (fprintf(busy_out,
                    "%" PRIu64 ",%s,%zu,%.15g,%.15g,%s,%zu,%s,%zu,%.15g,"
                    "%" PRIu64 "\n",
                    run_id,
                    bench->heterogeneous ? "heterogeneous" : "homogeneous",
                    bench->events, bench->energy_min, bench->energy_max, grid,
                    threads, mode, k, res->worker_busy[k],
                    res->worker_tracks[k]) < 0) {
            return -1;
        }
    }
    return 0;
}

static int run_measured_block(FILE *out, FILE *busy_out, uint64_t *next_run_id,
                              const bench_case_t *bench, const char *grid,
                              const char *case_label, sim_mode_t mode,
                              size_t threads, uint64_t seed, uint64_t warmup,
                              uint64_t reps, sim_context_t *ctx,
                              sim_result_t *res, bench_reference_t *ref,
                              double *rep_times, const char *mode_label)
{
    uint64_t r;
    double median;

    for (r = 0; r < warmup; ++r) {
        if (dispatch_engine(mode, threads, ctx, res) != 0) {
            fprintf(stderr, "engine call failed [%s %s P=%zu] (warm-up)\n",
                    case_label, mode_label, threads);
            return -1;
        }
        if (verify_result(case_label, mode_label, threads, res, ref) != 0) {
            return -1;
        }
    }

    for (r = 0; r < reps; ++r) {
        uint64_t run_id;

        if (dispatch_engine(mode, threads, ctx, res) != 0) {
            fprintf(stderr, "engine call failed [%s %s P=%zu]\n", case_label,
                    mode_label, threads);
            return -1;
        }
        if (res->mode != mode || res->n_workers != threads ||
            res->n_primaries != bench->events) {
            fprintf(stderr,
                    "verification failed [%s %s P=%zu]: result metadata\n",
                    case_label, mode_label, threads);
            return -1;
        }
        if (verify_result(case_label, mode_label, threads, res, ref) != 0) {
            return -1;
        }
        run_id = *next_run_id;
        *next_run_id += 1;
        if (print_result_row(out, run_id, bench, grid, mode_label, threads,
                             seed, r, res) != 0 ||
            print_worker_rows(busy_out, run_id, bench, grid, mode_label,
                              threads, res) != 0) {
            fprintf(stderr, "failed to write benchmark CSV output\n");
            return -1;
        }
        rep_times[r] = res->time_total;
    }

    median = median_of(rep_times, (size_t)reps);
    printf("  %-7s P=%-2zu  median total = %.6f s  (tracks=%" PRIu64 ")\n",
           mode_label, threads, median, res->stats.tracks_processed);
    fflush(stdout);
    return 0;
}

static int run_case(FILE *out, FILE *busy_out, uint64_t *next_run_id,
                    const bench_case_t *bench, size_t case_index,
                    size_t case_count, uint64_t seed, uint64_t warmup,
                    uint64_t reps, double *rep_times)
{
    sim_config_t cfg;
    sim_context_t ctx;
    sim_result_t res;
    bench_reference_t ref;
    char grid[96];
    char label[160];
    size_t i;

    memset(&ref, 0, sizeof(ref));
    memset(&ctx, 0, sizeof(ctx));
    memset(&res, 0, sizeof(res));

    sim_config_default(&cfg);
    cfg.nx = bench->nx;
    cfg.ny = bench->ny;
    cfg.nz = bench->nz;
    cfg.dx = bench->voxel;
    cfg.dy = bench->voxel;
    cfg.dz = bench->voxel;
    cfg.x0 = 0.5 * (double)cfg.nx * cfg.dx;
    cfg.y0 = 0.5 * (double)cfg.ny * cfg.dy;
    cfg.z0 = 0.0;
    cfg.n_primaries = bench->events;
    cfg.primary_type = PARTICLE_ELECTRON;
    cfg.heterogeneous = bench->heterogeneous;
    cfg.energy_min = bench->energy_min;
    cfg.energy_max = bench->energy_max;
    cfg.seed = seed;

    snprintf(grid, sizeof(grid), "%zux%zux%zu", bench->nx, bench->ny,
             bench->nz);
    snprintf(label, sizeof(label), "%s/%zu/%.6g-%.6g/%s/seed=%" PRIu64,
             bench->heterogeneous ? "heterogeneous" : "homogeneous",
             bench->events, bench->energy_min, bench->energy_max, grid, seed);
    printf("[%zu/%zu] %s (events=%zu, grid=%s, threads:", case_index + 1,
           case_count, label, bench->events, grid);
    for (i = 0; i < bench->n_threads; ++i) {
        printf(" %zu", bench->threads[i]);
    }
    printf(")\n");
    fflush(stdout);

    if (sim_context_init(&ctx, &cfg, BENCH_MAX_THREADS) != 0) {
        fprintf(stderr, "failed to initialize context for %s\n", label);
        return -1;
    }
    if (sim_result_init(&res, &ctx, BENCH_MAX_THREADS) != 0) {
        fprintf(stderr, "failed to initialize result for %s\n", label);
        sim_context_free(&ctx);
        return -1;
    }

    /* Sequential reference first; all other runs are checked against it. */
    if (run_measured_block(out, busy_out, next_run_id, bench, grid, label,
                           SIM_MODE_SEQUENTIAL, 1, seed, warmup, reps, &ctx,
                           &res, &ref, rep_times, "sequential") != 0) {
        sim_result_free(&res);
        sim_context_free(&ctx);
        return -1;
    }

    for (i = 0; i < bench->n_threads; ++i) {
        size_t threads = bench->threads[i];
        if (threads == 0 || threads > BENCH_MAX_THREADS) {
            fprintf(stderr, "invalid thread count %zu in matrix\n", threads);
            sim_result_free(&res);
            sim_context_free(&ctx);
            return -1;
        }
        if (run_measured_block(out, busy_out, next_run_id, bench, grid, label,
                               SIM_MODE_STATIC, threads, seed, warmup, reps,
                               &ctx, &res, &ref, rep_times, "static") != 0 ||
            run_measured_block(out, busy_out, next_run_id, bench, grid, label,
                               SIM_MODE_DYNAMIC, threads, seed, warmup, reps,
                               &ctx, &res, &ref, rep_times, "dynamic") != 0) {
            sim_result_free(&res);
            sim_context_free(&ctx);
            return -1;
        }
    }

    sim_result_free(&res);
    sim_context_free(&ctx);
    return 0;
}

int main(int argc, char **argv)
{
    bench_options_t opts;
    const bench_case_t *cases;
    size_t case_count;
    FILE *out = NULL;
    FILE *busy_out = NULL;
    double *rep_times = NULL;
    uint64_t next_run_id = 0;
    size_t i;
    double t_bench_start;
    int exit_code = 0;

    if (parse_options(argc, argv, &opts) != 0) {
        fprintf(stderr, "minicalo_benchmark: invalid arguments\n");
        print_usage(stderr);
        return 2;
    }
    if (opts.show_help) {
        print_usage(stdout);
        return 0;
    }

    out = fopen(opts.out_path, "w");
    if (out == NULL) {
        fprintf(stderr, "minicalo_benchmark: cannot open '%s' for writing\n",
                opts.out_path);
        return 1;
    }
    busy_out = fopen(opts.busy_path, "w");
    if (busy_out == NULL) {
        fprintf(stderr, "minicalo_benchmark: cannot open '%s' for writing\n",
                opts.busy_path);
        fclose(out);
        return 1;
    }

    if (fputs("run_id,workload,events,energy_min_gev,energy_max_gev,grid,"
              "threads,mode,seed,repetition,time_total_s,time_transport_s,"
              "time_worker_create_s,time_reduction_s,tracks_processed,"
              "initial_energy_gev,deposited_energy_gev,escaped_energy_gev,"
              "rest_mass_energy_gev,conservation_relative_error,"
              "deposit_errors,load_imbalance,worker_busy_mean_s,"
              "worker_busy_max_s,worker_busy_min_s,queue_overhead_s\n",
              out) == EOF ||
        fputs("run_id,workload,events,energy_min_gev,energy_max_gev,grid,"
              "threads,mode,worker,busy_s,tracks\n",
              busy_out) == EOF) {
        fprintf(stderr, "minicalo_benchmark: failed to write CSV headers\n");
        fclose(out);
        fclose(busy_out);
        return 1;
    }

    rep_times = (double *)malloc((size_t)opts.reps * sizeof(double));
    if (rep_times == NULL) {
        fprintf(stderr, "minicalo_benchmark: out of memory\n");
        fclose(out);
        fclose(busy_out);
        return 1;
    }

    cases = opts.quick ? BENCH_QUICK_CASES : BENCH_FULL_CASES;
    case_count = opts.quick ? sizeof(BENCH_QUICK_CASES) / sizeof(BENCH_QUICK_CASES[0])
                            : sizeof(BENCH_FULL_CASES) / sizeof(BENCH_FULL_CASES[0]);

    printf("MiniCalo benchmark: %s matrix, %zu case(s), reps=%" PRIu64
           ", warmup=%" PRIu64 ", seed=%" PRIu64 "\n",
           opts.quick ? "quick" : "full", case_count, opts.reps, opts.warmup,
           opts.seed);
    printf("results: %s\nworker_busy: %s\n", opts.out_path, opts.busy_path);

    t_bench_start = timer_monotonic();
    for (i = 0; i < case_count; ++i) {
        if (run_case(out, busy_out, &next_run_id, &cases[i], i, case_count,
                     opts.seed, opts.warmup, opts.reps, rep_times) != 0) {
            exit_code = 1;
            break;
        }
    }

    if (exit_code == 0 && (fflush(out) != 0 || fflush(busy_out) != 0)) {
        fprintf(stderr, "minicalo_benchmark: failed to flush CSV output\n");
        exit_code = 1;
    }
    {
        int out_close = fclose(out);
        int busy_close = fclose(busy_out);
        if (out_close != 0 || busy_close != 0) {
            fprintf(stderr, "minicalo_benchmark: failed to close CSV output\n");
            exit_code = 1;
        }
    }
    free(rep_times);

    if (exit_code == 0) {
        printf("benchmark complete: %" PRIu64 " measured runs in %.3f s\n",
               next_run_id, timer_monotonic() - t_bench_start);
    }
    return exit_code;
}
