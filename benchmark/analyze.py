#!/usr/bin/env python3
"""Analyse MiniCalo benchmark CSV output.

Reads benchmark/results.csv (one row per measured repetition) and, when
available, benchmark/worker_busy.csv (per-worker metrics).  Computes medians
and min-max variability, speedup, parallel efficiency, throughput, load
imbalance and the dynamic queue/synchronisation overhead proxy, then writes
a Markdown summary and (with matplotlib installed) PNG plots.

Usage:
    python benchmark/analyze.py [--results benchmark/results.csv]
        [--worker-busy benchmark/worker_busy.csv]
        [--out benchmark/summary.md] [--plots-dir benchmark/plots]
        [--no-plots]
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import statistics
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


REQUIRED_RESULTS_COLUMNS = [
    "run_id",
    "workload",
    "events",
    "energy_min_gev",
    "energy_max_gev",
    "grid",
    "threads",
    "mode",
    "seed",
    "repetition",
    "time_total_s",
    "time_transport_s",
    "time_worker_create_s",
    "time_reduction_s",
    "tracks_processed",
    "initial_energy_gev",
    "deposited_energy_gev",
    "escaped_energy_gev",
    "rest_mass_energy_gev",
    "conservation_relative_error",
    "deposit_errors",
    "load_imbalance",
    "worker_busy_mean_s",
    "worker_busy_max_s",
    "worker_busy_min_s",
    "queue_overhead_s",
]

REQUIRED_WORKER_COLUMNS = [
    "run_id",
    "workload",
    "events",
    "energy_min_gev",
    "energy_max_gev",
    "grid",
    "threads",
    "mode",
    "worker",
    "busy_s",
    "tracks",
]

VALID_MODES = ("sequential", "static", "dynamic")
VALID_WORKLOADS = ("homogeneous", "heterogeneous")
MODE_COLORS = {
    "sequential": "#7f7f7f",
    "static": "#1f77b4",
    "dynamic": "#d62728",
}
MODE_ORDER = ("sequential", "static", "dynamic")


class AnalysisError(Exception):
    """Clear, user-facing data or analysis error."""


class MissingMatplotlibError(AnalysisError):
    """Raised when plots are requested but matplotlib is unavailable."""


@dataclass(frozen=True)
class ConfigKey:
    workload: str
    events: int
    energy_min: float
    energy_max: float
    grid: str
    seed: int


@dataclass
class ResultRow:
    run_id: str
    config: ConfigKey
    threads: int
    mode: str
    repetition: int
    time_total: float
    time_transport: float
    time_worker_create: float
    time_reduction: float
    tracks_processed: int
    initial_energy: float
    deposited_energy: float
    escaped_energy: float
    rest_mass_energy: float
    conservation_relative_error: float
    deposit_errors: int
    load_imbalance: float
    worker_busy_mean: float
    worker_busy_max: float
    worker_busy_min: float
    queue_overhead: float


@dataclass
class WorkerRow:
    run_id: str
    config: ConfigKey
    threads: int
    mode: str
    worker: int
    busy_s: float
    tracks: int


@dataclass
class Series:
    median: float
    minimum: float
    maximum: float
    count: int


class GroupStats:
    def __init__(self, rows: Sequence[ResultRow]):
        self.rows = list(rows)
        self.time_total = make_series([r.time_total for r in self.rows])
        self.time_transport = make_series([r.time_transport for r in self.rows])
        self.time_worker_create = make_series(
            [r.time_worker_create for r in self.rows]
        )
        self.time_reduction = make_series([r.time_reduction for r in self.rows])
        self.load_imbalance = make_series([r.load_imbalance for r in self.rows])
        self.worker_busy_mean = make_series(
            [r.worker_busy_mean for r in self.rows]
        )
        self.worker_busy_max = make_series([r.worker_busy_max for r in self.rows])
        self.worker_busy_min = make_series([r.worker_busy_min for r in self.rows])
        self.queue_overhead = make_series([r.queue_overhead for r in self.rows])
        self.throughput_events = make_series(
            [
                (r.config.events / r.time_total) if r.time_total > 0.0 else 0.0
                for r in self.rows
            ]
        )
        self.throughput_tasks = make_series(
            [
                (r.tracks_processed / r.time_transport)
                if r.time_transport > 0.0
                else 0.0
                for r in self.rows
            ]
        )


def make_series(values: Sequence[float]) -> Series:
    if not values:
        raise AnalysisError("cannot summarise an empty series")
    return Series(
        median=float(statistics.median(values)),
        minimum=float(min(values)),
        maximum=float(max(values)),
        count=len(values),
    )


def parse_float(row: Dict[str, str], column: str, line: int) -> float:
    raw = (row.get(column) or "").strip()
    if raw == "":
        raise AnalysisError(f"line {line}: missing value for '{column}'")
    try:
        value = float(raw)
    except ValueError as exc:
        raise AnalysisError(
            f"line {line}: invalid float for '{column}': {raw!r}"
        ) from exc
    if not math.isfinite(value):
        raise AnalysisError(
            f"line {line}: non-finite value for '{column}': {raw!r}"
        )
    return value


def parse_int(row: Dict[str, str], column: str, line: int) -> int:
    raw = (row.get(column) or "").strip()
    if raw == "":
        raise AnalysisError(f"line {line}: missing value for '{column}'")
    try:
        return int(raw, 10)
    except ValueError as exc:
        raise AnalysisError(
            f"line {line}: invalid integer for '{column}': {raw!r}"
        ) from exc


def parse_config(
    row: Dict[str, str], line: int, require_seed: bool = True
) -> ConfigKey:
    workload = (row.get("workload") or "").strip()
    if workload not in VALID_WORKLOADS:
        raise AnalysisError(
            f"line {line}: invalid workload {workload!r} "
            f"(expected one of {', '.join(VALID_WORKLOADS)})"
        )
    grid = (row.get("grid") or "").strip()
    if not grid:
        raise AnalysisError(f"line {line}: missing grid value")
    events = parse_int(row, "events", line)
    if events <= 0:
        raise AnalysisError(f"line {line}: events must be positive")
    seed = 0
    if require_seed:
        seed = parse_int(row, "seed", line)
        if seed < 0:
            raise AnalysisError(f"line {line}: seed must be non-negative")
    emin = parse_float(row, "energy_min_gev", line)
    emax = parse_float(row, "energy_max_gev", line)
    if emin <= 0.0 or emax <= 0.0 or emax < emin:
        raise AnalysisError(
            f"line {line}: invalid energy range [{emin}, {emax}]"
        )
    return ConfigKey(
        workload=workload,
        events=events,
        energy_min=emin,
        energy_max=emax,
        grid=grid,
        seed=seed,
    )


def ensure_columns(
    fieldnames: Optional[Sequence[str]], required: Sequence[str], path: Path
) -> None:
    if not fieldnames:
        raise AnalysisError(f"{path}: missing CSV header")
    missing = [name for name in required if name not in fieldnames]
    if missing:
        raise AnalysisError(
            f"{path}: missing required column(s): {', '.join(missing)}"
        )


def load_results(path: Path) -> List[ResultRow]:
    if not path.is_file():
        raise AnalysisError(f"results file not found: {path}")
    rows: List[ResultRow] = []
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            ensure_columns(reader.fieldnames, REQUIRED_RESULTS_COLUMNS, path)
            for line, raw in enumerate(reader, start=2):
                if raw is None or all(
                    (value is None or str(value).strip() == "")
                    for value in raw.values()
                ):
                    continue
                run_id = (raw.get("run_id") or "").strip()
                if not run_id:
                    raise AnalysisError(f"line {line}: missing run_id")
                mode = (raw.get("mode") or "").strip()
                if mode not in VALID_MODES:
                    raise AnalysisError(
                        f"line {line}: invalid mode {mode!r} "
                        f"(expected one of {', '.join(VALID_MODES)})"
                    )
                threads = parse_int(raw, "threads", line)
                if threads <= 0:
                    raise AnalysisError(f"line {line}: threads must be positive")
                repetition = parse_int(raw, "repetition", line)
                if repetition < 0:
                    raise AnalysisError(
                        f"line {line}: repetition must be non-negative"
                    )
                tracks = parse_int(raw, "tracks_processed", line)
                if tracks < 0:
                    raise AnalysisError(
                        f"line {line}: tracks_processed must be non-negative"
                    )
                deposit_errors = parse_int(raw, "deposit_errors", line)
                if deposit_errors != 0:
                    raise AnalysisError(
                        f"line {line}: run {run_id} reports "
                        f"deposit_errors = {deposit_errors}"
                    )
                config = parse_config(raw, line)
                total = parse_float(raw, "time_total_s", line)
                transport = parse_float(raw, "time_transport_s", line)
                create = parse_float(raw, "time_worker_create_s", line)
                reduction = parse_float(raw, "time_reduction_s", line)
                for name, value in (
                    ("time_total_s", total),
                    ("time_transport_s", transport),
                    ("time_worker_create_s", create),
                    ("time_reduction_s", reduction),
                ):
                    if value < 0.0:
                        raise AnalysisError(
                            f"line {line}: negative timing for '{name}'"
                        )
                load_imbalance = parse_float(raw, "load_imbalance", line)
                if load_imbalance < 1.0:
                    raise AnalysisError(
                        f"line {line}: load_imbalance below 1.0: "
                        f"{load_imbalance}"
                    )
                busy_mean = parse_float(raw, "worker_busy_mean_s", line)
                busy_max = parse_float(raw, "worker_busy_max_s", line)
                busy_min = parse_float(raw, "worker_busy_min_s", line)
                if busy_mean < 0.0 or busy_max < 0.0 or busy_min < 0.0:
                    raise AnalysisError(
                        f"line {line}: negative worker busy time"
                    )
                queue_overhead = parse_float(raw, "queue_overhead_s", line)
                if queue_overhead < 0.0:
                    raise AnalysisError(
                        f"line {line}: negative queue_overhead_s"
                    )
                conservation = parse_float(
                    raw, "conservation_relative_error", line
                )
                if conservation < 0.0 or conservation > 1e-9:
                    raise AnalysisError(
                        f"line {line}: conservation_relative_error "
                        f"{conservation} outside [0, 1e-9]"
                    )
                initial = parse_float(raw, "initial_energy_gev", line)
                deposited = parse_float(raw, "deposited_energy_gev", line)
                escaped = parse_float(raw, "escaped_energy_gev", line)
                rest_mass = parse_float(raw, "rest_mass_energy_gev", line)
                if initial < 0.0 or deposited < 0.0 or escaped < 0.0 or rest_mass < 0.0:
                    raise AnalysisError(
                        f"line {line}: negative energy value"
                    )
                rows.append(
                    ResultRow(
                        run_id=run_id,
                        config=config,
                        threads=threads,
                        mode=mode,
                        repetition=repetition,
                        time_total=total,
                        time_transport=transport,
                        time_worker_create=create,
                        time_reduction=reduction,
                        tracks_processed=tracks,
                        initial_energy=initial,
                        deposited_energy=deposited,
                        escaped_energy=escaped,
                        rest_mass_energy=rest_mass,
                        conservation_relative_error=conservation,
                        deposit_errors=deposit_errors,
                        load_imbalance=load_imbalance,
                        worker_busy_mean=busy_mean,
                        worker_busy_max=busy_max,
                        worker_busy_min=busy_min,
                        queue_overhead=queue_overhead,
                    )
                )
    except csv.Error as exc:
        raise AnalysisError(f"{path}: malformed CSV: {exc}") from exc
    if not rows:
        raise AnalysisError(f"{path}: no measurement rows found")
    return rows


def load_worker_busy(path: Path) -> Dict[str, List[WorkerRow]]:
    if not path.is_file():
        raise FileNotFoundError(str(path))
    by_run: Dict[str, List[WorkerRow]] = defaultdict(list)
    seen: set[Tuple[str, int]] = set()
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            ensure_columns(reader.fieldnames, REQUIRED_WORKER_COLUMNS, path)
            for line, raw in enumerate(reader, start=2):
                if raw is None or all(
                    (value is None or str(value).strip() == "")
                    for value in raw.values()
                ):
                    continue
                run_id = (raw.get("run_id") or "").strip()
                if not run_id:
                    raise AnalysisError(f"{path}: line {line}: missing run_id")
                mode = (raw.get("mode") or "").strip()
                if mode not in VALID_MODES:
                    raise AnalysisError(
                        f"{path}: line {line}: invalid mode {mode!r}"
                    )
                threads = parse_int(raw, "threads", line)
                worker = parse_int(raw, "worker", line)
                if threads <= 0 or worker < 0 or worker >= threads:
                    raise AnalysisError(
                        f"{path}: line {line}: invalid worker/threads pair "
                        f"({worker}/{threads})"
                    )
                key = (run_id, worker)
                if key in seen:
                    raise AnalysisError(
                        f"{path}: line {line}: duplicate worker row for "
                        f"run_id {run_id}, worker {worker}"
                    )
                seen.add(key)
                config = parse_config(raw, line, require_seed=False)
                busy = parse_float(raw, "busy_s", line)
                tracks = parse_int(raw, "tracks", line)
                if busy < 0.0 or tracks < 0:
                    raise AnalysisError(
                        f"{path}: line {line}: negative busy/tracks value"
                    )
                by_run[run_id].append(
                    WorkerRow(
                        run_id=run_id,
                        config=config,
                        threads=threads,
                        mode=mode,
                        worker=worker,
                        busy_s=busy,
                        tracks=tracks,
                    )
                )
    except csv.Error as exc:
        raise AnalysisError(f"{path}: malformed CSV: {exc}") from exc
    return by_run


def fmt_num(value: float) -> str:
    return f"{value:g}"


def fmt_time(value: float) -> str:
    return f"{value:.4g}"


def fmt_series(series: Series) -> str:
    return (
        f"{series.median:.4g} "
        f"[{series.minimum:.4g}, {series.maximum:.4g}]"
    )


def fmt_metric(value: float) -> str:
    return f"{value:.3f}"


def energy_label(config: ConfigKey) -> str:
    if config.energy_min == config.energy_max:
        return f"{fmt_num(config.energy_min)} GeV"
    return f"{fmt_num(config.energy_min)}-{fmt_num(config.energy_max)} GeV"


def config_label(
    config: ConfigKey, include_seed: bool = False
) -> str:
    workload = "homogeneous" if config.workload == "homogeneous" else "heterogeneous"
    label = (
        f"{workload}, {config.events} events, {energy_label(config)}, "
        f"{config.grid}"
    )
    if include_seed:
        label += f", seed {config.seed}"
    return label


def short_config_label(config: ConfigKey, include_seed: bool = False) -> str:
    tag = "hom" if config.workload == "homogeneous" else "het"
    label = (
        f"{tag} {config.events} ev, {energy_label(config)}, {config.grid}"
    )
    if include_seed:
        label += f", seed {config.seed}"
    return label


def config_sort_key(config: ConfigKey) -> Tuple:
    workload_rank = 0 if config.workload == "homogeneous" else 1
    return (
        workload_rank,
        config.events,
        config.energy_min,
        config.energy_max,
        config.grid,
        config.seed,
    )


def scaling_sort_key(config: ConfigKey) -> Tuple:
    """Order non-baseline configurations by scaling study."""
    hom = config.workload == "homogeneous"
    grid32 = config.grid == "32x32x64"
    if hom and config.events != 1000:
        category = 0  # event scaling
    elif hom and config.events == 1000 and grid32:
        category = 1  # energy scaling
    elif hom and config.events == 1000 and not grid32:
        category = 2  # grid scaling
    elif not hom:
        category = 3  # heterogeneous workload
    else:
        category = 4
    return (
        category,
        config.events,
        config.energy_min,
        config.energy_max,
        config.grid,
        config.seed,
    )


def validate_rows(rows: Sequence[ResultRow]) -> None:
    seen_run_ids: set[str] = set()
    seen_repetitions: set[Tuple[ConfigKey, str, int, int]] = set()

    for row in rows:
        if row.run_id in seen_run_ids:
            raise AnalysisError(f"duplicate run_id in results: {row.run_id}")
        seen_run_ids.add(row.run_id)
        if row.mode == "sequential" and row.threads != 1:
            raise AnalysisError(
                f"run {row.run_id}: sequential row has threads={row.threads}"
            )
        rep_key = (row.config, row.mode, row.threads, row.repetition)
        if rep_key in seen_repetitions:
            raise AnalysisError(
                "duplicate measurement for "
                f"{short_config_label(row.config)}, {row.mode}, "
                f"P={row.threads}, repetition {row.repetition}"
            )
        seen_repetitions.add(rep_key)

    configs = sorted({row.config for row in rows}, key=config_sort_key)
    for config in configs:
        config_rows = [row for row in rows if row.config == config]
        seq_rows = [row for row in config_rows if row.mode == "sequential"]
        if not seq_rows:
            raise AnalysisError(
                "missing sequential reference for "
                f"{short_config_label(config, include_seed=True)}"
            )
        seq_tracks = {row.tracks_processed for row in seq_rows}
        if len(seq_tracks) != 1:
            raise AnalysisError(
                "sequential repetitions disagree on tracks_processed for "
                f"{short_config_label(config, include_seed=True)}"
            )
        reference_tracks = next(iter(seq_tracks))
        initial_energies = {row.initial_energy for row in config_rows}
        if len(initial_energies) != 1:
            raise AnalysisError(
                "rows disagree on initial_energy_gev for "
                f"{short_config_label(config, include_seed=True)}"
            )
        for row in config_rows:
            if row.mode != "sequential" and row.tracks_processed != reference_tracks:
                raise AnalysisError(
                    f"run {row.run_id}: {row.mode} tracks_processed "
                    f"{row.tracks_processed} != sequential {reference_tracks} "
                    f"for {short_config_label(config, include_seed=True)}"
                )

    by_group: Dict[Tuple[ConfigKey, str, int], List[ResultRow]] = defaultdict(list)
    for row in rows:
        by_group[(row.config, row.mode, row.threads)].append(row)
    for (config, mode, threads), group_rows in by_group.items():
        track_values = {row.tracks_processed for row in group_rows}
        if len(track_values) != 1:
            raise AnalysisError(
                f"inconsistent tracks_processed within "
                f"{short_config_label(config)}, {mode}, P={threads}"
            )


def build_groups(
    rows: Sequence[ResultRow],
) -> Dict[Tuple[ConfigKey, str, int], GroupStats]:
    grouped: Dict[Tuple[ConfigKey, str, int], List[ResultRow]] = defaultdict(list)
    for row in rows:
        grouped[(row.config, row.mode, row.threads)].append(row)
    return {key: GroupStats(value) for key, value in grouped.items()}


def select_baseline(
    configs: Sequence[ConfigKey],
    groups: Dict[Tuple[ConfigKey, str, int], GroupStats],
) -> ConfigKey:
    def thread_count(config: ConfigKey) -> int:
        return len(
            {
                threads
                for (cfg, mode, threads) in groups
                if cfg == config and mode in ("static", "dynamic")
            }
        )

    def score(config: ConfigKey) -> Tuple:
        return (
            0 if config.workload == "homogeneous" else 1,
            0 if config.events == 1000 else 1,
            0 if config.energy_min == 10.0 and config.energy_max == 10.0 else 1,
            abs(math.log10(config.energy_min / 10.0))
            if config.energy_min > 0.0
            else 99.0,
            0 if config.grid == "32x32x64" else 1,
            -thread_count(config),
            config.events,
            config.grid,
            config.seed,
        )

    return sorted(configs, key=score)[0]


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def speedup_values(
    seq_time: float, group: Optional[GroupStats], threads: int
) -> Tuple[str, str]:
    if group is None or group.time_total.median <= 0.0:
        return "n/a", "n/a"
    speedup = seq_time / group.time_total.median
    efficiency = speedup / float(threads)
    return fmt_metric(speedup), fmt_metric(efficiency)


def build_summary(
    results_path: Path,
    worker_path: Path,
    rows: Sequence[ResultRow],
    groups: Dict[Tuple[ConfigKey, str, int], GroupStats],
    baseline: ConfigKey,
    plots: Sequence[Path],
    plots_requested: bool,
    plot_error: Optional[str],
    seeds: Sequence[int],
    summary_dir: Path,
) -> str:
    configs = sorted({row.config for row in rows}, key=config_sort_key)
    include_seed = len(seeds) > 1
    baseline_label = config_label(baseline, include_seed=include_seed)
    modes_present = sorted({row.mode for row in rows}, key=MODE_ORDER.index)
    threads_all = sorted({row.threads for row in rows})
    other_configs = [cfg for cfg in configs if cfg != baseline]
    other_configs.sort(key=scaling_sort_key)

    out: List[str] = []
    out.append("# MiniCalo Benchmark Summary")
    out.append("")
    out.append(
        f"Generated by `benchmark/analyze.py` from `{results_path.as_posix()}`"
        + (
            f" and `{worker_path.as_posix()}`."
            if worker_path.is_file()
            else f" (per-worker file `{worker_path.as_posix()}` was not found)."
        )
    )
    out.append("")

    out.append("## Method and definitions")
    out.append("")
    out.append(
        f"- Measured repetitions: {len(rows)} rows across {len(configs)} "
        f"configuration(s), modes: {', '.join(modes_present)}, thread counts: "
        f"{', '.join(str(t) for t in threads_all)}, seed(s): "
        f"{', '.join(str(s) for s in seeds)}. Warm-up runs are not present in "
        "the CSV (the harness discards them)."
    )
    out.append(
        "- Grouping key: `(workload, events, energy_min_gev, energy_max_gev, "
        "grid, seed)` plus `(mode, threads)`. Each configuration has one "
        "sequential reference (P = 1)."
    )
    out.append(
        "- Central value and variability: **median [min, max]** over the "
        "measured repetitions. Tables 1-3 report this form for execution "
        "times; Table 4 reports the median plus min-max for load imbalance "
        "and queue overhead. All raw repetitions remain in `results.csv`."
    )
    out.append(
        "- Primary metric: end-to-end `time_total_s` (engine call including "
        "reset, worker creation, transport, and reduction). Context/result "
        "allocation and file I/O are outside the timed engine call. "
        "`time_worker_create_s` and `time_reduction_s` are also recorded."
    )
    out.append(
        "- `S(P) = T_seq / T_par(P)` and `eta(P) = S(P) / P`, using median "
        "end-to-end times of the same configuration. "
        "`throughput_events = events / time_total_s`; "
        "`throughput_tasks = tracks_processed / time_transport_s`."
    )
    out.append(
        "- `I(P) = max_i T_busy_i / mean_i T_busy_i` from the engine "
        "(clamped to >= 1). For dynamic runs, worker busy time accumulates "
        "only around `transport_segment`; for static runs it is the worker "
        "loop lifetime. Static busy time therefore includes per-event loop "
        "overhead; sequential has one worker."
    )
    out.append(
        "- Dynamic queue/synchronisation overhead proxy: "
        "`max(0, time_transport_s - worker_busy_mean_s)` (0 for sequential "
        "and static by definition). It aggregates queue waiting, lock "
        "contention and start/join skew around the transport phase."
    )
    out.append(
        f"- Plot baseline: **{baseline_label}** (selected as the preferred "
        "homogeneous 1,000-event, 10 GeV, 32x32x64 configuration, or the "
        "closest available configuration with the most thread counts)."
    )
    out.append("")

    # Table 1: execution times.
    out.append("## Table 1 - Execution time (median [min, max], seconds)")
    out.append("")
    out.append(f"Baseline configuration: {baseline_label}.")
    out.append("")
    seq_group = groups.get((baseline, "sequential", 1))
    seq_median = seq_group.time_total.median if seq_group is not None else 0.0
    base_threads = sorted(
        {
            threads
            for (cfg, mode, threads) in groups
            if cfg == baseline and mode in ("static", "dynamic")
        }
    )
    t1_rows: List[List[str]] = []
    for threads in base_threads:
        static_group = groups.get((baseline, "static", threads))
        dynamic_group = groups.get((baseline, "dynamic", threads))
        t1_rows.append(
            [
                str(baseline.events),
                str(threads),
                fmt_series(seq_group.time_total) if seq_group else "n/a",
                fmt_series(static_group.time_total) if static_group else "n/a",
                fmt_series(dynamic_group.time_total) if dynamic_group else "n/a",
            ]
        )
    out.append(
        markdown_table(
            [
                "Events",
                "Threads",
                "Sequential (s)",
                "Static (s)",
                "Dynamic (s)",
            ],
            t1_rows,
        )
    )
    out.append("")

    # Table 2: speedup and efficiency.
    out.append("## Table 2 - Speedup S(P) and parallel efficiency eta(P)")
    out.append("")
    out.append(
        f"Baseline configuration: {baseline_label}. S(P) and eta(P) use "
        "median end-to-end `time_total_s` relative to the sequential "
        "reference."
    )
    out.append("")
    t2_rows: List[List[str]] = []
    for threads in base_threads:
        static_group = groups.get((baseline, "static", threads))
        dynamic_group = groups.get((baseline, "dynamic", threads))
        static_s, static_eta = speedup_values(seq_median, static_group, threads)
        dynamic_s, dynamic_eta = speedup_values(seq_median, dynamic_group, threads)
        t2_rows.append(
            [
                str(baseline.events),
                str(threads),
                static_s,
                static_eta,
                dynamic_s,
                dynamic_eta,
            ]
        )
    out.append(
        markdown_table(
            [
                "Events",
                "Threads",
                "Static S(P)",
                "Static eta(P)",
                "Dynamic S(P)",
                "Dynamic eta(P)",
            ],
            t2_rows,
        )
    )
    out.append("")
    out.append(
        "Transport-only speedups can be computed directly from "
        "`time_transport_s` in `results.csv` (and are typically compared "
        "against the performance tables in `docs/report.md`)."
    )
    out.append("")

    # Table 3: scaling slices.
    out.append(
        "## Table 3 - Event, energy, grid, and workload scaling slices "
        "(median [min, max])"
    )
    out.append("")
    if other_configs:
        t3_rows: List[List[str]] = []
        for config in other_configs:
            seq_cfg = groups.get((config, "sequential", 1))
            seq_cfg_median = seq_cfg.time_total.median if seq_cfg else 0.0
            cfg_threads = sorted(
                {
                    threads
                    for (cfg, mode, threads) in groups
                    if cfg == config and mode in ("static", "dynamic")
                }
            )
            for threads in cfg_threads:
                static_group = groups.get((config, "static", threads))
                dynamic_group = groups.get((config, "dynamic", threads))
                static_s, static_eta = speedup_values(
                    seq_cfg_median, static_group, threads
                )
                dynamic_s, dynamic_eta = speedup_values(
                    seq_cfg_median, dynamic_group, threads
                )
                t3_rows.append(
                    [
                        short_config_label(config, include_seed=include_seed),
                        str(threads),
                        fmt_series(seq_cfg.time_total) if seq_cfg else "n/a",
                        fmt_series(static_group.time_total)
                        if static_group
                        else "n/a",
                        fmt_series(dynamic_group.time_total)
                        if dynamic_group
                        else "n/a",
                        static_s,
                        static_eta,
                        dynamic_s,
                        dynamic_eta,
                    ]
                )
        out.append(
            markdown_table(
                [
                    "Configuration",
                    "P",
                    "Sequential (s)",
                    "Static (s)",
                    "Dynamic (s)",
                    "Static S(P)",
                    "Static eta(P)",
                    "Dynamic S(P)",
                    "Dynamic eta(P)",
                ],
                t3_rows,
            )
        )
    else:
        out.append("No non-baseline configurations are present in the CSV.")
    out.append("")

    # Table 4: imbalance, overhead, worker workload, throughput.
    out.append(
        "## Table 4 - Load imbalance, worker workload, queue overhead, and "
        "throughput"
    )
    out.append("")
    out.append(
        "Non-sequential groups. Time columns are medians unless a [min, max] "
        "range is shown; throughput is the median of per-repetition values."
    )
    out.append("")
    t4_rows: List[List[str]] = []
    ordered_configs = [baseline] + other_configs
    for config in ordered_configs:
        cfg_threads = sorted(
            {
                threads
                for (cfg, mode, threads) in groups
                if cfg == config and mode in ("static", "dynamic")
            }
        )
        for threads in cfg_threads:
            for mode in ("static", "dynamic"):
                group = groups.get((config, mode, threads))
                if group is None:
                    continue
                t4_rows.append(
                    [
                        short_config_label(config, include_seed=include_seed),
                        str(threads),
                        mode,
                        fmt_series(group.load_imbalance),
                        fmt_time(group.worker_busy_mean.median),
                        fmt_time(group.worker_busy_max.median),
                        fmt_series(group.queue_overhead),
                        f"{group.throughput_events.median:.4g}",
                        f"{group.throughput_tasks.median:.4g}",
                    ]
                )
    out.append(
        markdown_table(
            [
                "Configuration",
                "P",
                "Mode",
                "I(P) median [min, max]",
                "Mean busy (s)",
                "Max busy (s)",
                "Queue/sync overhead (s) median [min, max]",
                "Events/s",
                "Tracks/s",
            ],
            t4_rows,
        )
    )
    out.append("")

    # Plots section.
    out.append("## Plots")
    out.append("")
    if plots_requested and plot_error is None and plots:
        out.append("Primary baseline used for thread-scaling plots: "
                   f"{baseline_label}.")
        out.append("")
        for plot_path in plots:
            try:
                rel = os.path.relpath(plot_path, start=summary_dir)
            except ValueError:
                rel = plot_path.as_posix()
            rel = rel.replace("\\", "/")
            out.append(f"- [{rel}]({rel})")
        out.append("")
    elif not plots_requested:
        out.append("Plot generation disabled with `--no-plots`.")
        out.append("")
    elif plot_error is not None:
        out.append(f"Plots were not generated: {plot_error}")
        out.append("")
    else:
        out.append("No plots were generated.")
        out.append("")

    out.append("## Data integrity checks")
    out.append("")
    out.append(
        "- Every configuration has a sequential reference; all static and "
        "dynamic rows have the same `tracks_processed` as sequential."
    )
    out.append(
        "- All rows have zero `deposit_errors`; all "
        "`conservation_relative_error` values are at most `1e-9`; all "
        "`load_imbalance` values are at least 1; duplicate run IDs, duplicate "
        "repetitions, and inconsistent within-group counters were rejected."
    )
    out.append(
        "- `summary.md` is deterministic for a given CSV input; re-running "
        "`analyze.py` reproduces the tables (and plots when matplotlib is "
        "available)."
    )
    out.append("")
    return "\n".join(out)


def import_pyplot():
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise MissingMatplotlibError(
            "matplotlib is required to generate plots; install it with "
            "'python -m pip install matplotlib' or pass --no-plots"
        ) from exc
    return plt


def plot_thread_scaling(
    plt,
    groups: Dict[Tuple[ConfigKey, str, int], GroupStats],
    baseline: ConfigKey,
    baseline_label: str,
    plots_dir: Path,
) -> List[Path]:
    written: List[Path] = []
    seq_group = groups[(baseline, "sequential", 1)]
    seq_med = seq_group.time_total.median
    threads = sorted(
        {
            threads
            for (cfg, mode, threads) in groups
            if cfg == baseline and mode in ("static", "dynamic")
        }
    )
    if not threads:
        return written

    def series_for(mode: str):
        xs: List[int] = []
        meds: List[float] = []
        lo: List[float] = []
        hi: List[float] = []
        for threads_value in threads:
            group = groups.get((baseline, mode, threads_value))
            if group is None:
                continue
            xs.append(threads_value)
            meds.append(group.time_total.median)
            lo.append(group.time_total.median - group.time_total.minimum)
            hi.append(group.time_total.maximum - group.time_total.median)
        return xs, meds, lo, hi

    # Execution time vs threads.
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.axhline(
        seq_med,
        color=MODE_COLORS["sequential"],
        linestyle="--",
        label="sequential (P=1)",
    )
    for mode in ("static", "dynamic"):
        xs, meds, lo, hi = series_for(mode)
        if xs:
            ax.errorbar(
                xs,
                meds,
                yerr=[lo, hi],
                marker="o",
                capsize=3,
                label=mode,
                color=MODE_COLORS[mode],
            )
    ax.set_xlabel("Threads P")
    ax.set_ylabel("Wall-clock time (s)")
    ax.set_title(f"Execution time vs threads\n{baseline_label}")
    ax.set_xticks(sorted(set([1] + threads)))
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    path = plots_dir / "time_vs_threads.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    written.append(path)

    # Speedup vs threads with ideal reference.
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ref_threads = sorted(set([1] + threads))
    ax.plot(
        ref_threads,
        ref_threads,
        "k--",
        label="ideal S(P) = P",
    )
    for mode in ("static", "dynamic"):
        xs: List[int] = []
        ys: List[float] = []
        lo: List[float] = []
        hi: List[float] = []
        for threads_value in threads:
            group = groups.get((baseline, mode, threads_value))
            if group is None or group.time_total.median <= 0.0:
                continue
            s_med = seq_med / group.time_total.median
            s_low = seq_med / group.time_total.maximum
            s_high = seq_med / group.time_total.minimum
            xs.append(threads_value)
            ys.append(s_med)
            lo.append(max(0.0, s_med - s_low))
            hi.append(max(0.0, s_high - s_med))
        if xs:
            ax.errorbar(
                xs,
                ys,
                yerr=[lo, hi],
                marker="o",
                capsize=3,
                label=mode,
                color=MODE_COLORS[mode],
            )
    ax.set_xlabel("Threads P")
    ax.set_ylabel("Speedup S(P) = T_seq / T_par(P)")
    ax.set_title(f"Speedup vs threads\n{baseline_label}")
    ax.set_xticks(ref_threads)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    path = plots_dir / "speedup_vs_threads.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    written.append(path)

    # Parallel efficiency vs threads.
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.axhline(1.0, color="k", linestyle="--", label="ideal eta(P) = 1")
    for mode in ("static", "dynamic"):
        xs = []
        ys = []
        lo = []
        hi = []
        for threads_value in threads:
            group = groups.get((baseline, mode, threads_value))
            if group is None or group.time_total.median <= 0.0:
                continue
            eta_med = (
                seq_med / group.time_total.median / float(threads_value)
            )
            eta_low = (
                seq_med / group.time_total.maximum / float(threads_value)
            )
            eta_high = (
                seq_med / group.time_total.minimum / float(threads_value)
            )
            xs.append(threads_value)
            ys.append(eta_med)
            lo.append(max(0.0, eta_med - eta_low))
            hi.append(max(0.0, eta_high - eta_med))
        if xs:
            ax.errorbar(
                xs,
                ys,
                yerr=[lo, hi],
                marker="o",
                capsize=3,
                label=mode,
                color=MODE_COLORS[mode],
            )
    ax.set_xlabel("Threads P")
    ax.set_ylabel("Efficiency eta(P) = S(P) / P")
    ax.set_title(f"Parallel efficiency vs threads\n{baseline_label}")
    ax.set_xticks(ref_threads)
    ax.set_ylim(bottom=0.0)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    path = plots_dir / "efficiency_vs_threads.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    written.append(path)

    # Static vs dynamic: median total time and load imbalance.
    fig, (ax_time, ax_imbalance) = plt.subplots(1, 2, figsize=(11.2, 4.5))
    for mode in ("static", "dynamic"):
        xs, meds, lo, hi = series_for(mode)
        if xs:
            ax_time.errorbar(
                xs,
                meds,
                yerr=[lo, hi],
                marker="o",
                capsize=3,
                label=mode,
                color=MODE_COLORS[mode],
            )
            imp_med = []
            imp_lo = []
            imp_hi = []
            imp_x = []
            for threads_value in threads:
                group = groups.get((baseline, mode, threads_value))
                if group is None:
                    continue
                imp_x.append(threads_value)
                imp_med.append(group.load_imbalance.median)
                imp_lo.append(
                    group.load_imbalance.median - group.load_imbalance.minimum
                )
                imp_hi.append(
                    group.load_imbalance.maximum - group.load_imbalance.median
                )
            if imp_x:
                ax_imbalance.errorbar(
                    imp_x,
                    imp_med,
                    yerr=[imp_lo, imp_hi],
                    marker="o",
                    capsize=3,
                    label=mode,
                    color=MODE_COLORS[mode],
                )
    ax_time.axhline(
        seq_med,
        color=MODE_COLORS["sequential"],
        linestyle="--",
        label="sequential (P=1)",
    )
    ax_time.set_yscale("log")
    ax_time.set_xlabel("Threads P")
    ax_time.set_ylabel("Wall-clock time (s, log scale)")
    ax_time.set_title("Time: static vs dynamic")
    ax_time.set_xticks(sorted(set([1] + threads)))
    ax_time.grid(True, alpha=0.3)
    ax_time.legend()
    ax_imbalance.axhline(1.0, color="k", linestyle="--", linewidth=1.0)
    ax_imbalance.set_xlabel("Threads P")
    ax_imbalance.set_ylabel("Load imbalance I(P)")
    ax_imbalance.set_title("Load imbalance: static vs dynamic")
    ax_imbalance.set_xticks(threads)
    ax_imbalance.grid(True, alpha=0.3)
    ax_imbalance.legend()
    fig.suptitle(baseline_label, fontsize=10)
    fig.tight_layout()
    path = plots_dir / "static_vs_dynamic.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    written.append(path)

    return written


def pick_median_run_id(
    rows: Sequence[ResultRow],
    config: ConfigKey,
    mode: str,
    threads: int,
) -> Optional[str]:
    group_rows = [
        row
        for row in rows
        if row.config == config and row.mode == mode and row.threads == threads
    ]
    if not group_rows:
        return None
    median_time = statistics.median([row.time_total for row in group_rows])
    best = min(
        group_rows,
        key=lambda row: (abs(row.time_total - median_time), row.run_id),
    )
    return best.run_id


def plot_worker_workload(
    plt,
    rows: Sequence[ResultRow],
    groups: Dict[Tuple[ConfigKey, str, int], GroupStats],
    worker_by_run: Dict[str, List[WorkerRow]],
    baseline: ConfigKey,
    baseline_label: str,
    plots_dir: Path,
) -> Tuple[List[Path], Optional[str]]:
    common_threads = sorted(
        {
            threads
            for (cfg, mode, threads) in groups
            if cfg == baseline and mode in ("static", "dynamic")
        }
    )
    if not common_threads:
        return [], "no static/dynamic baseline groups for worker workload plot"
    chosen_threads = 8 if 8 in common_threads else max(common_threads)

    selected: Dict[str, List[WorkerRow]] = {}
    for mode in ("static", "dynamic"):
        run_id = pick_median_run_id(rows, baseline, mode, chosen_threads)
        if run_id is None:
            continue
        matched_row = next(row for row in rows if row.run_id == run_id)
        workers = worker_by_run.get(run_id)
        if not workers:
            return [], (
                f"worker_busy CSV has no rows for run_id {run_id}; "
                "cannot draw worker workload plot"
            )
        if not all(
            w.mode == matched_row.mode
            and w.threads == matched_row.threads
            and w.config.workload == matched_row.config.workload
            and w.config.events == matched_row.config.events
            and w.config.energy_min == matched_row.config.energy_min
            and w.config.energy_max == matched_row.config.energy_max
            and w.config.grid == matched_row.config.grid
            for w in workers
        ):
            return [], (
                f"worker_busy CSV metadata does not match results for "
                f"run_id {run_id}; cannot draw worker workload plot"
            )
        selected[mode] = sorted(workers, key=lambda w: w.worker)

    if not selected:
        return [], "no matching worker rows available for baseline runs"

    fig, (ax_busy, ax_tracks) = plt.subplots(1, 2, figsize=(11.6, 4.6))
    n_modes = len(selected)
    bar_width = 0.8 / max(1, n_modes)
    for mode_index, mode in enumerate(("static", "dynamic")):
        if mode not in selected:
            continue
        workers = selected[mode]
        positions = [w.worker for w in workers]
        offset = (mode_index - (n_modes - 1) / 2.0) * bar_width
        shifted = [pos + offset for pos in positions]
        ax_busy.bar(
            shifted,
            [w.busy_s for w in workers],
            width=bar_width,
            label=mode,
            color=MODE_COLORS[mode],
        )
        ax_tracks.bar(
            shifted,
            [w.tracks for w in workers],
            width=bar_width,
            label=mode,
            color=MODE_COLORS[mode],
        )
    for ax in (ax_busy, ax_tracks):
        ax.set_xlabel("Worker index")
        ax.grid(True, axis="y", alpha=0.3)
        ax.legend()
    ax_busy.set_ylabel("Busy time (s)")
    ax_busy.set_title("Per-worker busy time")
    ax_tracks.set_ylabel("Processed tracks")
    ax_tracks.set_title("Per-worker processed tracks")
    fig.suptitle(
        f"Worker workload at P={chosen_threads} (median-time repetition)\n"
        f"{baseline_label}",
        fontsize=10,
    )
    fig.tight_layout()
    path = plots_dir / "worker_workload.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return [path], None


def generate_plots(
    rows: Sequence[ResultRow],
    groups: Dict[Tuple[ConfigKey, str, int], GroupStats],
    baseline: ConfigKey,
    baseline_label: str,
    worker_by_run: Dict[str, List[WorkerRow]],
    plots_dir: Path,
) -> Tuple[List[Path], Optional[str]]:
    plt = import_pyplot()
    plots_dir.mkdir(parents=True, exist_ok=True)
    written = plot_thread_scaling(plt, groups, baseline, baseline_label, plots_dir)
    worker_plots, worker_warning = plot_worker_workload(
        plt, rows, groups, worker_by_run, baseline, baseline_label, plots_dir
    )
    written.extend(worker_plots)
    return written, worker_warning


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate Markdown tables and plots from MiniCalo benchmark CSV files."
    )
    parser.add_argument(
        "--results",
        default="benchmark/results.csv",
        help="results CSV written by minicalo_benchmark (default: benchmark/results.csv)",
    )
    parser.add_argument(
        "--worker-busy",
        default="benchmark/worker_busy.csv",
        help="per-worker CSV written by minicalo_benchmark (default: benchmark/worker_busy.csv)",
    )
    parser.add_argument(
        "--out",
        default="benchmark/summary.md",
        help="Markdown summary output path (default: benchmark/summary.md)",
    )
    parser.add_argument(
        "--plots-dir",
        default="benchmark/plots",
        help="directory for PNG plots (default: benchmark/plots)",
    )
    parser.add_argument(
        "--no-plots",
        action="store_true",
        help="only write the Markdown summary; do not import matplotlib",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    results_path = Path(args.results)
    worker_path = Path(args.worker_busy)
    out_path = Path(args.out)
    plots_dir = Path(args.plots_dir)

    try:
        rows = load_results(results_path)
        validate_rows(rows)
        groups = build_groups(rows)
        configs = sorted({row.config for row in rows}, key=config_sort_key)
        baseline = select_baseline(configs, groups)
        seeds = sorted({row.config.seed for row in rows})
        include_seed = len(seeds) > 1
        baseline_label = config_label(baseline, include_seed=include_seed)

        worker_by_run: Dict[str, List[WorkerRow]] = {}
        worker_warning: Optional[str] = None
        try:
            worker_by_run = load_worker_busy(worker_path)
        except FileNotFoundError:
            if not args.no_plots:
                worker_warning = (
                    f"per-worker CSV not found: {worker_path}; "
                    "worker workload plot skipped"
                )
                print(f"analyze.py: warning: {worker_warning}", file=sys.stderr)

        plots: List[Path] = []
        plot_error: Optional[str] = None
        if not args.no_plots:
            try:
                plots, plot_warning = generate_plots(
                    rows,
                    groups,
                    baseline,
                    baseline_label,
                    worker_by_run,
                    plots_dir,
                )
                if plot_warning is not None:
                    print(
                        f"analyze.py: warning: {plot_warning}", file=sys.stderr
                    )
            except MissingMatplotlibError as exc:
                plot_error = str(exc)
                print(f"analyze.py: error: {plot_error}", file=sys.stderr)

        summary = build_summary(
            results_path,
            worker_path,
            rows,
            groups,
            baseline,
            plots,
            not args.no_plots,
            plot_error,
            seeds,
            out_path.parent,
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(summary, encoding="utf-8")
        print(f"wrote {out_path}")
        for plot_path in plots:
            print(f"wrote {plot_path}")
        if plot_error is not None:
            return 1
        return 0
    except (AnalysisError, OSError) as exc:
        print(f"analyze.py: error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
