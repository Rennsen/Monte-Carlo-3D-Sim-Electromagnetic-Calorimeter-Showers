#!/usr/bin/env python3
"""Render a MiniCalo 3D shower energy-deposition map from voxels.csv.

Input can be a run directory containing voxels.csv (and optionally
summary.json) or a direct path to voxels.csv.  The viewer is headless
(matplotlib Agg backend) and writes a labeled 3D scatter plot PNG.

Usage:
    python visualization/shower_viewer.py runs/sample_view \
        --out docs/figures/shower_3d.png [--elev 24] [--azim -58]
        [--min-energy 0.001] [--log]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


REQUIRED_COLUMNS = ["i", "j", "k", "x_cm", "y_cm", "z_cm", "edep_gev"]


class ViewerError(Exception):
    """Clear user-facing error for invalid input or rendering failure."""


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Render a 3D MiniCalo shower energy-deposition map to PNG."
    )
    parser.add_argument(
        "input",
        help="run directory containing voxels.csv (and optionally summary.json), "
        "or a direct path to voxels.csv",
    )
    parser.add_argument(
        "--out",
        default="shower_3d.png",
        help="output PNG path (default: shower_3d.png)",
    )
    parser.add_argument(
        "--elev",
        type=float,
        default=24.0,
        help="3D view elevation angle in degrees (default: 24)",
    )
    parser.add_argument(
        "--azim",
        type=float,
        default=-58.0,
        help="3D view azimuth angle in degrees (default: -58)",
    )
    parser.add_argument(
        "--min-energy",
        type=float,
        default=0.0,
        help="minimum voxel energy in GeV to display (default: 0, skip zeros)",
    )
    parser.add_argument(
        "--log",
        action="store_true",
        help="use a logarithmic color scale for deposited energy",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=160,
        help="output PNG resolution in dots per inch (default: 160)",
    )
    return parser.parse_args(argv)


def resolve_paths(input_arg: str) -> Tuple[Path, Optional[Path], str]:
    """Return (voxels_csv, summary_json_or_None, title_fallback)."""
    path = Path(input_arg)
    if not path.exists():
        raise ViewerError(f"input path does not exist: {path}")
    if path.is_dir():
        voxels = path / "voxels.csv"
        if not voxels.is_file():
            raise ViewerError(f"directory does not contain voxels.csv: {path}")
        summary = path / "summary.json"
        return voxels, (summary if summary.is_file() else None), path.name
    if path.is_file():
        if path.name.lower() == "summary.json":
            raise ViewerError(
                "input is summary.json; pass the run directory or voxels.csv"
            )
        summary = path.with_name("summary.json")
        return path, (summary if summary.is_file() else None), path.name
    raise ViewerError(f"input path is not a regular file or directory: {path}")


def load_summary(summary_path: Optional[Path]) -> Optional[Dict]:
    if summary_path is None:
        return None
    try:
        with summary_path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as exc:
        print(
            f"shower_viewer.py: warning: could not read {summary_path}: {exc}",
            file=sys.stderr,
        )
        return None
    if not isinstance(data, dict):
        print(
            f"shower_viewer.py: warning: {summary_path} is not a JSON object; "
            "ignoring it",
            file=sys.stderr,
        )
        return None
    return data


def load_voxels(
    voxels_path: Path, min_energy: float
) -> Tuple[List[float], List[float], List[float], List[float], int]:
    """Read voxels.csv, returning x, y, z, edep arrays and skipped count."""
    if not voxels_path.is_file():
        raise ViewerError(f"voxels file not found: {voxels_path}")
    x_values: List[float] = []
    y_values: List[float] = []
    z_values: List[float] = []
    energies: List[float] = []
    skipped = 0

    try:
        with voxels_path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames:
                raise ViewerError(f"{voxels_path}: missing CSV header")
            missing = [
                col for col in REQUIRED_COLUMNS if col not in reader.fieldnames
            ]
            if missing:
                raise ViewerError(
                    f"{voxels_path}: missing required column(s): "
                    f"{', '.join(missing)}"
                )
            for line, row in enumerate(reader, start=2):
                if row is None or all(
                    value is None or str(value).strip() == ""
                    for value in row.values()
                ):
                    continue
                values: Dict[str, float] = {}
                for column in ("x_cm", "y_cm", "z_cm", "edep_gev"):
                    raw = (row.get(column) or "").strip()
                    if raw == "":
                        raise ViewerError(
                            f"{voxels_path}: line {line}: missing '{column}'"
                        )
                    try:
                        parsed = float(raw)
                    except ValueError as exc:
                        raise ViewerError(
                            f"{voxels_path}: line {line}: invalid float for "
                            f"'{column}': {raw!r}"
                        ) from exc
                    if not math.isfinite(parsed):
                        raise ViewerError(
                            f"{voxels_path}: line {line}: non-finite '{column}'"
                        )
                    values[column] = parsed
                energy = values["edep_gev"]
                if energy < 0.0:
                    raise ViewerError(
                        f"{voxels_path}: line {line}: negative edep_gev "
                        f"({energy})"
                    )
                if energy <= 0.0 or energy < min_energy:
                    skipped += 1
                    continue
                x_values.append(values["x_cm"])
                y_values.append(values["y_cm"])
                z_values.append(values["z_cm"])
                energies.append(energy)
    except csv.Error as exc:
        raise ViewerError(f"{voxels_path}: malformed CSV: {exc}") from exc

    if not energies:
        threshold_note = (
            f" (min-energy threshold {min_energy:g} GeV)" if min_energy > 0.0 else ""
        )
        raise ViewerError(
            f"{voxels_path}: no nonzero energy-deposition voxels to plot"
            f"{threshold_note}"
        )
    return x_values, y_values, z_values, energies, skipped


def plot_title(summary: Optional[Dict], fallback: str) -> str:
    if summary is None:
        return f"MiniCalo energy deposition: {fallback}"
    events = summary.get("events")
    mode = summary.get("mode")
    beam = summary.get("beam_energy_gev")
    primary = summary.get("primary")
    parts: List[str] = []
    if events is not None:
        parts.append(f"{events} events")
    if isinstance(beam, dict):
        emin = beam.get("min")
        emax = beam.get("max")
        if isinstance(emin, (int, float)) and isinstance(emax, (int, float)):
            if float(emin) == float(emax):
                parts.append(f"{float(emin):g} GeV")
            else:
                parts.append(f"{float(emin):g}-{float(emax):g} GeV")
    if isinstance(primary, dict) and isinstance(primary.get("type"), str):
        parts.append(f"{primary['type']} beam")
    if isinstance(mode, str):
        parts.append(f"{mode} mode")
    if not parts:
        return f"MiniCalo energy deposition: {fallback}"
    return "MiniCalo shower: " + ", ".join(parts)


def axis_limits(
    summary: Optional[Dict], x: List[float], y: List[float], z: List[float]
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float]]:
    if summary is not None and isinstance(summary.get("detector_cm"), dict):
        det = summary["detector_cm"]
        lx = det.get("lx")
        ly = det.get("ly")
        lz = det.get("lz")
        if all(
            isinstance(v, (int, float)) and float(v) > 0.0
            for v in (lx, ly, lz)
        ):
            return (
                (0.0, float(lx)),
                (0.0, float(ly)),
                (0.0, float(lz)),
            )

    def padded(values: List[float]) -> Tuple[float, float]:
        low = min(values)
        high = max(values)
        span = high - low
        pad = 0.05 * span if span > 0.0 else 0.5
        return low - pad, high + pad

    return padded(x), padded(y), padded(z)


def render(
    x: List[float],
    y: List[float],
    z: List[float],
    energies: List[float],
    title: str,
    limits: Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float]],
    out_path: Path,
    elev: float,
    azim: float,
    use_log: bool,
    dpi: int,
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import LogNorm, Normalize
        import numpy as np
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ViewerError(
            "matplotlib (and numpy) is required for the 3D viewer; install "
            "with 'python -m pip install matplotlib'"
        ) from exc

    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    z_arr = np.asarray(z, dtype=float)
    e_arr = np.asarray(energies, dtype=float)

    # Draw low-energy points first so the shower core sits on top.
    order = np.argsort(e_arr)
    x_arr = x_arr[order]
    y_arr = y_arr[order]
    z_arr = z_arr[order]
    e_arr = e_arr[order]

    e_min = float(np.min(e_arr))
    e_max = float(np.max(e_arr))
    if use_log:
        vmin = max(e_min, float(np.nextafter(0.0, 1.0)))
        if e_max <= vmin:
            vmax = vmin * 10.0
        else:
            vmax = e_max
        norm = LogNorm(vmin=vmin, vmax=vmax)
        colorbar_label = "Deposited energy [GeV] (log scale)"
    else:
        norm = Normalize(vmin=0.0, vmax=e_max if e_max > 0.0 else 1.0)
        colorbar_label = "Deposited energy [GeV]"

    rel = np.sqrt(np.clip(e_arr / e_max, 0.0, 1.0))
    sizes = 8.0 + 46.0 * rel

    fig = plt.figure(figsize=(8.0, 6.6))
    ax = fig.add_subplot(111, projection="3d")
    scatter = ax.scatter(
        x_arr,
        y_arr,
        z_arr,
        c=e_arr,
        s=sizes,
        cmap="inferno",
        norm=norm,
        alpha=0.85,
        linewidths=0.0,
        depthshade=True,
    )

    (x_lo, x_hi), (y_lo, y_hi), (z_lo, z_hi) = limits
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.set_zlim(z_lo, z_hi)
    try:
        ax.set_box_aspect((x_hi - x_lo, y_hi - y_lo, z_hi - z_lo))
    except AttributeError:  # pragma: no cover - older matplotlib
        pass
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("y [cm]")
    ax.set_zlabel("z [cm]")
    ax.view_init(elev=elev, azim=azim)
    ax.set_title(title)

    colorbar = fig.colorbar(scatter, ax=ax, shrink=0.68, pad=0.10)
    colorbar.set_label(colorbar_label)
    fig.tight_layout()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    except OSError as exc:
        plt.close(fig)
        raise ViewerError(f"could not write output image {out_path}: {exc}") from exc
    plt.close(fig)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    try:
        if not math.isfinite(args.min_energy) or args.min_energy < 0.0:
            raise ViewerError("--min-energy must be a finite non-negative value")
        if not math.isfinite(args.elev) or not math.isfinite(args.azim):
            raise ViewerError("--elev and --azim must be finite angles")
        if args.dpi <= 0:
            raise ViewerError("--dpi must be positive")

        voxels_path, summary_path, fallback = resolve_paths(args.input)
        summary = load_summary(summary_path)
        x, y, z, energies, skipped = load_voxels(
            voxels_path, args.min_energy
        )
        title = plot_title(summary, fallback)
        limits = axis_limits(summary, x, y, z)
        out_path = Path(args.out)
        render(
            x,
            y,
            z,
            energies,
            title,
            limits,
            out_path,
            args.elev,
            args.azim,
            args.log,
            args.dpi,
        )
        print(
            f"wrote {out_path} ({len(energies)} voxels shown, "
            f"{skipped} skipped; max energy {max(energies):.4g} GeV)"
        )
        return 0
    except ViewerError as exc:
        print(f"shower_viewer.py: error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
