#!/usr/bin/env python3
"""Summarize Delta robot control logs.

Reads ``control_log*.csv`` files and reports, for each seed/file:

* torque saturation against the controller's hard output limit
  (1.40 N*m in ``plugin/DeltaControl.cc`` unless overridden);
* loop-closure error (``closure_mm``) mean and maximum;
* tracking errors when present, including ``serr`` (the suction
  target error in metres, where -1 is the plugin's "no cube" sentinel).

Missing columns, empty cells, non-numeric cells, and non-finite values
are handled safely: the affected metric is reported as ``n/a`` with a
warning instead of crashing or silently inventing a number.

Examples:
    python3 gazebo-dynamic/scripts/metrics_report.py
    python3 gazebo-dynamic/scripts/metrics_report.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/metrics_report.py --json
    python3 gazebo-dynamic/scripts/metrics_report.py path/to/control_log_seed7.csv
"""

from __future__ import annotations

import argparse
import csv
import glob as glob_module
import hashlib
import json
import math
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

DEFAULT_TORQUE_LIMIT = 1.40  # N*m, hard clamp in plugin/DeltaControl.cc
TORQUE_RE = re.compile(r"^(?:tau|torque)_?(\d+)$", re.IGNORECASE)
SEED_RE = re.compile(r"seed[_-]?(\d+)", re.IGNORECASE)
CLOSURE_COLUMNS = (
    ("closure_mm", "mm", 1.0),
    ("closure_err_mm", "mm", 1.0),
    ("closure_error_mm", "mm", 1.0),
    ("loop_closure_mm", "mm", 1.0),
    ("closure_m", "mm", 1000.0),
    ("closure_err_m", "mm", 1000.0),
    ("closure_error_m", "mm", 1000.0),
    ("closure", "reported units", 1.0),
    ("closure_err", "reported units", 1.0),
    ("closure_error", "reported units", 1.0),
    ("loop_closure", "reported units", 1.0),
)
TRACKING_RE = re.compile(
    r"^(?:serr|suction_err(?:or)?|tracking_err(?:or)?(?:_[xyz])?|"
    r"track_err(?:or)?(?:_[xyz])?|pos(?:ition)?_err(?:or)?(?:_[xyz])?|"
    r".*_tracking_err(?:or)?(?:_[xyz])?)$",
    re.IGNORECASE,
)


@dataclass
class SeriesStats:
    count: int = 0
    mean: Optional[float] = None
    mean_abs: Optional[float] = None
    rms: Optional[float] = None
    max: Optional[float] = None
    max_abs: Optional[float] = None


@dataclass
class TorqueStats:
    column: str
    samples: int = 0
    saturated_samples: int = 0
    saturation_percent: Optional[float] = None
    peak_abs: Optional[float] = None


@dataclass
class FileReport:
    path: str
    seed: Optional[int]
    rows: int = 0
    duration_s: Optional[float] = None
    torque_limit: float = DEFAULT_TORQUE_LIMIT
    torque_columns: list[str] = field(default_factory=list)
    torque_by_joint: list[TorqueStats] = field(default_factory=list)
    torque_rows: int = 0
    torque_saturated_rows: int = 0
    torque_saturation_percent: Optional[float] = None
    torque_peak_abs: Optional[float] = None
    closure_column: Optional[str] = None
    closure_unit: Optional[str] = None
    closure: SeriesStats = field(default_factory=SeriesStats)
    tracking: dict[str, SeriesStats] = field(default_factory=dict)
    invalid_cells: int = 0
    duplicate_of: Optional[str] = None
    warnings: list[str] = field(default_factory=list)


def parse_seed(path: Path) -> Optional[int]:
    match = SEED_RE.search(path.name)
    return int(match.group(1)) if match else None


def parse_float(raw: object) -> Optional[float]:
    """Return a finite float, or None for missing/non-numeric/non-finite."""
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def summarize(values: Sequence[float]) -> SeriesStats:
    if not values:
        return SeriesStats()
    count = len(values)
    return SeriesStats(
        count=count,
        mean=sum(values) / count,
        mean_abs=sum(abs(v) for v in values) / count,
        rms=math.sqrt(sum(v * v for v in values) / count),
        max=max(values),
        max_abs=max(abs(v) for v in values),
    )


def discover_inputs(inputs: Sequence[str]) -> list[Path]:
    """Expand files, directories, and globs; fall back to known results dirs."""
    found: list[Path] = []

    def add(path: Path) -> None:
        try:
            resolved = path.resolve()
        except OSError:
            resolved = path.absolute()
        if resolved not in found:
            found.append(resolved)

    if inputs:
        for item in inputs:
            path = Path(item).expanduser()
            if path.is_dir():
                for match in sorted(path.glob("control_log*.csv")):
                    add(match)
            elif path.is_file():
                add(path)
            else:
                # Treat a non-existent argument as a glob. glob.glob also
                # handles absolute patterns, unlike Path.glob.
                try:
                    matches = sorted(Path(p) for p in glob_module.glob(item))
                except (OSError, ValueError):
                    matches = []
                if matches:
                    for match in matches:
                        if match.is_file():
                            add(match)
                else:
                    add(path)  # kept so the caller can report it clearly
        return found

    script_dir = Path(__file__).resolve().parent
    candidates = [
        script_dir.parent / "results",
        Path.cwd() / "results",
        Path.cwd() / "gazebo-dynamic" / "results",
    ]
    for directory in candidates:
        if directory.is_dir():
            matches = sorted(directory.glob("control_log*.csv"))
            if matches:
                for match in matches:
                    add(match)
                break
    return found


def analyze_file(path: Path, torque_limit: float) -> FileReport:
    report = FileReport(path=str(path), seed=parse_seed(path), torque_limit=torque_limit)
    if torque_limit <= 0:
        raise ValueError("torque limit must be positive")
    if not path.is_file():
        report.warnings.append("file not found")
        return report

    try:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            fieldnames = [name.strip() for name in (reader.fieldnames or []) if name]
            if not fieldnames:
                report.warnings.append("missing CSV header")
                return report
            # Normalize header whitespace without renaming the columns.
            rows = [
                {(key.strip() if key else key): value for key, value in row.items()}
                for row in reader
            ]
    except OSError as exc:
        report.warnings.append(f"could not read file: {exc}")
        return report

    report.rows = len(rows)
    columns = set(fieldnames)

    def numeric_column(column: str) -> list[float]:
        values: list[float] = []
        for row in rows:
            raw = row.get(column)
            value = parse_float(raw)
            if value is None:
                if raw is not None and str(raw).strip():
                    report.invalid_cells += 1
                continue
            values.append(value)
        return values

    # Duration, when a time column is present.
    time_column = next((c for c in ("t", "time", "timestamp") if c in columns), None)
    if time_column is None:
        report.warnings.append("missing time column (t/time/timestamp)")
    else:
        times = numeric_column(time_column)
        if times:
            report.duration_s = max(times) - min(times)

    # Torque saturation, per joint and for any joint in a row.
    torque_columns = sorted(
        (c for c in columns if TORQUE_RE.match(c)),
        key=lambda c: int(TORQUE_RE.match(c).group(1)),  # type: ignore[union-attr]
    )
    report.torque_columns = torque_columns
    if not torque_columns:
        report.warnings.append("missing torque columns (tau0, tau1, ...)")
    else:
        threshold = torque_limit * (1.0 - 1e-9)
        per_joint_values: dict[str, list[float]] = {c: [] for c in torque_columns}
        for row in rows:
            row_values: list[float] = []
            for column in torque_columns:
                raw = row.get(column)
                value = parse_float(raw)
                if value is None:
                    if raw is not None and str(raw).strip():
                        report.invalid_cells += 1
                    continue
                per_joint_values[column].append(value)
                row_values.append(value)
            if row_values:
                report.torque_rows += 1
                if any(abs(v) >= threshold for v in row_values):
                    report.torque_saturated_rows += 1

        peaks: list[float] = []
        for column in torque_columns:
            values = per_joint_values[column]
            saturated = sum(1 for v in values if abs(v) >= threshold)
            peak = max((abs(v) for v in values), default=None)
            if peak is not None:
                peaks.append(peak)
            report.torque_by_joint.append(
                TorqueStats(
                    column=column,
                    samples=len(values),
                    saturated_samples=saturated,
                    saturation_percent=(100.0 * saturated / len(values)) if values else None,
                    peak_abs=peak,
                )
            )
        report.torque_peak_abs = max(peaks) if peaks else None
        if report.torque_rows:
            report.torque_saturation_percent = (
                100.0 * report.torque_saturated_rows / report.torque_rows
            )

    # Loop-closure error. closure_mm is the column the plugin writes.
    closure_choice = next((item for item in CLOSURE_COLUMNS if item[0] in columns), None)
    if closure_choice is None:
        report.warnings.append("missing closure column (closure_mm)")
    else:
        column, unit, scale = closure_choice
        report.closure_column = column
        report.closure_unit = unit
        values = [abs(v) * scale for v in numeric_column(column)]
        report.closure = summarize(values)
        if not values:
            report.warnings.append(f"no valid numeric values in {column}")

    # Tracking errors, if the log carries any. serr uses -1 as a sentinel
    # for "no suction target", so negative serr values are not errors.
    tracking_columns = sorted(c for c in columns if TRACKING_RE.match(c))
    if not tracking_columns:
        report.warnings.append("no tracking-error columns present")
    for column in tracking_columns:
        values = numeric_column(column)
        if column.lower() == "serr":
            values = [v for v in values if v >= 0]
        report.tracking[column] = summarize(values)
        if not values:
            report.warnings.append(f"no valid tracking values in {column}")

    return report


def mark_duplicates(reports: list[FileReport]) -> None:
    """Flag byte-identical logs so aggregates do not double-count them."""
    seen: dict[str, str] = {}
    for report in reports:
        path = Path(report.path)
        if not path.is_file():
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest in seen:
            report.duplicate_of = seen[digest]
        else:
            seen[digest] = report.path


def aggregate(reports: Sequence[FileReport]) -> dict[str, object]:
    """Aggregate unique, readable files using their per-file summaries."""
    unique = [r for r in reports if r.duplicate_of is None and r.rows > 0]
    torque_rows = sum(r.torque_rows for r in unique)
    saturated = sum(r.torque_saturated_rows for r in unique)
    closure_count = sum(r.closure.count for r in unique)
    closure_mean = None
    closure_max = None
    if closure_count:
        closure_mean = (
            sum((r.closure.mean or 0.0) * r.closure.count for r in unique) / closure_count
        )
        closure_max = max(
            (r.closure.max for r in unique if r.closure.max is not None), default=None
        )
    return {
        "files": len(reports),
        "unique_files": len(unique),
        "rows": sum(r.rows for r in unique),
        "torque_rows": torque_rows,
        "torque_saturated_rows": saturated,
        "torque_saturation_percent": (100.0 * saturated / torque_rows) if torque_rows else None,
        "closure_count": closure_count,
        "closure_mean": closure_mean,
        "closure_max": closure_max,
    }


def fmt(value: Optional[float], digits: int = 4) -> str:
    return "n/a" if value is None else f"{value:.{digits}g}"


def render_text(reports: Sequence[FileReport]) -> str:
    lines: list[str] = []
    for report in reports:
        seed = str(report.seed) if report.seed is not None else "default/unknown"
        lines.append(f"Seed {seed}: {Path(report.path).name}")
        lines.append(f"  path: {report.path}")
        if report.duplicate_of:
            lines.append(f"  duplicate of: {Path(report.duplicate_of).name} (same contents)")
        lines.append(
            f"  rows: {report.rows}  duration: {fmt(report.duration_s)} s"
        )
        if report.torque_columns:
            lines.append(
                "  torque saturation "
                f"(|tau| >= {report.torque_limit:g} N*m, any joint): "
                f"{report.torque_saturated_rows}/{report.torque_rows} rows "
                f"({fmt(report.torque_saturation_percent)}%), "
                f"peak |tau|: {fmt(report.torque_peak_abs)} N*m"
            )
            for joint in report.torque_by_joint:
                lines.append(
                    f"    {joint.column}: {joint.saturated_samples}/{joint.samples} "
                    f"({fmt(joint.saturation_percent)}%), peak {fmt(joint.peak_abs)} N*m"
                )
        else:
            lines.append("  torque saturation: n/a")
        if report.closure_column:
            lines.append(
                f"  loop closure ({report.closure_column}, {report.closure_unit}): "
                f"mean {fmt(report.closure.mean)}, max {fmt(report.closure.max)}, "
                f"n={report.closure.count}"
            )
        else:
            lines.append("  loop closure: n/a")
        if report.tracking:
            for column, stats in report.tracking.items():
                unit = " m" if column.lower() == "serr" else ""
                lines.append(
                    f"  tracking {column}: mean_abs {fmt(stats.mean_abs)}{unit}, "
                    f"rms {fmt(stats.rms)}{unit}, max_abs {fmt(stats.max_abs)}{unit}, "
                    f"n={stats.count}"
                )
        else:
            lines.append("  tracking errors: n/a (none present)")
        if report.invalid_cells:
            lines.append(f"  invalid numeric cells ignored: {report.invalid_cells}")
        for warning in report.warnings:
            lines.append(f"  warning: {warning}")
        lines.append("")

    summary = aggregate(reports)
    lines.append("Overall (unique files only):")
    lines.append(
        f"  files: {summary['unique_files']}/{summary['files']} unique, "
        f"rows: {summary['rows']}"
    )
    lines.append(
        "  torque saturation: "
        f"{summary['torque_saturated_rows']}/{summary['torque_rows']} rows "
        f"({fmt(summary['torque_saturation_percent'])}%)"  # type: ignore[arg-type]
    )
    lines.append(
        f"  loop closure: mean {fmt(summary['closure_mean'])}, "  # type: ignore[arg-type]
        f"max {fmt(summary['closure_max'])}, n={summary['closure_count']}"  # type: ignore[arg-type]
    )
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Report torque saturation, loop-closure, and tracking "
        "metrics from Delta control_log*.csv files."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="CSV files, directories containing control_log*.csv, or globs. "
        "Defaults to ../results relative to this script.",
    )
    parser.add_argument(
        "--torque-limit",
        type=float,
        default=DEFAULT_TORQUE_LIMIT,
        help="Torque saturation limit in N*m (default: %(default)s, the "
        "hard clamp in plugin/DeltaControl.cc).",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.torque_limit <= 0:
        print("error: --torque-limit must be positive", file=sys.stderr)
        return 2

    paths = discover_inputs(args.inputs)
    if not paths:
        print(
            "error: no control_log*.csv files found; pass a file, directory, or glob",
            file=sys.stderr,
        )
        return 2

    reports = [analyze_file(path, args.torque_limit) for path in paths]
    mark_duplicates(reports)

    if args.json:
        payload = {
            "torque_limit": args.torque_limit,
            "files": [asdict(report) for report in reports],
            "overall_unique_files": aggregate(reports),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports))

    # A readable report with warnings is still a successful report. Fail
    # only when nothing at all could be read.
    if all(report.rows == 0 for report in reports):
        print("error: no readable data rows in any input", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
