#!/usr/bin/env python3
"""Per-joint torque saturation report for Delta control logs.

Reads ``control_log*.csv`` files and reports, for every seed/file and
every torque column (``tau0``, ``tau1``, ``tau2``, ...), how close each
joint runs to the torque cap:

* saturated samples and saturation percent against the cap
  (default 1.40 N*m, the effort limit in ``gen_world.py`` / the
  ``pickplace.sdf`` joint limits and the hard clamp cited by
  ``metrics_report.py``);
* signed peak torque, peak |tau| as a percent of the cap, and the
  remaining headroom;
* samples above the cap (a clamp failure, distinct from sitting
  exactly at the cap) and near-cap samples (>= 90% of the cap);
* mean / mean-|tau| / RMS torque;
* first/last saturated time, number of saturation episodes, and the
  longest consecutive saturated run.

This is the per-joint audit companion to ``metrics_report.py``: that
tool's headline/overall saturation is "any joint in a row", while this
tool keeps every joint separate per seed and in the overall aggregate.
Counting definitions deliberately match ``metrics_report.py`` so the
two tools cross-check: a sample is saturated when
``|tau| >= cap * (1 - 1e-9)``, torque columns match ``tau<N>`` /
``torque<N>``, seeds come from ``seed<N>`` in the filename, and
byte-identical duplicate logs are excluded from the overall aggregate.
One deliberate difference: among byte-identical duplicates the seeded
filename is kept as canonical (so the overall aggregate is per-seed
correct); ``metrics_report.py`` keeps whichever sorts first. Totals are
identical either way.

Missing columns, empty cells, non-numeric cells, and non-finite values
are handled safely: they are counted and warned about instead of
crashing or silently inventing a number. Invalid/missing samples break
a saturated run.

Examples:
    python3 gazebo-dynamic/scripts/torque_report.py
    python3 gazebo-dynamic/scripts/torque_report.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/torque_report.py --json
    python3 gazebo-dynamic/scripts/torque_report.py --cap 1.40 path/to/control_log_seed7.csv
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

DEFAULT_CAP = 1.40  # N*m, joint effort limit / controller hard clamp
NEAR_CAP_FRACTION = 0.90
TORQUE_RE = re.compile(r"^(?:tau|torque)_?(\d+)$", re.IGNORECASE)
SEED_RE = re.compile(r"seed[_-]?(\d+)", re.IGNORECASE)
TIME_COLUMNS = ("t", "time", "timestamp")


@dataclass
class JointStats:
    column: str
    samples: int = 0
    saturated_samples: int = 0
    saturation_percent: Optional[float] = None
    above_cap_samples: int = 0
    near_cap_samples: int = 0
    near_cap_percent: Optional[float] = None
    peak_abs: Optional[float] = None
    peak_signed: Optional[float] = None
    peak_time_s: Optional[float] = None
    peak_percent_of_cap: Optional[float] = None
    headroom: Optional[float] = None
    min_signed: Optional[float] = None
    max_signed: Optional[float] = None
    mean: Optional[float] = None
    mean_abs: Optional[float] = None
    rms: Optional[float] = None
    first_saturated_time_s: Optional[float] = None
    last_saturated_time_s: Optional[float] = None
    saturation_episodes: int = 0
    longest_saturated_run_samples: int = 0
    longest_saturated_run_s: Optional[float] = None


@dataclass
class FileReport:
    path: str
    seed: Optional[int]
    rows: int = 0
    duration_s: Optional[float] = None
    cap: float = DEFAULT_CAP
    torque_columns: list[str] = field(default_factory=list)
    joints: list[JointStats] = field(default_factory=list)
    torque_rows: int = 0
    any_joint_saturated_rows: int = 0
    any_joint_saturation_percent: Optional[float] = None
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


def joint_stats(
    column: str,
    samples: Sequence[tuple[Optional[float], Optional[float]]],
    cap: float,
) -> JointStats:
    """Stats for one joint from (time, value) pairs in file order.

    A None value is a missing/invalid sample: excluded from every
    statistic and breaks a consecutive saturated run.
    """
    threshold = cap * (1.0 - 1e-9)  # same counting rule as metrics_report.py
    above_threshold = cap * (1.0 + 1e-9)
    near_threshold = NEAR_CAP_FRACTION * cap
    stats = JointStats(column=column)
    values = [value for _time, value in samples if value is not None]
    stats.samples = len(values)
    if not values:
        return stats

    stats.saturated_samples = sum(1 for v in values if abs(v) >= threshold)
    stats.saturation_percent = 100.0 * stats.saturated_samples / len(values)
    stats.above_cap_samples = sum(1 for v in values if abs(v) > above_threshold)
    stats.near_cap_samples = sum(1 for v in values if abs(v) >= near_threshold)
    stats.near_cap_percent = 100.0 * stats.near_cap_samples / len(values)

    peak_time, peak_value = max(
        ((t, v) for t, v in samples if v is not None),
        key=lambda pair: abs(pair[1]),  # type: ignore[arg-type]
    )
    stats.peak_signed = peak_value
    stats.peak_abs = abs(peak_value)  # type: ignore[arg-type]
    stats.peak_time_s = peak_time
    stats.peak_percent_of_cap = 100.0 * stats.peak_abs / cap
    stats.headroom = cap - stats.peak_abs
    stats.min_signed = min(values)
    stats.max_signed = max(values)
    stats.mean = sum(values) / len(values)
    stats.mean_abs = sum(abs(v) for v in values) / len(values)
    stats.rms = math.sqrt(sum(v * v for v in values) / len(values))

    run_samples = 0
    run_start_time: Optional[float] = None
    run_last_time: Optional[float] = None
    longest_run_s: Optional[float] = None
    for time_value, value in samples:
        saturated = value is not None and abs(value) >= threshold
        if saturated:
            if run_samples == 0:
                stats.saturation_episodes += 1
                run_start_time = time_value
                if stats.first_saturated_time_s is None:
                    stats.first_saturated_time_s = time_value
            run_samples += 1
            run_last_time = time_value
            stats.last_saturated_time_s = time_value
            if run_samples > stats.longest_saturated_run_samples:
                stats.longest_saturated_run_samples = run_samples
                if run_start_time is not None and run_last_time is not None:
                    longest_run_s = run_last_time - run_start_time
        else:
            run_samples = 0
            run_start_time = None
            run_last_time = None
    stats.longest_saturated_run_s = longest_run_s
    return stats


def analyze_file(path: Path, cap: float) -> FileReport:
    report = FileReport(path=str(path), seed=parse_seed(path), cap=cap)
    if not math.isfinite(cap) or cap <= 0:
        raise ValueError("torque cap must be a positive finite number")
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
            rows = [
                {(key.strip() if key else key): value for key, value in row.items()}
                for row in reader
            ]
    except OSError as exc:
        report.warnings.append(f"could not read file: {exc}")
        return report

    report.rows = len(rows)
    columns = set(fieldnames)
    time_column = next((c for c in TIME_COLUMNS if c in columns), None)
    if time_column is None:
        report.warnings.append("missing time column (t/time/timestamp)")

    times: list[Optional[float]] = []
    for row in rows:
        if time_column is None:
            times.append(None)
            continue
        raw_time = row.get(time_column)
        time_value = parse_float(raw_time)
        if time_value is None and raw_time is not None and str(raw_time).strip():
            report.invalid_cells += 1
        times.append(time_value)
    valid_times = [t for t in times if t is not None]
    if valid_times:
        report.duration_s = max(valid_times) - min(valid_times)

    torque_columns = sorted(
        (c for c in columns if TORQUE_RE.match(c)),
        key=lambda c: int(TORQUE_RE.match(c).group(1)),  # type: ignore[union-attr]
    )
    report.torque_columns = torque_columns
    if not torque_columns:
        report.warnings.append("missing torque columns (tau0, tau1, ...)")
        return report

    threshold = cap * (1.0 - 1e-9)
    per_joint: dict[str, list[tuple[Optional[float], Optional[float]]]] = {
        c: [] for c in torque_columns
    }
    for index, row in enumerate(rows):
        row_values: list[float] = []
        for column in torque_columns:
            raw = row.get(column)
            value = parse_float(raw)
            if value is None and raw is not None and str(raw).strip():
                report.invalid_cells += 1
            per_joint[column].append((times[index], value))
            if value is not None:
                row_values.append(value)
        if row_values:
            report.torque_rows += 1
            if any(abs(v) >= threshold for v in row_values):
                report.any_joint_saturated_rows += 1
    if report.torque_rows:
        report.any_joint_saturation_percent = (
            100.0 * report.any_joint_saturated_rows / report.torque_rows
        )

    for column in torque_columns:
        stats = joint_stats(column, per_joint[column], cap)
        report.joints.append(stats)
        if stats.samples == 0:
            report.warnings.append(f"no valid numeric values in {column}")
        if stats.above_cap_samples:
            report.warnings.append(
                f"{column}: {stats.above_cap_samples} sample(s) above the "
                f"{cap:g} N*m cap (peak |tau| {stats.peak_abs:g} N*m)"
            )
    return report


def mark_duplicates(reports: list[FileReport]) -> None:
    """Flag byte-identical logs so aggregates do not double-count them.

    Among duplicates the seeded filename is canonical, so a per-seed
    aggregate keeps the seed identity (e.g. control_log.csv identical
    to control_log_seed7.csv counts as seed 7, not as an unseeded run).
    """
    by_digest: dict[str, list[FileReport]] = {}
    for report in reports:
        path = Path(report.path)
        if not path.is_file():
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        by_digest.setdefault(digest, []).append(report)
    for group in by_digest.values():
        if len(group) < 2:
            continue
        canonical = next((r for r in group if r.seed is not None), group[0])
        for report in group:
            if report is not canonical:
                report.duplicate_of = canonical.path


def aggregate(reports: Sequence[FileReport], cap: float) -> dict[str, object]:
    """Per-joint aggregate over unique files, weighted by samples."""
    unique = [r for r in reports if r.duplicate_of is None and r.rows > 0]
    torque_rows = sum(r.torque_rows for r in unique)
    any_saturated = sum(r.any_joint_saturated_rows for r in unique)

    columns = sorted(
        {joint.column for r in unique for joint in r.joints},
        key=lambda c: int(TORQUE_RE.match(c).group(1)),  # type: ignore[union-attr]
    )
    joints: list[dict[str, object]] = []
    for column in columns:
        parts = [
            (report, joint)
            for report in unique
            for joint in report.joints
            if joint.column == column and joint.samples > 0
        ]
        samples = sum(joint.samples for _r, joint in parts)
        if not samples:
            continue
        saturated = sum(joint.saturated_samples for _r, joint in parts)
        near_cap = sum(joint.near_cap_samples for _r, joint in parts)
        peak_report, peak_joint = max(
            parts, key=lambda pair: pair[1].peak_abs or 0.0
        )
        joints.append(
            {
                "column": column,
                "seeds": sorted(
                    {r.seed for r, _j in parts if r.seed is not None}
                ),
                "samples": samples,
                "saturated_samples": saturated,
                "saturation_percent": 100.0 * saturated / samples,
                "above_cap_samples": sum(
                    joint.above_cap_samples for _r, joint in parts
                ),
                "near_cap_samples": near_cap,
                "near_cap_percent": 100.0 * near_cap / samples,
                "peak_abs": peak_joint.peak_abs,
                "peak_signed": peak_joint.peak_signed,
                "peak_seed": peak_report.seed,
                "peak_time_s": peak_joint.peak_time_s,
                "peak_percent_of_cap": (
                    100.0 * (peak_joint.peak_abs or 0.0) / cap
                ),
                "headroom": cap - (peak_joint.peak_abs or 0.0),
                "mean": sum(
                    (joint.mean or 0.0) * joint.samples for _r, joint in parts
                )
                / samples,
                "mean_abs": sum(
                    (joint.mean_abs or 0.0) * joint.samples
                    for _r, joint in parts
                )
                / samples,
                "rms": math.sqrt(
                    sum(
                        (joint.rms or 0.0) ** 2 * joint.samples
                        for _r, joint in parts
                    )
                    / samples
                ),
                "saturation_episodes": sum(
                    joint.saturation_episodes for _r, joint in parts
                ),
                "longest_saturated_run_samples": max(
                    joint.longest_saturated_run_samples for _r, joint in parts
                ),
            }
        )

    return {
        "files": len(reports),
        "unique_files": len(unique),
        "seeds": sorted({r.seed for r in unique if r.seed is not None}),
        "rows": sum(r.rows for r in unique),
        "torque_rows": torque_rows,
        "any_joint_saturated_rows": any_saturated,
        "any_joint_saturation_percent": (
            100.0 * any_saturated / torque_rows if torque_rows else None
        ),
        "joints": joints,
    }


def fmt(value: Optional[float], digits: int = 4) -> str:
    return "n/a" if value is None else f"{value:.{digits}g}"


def render_joint_line(joint: JointStats, cap: float) -> str:
    return (
        f"    {joint.column}: saturated {joint.saturated_samples}/"
        f"{joint.samples} ({fmt(joint.saturation_percent)}%), "
        f"peak {fmt(joint.peak_signed)} N*m "
        f"(|tau| {fmt(joint.peak_abs)}, {fmt(joint.peak_percent_of_cap)}% of cap"
        f"{'' if joint.peak_time_s is None else f' at t={fmt(joint.peak_time_s)}s'}), "
        f"headroom {fmt(joint.headroom)} N*m, "
        f"above-cap {joint.above_cap_samples}, "
        f"near-cap (>={NEAR_CAP_FRACTION:.0%} cap) {joint.near_cap_samples} "
        f"({fmt(joint.near_cap_percent)}%), "
        f"mean {fmt(joint.mean)}, mean|tau| {fmt(joint.mean_abs)}, "
        f"rms {fmt(joint.rms)} N*m, "
        f"episodes {joint.saturation_episodes}, "
        f"longest run {joint.longest_saturated_run_samples} samples"
        f"{'' if joint.longest_saturated_run_s is None else f' ({fmt(joint.longest_saturated_run_s)}s)'}"
        f"{'' if joint.first_saturated_time_s is None else f', first/last saturated t={fmt(joint.first_saturated_time_s)}s/{fmt(joint.last_saturated_time_s)}s'}"
    )


def render_text(reports: Sequence[FileReport], cap: float) -> str:
    lines = [
        f"Per-joint torque saturation vs cap {cap:g} N*m "
        f"(saturated: |tau| >= {cap:g} N*m, counting rule as metrics_report.py)"
    ]
    for report in reports:
        seed = str(report.seed) if report.seed is not None else "default/unknown"
        lines.append(f"Seed {seed}: {Path(report.path).name}")
        lines.append(f"  path: {report.path}")
        if report.duplicate_of:
            lines.append(
                f"  duplicate of: {Path(report.duplicate_of).name} "
                "(same contents; excluded from overall)"
            )
        lines.append(
            f"  rows: {report.rows}  duration: {fmt(report.duration_s)} s  "
            f"any-joint saturated rows: {report.any_joint_saturated_rows}/"
            f"{report.torque_rows} ({fmt(report.any_joint_saturation_percent)}%)"
        )
        if report.joints:
            for joint in report.joints:
                lines.append(render_joint_line(joint, cap))
        else:
            lines.append("  per-joint torque: n/a")
        if report.invalid_cells:
            lines.append(f"  invalid numeric cells ignored: {report.invalid_cells}")
        for warning in report.warnings:
            lines.append(f"  warning: {warning}")
        lines.append("")

    summary = aggregate(reports, cap)
    lines.append("Overall per joint (unique files only):")
    lines.append(
        f"  files: {summary['unique_files']}/{summary['files']} unique, "
        f"seeds: {summary['seeds']}, rows: {summary['rows']}, "
        f"any-joint saturated rows: {summary['any_joint_saturated_rows']}/"
        f"{summary['torque_rows']} "
        f"({fmt(summary['any_joint_saturation_percent'])}%)"  # type: ignore[arg-type]
    )
    for joint in summary["joints"]:  # type: ignore[union-attr]
        lines.append(
            f"    {joint['column']}: saturated {joint['saturated_samples']}/"
            f"{joint['samples']} ({fmt(joint['saturation_percent'])}%), "
            f"peak {fmt(joint['peak_signed'])} N*m "
            f"(|tau| {fmt(joint['peak_abs'])}, "
            f"{fmt(joint['peak_percent_of_cap'])}% of cap, "
            f"seed {joint['peak_seed']} t={fmt(joint['peak_time_s'])}s), "
            f"headroom {fmt(joint['headroom'])} N*m, "
            f"above-cap {joint['above_cap_samples']}, "
            f"near-cap {joint['near_cap_samples']} "
            f"({fmt(joint['near_cap_percent'])}%), "
            f"mean {fmt(joint['mean'])}, mean|tau| {fmt(joint['mean_abs'])}, "
            f"rms {fmt(joint['rms'])} N*m, "
            f"episodes {joint['saturation_episodes']}, "
            f"longest run {joint['longest_saturated_run_samples']} samples"
        )
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Report per-joint torque saturation against the cap "
        "from Delta control_log*.csv files, per seed and overall."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="CSV files, directories containing control_log*.csv, or globs. "
        "Defaults to ../results relative to this script.",
    )
    parser.add_argument(
        "--cap",
        "--torque-limit",
        dest="cap",
        type=float,
        default=DEFAULT_CAP,
        help="Torque cap in N*m (default: %(default)s, the joint effort "
        "limit / controller hard clamp).",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if not math.isfinite(args.cap) or args.cap <= 0:
        print("error: --cap must be a positive finite number", file=sys.stderr)
        return 2

    paths = discover_inputs(args.inputs)
    if not paths:
        print(
            "error: no control_log*.csv files found; pass a file, directory, or glob",
            file=sys.stderr,
        )
        return 2

    reports = [analyze_file(path, args.cap) for path in paths]
    mark_duplicates(reports)

    if args.json:
        payload = {
            "cap": args.cap,
            "saturation_rule": "|tau| >= cap * (1 - 1e-9), as metrics_report.py",
            "near_cap_fraction": NEAR_CAP_FRACTION,
            "files": [asdict(report) for report in reports],
            "overall_unique_files": aggregate(reports, args.cap),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports, args.cap))

    if all(
        joint.samples == 0 for report in reports for joint in report.joints
    ) or all(not report.joints for report in reports):
        print("error: no valid torque samples in any input", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
