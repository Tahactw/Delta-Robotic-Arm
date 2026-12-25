#!/usr/bin/env python3
"""Trajectory smoothness report for Delta control logs.

Reads ``control_log*.csv`` files (columns ``t,q0,q1,q2,tau0,tau1,tau2,...``)
and reports, per seed/file and per joint, how smooth the commanded joint
trajectory actually was:

* joint velocity / acceleration / jerk proxies from finite differences of
  the logged joint angles (RMS, mean-|.|, p95, max of the absolute value);
* velocity sign changes (zero crossings) as an oscillation proxy, also
  normalised per minute;
* saturation-adjacent smoothness: the same jerk statistics restricted to
  samples whose torque is at/above a near-cap threshold (default
  >= 95% of the 1.40 N*m cap, columns ``tau<N>`` / ``torque<N>``), plus
  the ratio of mean |jerk| near the cap versus away from it. If a log has
  no torque columns this section is reported as unavailable, not invented.

Method, stated plainly so the numbers are not over-read: velocity is the
forward difference ``(q[i+1]-q[i]) / (t[i+1]-t[i])`` at the interval
midpoint; acceleration and jerk are successive forward differences of
velocity and acceleration using the actual (possibly non-uniform)
midpoint spacings. No filtering/smoothing is applied, so these are
*proxies*: finite differences amplify quantisation and logging jitter,
especially jerk at the ~11 ms log period. Compare runs logged the same
way; do not treat a jerk proxy as a measured physical jerk.

Robustness: rows with missing/non-numeric/non-finite ``t`` or ``q`` are
counted and break the series (no derivative is taken across them);
duplicate or non-monotonic timestamps and gaps longer than
``--max-gap-s`` also break the series and are counted. Byte-identical
duplicate logs are excluded from the overall aggregate, keeping the
seeded filename as canonical, matching ``torque_report.py`` /
``metrics_report.py`` so seed totals cross-check (unique seeds 7 + 42
for the current results directory).

Gates: ``--max-vel-p95``, ``--max-jerk-p95`` and
``--max-sign-changes-per-min`` are regression gates, not physical safety
limits. The defaults sit roughly 25-35% above the seed 7/42 baseline
measured when this tool was added (vel p95 <= 2.39 rad/s, jerk p95
<= 5595 rad/s^3, sign changes <= 238/min), so a future run that gets
materially rougher fails while normal seed-to-seed variation passes.
Pass ``0`` for a gate to disable it.

Exit codes: 0 = report produced and all enabled gates pass;
1 = a gate failed; 2 = no usable input / bad arguments.

Examples:
    python3 gazebo-dynamic/scripts/smoothness_report.py
    python3 gazebo-dynamic/scripts/smoothness_report.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/smoothness_report.py --json
    python3 gazebo-dynamic/scripts/smoothness_report.py --self-test
    python3 gazebo-dynamic/scripts/smoothness_report.py --max-jerk-p95 7500 path/to/control_log_seed7.csv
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
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

DEFAULT_CAP = 1.40  # N*m, joint effort limit / controller hard clamp
DEFAULT_NEAR_CAP_FRACTION = 0.95
DEFAULT_MAX_GAP_S = 0.10
DEFAULT_MAX_VEL_P95 = 3.0  # rad/s, regression gate (see module docstring)
DEFAULT_MAX_JERK_P95 = 7500.0  # rad/s^3 proxy, regression gate
DEFAULT_MAX_SIGN_CHANGES_PER_MIN = 300.0
JOINT_RE = re.compile(r"^(?:q|joint)_?(\d+)$", re.IGNORECASE)
TORQUE_RE = re.compile(r"^(?:tau|torque)_?(\d+)$", re.IGNORECASE)
SEED_RE = re.compile(r"seed[_-]?(\d+)", re.IGNORECASE)
TIME_COLUMNS = ("t", "time", "timestamp")


@dataclass
class SeriesStats:
    samples: int = 0
    rms: Optional[float] = None
    mean_abs: Optional[float] = None
    p95_abs: Optional[float] = None
    max_abs: Optional[float] = None


@dataclass
class JointSmoothness:
    column: str
    torque_column: Optional[str] = None
    valid_samples: int = 0
    velocity: SeriesStats = field(default_factory=SeriesStats)  # rad/s
    acceleration: SeriesStats = field(default_factory=SeriesStats)  # rad/s^2
    jerk: SeriesStats = field(default_factory=SeriesStats)  # rad/s^3 proxy
    velocity_sign_changes: int = 0
    velocity_sign_changes_per_min: Optional[float] = None
    # Saturation-adjacent jerk (samples with |tau| >= near-cap threshold).
    near_cap_threshold: Optional[float] = None
    near_cap_jerk: SeriesStats = field(default_factory=SeriesStats)
    away_from_cap_jerk_mean_abs: Optional[float] = None
    near_cap_jerk_ratio: Optional[float] = None


@dataclass
class FileReport:
    path: str
    seed: Optional[int]
    rows: int = 0
    duration_s: Optional[float] = None
    joint_columns: list[str] = field(default_factory=list)
    joints: list[JointSmoothness] = field(default_factory=list)
    invalid_rows: int = 0
    duplicate_or_nonmonotonic_timestamps: int = 0
    gaps_over_max: int = 0
    duplicate_of: Optional[str] = None
    gate_failures: list[str] = field(default_factory=list)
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


def percentile_abs(values: Sequence[float], fraction: float) -> Optional[float]:
    if not values:
        return None
    ordered = sorted(abs(v) for v in values)
    index = min(len(ordered) - 1, max(0, math.ceil(fraction * len(ordered)) - 1))
    return ordered[index]


def series_stats(values: Sequence[float]) -> SeriesStats:
    if not values:
        return SeriesStats()
    return SeriesStats(
        samples=len(values),
        rms=math.sqrt(sum(v * v for v in values) / len(values)),
        mean_abs=sum(abs(v) for v in values) / len(values),
        p95_abs=percentile_abs(values, 0.95),
        max_abs=max(abs(v) for v in values),
    )


def derivative(times: Sequence[float], values: Sequence[float]) -> tuple[list[float], list[float]]:
    """Forward differences at interval midpoints; caller guarantees dt > 0."""
    out_times: list[float] = []
    out_values: list[float] = []
    for i in range(len(values) - 1):
        dt = times[i + 1] - times[i]
        if dt <= 0:
            continue
        out_times.append(0.5 * (times[i] + times[i + 1]))
        out_values.append((values[i + 1] - values[i]) / dt)
    return out_times, out_values


def split_segments(
    samples: list[tuple[float, float, Optional[float]]], max_gap_s: float
) -> tuple[list[list[tuple[float, float, Optional[float]]]], int, int]:
    """Split (t, q, tau) samples on duplicate/non-monotonic t and long gaps.

    Returns (segments, duplicate_or_nonmonotonic_count, gap_count). A
    sample that does not advance time is dropped (counted), never used
    as a zero-length derivative interval.
    """
    segments: list[list[tuple[float, float, Optional[float]]]] = []
    current: list[tuple[float, float, Optional[float]]] = []
    duplicates = 0
    gaps = 0
    for sample in samples:
        if current:
            dt = sample[0] - current[-1][0]
            if dt <= 0:
                duplicates += 1
                continue
            if dt > max_gap_s:
                gaps += 1
                if len(current) >= 2:
                    segments.append(current)
                current = []
        current.append(sample)
    if len(current) >= 2:
        segments.append(current)
    return segments, duplicates, gaps


def joint_smoothness(
    column: str,
    torque_column: Optional[str],
    samples: list[tuple[float, float, Optional[float]]],
    *,
    max_gap_s: float,
    cap: float,
    near_cap_fraction: float,
) -> tuple[JointSmoothness, int, int]:
    segments, duplicates, gaps = split_segments(samples, max_gap_s)
    velocities: list[float] = []
    accelerations: list[float] = []
    jerks: list[float] = []
    near_cap_jerks: list[float] = []
    away_jerks: list[float] = []
    sign_changes = 0
    threshold = cap * near_cap_fraction if torque_column else None
    total_span = 0.0

    for segment in segments:
        times = [s[0] for s in segment]
        angles = [s[1] for s in segment]
        total_span += times[-1] - times[0]
        vel_times, vel = derivative(times, angles)
        acc_times, acc = derivative(vel_times, vel)
        _, jerk = derivative(acc_times, acc)
        velocities.extend(vel)
        accelerations.extend(acc)
        jerks.extend(jerk)
        previous_sign = 0
        for value in vel:
            sign = (value > 0) - (value < 0)
            if sign and previous_sign and sign != previous_sign:
                sign_changes += 1
            if sign:
                previous_sign = sign
        if threshold is not None:
            # jerk[k] is centred near original sample k+1 of the segment.
            for k, value in enumerate(jerk):
                tau = segment[k + 1][2] if k + 1 < len(segment) else None
                if tau is None:
                    continue
                if abs(tau) >= threshold:
                    near_cap_jerks.append(value)
                else:
                    away_jerks.append(value)

    joint = JointSmoothness(
        column=column,
        torque_column=torque_column,
        valid_samples=len(samples),
        velocity=series_stats(velocities),
        acceleration=series_stats(accelerations),
        jerk=series_stats(jerks),
        velocity_sign_changes=sign_changes,
        velocity_sign_changes_per_min=(
            sign_changes / (total_span / 60.0) if total_span > 0 else None
        ),
        near_cap_threshold=threshold,
        near_cap_jerk=series_stats(near_cap_jerks),
        away_from_cap_jerk_mean_abs=(
            sum(abs(v) for v in away_jerks) / len(away_jerks) if away_jerks else None
        ),
    )
    if (
        joint.near_cap_jerk.mean_abs is not None
        and joint.away_from_cap_jerk_mean_abs
    ):
        joint.near_cap_jerk_ratio = (
            joint.near_cap_jerk.mean_abs / joint.away_from_cap_jerk_mean_abs
        )
    return joint, duplicates, gaps


def analyse_file(
    path: Path,
    *,
    cap: float,
    near_cap_fraction: float,
    max_gap_s: float,
    max_vel_p95: float,
    max_jerk_p95: float,
    max_sign_changes_per_min: float,
) -> FileReport:
    report = FileReport(path=str(path), seed=parse_seed(path))
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        time_column = next((c for c in TIME_COLUMNS if c in fieldnames), None)
        joint_columns = sorted(
            (c for c in fieldnames if JOINT_RE.match(c)),
            key=lambda c: int(JOINT_RE.match(c).group(1)),  # type: ignore[union-attr]
        )
        torque_by_index = {
            int(TORQUE_RE.match(c).group(1)): c  # type: ignore[union-attr]
            for c in fieldnames
            if TORQUE_RE.match(c)
        }
        if time_column is None or not joint_columns:
            report.warnings.append(
                f"missing time/joint columns (found: {', '.join(fieldnames) or 'none'})"
            )
            return report
        report.joint_columns = joint_columns
        samples: dict[str, list[tuple[float, float, Optional[float]]]] = {
            c: [] for c in joint_columns
        }
        first_t: Optional[float] = None
        last_t: Optional[float] = None
        for row in reader:
            report.rows += 1
            t = parse_float(row.get(time_column))
            if t is None:
                report.invalid_rows += 1
                continue
            if first_t is None:
                first_t = t
            last_t = t
            row_invalid = False
            for column in joint_columns:
                q = parse_float(row.get(column))
                if q is None:
                    row_invalid = True
                    continue
                index = int(JOINT_RE.match(column).group(1))  # type: ignore[union-attr]
                torque_column = torque_by_index.get(index)
                tau = parse_float(row.get(torque_column)) if torque_column else None
                samples[column].append((t, q, tau))
            if row_invalid:
                report.invalid_rows += 1
    if first_t is not None and last_t is not None and last_t > first_t:
        report.duration_s = last_t - first_t

    for column in joint_columns:
        index = int(JOINT_RE.match(column).group(1))  # type: ignore[union-attr]
        joint, duplicates, gaps = joint_smoothness(
            column,
            torque_by_index.get(index),
            samples[column],
            max_gap_s=max_gap_s,
            cap=cap,
            near_cap_fraction=near_cap_fraction,
        )
        # Timestamp problems are a property of the shared time column;
        # count them once (first joint), not once per joint.
        if column == joint_columns[0]:
            report.duplicate_or_nonmonotonic_timestamps = duplicates
            report.gaps_over_max = gaps
        report.joints.append(joint)
        if max_vel_p95 > 0 and (joint.velocity.p95_abs or 0) > max_vel_p95:
            report.gate_failures.append(
                f"{column} velocity p95 {joint.velocity.p95_abs:.3f} rad/s "
                f"> gate {max_vel_p95:g}"
            )
        if max_jerk_p95 > 0 and (joint.jerk.p95_abs or 0) > max_jerk_p95:
            report.gate_failures.append(
                f"{column} jerk p95 {joint.jerk.p95_abs:.1f} rad/s^3 "
                f"> gate {max_jerk_p95:g}"
            )
        if (
            max_sign_changes_per_min > 0
            and (joint.velocity_sign_changes_per_min or 0) > max_sign_changes_per_min
        ):
            report.gate_failures.append(
                f"{column} velocity sign changes "
                f"{joint.velocity_sign_changes_per_min:.1f}/min "
                f"> gate {max_sign_changes_per_min:g}"
            )
    if report.invalid_rows:
        report.warnings.append(f"{report.invalid_rows} invalid row(s) skipped")
    if report.duplicate_or_nonmonotonic_timestamps:
        report.warnings.append(
            f"{report.duplicate_or_nonmonotonic_timestamps} duplicate/non-monotonic "
            "timestamp(s) dropped"
        )
    if report.gaps_over_max:
        report.warnings.append(
            f"{report.gaps_over_max} gap(s) over {max_gap_s:g}s broke the series"
        )
    return report


def discover_inputs(inputs: Sequence[str]) -> list[Path]:
    paths: list[Path] = []
    for raw in inputs:
        path = Path(raw)
        if path.is_dir():
            paths.extend(sorted(path.glob("control_log*.csv")))
        elif any(ch in raw for ch in "*?["):
            paths.extend(sorted(Path(p) for p in glob_module.glob(raw)))
        elif path.is_file():
            paths.append(path)
    # De-duplicate while preserving order.
    seen: set[Path] = set()
    unique: list[Path] = []
    for path in paths:
        resolved = path.resolve()
        if resolved not in seen:
            seen.add(resolved)
            unique.append(path)
    return unique


def mark_duplicates(reports: list[FileReport]) -> None:
    """Exclude byte-identical duplicates from overall; seeded name wins."""
    by_hash: dict[str, list[FileReport]] = {}
    for report in reports:
        digest = hashlib.sha256(Path(report.path).read_bytes()).hexdigest()
        by_hash.setdefault(digest, []).append(report)
    for group in by_hash.values():
        if len(group) < 2:
            continue
        canonical = next((r for r in group if r.seed is not None), group[0])
        for report in group:
            if report is not canonical:
                report.duplicate_of = canonical.path


def fmt(value: Optional[float], digits: int = 3) -> str:
    return "-" if value is None else f"{value:.{digits}f}"


def render_text(reports: list[FileReport], args: argparse.Namespace) -> str:
    lines: list[str] = []
    lines.append(
        "Trajectory smoothness (finite-difference proxies, no filtering; "
        f"near-cap = |tau| >= {args.near_cap_fraction:.0%} of {args.cap:g} N*m)"
    )
    for report in reports:
        seed = f"seed {report.seed}" if report.seed is not None else "no seed"
        dup = f" [duplicate of {report.duplicate_of}; excluded from overall]" if report.duplicate_of else ""
        lines.append(
            f"\n{report.path} ({seed}, {report.rows} rows, "
            f"{fmt(report.duration_s, 3)}s){dup}"
        )
        for warning in report.warnings:
            lines.append(f"  warning: {warning}")
        for joint in report.joints:
            lines.append(
                f"  {joint.column}: vel rms/p95/max "
                f"{fmt(joint.velocity.rms)}/{fmt(joint.velocity.p95_abs)}/"
                f"{fmt(joint.velocity.max_abs)} rad/s | "
                f"acc rms/p95/max {fmt(joint.acceleration.rms, 2)}/"
                f"{fmt(joint.acceleration.p95_abs, 2)}/"
                f"{fmt(joint.acceleration.max_abs, 2)} rad/s^2 | "
                f"jerk rms/p95/max {fmt(joint.jerk.rms, 1)}/"
                f"{fmt(joint.jerk.p95_abs, 1)}/{fmt(joint.jerk.max_abs, 1)} rad/s^3 | "
                f"vel sign changes {joint.velocity_sign_changes} "
                f"({fmt(joint.velocity_sign_changes_per_min, 1)}/min)"
            )
            if joint.torque_column:
                lines.append(
                    f"    saturation-adjacent ({joint.torque_column}, "
                    f"|tau| >= {fmt(joint.near_cap_threshold)} N*m): "
                    f"{joint.near_cap_jerk.samples} jerk samples, "
                    f"mean|jerk| {fmt(joint.near_cap_jerk.mean_abs, 1)}, "
                    f"p95 {fmt(joint.near_cap_jerk.p95_abs, 1)}, "
                    f"max {fmt(joint.near_cap_jerk.max_abs, 1)}; "
                    f"away mean|jerk| {fmt(joint.away_from_cap_jerk_mean_abs, 1)}; "
                    f"ratio {fmt(joint.near_cap_jerk_ratio, 2)}x"
                )
            else:
                lines.append("    saturation-adjacent: no torque column, unavailable")
        for failure in report.gate_failures:
            lines.append(f"  GATE FAIL: {failure}")
    unique = [r for r in reports if not r.duplicate_of]
    seeds = sorted(r.seed for r in unique if r.seed is not None)
    lines.append(
        f"\nOverall unique logs: {len(unique)} (seeds {seeds}); "
        f"gate failures: {sum(len(r.gate_failures) for r in unique)}"
    )
    return "\n".join(lines)


def write_csv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def run_self_test() -> int:
    """Synthetic checks with known answers; returns 0 only if all pass."""
    failures: list[str] = []

    def check(name: str, condition: bool, detail: str = "") -> None:
        print(f"{'ok' if condition else 'FAIL'}: {name}" + (f" ({detail})" if detail and not condition else ""))
        if not condition:
            failures.append(name)

    def analyse(rows: list[list[object]], header=None, **overrides) -> FileReport:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "control_log_seed99.csv"
            write_csv(path, header or ["t", "q0", "tau0"], rows)
            kwargs = dict(
                cap=1.40,
                near_cap_fraction=0.95,
                max_gap_s=0.10,
                max_vel_p95=0.0,
                max_jerk_p95=0.0,
                max_sign_changes_per_min=0.0,
            )
            kwargs.update(overrides)
            return analyse_file(path, **kwargs)

    # Constant velocity: q = 2t -> vel 2, acc/jerk 0, no sign changes.
    rows = [[i * 0.01, 2.0 * i * 0.01, 0.0] for i in range(101)]
    joint = analyse(rows).joints[0]
    check("constant velocity vel", abs((joint.velocity.rms or 0) - 2.0) < 1e-9)
    check("constant velocity zero jerk", (joint.jerk.max_abs or 0) < 1e-6)
    check("constant velocity no sign changes", joint.velocity_sign_changes == 0)

    # Quadratic q = t^2 -> acc = 2, jerk = 0.
    rows = [[i * 0.01, (i * 0.01) ** 2, 0.0] for i in range(101)]
    joint = analyse(rows).joints[0]
    check("quadratic acc=2", abs((joint.acceleration.rms or 0) - 2.0) < 1e-6)
    check("quadratic zero jerk", (joint.jerk.max_abs or 0) < 1e-4)

    # Cubic q = t^3 -> jerk = 6.
    rows = [[i * 0.01, (i * 0.01) ** 3, 0.0] for i in range(101)]
    joint = analyse(rows).joints[0]
    check("cubic jerk=6", abs((joint.jerk.rms or 0) - 6.0) < 1e-3, str(joint.jerk.rms))

    # Step in q creates a known velocity spike: 0.1 rad in 0.01 s = 10 rad/s.
    rows = [[i * 0.01, 0.0 if i < 50 else 0.1, 0.0] for i in range(101)]
    joint = analyse(rows).joints[0]
    check("step velocity spike", abs((joint.velocity.max_abs or 0) - 10.0) < 1e-9)

    # Oscillation: sign of velocity flips each sample.
    rows = [[i * 0.01, 0.01 if i % 2 else 0.0, 0.0] for i in range(11)]
    joint = analyse(rows).joints[0]
    check("oscillation sign changes", joint.velocity_sign_changes == 9, str(joint.velocity_sign_changes))

    # Saturation-adjacent: tau at cap for the middle samples only.
    rows = []
    for i in range(101):
        tau = 1.40 if 40 <= i <= 60 else 0.0
        rows.append([i * 0.01, (i * 0.01) ** 3, tau])
    joint = analyse(rows).joints[0]
    check("near-cap threshold", abs((joint.near_cap_threshold or 0) - 1.33) < 1e-12)
    check(
        "near-cap jerk sample count",
        joint.near_cap_jerk.samples == 21,
        str(joint.near_cap_jerk.samples),
    )
    check("near-cap jerk value", abs((joint.near_cap_jerk.mean_abs or 0) - 6.0) < 1e-3)

    # Bad rows: non-finite q, missing t, duplicate timestamp, long gap.
    rows = [[i * 0.01, 2.0 * i * 0.01, 0.0] for i in range(51)]
    rows[10][1] = "nan"
    rows[20][0] = ""
    rows[30][0] = rows[29][0]  # duplicate timestamp
    for i in range(40, 51):
        rows[i][0] = float(rows[i][0]) + 5.0  # 5 s gap
    report = analyse(rows)
    joint = report.joints[0]
    check("invalid rows counted", report.invalid_rows == 2, str(report.invalid_rows))
    check(
        "duplicate timestamp counted",
        report.duplicate_or_nonmonotonic_timestamps == 1,
        str(report.duplicate_or_nonmonotonic_timestamps),
    )
    check("gap counted", report.gaps_over_max == 1, str(report.gaps_over_max))
    check(
        "no derivative across breaks (vel stays 2)",
        abs((joint.velocity.max_abs or 0) - 2.0) < 1e-9,
        str(joint.velocity.max_abs),
    )

    # Non-uniform timestamps: q = 3t sampled irregularly -> vel still 3.
    times = [0.0, 0.003, 0.02, 0.021, 0.05, 0.09, 0.2]
    rows = [[t, 3.0 * t, 0.0] for t in times]
    joint = analyse(rows, max_gap_s=1.0).joints[0]
    check("non-uniform dt velocity", abs((joint.velocity.rms or 0) - 3.0) < 1e-9)

    # Gate failure is reported, and disabling the gate clears it.
    rows = [[i * 0.01, 10.0 * i * 0.01, 0.0] for i in range(101)]
    check("gate failure reported", bool(analyse(rows, max_vel_p95=3.0).gate_failures))
    check("gate disabled with 0", not analyse(rows, max_vel_p95=0.0).gate_failures)

    # Missing torque column: saturation-adjacent unavailable, not invented.
    rows = [[i * 0.01, 0.0] for i in range(11)]
    joint = analyse(rows, header=["t", "q0"]).joints[0]
    check("no torque column handled", joint.torque_column is None and joint.near_cap_jerk.samples == 0)

    print(f"self-test: {'FAILED ' + ', '.join(failures) if failures else 'all checks passed'}")
    return 1 if failures else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "inputs",
        nargs="*",
        help="control_log CSV files, directories, or globs "
        "(default: gazebo-dynamic/results next to this script's parent)",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    parser.add_argument("--self-test", action="store_true", help="Run synthetic self-tests and exit.")
    parser.add_argument("--cap", type=float, default=DEFAULT_CAP, help="Torque cap N*m (default 1.40).")
    parser.add_argument(
        "--near-cap-fraction",
        type=float,
        default=DEFAULT_NEAR_CAP_FRACTION,
        help="Saturation-adjacent threshold as a fraction of cap (default 0.95).",
    )
    parser.add_argument(
        "--max-gap-s",
        type=float,
        default=DEFAULT_MAX_GAP_S,
        help="Timestamp gap that breaks the series, seconds (default 0.10).",
    )
    parser.add_argument("--max-vel-p95", type=float, default=DEFAULT_MAX_VEL_P95,
                        help="Gate: velocity p95 rad/s, 0 disables (default 3.0).")
    parser.add_argument("--max-jerk-p95", type=float, default=DEFAULT_MAX_JERK_P95,
                        help="Gate: jerk p95 rad/s^3, 0 disables (default 7500).")
    parser.add_argument(
        "--max-sign-changes-per-min",
        type=float,
        default=DEFAULT_MAX_SIGN_CHANGES_PER_MIN,
        help="Gate: velocity sign changes/min, 0 disables (default 300).",
    )
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.self_test:
        return run_self_test()
    for name in ("cap", "near_cap_fraction", "max_gap_s",
                 "max_vel_p95", "max_jerk_p95", "max_sign_changes_per_min"):
        value = getattr(args, name)
        if not math.isfinite(value) or value < 0:
            print(f"error: --{name.replace('_', '-')} must be finite and >= 0", file=sys.stderr)
            return 2
    if args.cap == 0 or args.near_cap_fraction == 0 or args.max_gap_s == 0:
        print("error: --cap, --near-cap-fraction and --max-gap-s must be > 0", file=sys.stderr)
        return 2
    inputs = args.inputs or [str(Path(__file__).resolve().parent.parent / "results")]
    paths = discover_inputs(inputs)
    if not paths:
        print(f"error: no control_log*.csv found in {inputs}", file=sys.stderr)
        return 2
    reports = [
        analyse_file(
            path,
            cap=args.cap,
            near_cap_fraction=args.near_cap_fraction,
            max_gap_s=args.max_gap_s,
            max_vel_p95=args.max_vel_p95,
            max_jerk_p95=args.max_jerk_p95,
            max_sign_changes_per_min=args.max_sign_changes_per_min,
        )
        for path in paths
    ]
    mark_duplicates(reports)
    usable = [r for r in reports if r.joints]
    if not usable:
        print("error: no usable logs (missing t/q columns?)", file=sys.stderr)
        for report in reports:
            for warning in report.warnings:
                print(f"  {report.path}: {warning}", file=sys.stderr)
        return 2
    if args.json:
        payload = {
            "cap": args.cap,
            "near_cap_fraction": args.near_cap_fraction,
            "gates": {
                "max_vel_p95": args.max_vel_p95,
                "max_jerk_p95": args.max_jerk_p95,
                "max_sign_changes_per_min": args.max_sign_changes_per_min,
            },
            "files": [asdict(r) for r in reports],
            "overall_unique_seeds": sorted(
                r.seed for r in reports if not r.duplicate_of and r.seed is not None
            ),
            "gate_failures": sum(
                len(r.gate_failures) for r in reports if not r.duplicate_of
            ),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports, args))
    return 1 if any(r.gate_failures for r in reports if not r.duplicate_of) else 0


if __name__ == "__main__":
    raise SystemExit(main())
