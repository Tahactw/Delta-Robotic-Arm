#!/usr/bin/env python3
"""Audit suction engagement/error in Delta control logs, per seed.

Reads ``control_log*.csv`` files and audits the ``suction`` and
``serr`` columns written by ``plugin/DeltaControl.cc``:

* ``suction`` is 1 while a target cube is selected (commanded), 0
  otherwise. It is *not* the plugin's internal engaged latch.
* ``serr`` is the distance in metres from the cube centre to the cup
  target point, or -1 (sentinel) when no cube is selected/found.
* The plugin latches engagement the first time ``serr < 0.028`` m
  (28 mm) during a commanded episode and keeps applying force until
  the suction command changes, even if ``serr`` later exceeds 28 mm.

Honest model limits (``gazebo-dynamic/README.md`` "Honest limits" and
``plugin/DeltaControl.cc``): suction is a capped spring-damper wrench,
not airflow simulation. Force is gravity compensation for the 50 g
cube plus ``180 * err - 10 * vel``, capped at 8 N magnitude; it
engages only if the cube is within 28 mm of the cup target. (One stale
plugin comment says "capped at 18 N"; the code caps at 8.0 N, matching
the README.)

Cap proximity: the log has no force column, so actual force/cap
saturation cannot be measured from these CSVs and is reported as such.
As a clearly-labelled proxy only, this tool reports the spring term
magnitude ``k * serr`` (k = 180 N/m) against the 8 N cap; that ignores
the damping term and the gravity-compensation vector, so it is not the
applied force and cannot prove the cap was or was not reached.

Per seed/file and overall (unique logs only) it reports commanded
episodes, time-to-engage, engagement success, ``serr`` statistics
while commanded (mean/median/p95/RMS/max, fraction below the 28 mm
engage threshold), above-threshold samples after engagement, the
spring-proxy cap proximity, and data anomalies (invalid suction
values, ``serr >= 0`` while suction is off, suction on with the -1
sentinel, episodes that never engage). Byte-identical duplicate logs
are excluded from the overall aggregate, keeping the seeded filename
as canonical (``control_log.csv`` identical to
``control_log_seed7.csv`` counts as seed 7).

Exit codes: 0 = audit complete, no anomalies; 1 = audit complete,
anomalies found (listed as warnings); 2 = no inputs, missing
suction/serr columns or no valid suction samples, or bad arguments.

Examples:
    python3 gazebo-dynamic/scripts/suction_audit.py
    python3 gazebo-dynamic/scripts/suction_audit.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/suction_audit.py --json
    python3 gazebo-dynamic/scripts/suction_audit.py path/to/control_log_seed7.csv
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

DEFAULT_ENGAGE_M = 0.028  # plugin: engaged_ latches when serr < 0.028
DEFAULT_CAP_N = 8.0  # plugin: if (F.Length() > 8.0) F = F.Normalized() * 8.0
DEFAULT_SPRING_K = 180.0  # N/m, plugin spring term 180.0 * err
SEED_RE = re.compile(r"seed[_-]?(\d+)", re.IGNORECASE)
TIME_COLUMNS = ("t", "time", "timestamp")
SUCTION_COLUMNS = ("suction",)
SERR_COLUMNS = ("serr", "suction_err", "suction_error")


@dataclass
class Episode:
    index: int
    start_time_s: Optional[float] = None
    end_time_s: Optional[float] = None
    samples: int = 0
    duration_s: Optional[float] = None
    serr_first_m: Optional[float] = None
    serr_min_m: Optional[float] = None
    serr_mean_m: Optional[float] = None
    serr_max_m: Optional[float] = None
    serr_last_m: Optional[float] = None
    engaged: bool = False
    engage_time_s: Optional[float] = None
    time_to_engage_s: Optional[float] = None
    below_engage_samples: int = 0
    below_engage_percent: Optional[float] = None
    above_engage_after_engagement_samples: int = 0
    spring_proxy_peak_n: Optional[float] = None


@dataclass
class SerrStats:
    samples: int = 0
    mean_m: Optional[float] = None
    median_m: Optional[float] = None
    p95_m: Optional[float] = None
    rms_m: Optional[float] = None
    min_m: Optional[float] = None
    max_m: Optional[float] = None
    below_engage_samples: int = 0
    below_engage_percent: Optional[float] = None
    spring_proxy_peak_n: Optional[float] = None
    spring_proxy_peak_percent_of_cap: Optional[float] = None
    spring_proxy_near_cap_samples: int = 0  # proxy >= 90% of cap
    spring_proxy_at_or_above_cap_samples: int = 0


@dataclass
class FileReport:
    path: str
    seed: Optional[int]
    rows: int = 0
    duration_s: Optional[float] = None
    suction_column: Optional[str] = None
    serr_column: Optional[str] = None
    commanded_samples: int = 0
    commanded_percent: Optional[float] = None
    episodes: list[Episode] = field(default_factory=list)
    episodes_engaged: int = 0
    serr_commanded: SerrStats = field(default_factory=SerrStats)
    sentinel_samples: int = 0
    invalid_cells: int = 0
    anomalies: int = 0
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


def percentile_nearest_rank(values: Sequence[float], fraction: float) -> float:
    ordered = sorted(values)
    rank = max(1, math.ceil(fraction * len(ordered)))
    return ordered[rank - 1]


def serr_stats(
    values: Sequence[float], engage_m: float, cap_n: float, spring_k: float
) -> SerrStats:
    stats = SerrStats(samples=len(values))
    if not values:
        return stats
    stats.mean_m = sum(values) / len(values)
    stats.median_m = percentile_nearest_rank(values, 0.50)
    stats.p95_m = percentile_nearest_rank(values, 0.95)
    stats.rms_m = math.sqrt(sum(v * v for v in values) / len(values))
    stats.min_m = min(values)
    stats.max_m = max(values)
    stats.below_engage_samples = sum(1 for v in values if v < engage_m)
    stats.below_engage_percent = 100.0 * stats.below_engage_samples / len(values)
    proxy = [spring_k * v for v in values]
    stats.spring_proxy_peak_n = max(proxy)
    stats.spring_proxy_peak_percent_of_cap = (
        100.0 * stats.spring_proxy_peak_n / cap_n
    )
    stats.spring_proxy_near_cap_samples = sum(
        1 for p in proxy if p >= 0.90 * cap_n
    )
    stats.spring_proxy_at_or_above_cap_samples = sum(
        1 for p in proxy if p >= cap_n
    )
    return stats


def build_episode(
    index: int,
    samples: Sequence[tuple[Optional[float], Optional[float]]],
    engage_m: float,
    spring_k: float,
) -> Episode:
    """One commanded episode from (time, serr) pairs in file order."""
    episode = Episode(index=index, samples=len(samples))
    times = [t for t, _s in samples if t is not None]
    if times:
        episode.start_time_s = samples[0][0]
        episode.end_time_s = samples[-1][0]
        if episode.start_time_s is not None and episode.end_time_s is not None:
            episode.duration_s = episode.end_time_s - episode.start_time_s
    valid = [(t, s) for t, s in samples if s is not None and s >= 0]
    if valid:
        values = [s for _t, s in valid]  # type: ignore[misc]
        episode.serr_first_m = values[0]
        episode.serr_min_m = min(values)
        episode.serr_mean_m = sum(values) / len(values)
        episode.serr_max_m = max(values)
        episode.serr_last_m = values[-1]
        episode.spring_proxy_peak_n = spring_k * episode.serr_max_m
    episode.below_engage_samples = sum(
        1 for _t, s in valid if s is not None and s < engage_m
    )
    if valid:
        episode.below_engage_percent = (
            100.0 * episode.below_engage_samples / len(valid)
        )
    engaged = False
    for time_value, serr in samples:
        if serr is None or serr < 0:
            continue
        if not engaged and serr < engage_m:
            engaged = True
            episode.engaged = True
            episode.engage_time_s = time_value
            if time_value is not None and episode.start_time_s is not None:
                episode.time_to_engage_s = time_value - episode.start_time_s
        elif engaged and serr >= engage_m:
            # Latched: plugin keeps applying force above the threshold.
            episode.above_engage_after_engagement_samples += 1
    return episode


def analyze_file(
    path: Path, engage_m: float, cap_n: float, spring_k: float
) -> FileReport:
    report = FileReport(path=str(path), seed=parse_seed(path))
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
    report.suction_column = next(
        (c for c in SUCTION_COLUMNS if c in columns), None
    )
    report.serr_column = next((c for c in SERR_COLUMNS if c in columns), None)
    if report.suction_column is None:
        report.warnings.append("missing suction column (suction)")
    if report.serr_column is None:
        report.warnings.append("missing suction error column (serr)")
    if report.suction_column is None or report.serr_column is None:
        return report

    samples: list[tuple[Optional[float], Optional[float], Optional[float]]] = []
    invalid_suction = 0
    serr_while_off = 0
    sentinel_while_on = 0
    for row in rows:
        time_value = None
        if time_column is not None:
            raw_time = row.get(time_column)
            time_value = parse_float(raw_time)
            if time_value is None and raw_time is not None and str(raw_time).strip():
                report.invalid_cells += 1
        raw_suction = row.get(report.suction_column)
        suction = parse_float(raw_suction)
        if suction is None:
            if raw_suction is not None and str(raw_suction).strip():
                report.invalid_cells += 1
            invalid_suction += 1
        elif suction not in (0.0, 1.0):
            invalid_suction += 1
        raw_serr = row.get(report.serr_column)
        serr = parse_float(raw_serr)
        if serr is None and raw_serr is not None and str(raw_serr).strip():
            report.invalid_cells += 1
        if serr is not None and serr < 0:
            report.sentinel_samples += 1
            if suction == 1.0:
                sentinel_while_on += 1
        if suction == 0.0 and serr is not None and serr >= 0:
            serr_while_off += 1
        samples.append((time_value, suction, serr))

    valid_times = [t for t, _s, _e in samples if t is not None]
    if valid_times:
        report.duration_s = max(valid_times) - min(valid_times)
    report.commanded_samples = sum(1 for _t, s, _e in samples if s == 1.0)
    if report.rows:
        report.commanded_percent = 100.0 * report.commanded_samples / report.rows

    current: list[tuple[Optional[float], Optional[float]]] = []
    for time_value, suction, serr in samples:
        if suction == 1.0:
            current.append((time_value, serr))
        elif current:
            report.episodes.append(
                build_episode(
                    len(report.episodes) + 1, current, engage_m, spring_k
                )
            )
            current = []
    if current:
        report.episodes.append(
            build_episode(len(report.episodes) + 1, current, engage_m, spring_k)
        )
    report.episodes_engaged = sum(1 for e in report.episodes if e.engaged)

    commanded_serr = [
        serr
        for _t, suction, serr in samples
        if suction == 1.0 and serr is not None and serr >= 0
    ]
    report.serr_commanded = serr_stats(
        commanded_serr, engage_m, cap_n, spring_k
    )

    def anomaly(count: int, message: str) -> None:
        if count:
            report.anomalies += count
            report.warnings.append(message)

    anomaly(
        invalid_suction,
        f"{invalid_suction} invalid suction value(s) (expected 0/1)",
    )
    anomaly(
        serr_while_off,
        f"{serr_while_off} sample(s) with serr >= 0 while suction is off "
        "(plugin writes the -1 sentinel then)",
    )
    anomaly(
        sentinel_while_on,
        f"{sentinel_while_on} commanded sample(s) with serr sentinel -1 "
        "(target cube not found?)",
    )
    never_engaged = [e.index for e in report.episodes if not e.engaged]
    anomaly(
        len(never_engaged),
        f"episode(s) {never_engaged} never reached serr < "
        f"{engage_m * 1000:g} mm (never engaged)",
    )
    return report


def mark_duplicates(reports: list[FileReport]) -> None:
    """Flag byte-identical logs; seeded filename is canonical."""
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


def aggregate(
    reports: Sequence[FileReport], engage_m: float, cap_n: float, spring_k: float
) -> dict[str, object]:
    """Overall over unique files. Serr percentiles need raw values, so
    mean/RMS/below-engage are sample-weighted from per-file stats and
    median/p95 are reported per file only."""
    unique = [r for r in reports if r.duplicate_of is None and r.rows > 0]
    episodes = [e for r in unique for e in r.episodes]
    serr_samples = sum(r.serr_commanded.samples for r in unique)
    engage_times = [
        e.time_to_engage_s for e in episodes if e.time_to_engage_s is not None
    ]
    return {
        "files": len(reports),
        "unique_files": len(unique),
        "seeds": sorted({r.seed for r in unique if r.seed is not None}),
        "rows": sum(r.rows for r in unique),
        "commanded_samples": sum(r.commanded_samples for r in unique),
        "episodes": len(episodes),
        "episodes_engaged": sum(1 for e in episodes if e.engaged),
        "time_to_engage_s": {
            "count": len(engage_times),
            "mean": (
                sum(engage_times) / len(engage_times) if engage_times else None
            ),
            "max": max(engage_times) if engage_times else None,
        },
        "serr_commanded_samples": serr_samples,
        "serr_mean_m": (
            sum(
                (r.serr_commanded.mean_m or 0.0) * r.serr_commanded.samples
                for r in unique
            )
            / serr_samples
            if serr_samples
            else None
        ),
        "serr_rms_m": (
            math.sqrt(
                sum(
                    (r.serr_commanded.rms_m or 0.0) ** 2
                    * r.serr_commanded.samples
                    for r in unique
                )
                / serr_samples
            )
            if serr_samples
            else None
        ),
        "serr_max_m": max(
            (
                r.serr_commanded.max_m
                for r in unique
                if r.serr_commanded.max_m is not None
            ),
            default=None,
        ),
        "below_engage_samples": sum(
            r.serr_commanded.below_engage_samples for r in unique
        ),
        "below_engage_percent": (
            100.0
            * sum(r.serr_commanded.below_engage_samples for r in unique)
            / serr_samples
            if serr_samples
            else None
        ),
        "above_engage_after_engagement_samples": sum(
            e.above_engage_after_engagement_samples for e in episodes
        ),
        "spring_proxy_peak_n": max(
            (
                r.serr_commanded.spring_proxy_peak_n
                for r in unique
                if r.serr_commanded.spring_proxy_peak_n is not None
            ),
            default=None,
        ),
        "spring_proxy_near_cap_samples": sum(
            r.serr_commanded.spring_proxy_near_cap_samples for r in unique
        ),
        "spring_proxy_at_or_above_cap_samples": sum(
            r.serr_commanded.spring_proxy_at_or_above_cap_samples
            for r in unique
        ),
        "anomalies": sum(r.anomalies for r in unique),
        "engage_threshold_m": engage_m,
        "cap_n": cap_n,
        "spring_k_n_per_m": spring_k,
        "force_logged": False,
    }


def fmt(value: Optional[float], digits: int = 4) -> str:
    return "n/a" if value is None else f"{value:.{digits}g}"


def mm(value: Optional[float]) -> str:
    return "n/a" if value is None else f"{value * 1000:.4g}"


def render_text(
    reports: Sequence[FileReport], engage_m: float, cap_n: float, spring_k: float
) -> str:
    lines = [
        "Suction audit (capped spring-damper wrench, not airflow; "
        f"engage serr < {engage_m * 1000:g} mm, force cap {cap_n:g} N, "
        f"spring k {spring_k:g} N/m)",
        "Force is not logged: cap proximity below is the spring-term "
        "proxy k*serr only (ignores damping + gravity comp), not "
        "measured force.",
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
            f"commanded: {report.commanded_samples} samples "
            f"({fmt(report.commanded_percent)}%), "
            f"episodes: {len(report.episodes)} "
            f"({report.episodes_engaged} engaged), "
            f"sentinel serr=-1: {report.sentinel_samples}"
        )
        stats = report.serr_commanded
        if stats.samples:
            lines.append(
                f"  serr while commanded (mm): mean {mm(stats.mean_m)}, "
                f"median {mm(stats.median_m)}, p95 {mm(stats.p95_m)}, "
                f"rms {mm(stats.rms_m)}, min {mm(stats.min_m)}, "
                f"max {mm(stats.max_m)}, n={stats.samples}; "
                f"below {engage_m * 1000:g} mm: "
                f"{stats.below_engage_samples}/{stats.samples} "
                f"({fmt(stats.below_engage_percent)}%)"
            )
            lines.append(
                f"  spring proxy k*serr peak: "
                f"{fmt(stats.spring_proxy_peak_n)} N "
                f"({fmt(stats.spring_proxy_peak_percent_of_cap)}% of "
                f"{cap_n:g} N cap), proxy >=90% cap: "
                f"{stats.spring_proxy_near_cap_samples}, "
                f"proxy >= cap: {stats.spring_proxy_at_or_above_cap_samples} "
                "(proxy only, force not logged)"
            )
        else:
            lines.append("  serr while commanded: n/a")
        for episode in report.episodes:
            lines.append(
                f"    episode {episode.index}: "
                f"t={fmt(episode.start_time_s)}..{fmt(episode.end_time_s)}s "
                f"({episode.samples} samples), "
                f"serr first/min/mean/max/last mm: {mm(episode.serr_first_m)}/"
                f"{mm(episode.serr_min_m)}/{mm(episode.serr_mean_m)}/"
                f"{mm(episode.serr_max_m)}/{mm(episode.serr_last_m)}, "
                f"engaged: {'yes' if episode.engaged else 'NO'}"
                f"{'' if episode.time_to_engage_s is None else f' after {fmt(episode.time_to_engage_s)}s'}, "
                f"below-threshold {episode.below_engage_samples} "
                f"({fmt(episode.below_engage_percent)}%), "
                f"above-threshold after engagement: "
                f"{episode.above_engage_after_engagement_samples}"
            )
        if report.invalid_cells:
            lines.append(f"  invalid numeric cells ignored: {report.invalid_cells}")
        for warning in report.warnings:
            lines.append(f"  warning: {warning}")
        lines.append("")

    summary = aggregate(reports, engage_m, cap_n, spring_k)
    lines.append("Overall (unique files only):")
    lines.append(
        f"  files: {summary['unique_files']}/{summary['files']} unique, "
        f"seeds: {summary['seeds']}, rows: {summary['rows']}, "
        f"commanded samples: {summary['commanded_samples']}, "
        f"episodes: {summary['episodes']} "
        f"({summary['episodes_engaged']} engaged), "
        f"time-to-engage mean/max: "
        f"{fmt(summary['time_to_engage_s']['mean'])}s/"  # type: ignore[index]
        f"{fmt(summary['time_to_engage_s']['max'])}s"  # type: ignore[index]
    )
    lines.append(
        f"  serr while commanded: mean {mm(summary['serr_mean_m'])} mm, "  # type: ignore[arg-type]
        f"rms {mm(summary['serr_rms_m'])} mm, "  # type: ignore[arg-type]
        f"max {mm(summary['serr_max_m'])} mm, "  # type: ignore[arg-type]
        f"below {engage_m * 1000:g} mm: {summary['below_engage_samples']}/"
        f"{summary['serr_commanded_samples']} "
        f"({fmt(summary['below_engage_percent'])}%), "  # type: ignore[arg-type]
        f"above-threshold after engagement: "
        f"{summary['above_engage_after_engagement_samples']}"
    )
    lines.append(
        f"  spring proxy peak: {fmt(summary['spring_proxy_peak_n'])} N "  # type: ignore[arg-type]
        f"vs {cap_n:g} N cap (proxy only, force not logged), "
        f"proxy >=90% cap: {summary['spring_proxy_near_cap_samples']}, "
        f"proxy >= cap: {summary['spring_proxy_at_or_above_cap_samples']}, "
        f"anomalies: {summary['anomalies']}"
    )
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Audit suction engagement and serr error from Delta "
        "control_log*.csv files, per seed and overall. Exit 0 clean, "
        "1 anomalies found, 2 no usable input."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="CSV files, directories containing control_log*.csv, or globs. "
        "Defaults to ../results relative to this script.",
    )
    parser.add_argument(
        "--engage-mm",
        type=float,
        default=DEFAULT_ENGAGE_M * 1000.0,
        help="Engagement threshold in mm (default: %(default)s, plugin 28 mm).",
    )
    parser.add_argument(
        "--cap-n",
        type=float,
        default=DEFAULT_CAP_N,
        help="Suction force cap in N for the spring proxy "
        "(default: %(default)s, plugin/README 8 N).",
    )
    parser.add_argument(
        "--spring-k",
        type=float,
        default=DEFAULT_SPRING_K,
        help="Spring stiffness N/m for the proxy (default: %(default)s).",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    engage_m = args.engage_mm / 1000.0
    for name, value in (
        ("--engage-mm", args.engage_mm),
        ("--cap-n", args.cap_n),
        ("--spring-k", args.spring_k),
    ):
        if not math.isfinite(value) or value <= 0:
            print(f"error: {name} must be a positive finite number", file=sys.stderr)
            return 2

    paths = discover_inputs(args.inputs)
    if not paths:
        print(
            "error: no control_log*.csv files found; pass a file, directory, or glob",
            file=sys.stderr,
        )
        return 2

    reports = [
        analyze_file(path, engage_m, args.cap_n, args.spring_k) for path in paths
    ]
    mark_duplicates(reports)

    if args.json:
        payload = {
            "model": (
                "capped spring-damper wrench, not airflow simulation; "
                "force not logged, spring proxy k*serr only"
            ),
            "engage_threshold_m": engage_m,
            "cap_n": args.cap_n,
            "spring_k_n_per_m": args.spring_k,
            "files": [asdict(report) for report in reports],
            "overall_unique_files": aggregate(
                reports, engage_m, args.cap_n, args.spring_k
            ),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports, engage_m, args.cap_n, args.spring_k))

    usable = [
        r
        for r in reports
        if r.suction_column is not None
        and r.serr_column is not None
        and r.rows > 0
    ]
    if not usable:
        print(
            "error: no input with suction/serr columns and data rows",
            file=sys.stderr,
        )
        return 2
    if sum(r.anomalies for r in reports if r.duplicate_of is None):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
