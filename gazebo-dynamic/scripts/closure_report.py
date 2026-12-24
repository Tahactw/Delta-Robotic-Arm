#!/usr/bin/env python3
"""Closure-error report for the Delta Gazebo dynamic simulation.

Reads ``results/control_log*.csv`` files (one per seed) and reports the
``closure_mm`` column: mean, p95, max, and threshold breaches.

The platform ball joints in this simulation are enforced as stiff
spring-damper penalty constraints, not hard joints, so a small closure
error is expected by design. This tool quantifies that error and its
limits instead of hiding it.

Exit codes:
    0  every sample is at or below the fail threshold
    1  at least one sample breaches the fail threshold
    2  no usable data (missing file, missing column, or empty column)

Usage:
    python3 scripts/closure_report.py [CSV ...]
    python3 scripts/closure_report.py --warn-mm 1 --fail-mm 3
    python3 scripts/closure_report.py --self-test

With no CSV arguments, the tool reads ``../results/control_log*.csv``
relative to this script (i.e. ``gazebo-dynamic/results/``).
"""

from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import math
import os
import re
import sys

COLUMN = "closure_mm"


def percentile(values: list[float], pct: float) -> float:
    """Percentile with linear interpolation between closest ranks."""
    if not values:
        raise ValueError("percentile of empty data")
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    rank = (pct / 100.0) * (len(ordered) - 1)
    low = math.floor(rank)
    high = math.ceil(rank)
    if low == high:
        return ordered[int(rank)]
    return ordered[low] + (ordered[high] - ordered[low]) * (rank - low)


def summarize(values: list[float], thresholds: list[float]) -> dict:
    return {
        "n": len(values),
        "mean": sum(values) / len(values),
        "p95": percentile(values, 95),
        "max": max(values),
        "breaches": {
            t: sum(1 for v in values if v > t) for t in thresholds
        },
    }


def seed_label(path: str) -> str:
    match = re.search(r"seed(\d+)", os.path.basename(path))
    return f"seed{match.group(1)}" if match else os.path.basename(path)


def read_closure(path: str) -> list[float]:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or COLUMN not in reader.fieldnames:
            raise ValueError(
                f"{path}: missing '{COLUMN}' column "
                f"(found: {reader.fieldnames})"
            )
        values = []
        for row in reader:
            raw = (row.get(COLUMN) or "").strip()
            if raw:
                values.append(float(raw))
    if not values:
        raise ValueError(f"{path}: '{COLUMN}' column is empty")
    return values


def file_digest(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def report(paths: list[str], warn_mm: float, fail_mm: float) -> int:
    thresholds = sorted({warn_mm, fail_mm})
    print("Delta closure-error report (penalty constraint, not a hard joint)")
    print(f"column={COLUMN}  thresholds_mm={thresholds}  fail_above={fail_mm}mm")
    header = (
        f"{'file':<28} {'seed':<10} {'n':>6} {'mean_mm':>9} "
        f"{'p95_mm':>9} {'max_mm':>9}"
    )
    for t in thresholds:
        header += f"  {'>' + format(t, 'g') + 'mm':>12}"
    print(header)

    digests: dict[str, str] = {}
    worst = 0.0
    for path in paths:
        values = read_closure(path)
        stats = summarize(values, thresholds)
        worst = max(worst, stats["max"])
        line = (
            f"{os.path.basename(path):<28} {seed_label(path):<10} "
            f"{stats['n']:>6} {stats['mean']:>9.4f} "
            f"{stats['p95']:>9.4f} {stats['max']:>9.4f}"
        )
        for t in thresholds:
            count = stats["breaches"][t]
            line += f"  {count:>6} ({100.0 * count / stats['n']:5.2f}%)"
        print(line)
        digests[path] = file_digest(path)

    seen: dict[str, str] = {}
    for path, digest in digests.items():
        if digest in seen:
            print(
                f"note: {os.path.basename(path)} is byte-identical to "
                f"{os.path.basename(seen[digest])} (same run, not a "
                "separate seed)"
            )
        else:
            seen[digest] = path

    if worst > fail_mm:
        print(f"RESULT: FAIL max closure {worst:.4f}mm > {fail_mm:g}mm")
        return 1
    print(f"RESULT: PASS max closure {worst:.4f}mm <= {fail_mm:g}mm")
    return 0


def self_test() -> int:
    values = [0.0, 0.5, 1.0, 2.0, 4.0]
    stats = summarize(values, [1.0, 3.0])
    assert stats["n"] == 5
    assert abs(stats["mean"] - 1.5) < 1e-12
    assert abs(stats["max"] - 4.0) < 1e-12
    assert abs(stats["p95"] - 3.6) < 1e-12, stats["p95"]
    assert stats["breaches"] == {1.0: 2, 3.0: 1}
    assert seed_label("results/control_log_seed42.csv") == "seed42"
    assert seed_label("results/control_log.csv") == "control_log.csv"
    print("self-test: PASS")
    return 0


def default_paths() -> list[str]:
    here = os.path.dirname(os.path.abspath(__file__))
    pattern = os.path.join(here, "..", "results", "control_log*.csv")
    return sorted(glob.glob(pattern))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="*", help="control_log CSV files")
    parser.add_argument("--warn-mm", type=float, default=1.0)
    parser.add_argument("--fail-mm", type=float, default=3.0)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args(argv)

    if args.self_test:
        return self_test()
    paths = args.csv or default_paths()
    if not paths:
        print("error: no control_log*.csv files found", file=sys.stderr)
        return 2
    try:
        return report(paths, args.warn_mm, args.fail_mm)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
