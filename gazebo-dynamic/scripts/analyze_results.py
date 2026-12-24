#!/usr/bin/env python3
"""Independently validate and summarize Delta ``run_result*.json`` files.

The tool checks the schema written by ``scripts/main.py`` without importing
or trusting that script:

* required top-level fields and their types/ranges;
* cube counts: ``counts`` by colour, ``sorted``, ``cubes``, event count,
  and final-pose count must agree;
* ``verified`` must equal the number of final poses with
  ``in_correct_box`` true, and is reported against the total cube count;
* every event and final pose must be complete, finite, uniquely indexed,
  and consistent with the cube colour cycle used by the run;
* the seed in the file must match a ``seed<N>`` filename when present.

Exit codes:
    0  every input is complete and consistent
    1  at least one input is unreadable, invalid, incomplete, or deficient
    2  no input files were found, or the command line is invalid

Examples:
    python3 gazebo-dynamic/scripts/analyze_results.py
    python3 gazebo-dynamic/scripts/analyze_results.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/analyze_results.py --json
    python3 gazebo-dynamic/scripts/analyze_results.py path/to/run_result_seed7.json
"""

from __future__ import annotations

import argparse
import glob as glob_module
import hashlib
import json
import math
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

REQUIRED_FIELDS = (
    "counts",
    "sorted",
    "cubes",
    "belt",
    "seed",
    "sim_time",
    "events",
    "final",
    "verified",
)
EXPECTED_COLORS = ("red", "green", "blue")
EVENT_FIELDS = ("cube", "color", "detect_x", "y", "vel", "t")
FINAL_FIELDS = ("pos", "in_correct_box")
SEED_RE = re.compile(r"seed[_-]?(\d+)", re.IGNORECASE)
FINAL_KEY_RE = re.compile(r"^cube_(\d+)_([a-z]+)$", re.IGNORECASE)


@dataclass
class FileReport:
    path: str
    seed: Optional[int] = None
    filename_seed: Optional[int] = None
    cubes: Optional[int] = None
    sorted: Optional[int] = None
    verified: Optional[int] = None
    verified_percent: Optional[float] = None
    counts: dict[str, int] = field(default_factory=dict)
    events: Optional[int] = None
    final_entries: Optional[int] = None
    final_in_correct_box: Optional[int] = None
    belt: Optional[float] = None
    sim_time: Optional[float] = None
    duplicate_of: Optional[str] = None
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def valid(self) -> bool:
        return not self.errors


def is_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def is_number(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def parse_filename_seed(path: Path) -> Optional[int]:
    match = SEED_RE.search(path.name)
    return int(match.group(1)) if match else None


def discover_inputs(inputs: Sequence[str]) -> list[Path]:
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
                for match in sorted(path.glob("run_result*.json")):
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
                    add(path)
        return found

    script_dir = Path(__file__).resolve().parent
    candidates = [
        script_dir.parent / "results",
        Path.cwd() / "results",
        Path.cwd() / "gazebo-dynamic" / "results",
    ]
    for directory in candidates:
        if directory.is_dir():
            matches = sorted(directory.glob("run_result*.json"))
            if matches:
                for match in matches:
                    add(match)
                break
    return found


def expected_color(cube_index: int) -> str:
    return EXPECTED_COLORS[cube_index % len(EXPECTED_COLORS)]


def analyze_file(path: Path) -> FileReport:
    report = FileReport(path=str(path), filename_seed=parse_filename_seed(path))
    error = report.errors.append
    warn = report.warnings.append

    if not path.is_file():
        error("file not found")
        return report

    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        error(f"could not read file: {exc}")
        return report
    except json.JSONDecodeError as exc:
        error(f"invalid JSON: {exc.msg} at line {exc.lineno} column {exc.colno}")
        return report

    if not isinstance(data, dict):
        error(f"top level must be a JSON object, got {type(data).__name__}")
        return report

    for name in REQUIRED_FIELDS:
        if name not in data:
            error(f"missing required field: {name}")
    for name in sorted(set(data) - set(REQUIRED_FIELDS)):
        warn(f"unexpected top-level field: {name}")

    # Scalar fields.
    for name in ("sorted", "cubes", "verified", "seed"):
        value = data.get(name)
        if name in data and not is_int(value):
            error(f"{name} must be an integer, got {value!r}")
    for name in ("sorted", "cubes", "verified"):
        value = data.get(name)
        if is_int(value) and value < 0:
            error(f"{name} must not be negative, got {value}")
    if is_int(data.get("cubes")) and data["cubes"] == 0:
        error("cubes must be greater than zero")

    report.seed = data["seed"] if is_int(data.get("seed")) else None
    report.cubes = data["cubes"] if is_int(data.get("cubes")) else None
    report.sorted = data["sorted"] if is_int(data.get("sorted")) else None
    report.verified = data["verified"] if is_int(data.get("verified")) else None

    for name in ("belt", "sim_time"):
        value = data.get(name)
        if name in data:
            if not is_number(value):
                error(f"{name} must be a finite number, got {value!r}")
            elif float(value) < 0:
                error(f"{name} must not be negative, got {value}")
            else:
                setattr(report, name, float(value))

    if (
        report.filename_seed is not None
        and report.seed is not None
        and report.filename_seed != report.seed
    ):
        error(
            f"seed mismatch: filename says {report.filename_seed}, "
            f"file contents say {report.seed}"
        )

    if report.cubes is not None:
        if report.sorted is not None and report.sorted > report.cubes:
            error(f"sorted ({report.sorted}) exceeds cubes ({report.cubes})")
        if report.verified is not None and report.verified > report.cubes:
            error(f"verified ({report.verified}) exceeds cubes ({report.cubes})")
        if report.cubes > 0 and report.verified is not None:
            report.verified_percent = 100.0 * report.verified / report.cubes

    # Colour counts.
    counts = data.get("counts")
    if "counts" in data:
        if not isinstance(counts, dict):
            error(f"counts must be an object, got {type(counts).__name__}")
        else:
            for color in EXPECTED_COLORS:
                if color not in counts:
                    error(f"counts is missing colour: {color}")
            for color, value in counts.items():
                if not is_int(value) or value < 0:
                    error(f"counts.{color} must be a non-negative integer, got {value!r}")
                else:
                    report.counts[str(color)] = value
                if color not in EXPECTED_COLORS:
                    warn(f"unexpected colour in counts: {color}")
            if report.sorted is not None and len(report.counts) == len(counts):
                total_counted = sum(report.counts.values())
                if total_counted != report.sorted:
                    error(
                        f"counts sum ({total_counted}) does not equal "
                        f"sorted ({report.sorted})"
                    )

    # Events.
    events = data.get("events")
    event_colors: dict[str, int] = {}
    if "events" in data:
        if not isinstance(events, list):
            error(f"events must be a list, got {type(events).__name__}")
        else:
            report.events = len(events)
            seen_cubes: set[int] = set()
            for index, event in enumerate(events):
                label = f"events[{index}]"
                if not isinstance(event, dict):
                    error(f"{label} must be an object, got {type(event).__name__}")
                    continue
                for name in EVENT_FIELDS:
                    if name not in event:
                        error(f"{label} is missing field: {name}")
                cube = event.get("cube")
                if "cube" in event:
                    if not is_int(cube) or cube < 0:
                        error(f"{label}.cube must be a non-negative integer, got {cube!r}")
                    else:
                        if cube in seen_cubes:
                            error(f"duplicate event for cube {cube}")
                        seen_cubes.add(cube)
                        if report.cubes is not None and cube >= report.cubes:
                            error(
                                f"{label}.cube ({cube}) is outside the cube "
                                f"range 0..{report.cubes - 1}"
                            )
                color = event.get("color")
                if "color" in event:
                    if not isinstance(color, str) or color not in EXPECTED_COLORS:
                        error(f"{label}.color must be one of {EXPECTED_COLORS}, got {color!r}")
                    else:
                        event_colors[color] = event_colors.get(color, 0) + 1
                        if is_int(cube) and cube >= 0 and color != expected_color(cube):
                            error(
                                f"{label} colour {color!r} does not match cube "
                                f"{cube} expected colour {expected_color(cube)!r}"
                            )
                for name in ("detect_x", "y", "vel", "t"):
                    if name in event and not is_number(event[name]):
                        error(f"{label}.{name} must be a finite number, got {event[name]!r}")
                if is_number(event.get("vel")) and float(event["vel"]) < 0:
                    error(f"{label}.vel must not be negative, got {event['vel']}")
                if is_number(event.get("t")) and float(event["t"]) < 0:
                    error(f"{label}.t must not be negative, got {event['t']}")
            if report.sorted is not None and report.events != report.sorted:
                error(
                    f"event count ({report.events}) does not equal "
                    f"sorted ({report.sorted})"
                )
            # Colour totals in events should match the sorted colour counts.
            if report.counts and event_colors:
                for color in EXPECTED_COLORS:
                    if event_colors.get(color, 0) != report.counts.get(color, 0):
                        error(
                            f"events for {color} ({event_colors.get(color, 0)}) "
                            f"do not equal counts.{color} "
                            f"({report.counts.get(color, 0)})"
                        )

    # Final poses.
    final = data.get("final")
    if "final" in data:
        if not isinstance(final, dict):
            error(f"final must be an object, got {type(final).__name__}")
        else:
            report.final_entries = len(final)
            correct = 0
            seen_final: set[int] = set()
            for key, entry in final.items():
                label = f"final.{key}"
                match = FINAL_KEY_RE.match(str(key))
                cube_index: Optional[int] = None
                if not match:
                    error(f"{label} key must look like cube_<index>_<colour>")
                else:
                    cube_index = int(match.group(1))
                    key_color = match.group(2).lower()
                    if cube_index in seen_final:
                        error(f"duplicate final entry for cube {cube_index}")
                    seen_final.add(cube_index)
                    if report.cubes is not None and cube_index >= report.cubes:
                        error(
                            f"{label} index ({cube_index}) is outside the cube "
                            f"range 0..{report.cubes - 1}"
                        )
                    if key_color != expected_color(cube_index):
                        error(
                            f"{label} colour {key_color!r} does not match cube "
                            f"{cube_index} expected colour "
                            f"{expected_color(cube_index)!r}"
                        )
                if not isinstance(entry, dict):
                    error(f"{label} must be an object, got {type(entry).__name__}")
                    continue
                for name in FINAL_FIELDS:
                    if name not in entry:
                        error(f"{label} is missing field: {name}")
                pos = entry.get("pos")
                if "pos" in entry:
                    if (
                        not isinstance(pos, list)
                        or len(pos) != 3
                        or not all(is_number(v) for v in pos)
                    ):
                        error(f"{label}.pos must be three finite numbers, got {pos!r}")
                in_box = entry.get("in_correct_box")
                if "in_correct_box" in entry:
                    if not isinstance(in_box, bool):
                        error(f"{label}.in_correct_box must be a boolean, got {in_box!r}")
                    elif in_box:
                        correct += 1
            report.final_in_correct_box = correct
            if report.cubes is not None and report.final_entries != report.cubes:
                error(
                    f"final entry count ({report.final_entries}) does not equal "
                    f"cubes ({report.cubes})"
                )
            if report.verified is not None and correct != report.verified:
                error(
                    f"verified ({report.verified}) does not equal final "
                    f"in_correct_box count ({correct})"
                )

    # Completeness of the run itself is a deficiency, not just a statistic.
    if (
        report.cubes is not None
        and report.sorted is not None
        and report.sorted < report.cubes
    ):
        error(f"incomplete run: sorted {report.sorted} of {report.cubes} cubes")
    if (
        report.cubes is not None
        and report.verified is not None
        and report.verified < report.cubes
    ):
        error(f"incomplete verification: verified {report.verified} of {report.cubes} cubes")

    return report


def mark_duplicates(reports: list[FileReport]) -> None:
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

    # The same seed with different contents is a real inconsistency.
    by_seed: dict[int, list[FileReport]] = {}
    for report in reports:
        if report.seed is not None and report.duplicate_of is None:
            by_seed.setdefault(report.seed, []).append(report)
    for seed, group in by_seed.items():
        if len(group) > 1:
            names = ", ".join(Path(r.path).name for r in group)
            for report in group:
                report.errors.append(f"duplicate seed {seed} with different contents: {names}")


def aggregate(reports: Sequence[FileReport]) -> dict[str, object]:
    unique = [r for r in reports if r.duplicate_of is None]
    cubes = sum(r.cubes or 0 for r in unique)
    verified = sum(r.verified or 0 for r in unique)
    return {
        "files": len(reports),
        "unique_files": len(unique),
        "valid_files": sum(1 for r in reports if r.valid),
        "invalid_files": sum(1 for r in reports if not r.valid),
        "seeds": sorted({r.seed for r in unique if r.seed is not None}),
        "cubes": cubes,
        "sorted": sum(r.sorted or 0 for r in unique),
        "verified": verified,
        "verified_percent": (100.0 * verified / cubes) if cubes else None,
    }


def fmt(value: object) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def render_text(reports: Sequence[FileReport]) -> str:
    headers = [
        "seed", "file", "cubes", "sorted", "verified", "verified%",
        "counts(r/g/b)", "events", "final", "sim_time", "belt", "status",
    ]
    rows: list[list[str]] = []
    for r in reports:
        counts = "/".join(fmt(r.counts.get(c)) for c in EXPECTED_COLORS)
        status = "OK" if r.valid else "DEFICIENT"
        if r.duplicate_of:
            status += " (duplicate)"
        rows.append([
            fmt(r.seed), Path(r.path).name, fmt(r.cubes), fmt(r.sorted),
            fmt(r.verified), fmt(r.verified_percent), counts, fmt(r.events),
            fmt(r.final_entries), fmt(r.sim_time), fmt(r.belt), status,
        ])

    widths = [
        max(len(headers[i]), *(len(row[i]) for row in rows)) if rows else len(headers[i])
        for i in range(len(headers))
    ]

    def line(cells: Sequence[str]) -> str:
        return "  ".join(cell.ljust(widths[i]) for i, cell in enumerate(cells)).rstrip()

    lines = [line(headers), line(["-" * w for w in widths])]
    lines.extend(line(row) for row in rows)

    for report in reports:
        if report.duplicate_of:
            lines.append(
                f"{Path(report.path).name}: duplicate of "
                f"{Path(report.duplicate_of).name} (same contents; excluded from overall)"
            )
        for message in report.errors:
            lines.append(f"{Path(report.path).name}: ERROR: {message}")
        for message in report.warnings:
            lines.append(f"{Path(report.path).name}: warning: {message}")

    summary = aggregate(reports)
    lines.append("")
    lines.append(
        "Overall (unique files only): "
        f"{summary['valid_files']}/{summary['files']} files valid, "
        f"seeds {summary['seeds']}, sorted {summary['sorted']}/{summary['cubes']}, "
        f"verified {summary['verified']}/{summary['cubes']} "
        f"({fmt(summary['verified_percent'])}%)"
    )
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Validate and summarize Delta run_result*.json files."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="JSON files, directories containing run_result*.json, or globs. "
        "Defaults to ../results relative to this script.",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of a table.")
    parser.add_argument(
        "--strict-warnings",
        action="store_true",
        help="Treat warnings (such as unexpected fields) as deficiencies.",
    )
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    paths = discover_inputs(args.inputs)
    if not paths:
        print(
            "error: no run_result*.json files found; pass a file, directory, or glob",
            file=sys.stderr,
        )
        return 2

    reports = [analyze_file(path) for path in paths]
    mark_duplicates(reports)

    if args.json:
        payload = {
            "files": [
                {**asdict(report), "valid": report.valid} for report in reports
            ],
            "overall_unique_files": aggregate(reports),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports))

    deficient = any(not report.valid for report in reports)
    if args.strict_warnings and any(report.warnings for report in reports):
        deficient = True
    return 1 if deficient else 0


if __name__ == "__main__":
    raise SystemExit(main())
