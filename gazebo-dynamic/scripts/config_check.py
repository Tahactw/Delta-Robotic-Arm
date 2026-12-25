#!/usr/bin/env python3
"""Cross-check Delta Robot run configuration for documentation/world drift.

Text parsing only: this tool never imports project code and never runs Gazebo.
It compares the canonical defaults and limits stated in ``run.sh``, the
gazebo-dynamic README/RUNBOOK, and the generated world SDF:

* belt speed (run.sh default vs README/RUNBOOK, and inside the SDF
  TrackController velocity bounds),
* torque cap (README hard limit vs every SDF joint ``<effort>``),
* suction force cap (README vs SDF ``<suction_cap>`` when present),
* seeds (run.sh default vs the validated seed set in README/RUNBOOK).

Exit codes: 0 = consistent (warnings allowed unless ``--strict``),
1 = mismatch found, 2 = a required file is missing/unreadable or a
canonical value could not be parsed.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

TOL = 1e-9


@dataclass
class Report:
    checks: list[dict[str, str]] = field(default_factory=list)

    def add(self, status: str, name: str, detail: str) -> None:
        self.checks.append({"status": status, "check": name, "detail": detail})

    @property
    def failures(self) -> int:
        return sum(1 for c in self.checks if c["status"] == "FAIL")

    @property
    def warnings(self) -> int:
        return sum(1 for c in self.checks if c["status"] == "WARN")


class ParseError(Exception):
    """A required canonical value could not be parsed (exit 2)."""


def read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8")
    except OSError as exc:
        raise ParseError(f"cannot read {path}: {exc}") from exc


def search_one(pattern: str, text: str, what: str, flags: int = 0) -> re.Match[str]:
    match = re.search(pattern, text, flags)
    if match is None:
        raise ParseError(f"could not parse {what}")
    return match


def parse_run_sh(text: str) -> tuple[int, float]:
    seed = int(search_one(r"SEED=\$\{SEED:-(\d+)\}", text, "run.sh SEED default").group(1))
    belt = float(search_one(r"BELT=\$\{BELT:-([0-9.]+)\}", text, "run.sh BELT default").group(1))
    return seed, belt


def parse_readme(text: str) -> dict[str, object]:
    # Canonical belt speed is the run example ("seed 7, 6 cubes, belt
    # 100 mm/s"); the README also mentions the old 50 mm/s belt in a
    # before/after comparison table, which must not be read as current.
    belt_mm = float(
        search_one(
            r"seed\s+\d+,\s*\d+\s*cubes,\s*belt\s+([0-9.]+)\s*mm/s",
            text,
            "README belt speed",
            re.I,
        ).group(1)
    )
    seeds_match = search_one(
        r"[Vv]alidated on seeds\s+(\d+)\s+and\s+(\d+)", text, "README validated seeds"
    )
    torque = float(
        search_one(r"hard limit\s+([0-9.]+)\s*N[·.]m", text, "README torque cap").group(1)
    )
    suction = float(
        search_one(r"Suction is[^\n]*?\(([0-9.]+)\s*N cap", text, "README suction cap").group(1)
    )
    return {
        "belt_mps": belt_mm / 1000.0,
        "seeds": {int(seeds_match.group(1)), int(seeds_match.group(2))},
        "torque_nm": torque,
        "suction_n": suction,
    }


def parse_runbook(text: str) -> dict[str, object]:
    defaults = search_one(
        r"SEED=(\d+),\s*CUBES=\d+,\s*BELT=([0-9.]+)", text, "RUNBOOK defaults"
    )
    seeds_match = search_one(
        r"seeds[^\d\n]{0,4}(\d+)[^\d\n]{1,4}(\d+)", text, "RUNBOOK seeds"
    )
    return {
        "seed": int(defaults.group(1)),
        "belt_mps": float(defaults.group(2)),
        "seeds": {int(seeds_match.group(1)), int(seeds_match.group(2))},
    }


def parse_world(text: str) -> dict[str, object]:
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ParseError(f"world SDF is not well-formed XML: {exc}") from exc

    def floats(tag: str) -> list[float]:
        values: list[float] = []
        for elem in root.iter(tag):
            if elem.text is None:
                raise ParseError(f"SDF <{tag}> has no value")
            try:
                value = float(elem.text.strip())
            except ValueError as exc:
                raise ParseError(f"SDF <{tag}> value {elem.text!r} is not numeric") from exc
            if not math.isfinite(value):
                raise ParseError(f"SDF <{tag}> value {elem.text!r} is not finite")
            values.append(value)
        return values

    track_bounds: tuple[float, float] | None = None
    for plugin in root.iter("plugin"):
        if "TrackController" in (plugin.get("name") or ""):
            low = plugin.findtext("min_velocity")
            high = plugin.findtext("max_velocity")
            if low is not None and high is not None:
                track_bounds = (float(low), float(high))

    seed_values = floats("seed")
    return {
        "efforts": floats("effort"),
        "suction_caps": floats("suction_cap"),
        "track_bounds": track_bounds,
        "seeds": seed_values,
    }


def close(a: float, b: float) -> bool:
    return abs(a - b) <= TOL


def run_checks(root: Path, overrides: dict[str, Path | None]) -> Report:
    report = Report()
    run_sh = overrides.get("run_sh") or root / "run.sh"
    readme = overrides.get("readme") or root / "README.md"
    runbook = overrides.get("runbook") or root / "RUNBOOK.md"
    world = overrides.get("world") or root / "worlds" / "pickplace.sdf"

    seed_default, belt_default = parse_run_sh(read_text(run_sh))
    doc = parse_readme(read_text(readme))
    book = parse_runbook(read_text(runbook))
    sdf = parse_world(read_text(world))

    # Belt speed: run.sh default vs README (mm/s) vs RUNBOOK (m/s).
    if close(belt_default, float(doc["belt_mps"])) and close(belt_default, float(book["belt_mps"])):
        report.add("PASS", "belt_speed",
                   f"run.sh={belt_default} m/s, README={doc['belt_mps']} m/s, "
                   f"RUNBOOK={book['belt_mps']} m/s")
    else:
        report.add("FAIL", "belt_speed",
                   f"run.sh={belt_default} m/s, README={doc['belt_mps']} m/s, "
                   f"RUNBOOK={book['belt_mps']} m/s")

    bounds = sdf["track_bounds"]
    if bounds is None:
        report.add("WARN", "belt_track_bounds",
                   "no TrackController min/max velocity in SDF; belt bound unverified")
    elif bounds[0] - TOL <= belt_default <= bounds[1] + TOL:
        report.add("PASS", "belt_track_bounds",
                   f"belt {belt_default} m/s inside TrackController bounds {bounds}")
    else:
        report.add("FAIL", "belt_track_bounds",
                   f"belt {belt_default} m/s outside TrackController bounds {bounds}")

    # Torque cap: README hard limit vs every SDF joint effort.
    efforts: list[float] = sdf["efforts"]  # type: ignore[assignment]
    torque = float(doc["torque_nm"])
    if not efforts:
        report.add("FAIL", "torque_cap", "no <effort> values in SDF")
    elif all(close(e, torque) for e in efforts):
        report.add("PASS", "torque_cap",
                   f"README hard limit {torque} N·m matches all {len(efforts)} SDF <effort> values")
    else:
        report.add("FAIL", "torque_cap",
                   f"README hard limit {torque} N·m vs SDF <effort> values {efforts}")

    # Suction cap: README vs SDF tag when the generated world carries it.
    caps: list[float] = sdf["suction_caps"]  # type: ignore[assignment]
    suction = float(doc["suction_n"])
    if not caps:
        report.add("WARN", "suction_cap",
                   f"README cap {suction} N; SDF has no <suction_cap> tag "
                   "(stale generated world or plugin-hardcoded value), unverified in SDF")
    elif all(close(c, suction) for c in caps):
        report.add("PASS", "suction_cap",
                   f"README cap {suction} N matches SDF <suction_cap> {caps}")
    else:
        report.add("FAIL", "suction_cap",
                   f"README cap {suction} N vs SDF <suction_cap> {caps}")

    # Seeds: default must be a validated seed; README/RUNBOOK sets must agree.
    doc_seeds: set[int] = doc["seeds"]  # type: ignore[assignment]
    book_seeds: set[int] = book["seeds"]  # type: ignore[assignment]
    if doc_seeds == book_seeds and seed_default in doc_seeds and book["seed"] == seed_default:
        report.add("PASS", "seeds",
                   f"default seed {seed_default}; validated seeds {sorted(doc_seeds)} "
                   "agree in README/RUNBOOK")
    else:
        report.add("FAIL", "seeds",
                   f"run.sh default {seed_default}, RUNBOOK default {book['seed']}, "
                   f"README validated {sorted(doc_seeds)}, RUNBOOK {sorted(book_seeds)}")

    sdf_seeds: list[float] = sdf["seeds"]  # type: ignore[assignment]
    if not sdf_seeds:
        report.add("WARN", "seed_in_sdf",
                   "SDF stores no <seed>; seed is set at generation time only")
    elif all(int(s) == seed_default for s in sdf_seeds):
        report.add("PASS", "seed_in_sdf", f"SDF seed {sdf_seeds} matches default {seed_default}")
    else:
        report.add("FAIL", "seed_in_sdf",
                   f"SDF seed {sdf_seeds} != run.sh default {seed_default}")

    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent,
                        help="gazebo-dynamic directory (default: parent of scripts/)")
    parser.add_argument("--run-sh", type=Path, default=None)
    parser.add_argument("--readme", type=Path, default=None)
    parser.add_argument("--runbook", type=Path, default=None)
    parser.add_argument("--world", type=Path, default=None)
    parser.add_argument("--strict", action="store_true", help="warnings also fail (exit 1)")
    parser.add_argument("--json", action="store_true", help="emit JSON instead of text")
    args = parser.parse_args(argv)

    overrides = {"run_sh": args.run_sh, "readme": args.readme,
                 "runbook": args.runbook, "world": args.world}
    try:
        report = run_checks(args.root, overrides)
    except ParseError as exc:
        if args.json:
            print(json.dumps({"result": "ERROR", "error": str(exc)}))
        else:
            print(f"ERROR: {exc}")
        return 2

    failed = report.failures > 0 or (args.strict and report.warnings > 0)
    if args.json:
        print(json.dumps({
            "result": "FAIL" if failed else "PASS",
            "failures": report.failures,
            "warnings": report.warnings,
            "checks": report.checks,
        }, ensure_ascii=False, indent=2))
    else:
        for check in report.checks:
            print(f"{check['status']:4} {check['check']}: {check['detail']}")
        print(f"Summary: {report.failures} failure(s), {report.warnings} warning(s) "
              f"-> {'FAIL' if failed else 'PASS'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
