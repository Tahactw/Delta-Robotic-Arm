#!/usr/bin/env python3
"""Log triage classifier for the Delta Gazebo dynamic simulation.

Classifies anomalies in the per-seed result/control logs
(``results/run_result_seed<N>.json`` + ``results/control_log_seed<N>.csv``)
into four named classes, with counts per seed, so a bad run says *what*
went wrong instead of only failing a gate:

* ``missed_pick`` -- cubes that were not verified in their correct box
  (``cubes - verified``), cubes not sorted, final positions outside the
  correct box, and pick events short of the cube count. Read from the
  result JSON; reported as ``n/a`` when that file is absent, never
  guessed from the control log alone.
* ``closure_breach`` -- ``closure_mm`` samples above the fail threshold
  (default 3 mm, matching ``closure_report.py``), grouped into
  consecutive episodes. Samples above the 1 mm warn threshold are
  counted separately and do not by themselves fail triage: the healthy
  seed 7/42 reference logs have ~230 of them each.
* ``saturation_burst`` -- consecutive rows with any joint torque at the
  1.40 N*m hard clamp (``plugin/DeltaControl.cc``) lasting at least
  ``--burst-rows`` rows (default 5, ~55 ms at the 11 ms log period),
  plus the overall saturated-row percentage against the 5% seed-gate
  limit. Isolated single-row saturation is normal in the reference
  logs (31 rows, max run 1, ~1% on both seeds) and is not a burst.
* ``stale_rows`` -- log rows that stop advancing: non-increasing ``t``,
  time gaps over ``--stale-gap-factor`` x the median period, and
  consecutive rows frozen identical in joints, pose, and torque.

Exit codes, CI-style:
    0  no anomaly class triggered on any requested seed
    1  at least one anomaly class triggered
    2  data error (missing/unreadable/malformed log, bad arguments);
       a data error is never reported as clean or as an anomaly

Examples:
    python3 gazebo-dynamic/scripts/log_triage.py
    python3 gazebo-dynamic/scripts/log_triage.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/log_triage.py --seeds 7,42 --json
    python3 gazebo-dynamic/scripts/log_triage.py --self-test
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Optional, Sequence

DEFAULT_TORQUE_CAP = 1.40  # N*m, hard clamp in plugin/DeltaControl.cc
DEFAULT_CLOSURE_WARN_MM = 1.0
DEFAULT_CLOSURE_FAIL_MM = 3.0
DEFAULT_BURST_ROWS = 5
DEFAULT_MAX_SATURATION_PCT = 5.0
DEFAULT_STALE_GAP_FACTOR = 3.0
TORQUE_COLUMNS = ("tau0", "tau1", "tau2")
FROZEN_COLUMNS = ("q0", "q1", "q2", "tau0", "tau1", "tau2", "px", "py", "pz")
REQUIRED_COLUMNS = ("t", "closure_mm") + TORQUE_COLUMNS


class DataError(Exception):
    """A log is missing, unreadable, or malformed (exit 2, not a verdict)."""


@dataclass
class SeedTriage:
    seed: int
    rows: int = 0
    # missed_pick (None when the result JSON is absent)
    missed_pick: Optional[int] = None
    unsorted: Optional[int] = None
    final_outside_box: Optional[int] = None
    missing_events: Optional[int] = None
    # closure_breach
    closure_max_mm: Optional[float] = None
    closure_warn_rows: int = 0
    closure_breach_rows: int = 0
    closure_breach_episodes: int = 0
    # saturation_burst
    saturated_rows: int = 0
    saturation_pct: float = 0.0
    saturation_max_run: int = 0
    saturation_bursts: int = 0
    # stale_rows
    stale_nonincreasing_t: int = 0
    stale_gaps: int = 0
    stale_frozen_rows: int = 0
    anomalies: list[str] = field(default_factory=list)

    @property
    def stale_rows(self) -> int:
        return self.stale_nonincreasing_t + self.stale_gaps + self.stale_frozen_rows


@dataclass(frozen=True)
class Thresholds:
    torque_cap: float = DEFAULT_TORQUE_CAP
    closure_warn_mm: float = DEFAULT_CLOSURE_WARN_MM
    closure_fail_mm: float = DEFAULT_CLOSURE_FAIL_MM
    burst_rows: int = DEFAULT_BURST_ROWS
    max_saturation_pct: float = DEFAULT_MAX_SATURATION_PCT
    stale_gap_factor: float = DEFAULT_STALE_GAP_FACTOR

    def validate(self) -> None:
        for name, value in (
            ("--torque-cap", self.torque_cap),
            ("--closure-warn-mm", self.closure_warn_mm),
            ("--closure-fail-mm", self.closure_fail_mm),
            ("--max-saturation-pct", self.max_saturation_pct),
            ("--stale-gap-factor", self.stale_gap_factor),
        ):
            if not math.isfinite(value) or value <= 0:
                raise DataError(f"{name} must be a positive finite number, got {value!r}")
        if self.closure_warn_mm > self.closure_fail_mm:
            raise DataError("--closure-warn-mm must not exceed --closure-fail-mm")
        if self.burst_rows < 1:
            raise DataError(f"--burst-rows must be >= 1, got {self.burst_rows!r}")


def _parse_finite(raw: object, path: Path, column: str, row_number: int) -> float:
    try:
        value = float(str(raw).strip())
    except (TypeError, ValueError):
        raise DataError(f"{path}: row {row_number}: {column}={raw!r} is not a number") from None
    if not math.isfinite(value):
        raise DataError(f"{path}: row {row_number}: {column}={raw!r} is not finite")
    return value


def _runs(flags: Sequence[bool]) -> list[int]:
    """Lengths of consecutive True runs."""
    lengths: list[int] = []
    current = 0
    for flag in flags:
        if flag:
            current += 1
        elif current:
            lengths.append(current)
            current = 0
    if current:
        lengths.append(current)
    return lengths


def triage_result_json(path: Path, triage: SeedTriage) -> None:
    """Fill the missed_pick fields from run_result_seed<N>.json, if present."""
    if not path.exists():
        return
    try:
        result = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise DataError(f"{path}: unreadable result JSON ({exc})") from None
    if not isinstance(result, dict):
        raise DataError(f"{path}: result JSON is not an object")
    for key in ("cubes", "sorted", "verified"):
        if not isinstance(result.get(key), int):
            raise DataError(f"{path}: {key}={result.get(key)!r} is not an integer count")
    cubes, sorted_count, verified = result["cubes"], result["sorted"], result["verified"]
    triage.missed_pick = max(0, cubes - verified)
    triage.unsorted = max(0, cubes - sorted_count)
    final = result.get("final")
    if isinstance(final, dict):
        triage.final_outside_box = sum(
            1 for entry in final.values()
            if isinstance(entry, dict) and entry.get("in_correct_box") is not True
        )
    events = result.get("events")
    if isinstance(events, list):
        triage.missing_events = max(0, cubes - len(events))


def triage_control_log(path: Path, triage: SeedTriage, thresholds: Thresholds) -> None:
    if not path.exists():
        raise DataError(f"{path}: control log not found")
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            missing = [c for c in REQUIRED_COLUMNS if c not in fieldnames]
            if missing:
                raise DataError(
                    f"{path}: missing column(s) {', '.join(missing)} "
                    f"(found: {', '.join(fieldnames) or 'none'})"
                )
            rows = list(reader)
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        raise DataError(f"{path}: unreadable control log ({exc})") from None
    if not rows:
        raise DataError(f"{path}: control log has no data rows")

    times: list[float] = []
    closure: list[float] = []
    saturated: list[bool] = []
    frozen_rows = 0
    previous: Optional[dict] = None
    for index, row in enumerate(rows):
        row_number = index + 2  # header is line 1
        times.append(_parse_finite(row.get("t"), path, "t", row_number))
        closure.append(_parse_finite(row.get("closure_mm"), path, "closure_mm", row_number))
        saturated.append(any(
            abs(_parse_finite(row.get(c), path, c, row_number)) >= thresholds.torque_cap - 1e-9
            for c in TORQUE_COLUMNS
        ))
        if previous is not None and all(
            c in row and row.get(c) == previous.get(c) for c in FROZEN_COLUMNS
        ):
            frozen_rows += 1
        previous = row

    triage.rows = len(rows)
    triage.closure_max_mm = max(closure)
    triage.closure_warn_rows = sum(1 for v in closure if v > thresholds.closure_warn_mm)
    breach = [v > thresholds.closure_fail_mm for v in closure]
    triage.closure_breach_rows = sum(breach)
    triage.closure_breach_episodes = len(_runs(breach))

    saturation_runs = _runs(saturated)
    triage.saturated_rows = sum(saturated)
    triage.saturation_pct = 100.0 * triage.saturated_rows / len(rows)
    triage.saturation_max_run = max(saturation_runs) if saturation_runs else 0
    triage.saturation_bursts = sum(1 for r in saturation_runs if r >= thresholds.burst_rows)

    deltas = [b - a for a, b in zip(times, times[1:])]
    triage.stale_nonincreasing_t = sum(1 for d in deltas if d <= 0)
    positive = [d for d in deltas if d > 0]
    if positive:
        gap_limit = thresholds.stale_gap_factor * statistics.median(positive)
        triage.stale_gaps = sum(1 for d in deltas if d > gap_limit)
    triage.stale_frozen_rows = frozen_rows


def classify(triage: SeedTriage, thresholds: Thresholds) -> SeedTriage:
    """Name every anomaly class this seed triggered (empty means clean)."""
    anomalies: list[str] = []
    if triage.missed_pick:
        anomalies.append("missed_pick")
    if triage.closure_breach_rows:
        anomalies.append("closure_breach")
    if triage.saturation_bursts or triage.saturation_pct > thresholds.max_saturation_pct:
        anomalies.append("saturation_burst")
    if triage.stale_rows:
        anomalies.append("stale_rows")
    triage.anomalies = anomalies
    return triage


def triage_seed(results_dir: Path, seed: int, thresholds: Thresholds) -> SeedTriage:
    triage = SeedTriage(seed=seed)
    triage_result_json(results_dir / f"run_result_seed{seed}.json", triage)
    triage_control_log(results_dir / f"control_log_seed{seed}.csv", triage, thresholds)
    return classify(triage, thresholds)


def render_text(results: Sequence[SeedTriage], thresholds: Thresholds) -> str:
    lines = [
        "Delta log triage (missed pick / closure breach / saturation burst / stale rows)",
        f"closure warn >{thresholds.closure_warn_mm:g}mm fail >{thresholds.closure_fail_mm:g}mm; "
        f"saturation cap {thresholds.torque_cap:g} N*m, burst >= {thresholds.burst_rows} rows "
        f"or >{thresholds.max_saturation_pct:g}% of rows; "
        f"stale gap >{thresholds.stale_gap_factor:g}x median period",
        f"{'seed':>4} {'rows':>6} {'missed_pick':>11} {'closure_breach':>14} "
        f"{'saturation_burst':>16} {'stale_rows':>10}  verdict",
    ]
    for r in results:
        missed = "n/a" if r.missed_pick is None else str(r.missed_pick)
        verdict = "CLEAN" if not r.anomalies else "ANOMALY: " + ", ".join(r.anomalies)
        lines.append(
            f"{r.seed:>4} {r.rows:>6} {missed:>11} "
            f"{r.closure_breach_rows:>7} rows/{r.closure_breach_episodes:<3}ep "
            f"{r.saturation_bursts:>7} bursts     "
            f"{r.stale_rows:>10}  {verdict}"
        )
        lines.append(
            f"     closure max {r.closure_max_mm:.3f}mm (warn rows {r.closure_warn_rows}); "
            f"saturated {r.saturated_rows}/{r.rows} ({r.saturation_pct:.2f}%, "
            f"max run {r.saturation_max_run}); "
            f"stale: nonincreasing_t={r.stale_nonincreasing_t} gaps={r.stale_gaps} "
            f"frozen={r.stale_frozen_rows}"
            + ("" if r.missed_pick is None else
               f"; unsorted={r.unsorted} final_outside_box={r.final_outside_box} "
               f"missing_events={r.missing_events}")
        )
    bad = [r.seed for r in results if r.anomalies]
    lines.append(
        "RESULT: CLEAN (no anomaly class triggered)" if not bad
        else f"RESULT: ANOMALIES on seed(s) {', '.join(map(str, bad))}"
    )
    return "\n".join(lines)


def _write_fixture(directory: Path, seed: int = 7, *, verified: int = 6,
                   closure: Sequence[float] = (0.2,) * 20,
                   taus: Optional[Sequence[float]] = None,
                   times: Optional[Sequence[float]] = None,
                   frozen: bool = False) -> None:
    cubes = 6
    result = {
        "cubes": cubes, "sorted": verified, "verified": verified, "seed": seed,
        "events": [{"cube": i} for i in range(verified)],
        "final": {f"cube_{i}": {"in_correct_box": i < verified} for i in range(cubes)},
    }
    (directory / f"run_result_seed{seed}.json").write_text(json.dumps(result), encoding="utf-8")
    taus = taus if taus is not None else (0.1,) * len(closure)
    times = times if times is not None else tuple(0.011 * (i + 1) for i in range(len(closure)))
    lines = ["t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm"]
    for i, (t, cl, tau) in enumerate(zip(times, closure, taus)):
        pose = 0.0 if frozen else i * 0.001
        lines.append(f"{t},{pose},{pose},{pose},{tau},0,0,{pose},0,0.35,0,-1,{cl}")
    (directory / f"control_log_seed{seed}.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def self_test() -> int:
    checks: list[tuple[str, bool, str]] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, ok, detail))

    thresholds = Thresholds()
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)

        def outcome(**kwargs) -> SeedTriage:
            _write_fixture(directory, **kwargs)
            return triage_seed(directory, 7, thresholds)

        clean = outcome()
        check("clean log triggers nothing", clean.anomalies == [], str(clean.anomalies))
        # Warn-level closure alone (healthy reference logs have ~230 such rows).
        warn_only = outcome(closure=(2.0,) * 20)
        check("closure warn rows do not fail", warn_only.anomalies == []
              and warn_only.closure_warn_rows == 20, str(warn_only))
        missed = outcome(verified=4)
        check("missed_pick classified", missed.anomalies == ["missed_pick"]
              and missed.missed_pick == 2 and missed.final_outside_box == 2, str(missed))
        breach = outcome(closure=(0.2, 3.5, 3.6, 0.2, 4.0) + (0.2,) * 15)
        check("closure_breach rows/episodes", breach.anomalies == ["closure_breach"]
              and breach.closure_breach_rows == 3 and breach.closure_breach_episodes == 2,
              str(breach))
        burst = outcome(taus=(1.40,) * 6 + (0.1,) * 94, closure=(0.2,) * 100)
        check("saturation_burst classified", burst.anomalies == ["saturation_burst"]
              and burst.saturation_bursts == 1 and burst.saturation_max_run == 6, str(burst))
        isolated = outcome(taus=(1.40,) + (0.1,) * 24 + (1.40,) + (0.1,) * 74,
                           closure=(0.2,) * 100)
        check("isolated saturation is not a burst", isolated.anomalies == []
              and isolated.saturated_rows == 2 and isolated.saturation_max_run == 1,
              str(isolated))
        stale = outcome(times=tuple(0.011 * (i + 1) for i in range(10)) + (0.5,)
                        + tuple(0.5 + 0.011 * (i + 1) for i in range(9)))
        check("stale gap classified", stale.anomalies == ["stale_rows"]
              and stale.stale_gaps == 1, str(stale))
        frozen = outcome(frozen=True)
        check("frozen rows classified stale", "stale_rows" in frozen.anomalies
              and frozen.stale_frozen_rows == 19, str(frozen))
        # CLI exit codes: clean 0, anomaly 1, data error 2.
        _write_fixture(directory)
        check("CLI clean exit 0", main([str(directory), "--seeds", "7"]) == 0)
        _write_fixture(directory, verified=5)
        check("CLI anomaly exit 1", main([str(directory), "--seeds", "7"]) == 1)
        check("CLI missing seed exit 2", main([str(directory), "--seeds", "7,42"]) == 2)
        check("CLI bad threshold exit 2", main([str(directory), "--burst-rows", "0"]) == 2)
        _write_fixture(directory, closure=(0.2, float("nan")) + (0.2,) * 18)
        check("non-finite closure is a data error", main([str(directory), "--seeds", "7"]) == 2)

    failed = [c for c in checks if not c[1]]
    for name, ok, detail in checks:
        print(f"{'PASS' if ok else 'FAIL'}: {name}" + ("" if ok else f" -- {detail}"))
    print(f"self-test: {len(checks) - len(failed)}/{len(checks)} passed")
    return 1 if failed else 0


def parse_seeds(raw: str) -> list[int]:
    try:
        seeds = [int(part) for part in raw.split(",") if part.strip()]
    except ValueError:
        raise DataError(f"--seeds must be comma-separated integers, got {raw!r}") from None
    if not seeds:
        raise DataError("--seeds must name at least one seed")
    return seeds


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", nargs="?", default=None,
                        help="directory holding run_result_seed<N>.json / "
                             "control_log_seed<N>.csv (default: ../results "
                             "relative to this script, else ./results)")
    parser.add_argument("--seeds", default="7,42", help="comma-separated seeds (default 7,42)")
    parser.add_argument("--torque-cap", type=float, default=DEFAULT_TORQUE_CAP)
    parser.add_argument("--closure-warn-mm", type=float, default=DEFAULT_CLOSURE_WARN_MM)
    parser.add_argument("--closure-fail-mm", type=float, default=DEFAULT_CLOSURE_FAIL_MM)
    parser.add_argument("--burst-rows", type=int, default=DEFAULT_BURST_ROWS)
    parser.add_argument("--max-saturation-pct", type=float, default=DEFAULT_MAX_SATURATION_PCT)
    parser.add_argument("--stale-gap-factor", type=float, default=DEFAULT_STALE_GAP_FACTOR)
    parser.add_argument("--json", action="store_true", help="emit JSON instead of text")
    parser.add_argument("--self-test", action="store_true", help="run synthetic checks and exit")
    args = parser.parse_args(argv)

    if args.self_test:
        return self_test()

    if args.results_dir:
        results_dir = Path(args.results_dir)
    else:
        beside_script = Path(__file__).resolve().parent.parent / "results"
        results_dir = beside_script if beside_script.is_dir() else Path("results")

    thresholds = Thresholds(
        torque_cap=args.torque_cap,
        closure_warn_mm=args.closure_warn_mm,
        closure_fail_mm=args.closure_fail_mm,
        burst_rows=args.burst_rows,
        max_saturation_pct=args.max_saturation_pct,
        stale_gap_factor=args.stale_gap_factor,
    )
    try:
        thresholds.validate()
        results = [triage_seed(results_dir, seed, thresholds)
                   for seed in parse_seeds(args.seeds)]
    except DataError as exc:
        print(f"DATA ERROR: {exc}", file=sys.stderr)
        return 2

    if args.json:
        payload = []
        for r in results:
            entry = asdict(r)
            entry["stale_rows"] = r.stale_rows
            entry["verdict"] = "clean" if not r.anomalies else "anomaly"
            payload.append(entry)
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(results, thresholds))
    return 1 if any(r.anomalies for r in results) else 0


if __name__ == "__main__":
    sys.exit(main())
