#!/usr/bin/env python3
"""Seed regression gate for Delta simulation results (CI-style).

For each required seed (default 7 and 42, the validated reference runs)
this loads ``run_result_seed<N>.json`` and ``control_log_seed<N>.csv``
from a results directory and checks four metrics against thresholds:

* pick success: ``verified / cubes`` from the run result (``sorted`` is
  reported too, but the gate uses ``verified`` -- final poses scored
  against box bounds -- because that is the honest success count);
* closure error mean and max: ``closure_mm`` column of the control log;
* torque saturation: percent of log rows where any joint is at the
  1.40 N*m cap (``|tau| >= cap * (1 - 1e-9)``, ``tau<N>``/``torque<N>``
  columns), matching ``metrics_report.py`` / ``torque_report.py``.

Only the seeded filenames are read, so the byte-identical unseeded
duplicates in the results directory (``run_result.json`` /
``control_log.csv``, copies of seed 7) can never double-count a seed.
A missing seeded file is a data error, not a silent skip.

Default thresholds and why (reference values are the seed 7/42 runs
documented in ``gazebo-dynamic/README.md``: 6/6 verified both seeds,
closure mean ~0.28 mm / max ~2.9 mm, saturation ~1%):

* ``--min-pick-success-pct 100`` -- reference runs are perfect, so any
  dropped/unverified cube is a regression, not noise;
* ``--max-closure-mean-mm 0.5`` / ``--max-closure-max-mm 5.0`` --
  roughly 1.7-1.8x headroom over the reference for run variation,
  still catching a real closure degradation;
* ``--max-saturation-pct 5.0`` -- allows normal transients above the
  ~1% reference, flags a change that starts living on the torque cap.

All thresholds are CLI-configurable. Exit codes, CI-style:
0 = every seed passes every gate; 1 = gate failure (each failure named
per seed/metric); 2 = usage or data error (missing/malformed files,
seed mismatch, non-finite or invalid values in gated columns, bad
threshold arguments). A data error is never reported as a pass or as a
regression -- the gate could not judge, and CI should say so.

Examples:
    python3 gazebo-dynamic/scripts/seed_gate.py
    python3 gazebo-dynamic/scripts/seed_gate.py gazebo-dynamic/results
    python3 gazebo-dynamic/scripts/seed_gate.py --json
    python3 gazebo-dynamic/scripts/seed_gate.py --seeds 7,42 --max-saturation-pct 2
    python3 gazebo-dynamic/scripts/seed_gate.py --self-test
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

DEFAULT_SEEDS = (7, 42)
DEFAULT_CAP = 1.40  # N*m, joint effort limit / controller hard clamp
DEFAULT_MIN_PICK_SUCCESS_PCT = 100.0
DEFAULT_MAX_CLOSURE_MEAN_MM = 0.5
DEFAULT_MAX_CLOSURE_MAX_MM = 5.0
DEFAULT_MAX_SATURATION_PCT = 5.0
TORQUE_RE = re.compile(r"^(?:tau|torque)_?(\d+)$", re.IGNORECASE)


class DataError(Exception):
    """Input cannot be judged: missing/malformed/inconsistent data."""


@dataclass
class SeedResult:
    seed: int
    cubes: int = 0
    sorted_cubes: int = 0
    verified: int = 0
    pick_success_pct: Optional[float] = None
    log_rows: int = 0
    closure_mean_mm: Optional[float] = None
    closure_max_mm: Optional[float] = None
    saturation_pct: Optional[float] = None
    saturated_rows: int = 0
    failures: list[str] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return not self.failures


@dataclass
class Thresholds:
    min_pick_success_pct: float = DEFAULT_MIN_PICK_SUCCESS_PCT
    max_closure_mean_mm: float = DEFAULT_MAX_CLOSURE_MEAN_MM
    max_closure_max_mm: float = DEFAULT_MAX_CLOSURE_MAX_MM
    max_saturation_pct: float = DEFAULT_MAX_SATURATION_PCT
    cap: float = DEFAULT_CAP


def _require_int(data: dict, key: str, path: Path) -> int:
    value = data.get(key)
    if isinstance(value, bool) or not isinstance(value, int):
        raise DataError(f"{path}: '{key}' must be an integer, got {value!r}")
    return value


def load_run_result(results_dir: Path, seed: int) -> tuple[int, int, int]:
    """Return (cubes, sorted, verified) for a seed, or raise DataError."""
    path = results_dir / f"run_result_seed{seed}.json"
    if not path.is_file():
        raise DataError(f"missing run result for seed {seed}: {path}")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise DataError(f"{path}: unreadable/malformed JSON ({exc})") from exc
    if not isinstance(data, dict):
        raise DataError(f"{path}: top level must be a JSON object")
    file_seed = data.get("seed")
    if file_seed is not None and file_seed != seed:
        raise DataError(f"{path}: seed field {file_seed!r} does not match filename seed {seed}")
    cubes = _require_int(data, "cubes", path)
    sorted_cubes = _require_int(data, "sorted", path)
    verified = _require_int(data, "verified", path)
    if cubes <= 0:
        raise DataError(f"{path}: cubes must be > 0, got {cubes}")
    for name, value in (("sorted", sorted_cubes), ("verified", verified)):
        if not 0 <= value <= cubes:
            raise DataError(f"{path}: {name}={value} outside 0..cubes={cubes}")
    return cubes, sorted_cubes, verified


def _parse_finite(raw: object, path: Path, column: str, row_number: int) -> float:
    try:
        value = float(str(raw).strip())
    except (TypeError, ValueError):
        raise DataError(f"{path}: row {row_number} column {column} not numeric: {raw!r}")
    if not math.isfinite(value):
        raise DataError(f"{path}: row {row_number} column {column} not finite: {raw!r}")
    return value


def load_control_log(results_dir: Path, seed: int, cap: float) -> tuple[int, float, float, int, float]:
    """Return (rows, closure_mean, closure_max, saturated_rows, saturation_pct)."""
    path = results_dir / f"control_log_seed{seed}.csv"
    if not path.is_file():
        raise DataError(f"missing control log for seed {seed}: {path}")
    closure: list[float] = []
    saturated_rows = 0
    try:
        with path.open(newline="", encoding="utf-8", errors="strict") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            if "closure_mm" not in fieldnames:
                raise DataError(f"{path}: missing closure_mm column (found: {', '.join(fieldnames)})")
            torque_columns = [c for c in fieldnames if TORQUE_RE.match(c)]
            if not torque_columns:
                raise DataError(f"{path}: no tau<N>/torque<N> columns (found: {', '.join(fieldnames)})")
            for row_number, row in enumerate(reader, start=2):
                closure.append(_parse_finite(row.get("closure_mm"), path, "closure_mm", row_number))
                taus = [
                    _parse_finite(row.get(column), path, column, row_number)
                    for column in torque_columns
                ]
                if any(abs(tau) >= cap * (1 - 1e-9) for tau in taus):
                    saturated_rows += 1
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        raise DataError(f"{path}: unreadable CSV ({exc})") from exc
    if not closure:
        raise DataError(f"{path}: no data rows")
    rows = len(closure)
    return rows, sum(closure) / rows, max(closure), saturated_rows, 100.0 * saturated_rows / rows


def evaluate_seed(results_dir: Path, seed: int, thresholds: Thresholds) -> SeedResult:
    cubes, sorted_cubes, verified = load_run_result(results_dir, seed)
    rows, closure_mean, closure_max, saturated_rows, saturation_pct = load_control_log(
        results_dir, seed, thresholds.cap
    )
    result = SeedResult(
        seed=seed,
        cubes=cubes,
        sorted_cubes=sorted_cubes,
        verified=verified,
        pick_success_pct=100.0 * verified / cubes,
        log_rows=rows,
        closure_mean_mm=closure_mean,
        closure_max_mm=closure_max,
        saturation_pct=saturation_pct,
        saturated_rows=saturated_rows,
    )
    checks = [
        ("pick success", result.pick_success_pct, ">=", thresholds.min_pick_success_pct, "%"),
        ("closure mean", closure_mean, "<=", thresholds.max_closure_mean_mm, " mm"),
        ("closure max", closure_max, "<=", thresholds.max_closure_max_mm, " mm"),
        ("saturation", saturation_pct, "<=", thresholds.max_saturation_pct, "%"),
    ]
    for name, value, operator, limit, unit in checks:
        failed = value < limit if operator == ">=" else value > limit
        if failed:
            result.failures.append(
                f"seed {seed} {name} {value:.4g}{unit} violates {operator} {limit:g}{unit}"
            )
    return result


def evaluate(results_dir: Path, seeds: Sequence[int], thresholds: Thresholds) -> list[SeedResult]:
    if not results_dir.is_dir():
        raise DataError(f"results directory not found: {results_dir}")
    if not seeds:
        raise DataError("no seeds requested")
    return [evaluate_seed(results_dir, seed, thresholds) for seed in seeds]


def render_text(results: list[SeedResult], thresholds: Thresholds) -> str:
    lines = [
        "Seed regression gate "
        f"(pick >= {thresholds.min_pick_success_pct:g}%, "
        f"closure mean <= {thresholds.max_closure_mean_mm:g} mm, "
        f"closure max <= {thresholds.max_closure_max_mm:g} mm, "
        f"saturation <= {thresholds.max_saturation_pct:g}% at {thresholds.cap:g} N*m cap)"
    ]
    header = (
        f"{'seed':>4} {'pick':>12} {'closure mean':>13} {'closure max':>12} "
        f"{'saturation':>18}  result"
    )
    lines.append(header)
    for r in results:
        lines.append(
            f"{r.seed:>4} "
            f"{r.verified}/{r.cubes} {r.pick_success_pct:5.1f}% "
            f"{r.closure_mean_mm:>10.4f} mm "
            f"{r.closure_max_mm:>9.3f} mm "
            f"{r.saturated_rows}/{r.log_rows} {r.saturation_pct:5.3f}%  "
            f"{'PASS' if r.passed else 'FAIL'}"
        )
        for failure in r.failures:
            lines.append(f"     FAIL: {failure}")
    overall = all(r.passed for r in results)
    lines.append(f"Gate: {'PASS' if overall else 'FAIL'} ({len(results)} seed(s))")
    return "\n".join(lines)


def _write_fixture(
    directory: Path,
    seed: int = 7,
    *,
    cubes: int = 6,
    sorted_cubes: int = 6,
    verified: int = 6,
    closure: Sequence[float] = (0.2, 0.3, 0.4),
    taus: Sequence[float] = (0.1, 0.2, 0.3),
    result_text: Optional[str] = None,
    write_result: bool = True,
    write_log: bool = True,
) -> None:
    if write_result:
        text = result_text if result_text is not None else json.dumps(
            {"seed": seed, "cubes": cubes, "sorted": sorted_cubes, "verified": verified}
        )
        (directory / f"run_result_seed{seed}.json").write_text(text, encoding="utf-8")
    if write_log:
        lines = ["t,q0,tau0,closure_mm"]
        for i, (cl, tau) in enumerate(zip(closure, taus)):
            lines.append(f"{i * 0.011:.3f},0.0,{tau},{cl}")
        (directory / f"control_log_seed{seed}.csv").write_text(
            "\n".join(lines) + "\n", encoding="utf-8"
        )


def run_self_test() -> int:
    """Synthetic checks: pass, each threshold failure, data errors -> 2."""
    failures: list[str] = []

    def check(name: str, condition: bool, detail: str = "") -> None:
        print(f"{'ok' if condition else 'FAIL'}: {name}" + (f" ({detail})" if detail and not condition else ""))
        if not condition:
            failures.append(name)

    thresholds = Thresholds()

    def outcome(**fixture) -> tuple[str, list[str]]:
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            _write_fixture(directory, **fixture)
            try:
                results = evaluate(directory, [7], thresholds)
            except DataError as exc:
                return "data-error", [str(exc)]
            return ("pass" if results[0].passed else "fail"), results[0].failures

    status, _ = outcome()
    check("synthetic pass", status == "pass", status)
    status, msgs = outcome(verified=5)
    check("pick success failure", status == "fail" and any("pick" in m for m in msgs), str(msgs))
    status, msgs = outcome(closure=(0.6, 0.6, 0.6))
    check("closure mean failure", status == "fail" and any("closure mean" in m for m in msgs), str(msgs))
    status, msgs = outcome(closure=(0.1, 0.1, 6.0))
    check("closure max failure", status == "fail" and any("closure max" in m for m in msgs), str(msgs))
    # 1 of 3 rows at cap = 33% saturation > 5% gate.
    status, msgs = outcome(taus=(1.40, 0.0, 0.0))
    check("saturation failure", status == "fail" and any("saturation" in m for m in msgs), str(msgs))
    status, _ = outcome(write_result=False)
    check("missing result -> data error", status == "data-error", status)
    status, _ = outcome(write_log=False)
    check("missing log -> data error", status == "data-error", status)
    status, _ = outcome(result_text="{not json")
    check("malformed JSON -> data error", status == "data-error", status)
    status, _ = outcome(result_text=json.dumps({"seed": 42, "cubes": 6, "sorted": 6, "verified": 6}))
    check("seed mismatch -> data error", status == "data-error", status)
    status, _ = outcome(closure=(0.2, float("nan"), 0.3))
    check("non-finite closure -> data error", status == "data-error", status)
    status, _ = outcome(taus=(0.1, float("inf"), 0.3))
    check("non-finite tau -> data error", status == "data-error", status)
    status, _ = outcome(verified=7)
    check("verified > cubes -> data error", status == "data-error", status)

    # CLI exit codes through main(): pass 0, gate fail 1, data error 2.
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_fixture(directory)
        check("CLI pass exit 0", main([str(directory), "--seeds", "7"]) == 0)
        _write_fixture(directory, verified=5)
        check("CLI gate fail exit 1", main([str(directory), "--seeds", "7"]) == 1)
        check("CLI missing seed exit 2", main([str(directory), "--seeds", "7,42"]) == 2)
        check("CLI bad threshold exit 2", main([str(directory), "--max-saturation-pct", "nan"]) == 2)

    print(f"self-test: {'FAILED ' + ', '.join(failures) if failures else 'all checks passed'}")
    return 1 if failures else 0


def parse_seeds(raw: str) -> list[int]:
    seeds: list[int] = []
    for part in raw.split(","):
        part = part.strip()
        if not part:
            continue
        try:
            seed = int(part)
        except ValueError:
            raise DataError(f"invalid seed {part!r} in --seeds {raw!r}")
        if seed not in seeds:
            seeds.append(seed)
    if not seeds:
        raise DataError("--seeds must name at least one seed")
    return seeds


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "results_dir",
        nargs="?",
        help="directory holding run_result_seed<N>.json / control_log_seed<N>.csv "
        "(default: gazebo-dynamic/results next to this script's parent)",
    )
    parser.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS),
                        help="comma-separated required seeds (default 7,42)")
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    parser.add_argument("--self-test", action="store_true", help="Run synthetic self-tests and exit.")
    parser.add_argument("--cap", type=float, default=DEFAULT_CAP, help="Torque cap N*m (default 1.40).")
    parser.add_argument("--min-pick-success-pct", type=float,
                        default=DEFAULT_MIN_PICK_SUCCESS_PCT,
                        help="Gate: verified/cubes percent minimum (default 100).")
    parser.add_argument("--max-closure-mean-mm", type=float,
                        default=DEFAULT_MAX_CLOSURE_MEAN_MM,
                        help="Gate: closure_mm mean maximum (default 0.5).")
    parser.add_argument("--max-closure-max-mm", type=float,
                        default=DEFAULT_MAX_CLOSURE_MAX_MM,
                        help="Gate: closure_mm max maximum (default 5.0).")
    parser.add_argument("--max-saturation-pct", type=float,
                        default=DEFAULT_MAX_SATURATION_PCT,
                        help="Gate: any-joint saturation percent maximum (default 5.0).")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.self_test:
        return run_self_test()
    thresholds = Thresholds(
        min_pick_success_pct=args.min_pick_success_pct,
        max_closure_mean_mm=args.max_closure_mean_mm,
        max_closure_max_mm=args.max_closure_max_mm,
        max_saturation_pct=args.max_saturation_pct,
        cap=args.cap,
    )
    for name, value in asdict(thresholds).items():
        if not math.isfinite(value) or value < 0:
            print(f"error: threshold {name} must be finite and >= 0, got {value}", file=sys.stderr)
            return 2
    if thresholds.cap == 0:
        print("error: --cap must be > 0", file=sys.stderr)
        return 2
    if thresholds.min_pick_success_pct > 100 or thresholds.max_saturation_pct > 100:
        print("error: percent thresholds must be <= 100", file=sys.stderr)
        return 2
    results_dir = (
        Path(args.results_dir)
        if args.results_dir
        else Path(__file__).resolve().parent.parent / "results"
    )
    try:
        seeds = parse_seeds(args.seeds)
        results = evaluate(results_dir, seeds, thresholds)
    except DataError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps({
            "thresholds": asdict(thresholds),
            "seeds": [asdict(r) | {"passed": r.passed} for r in results],
            "gate_passed": all(r.passed for r in results),
        }, indent=2))
    else:
        print(render_text(results, thresholds))
    return 0 if all(r.passed for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
