#!/usr/bin/env python3
"""Measure forearm axial spin from seeded Delta control logs (Issue #128).

Reads one or more seeded ``control_log_seed<N>.csv`` files with the current
32-column header (DeltaControl plugin, main after PR #88 + #108) and reports,
per rod ``spin0..spin5`` (axial angular velocity, rad/s):

- populate checks: header fields, finite values, nonzero fraction;
- peak / RMS / mean |spin|, fraction above 0.1 / 1 / 5 rad/s;
- residual RMS over the final 2 s;
- episodes of |spin| > 1 rad/s (gaps < 0.05 s merged) and a log-linear
  tail fit tau_fit per episode, excluding tails that overlap forcing
  (``saturated=1`` or a ``suction`` transition), per the #109 spec;
- ``rod_twist_max_deg`` and ``cube_lat_mm`` summaries.

Exit semantics (consistent in help, text, and JSON): exit 1 = documented
STOP (any spin column all-zero -- component never populated -- or any
non-finite/unparseable spin value). Exit 2 = unusable input (missing file,
header not exactly the current 32-column header -- extra, reordered, or
missing fields -- or fewer than 10 usable rows). All files are reported
even when one is missing/unusable. Exit 2 takes precedence over exit 1
when multiple files are given.
Exit 0: measurement reported. PROPOSED thresholds from #109 (tau_fit
0.05-0.2 s, no episode > 1 s above 1 rad/s, peak <= 20 rad/s, residual
RMS <= 0.1 rad/s) are reported as PROPOSED flags only -- they never change
the exit code; Dash/Remy have not adopted them as gates.

Stdlib only. No simulation is run by this tool.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

EXPECTED_HEADER = [
    "t", "q0", "q1", "q2", "tau0", "tau1", "tau2", "px", "py", "pz",
    "suction", "serr", "closure_mm", "phase", "qdes0", "qdes1", "qdes2",
    "track_err_rad", "saturated", "ff0", "ff1", "ff2",
    "rod_twist_max_deg", "cube_lat_mm", "engaged", "suction_force_n",
    "spin0", "spin1", "spin2", "spin3", "spin4", "spin5",
]
SPIN_COLS = [f"spin{i}" for i in range(6)]
REQUIRED_COLS = ["t", "suction", "saturated", "rod_twist_max_deg",
                 "cube_lat_mm", "engaged", "suction_force_n"] + SPIN_COLS

# PROPOSED thresholds (#109) -- reported, never gated.
PROPOSED = {
    "tau_fit_s": (0.05, 0.2),
    "episode_max_s": 1.0,
    "peak_rad_s": 20.0,
    "residual_rms_rad_s": 0.1,
}


def _finite_float(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def load_log(path):
    """Return (rows, header, problems). Rows are dicts of finite floats for
    required columns; malformed rows are counted, not silently kept."""
    problems = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        if header != EXPECTED_HEADER:
            return [], header, [
                "header mismatch: not exactly the current 32-column header "
                f"(got {len(header)} cols: {','.join(header)})"]
        rows = []
        malformed = 0
        spin_bad = 0
        prev_t = None
        for raw in reader:
            row = {}
            ok = True
            for col in REQUIRED_COLS:
                value = _finite_float(raw.get(col))
                if value is None:
                    ok = False
                    break
                row[col] = value
            if not ok:
                if any(_finite_float(raw.get(c)) is None for c in SPIN_COLS):
                    spin_bad += 1
                else:
                    malformed += 1
                continue
            if prev_t is not None and row["t"] <= prev_t:
                malformed += 1
                continue
            prev_t = row["t"]
            rows.append(row)
    if malformed:
        problems.append(f"{malformed} malformed/non-monotonic rows skipped")
    if spin_bad:
        problems.append(f"STOP: {spin_bad} rows with non-finite/unparseable "
                        "spin values")
    if len(rows) < 10:
        problems.append(f"only {len(rows)} usable rows")
    return rows, header, problems


def episodes(times, values, threshold=1.0, merge_gap=0.05):
    """Maximal contiguous |value| > threshold spans, merging gaps < merge_gap.
    Returns list of (start_idx, end_idx_exclusive)."""
    spans = []
    start = None
    for i, v in enumerate(values):
        if abs(v) > threshold and start is None:
            start = i
        elif abs(v) <= threshold and start is not None:
            spans.append([start, i])
            start = None
    if start is not None:
        spans.append([start, len(values)])
    merged = []
    for span in spans:
        if merged and times[span[0]] - times[merged[-1][1] - 1] < merge_gap:
            merged[-1][1] = span[1]
        else:
            merged.append(span)
    return [(s, e) for s, e in merged]


def fit_tau(times, values, start, end):
    """Log-linear tail fit from episode peak down to max(5% peak, 0.05).
    Returns (tau, r2, n, tail_end_idx) or None if the tail is too short.
    tail_end_idx is exclusive, for forcing checks over the fitted tail."""
    peak_idx = max(range(start, end), key=lambda i: abs(values[i]))
    peak = abs(values[peak_idx])
    floor = max(0.05 * peak, 0.05)
    xs, ys = [], []
    tail_end = peak_idx
    for i in range(peak_idx, len(values)):
        tail_end = i
        v = abs(values[i])
        if v < floor:
            break
        xs.append(times[i] - times[peak_idx])
        ys.append(math.log(v))
    if len(xs) < 8 or xs[-1] < 0.08:
        return None
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    if slope >= 0:
        return None
    intercept = my - slope * mx
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return (-1.0 / slope, r2, n, tail_end + 1)


def forced_mask(rows):
    """True where saturated=1 or suction changed vs previous row."""
    mask = []
    prev_suction = None
    for row in rows:
        forced = row["saturated"] >= 0.5
        if prev_suction is not None and row["suction"] != prev_suction:
            forced = True
        mask.append(forced)
        prev_suction = row["suction"]
    return mask


def analyse(path):
    try:
        rows, header, problems = load_log(path)
    except OSError as exc:
        rows, header, problems = [], [], [f"unreadable input: {exc.strerror or exc}"]
    result = {"file": str(path), "header_cols": len(header),
              "header_matches_32col": header == EXPECTED_HEADER,
              "rows": len(rows), "problems": problems, "rods": {},
              "stop": [], "tau_fit_median_s": None, "proposed_flags": [],
              "rod_twist_max_deg": {"max": None, "mean": None, "valid_rows": 0},
              "cube_lat_mm": {"max": None, "mean": None, "valid_rows": 0},
              "unusable": False, "t_span_s": None, "median_dt_s": None,
              "max_gap_s": None}
    if any(p.startswith("STOP:") for p in problems):
        result["stop"].append("non-finite/unparseable spin values")
    if len(rows) < 10:
        result["stop"].append(f"short log: {len(rows)} usable rows (<10)")
        result["unusable"] = True
        return result
    times = [r["t"] for r in rows]
    forced = forced_mask(rows)
    result["t_span_s"] = [times[0], times[-1]]
    dts = sorted(b - a for a, b in zip(times, times[1:]))
    result["median_dt_s"] = dts[len(dts) // 2] if dts else None
    result["max_gap_s"] = dts[-1] if dts else None

    for col in SPIN_COLS:
        values = [r[col] for r in rows]
        peak = max(abs(v) for v in values)
        nonzero = sum(1 for v in values if v != 0.0)
        if nonzero == 0:
            result["stop"].append(f"{col} all-zero (never populated)")
        rms = math.sqrt(sum(v * v for v in values) / len(values))
        tail = [v for t, v in zip(times, values) if t >= times[-1] - 2.0]
        residual = math.sqrt(sum(v * v for v in tail) / len(tail)) if tail else None
        eps = []
        for s, e in episodes(times, values):
            fit = fit_tau(times, values, s, e)
            tail_end = fit[3] if fit else e
            tail_forced = any(forced[s:tail_end])
            eps.append({
                "start_s": times[s], "end_s": times[e - 1],
                "duration_s": times[e - 1] - times[s],
                "peak_rad_s": max(abs(v) for v in values[s:e]),
                "forced_overlap": tail_forced,
                "tau_fit_s": (fit[0] if fit and not tail_forced else None),
                "tau_r2": (fit[1] if fit and not tail_forced else None),
            })
        result["rods"][col] = {
            "peak_rad_s": peak, "rms_rad_s": rms,
            "mean_abs_rad_s": sum(abs(v) for v in values) / len(values),
            "nonzero_frac": nonzero / len(values),
            "frac_gt_0.1": sum(1 for v in values if abs(v) > 0.1) / len(values),
            "frac_gt_1": sum(1 for v in values if abs(v) > 1.0) / len(values),
            "frac_gt_5": sum(1 for v in values if abs(v) > 5.0) / len(values),
            "residual_rms_rad_s": residual,
            "episodes": eps,
        }

    for col in ("rod_twist_max_deg", "cube_lat_mm"):
        vals = [r[col] for r in rows if r[col] >= 0]
        result[col] = {
            "max": max(vals) if vals else None,
            "mean": sum(vals) / len(vals) if vals else None,
            "valid_rows": len(vals),
        }

    taus = [e["tau_fit_s"] for rod in result["rods"].values()
            for e in rod["episodes"] if e["tau_fit_s"] is not None]
    result["tau_fit_median_s"] = sorted(taus)[len(taus) // 2] if taus else None
    result["proposed_flags"] = proposed_flags(result)
    return result


def proposed_flags(result):
    flags = []
    lo, hi = PROPOSED["tau_fit_s"]
    tau = result.get("tau_fit_median_s")
    if tau is not None and not lo <= tau <= hi:
        flags.append(f"PROPOSED: tau_fit median {tau:.3f}s outside {lo}-{hi}s")
    for col, rod in result["rods"].items():
        if rod["peak_rad_s"] > PROPOSED["peak_rad_s"]:
            flags.append(f"PROPOSED: {col} peak {rod['peak_rad_s']:.1f} > "
                         f"{PROPOSED['peak_rad_s']} rad/s")
        if (rod["residual_rms_rad_s"] is not None
                and rod["residual_rms_rad_s"] > PROPOSED["residual_rms_rad_s"]):
            flags.append(f"PROPOSED: {col} residual RMS "
                         f"{rod['residual_rms_rad_s']:.3f} > "
                         f"{PROPOSED['residual_rms_rad_s']} rad/s")
        for e in rod["episodes"]:
            if e["duration_s"] > PROPOSED["episode_max_s"]:
                flags.append(f"PROPOSED: {col} episode {e['duration_s']:.2f}s "
                             f"> {PROPOSED['episode_max_s']}s above 1 rad/s")
    return flags


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("logs", nargs="+", help="seeded control_log CSV path(s)")
    parser.add_argument("--json", action="store_true", help="JSON output")
    args = parser.parse_args(argv)

    results = []
    exit_code = 0
    for path in args.logs:
        if not Path(path).exists():
            print(f"error: no such file: {path}", file=sys.stderr)
            results.append({"file": str(path), "rows": 0, "header_cols": 0,
                            "header_matches_32col": False,
                            "problems": ["missing file"], "rods": {},
                            "stop": ["missing file"], "unusable": True,
                            "tau_fit_median_s": None, "proposed_flags": [],
                            "rod_twist_max_deg": {"max": None, "mean": None,
                                                  "valid_rows": 0},
                            "cube_lat_mm": {"max": None, "mean": None,
                                            "valid_rows": 0},
                            "t_span_s": None, "median_dt_s": None,
                            "max_gap_s": None})
            exit_code = 2
            continue
        result = analyse(path)
        results.append(result)
        if result["unusable"]:
            exit_code = 2
        elif result["stop"] and exit_code == 0:
            exit_code = 1

    if args.json:
        print(json.dumps(results, indent=2))
        return exit_code

    for r in results:
        print(f"== {r['file']} rows={r['rows']} header_cols={r['header_cols']} "
              f"32col_match={r['header_matches_32col']}")
        for p in r["problems"]:
            print(f"   note: {p}")
        for s in r["stop"]:
            print(f"   STOP: {s}")
        for col, rod in r["rods"].items():
            print(f"   {col}: peak={rod['peak_rad_s']:.3f} rms={rod['rms_rad_s']:.3f} "
                  f"nonzero={rod['nonzero_frac']:.1%} "
                  f">1rad/s={rod['frac_gt_1']:.1%} "
                  f"residual_rms={rod['residual_rms_rad_s']:.3f} "
                  f"episodes={len(rod['episodes'])}")
            for e in rod["episodes"]:
                tau = f"{e['tau_fit_s']:.3f}s" if e["tau_fit_s"] else "n/a"
                print(f"      episode {e['start_s']:.2f}-{e['end_s']:.2f}s "
                      f"peak={e['peak_rad_s']:.2f} tau_fit={tau}"
                      f"{' (forced, excluded)' if e['forced_overlap'] else ''}")
        print(f"   tau_fit_median={r['tau_fit_median_s']}")
        for col in ("rod_twist_max_deg", "cube_lat_mm"):
            s = r[col]
            print(f"   {col}: max={s['max']} mean={s['mean']}")
        for f in r["proposed_flags"]:
            print(f"   {f} (proposed, not a gate)")
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
