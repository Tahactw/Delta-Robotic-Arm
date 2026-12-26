#!/usr/bin/env python3
"""Spin-decay evidence from control logs (#109 spec, #118 retune).

Reads control_log CSVs (28 cols, spin0..spin5 axial rad/s) and reports,
per seed: populate checks, per-rod peak/RMS/residual, episodes
|spin|>1 rad/s with tail log-linear tau fits (forced tails excluded:
saturated rows or suction transitions), plus rod_twist_max_deg and
suction serr / cube_lat_mm while engaged. Stdlib only.

Usage: spin_decay.py LOG.csv [LOG.csv ...]
"""
import csv, json, math, statistics, sys


def _f(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return float("nan")


def analyze(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    t = [_f(r, "t") for r in rows]
    out = {"path": path, "rows": len(rows),
           "t_first": t[0] if t else None, "t_last": t[-1] if t else None}
    dts = [b - a for a, b in zip(t, t[1:]) if math.isfinite(a) and math.isfinite(b)]
    out["median_dt"] = statistics.median(dts) if dts else None
    out["max_gap"] = max(dts) if dts else None
    rods, taus = [], []
    for k in range(6):
        col = f"spin{k}"
        vals = [_f(r, col) for r in rows]
        finite = [v for v in vals if math.isfinite(v)]
        rod = {"rod": k, "finite": len(finite), "n": len(vals),
               "nonzero_frac": (sum(v != 0 for v in finite) / len(finite)
                                if finite else 0.0),
               "peak": max((abs(v) for v in finite), default=0.0),
               "rms": math.sqrt(statistics.mean([v * v for v in finite]))
               if finite else 0.0}
        tail = [v for v, tt in zip(vals, t)
                if math.isfinite(v) and tt >= (t[-1] - 2.0)]
        rod["residual_rms_2s"] = (math.sqrt(statistics.mean(
            [v * v for v in tail])) if tail else 0.0)
        for thr in (0.1, 1.0, 5.0):
            rod[f"frac_gt_{thr}"] = (sum(abs(v) > thr for v in finite)
                                     / len(finite) if finite else 0.0)
        # Episodes |spin|>1, merged across gaps <0.05 s (#109 C).
        eps, i = [], 0
        while i < len(vals):
            if not (math.isfinite(vals[i]) and abs(vals[i]) > 1.0):
                i += 1
                continue
            j = i
            while j < len(vals):
                if math.isfinite(vals[j]) and abs(vals[j]) > 1.0:
                    j += 1
                    continue
                # look ahead: merge if back above 1 within 0.05 s
                m = j
                while (m < len(vals) and t[m] - t[j] < 0.05
                       and not (math.isfinite(vals[m]) and abs(vals[m]) > 1.0)):
                    m += 1
                if m < len(vals) and abs(vals[m]) > 1.0 and t[m] - t[j] < 0.05:
                    j = m
                    continue
                break
            eps.append((i, j))
            i = j
        rod["episodes"] = []
        for a, b in eps:
            pk = max(range(a, b), key=lambda m: abs(vals[m]))
            floor = max(0.05 * abs(vals[pk]), 0.05)
            e = pk
            while e < len(vals) and math.isfinite(vals[e]) and abs(vals[e]) > floor:
                e += 1
            forced = (any(rows[m].get("saturated") == "1"
                          for m in range(pk, e))
                      or len({rows[m].get("suction") for m in range(pk, e)}) > 1)
            ep = {"t_start": t[a], "duration": t[b - 1] - t[a],
                  "peak": vals[pk], "forced": forced, "tau_fit": None,
                  "r2": None}
            if e - pk >= 8 and t[e - 1] - t[pk] >= 0.08 and not forced:
                xs = t[pk:e]
                ys = [math.log(abs(v)) for v in vals[pk:e]]
                mx, my = statistics.mean(xs), statistics.mean(ys)
                sxx = sum((x - mx) ** 2 for x in xs)
                if sxx > 0:
                    slope = sum((x - mx) * (y - my)
                                for x, y in zip(xs, ys)) / sxx
                    if slope < 0:
                        ep["tau_fit"] = -1.0 / slope
                        ss_res = sum((y - (my + slope * (x - mx))) ** 2
                                     for x, y in zip(xs, ys))
                        ss_tot = sum((y - my) ** 2 for y in ys)
                        ep["r2"] = 1 - ss_res / ss_tot if ss_tot > 0 else None
                        taus.append(ep["tau_fit"])
            rod["episodes"].append(ep)
        rods.append(rod)
    out["rods"] = rods
    out["peak_spin"] = max(r["peak"] for r in rods)
    out["max_rms"] = max(r["rms"] for r in rods)
    out["max_residual_rms_2s"] = max(r["residual_rms_2s"] for r in rods)
    out["episodes_total"] = sum(len(r["episodes"]) for r in rods)
    out["max_episode_duration"] = max(
        (e["duration"] for r in rods for e in r["episodes"]), default=0.0)
    out["tau_fits"] = taus
    out["tau_median"] = statistics.median(taus) if taus else None
    twist = [_f(r, "rod_twist_max_deg") for r in rows]
    twist = [v for v in twist if math.isfinite(v)]
    out["twist_max_deg"] = max(twist) if twist else None
    out["twist_mean_deg"] = statistics.mean(twist) if twist else None
    for key, col in (("serr_engaged_mm", "serr"), ("cube_lat_mm", "cube_lat_mm")):
        vals = [_f(r, col) for r in rows if r.get("engaged") == "1"]
        if col == "serr":  # log serr is metres
            vals = [v * 1000.0 for v in vals]
        vals = [v for v in vals if math.isfinite(v) and v >= 0]
        if vals:
            svals = sorted(vals)
            out[key] = {"n": len(vals), "mean": statistics.mean(vals),
                        "p95": svals[min(len(svals) - 1,
                                          int(0.95 * len(svals)))],
                        "max": max(vals)}
        else:
            out[key] = None
    sat = [r.get("saturated") == "1" for r in rows]
    out["saturation_frac"] = sum(sat) / len(sat) if sat else None
    return out


def main(argv):
    results = [analyze(p) for p in argv[1:]]
    for r in results:
        print(f"{r['path']} rows={r['rows']} t={r['t_first']}..{r['t_last']} "
              f"median_dt={r['median_dt']} max_gap={r['max_gap']}")
        for rod in r["rods"]:
            print(f" spin{rod['rod']}: peak {rod['peak']:.3f} rms {rod['rms']:.4f} "
                  f"nonzero {rod['nonzero_frac']:.1%} "
                  f"residual2s {rod['residual_rms_2s']:.4f} "
                  f"episodes {len(rod['episodes'])}")
            for e in rod["episodes"]:
                if e["tau_fit"] is not None:
                    print(f"   ep t={e['t_start']:.2f} dur={e['duration']:.2f} "
                          f"peak {e['peak']:.2f} tau_fit {e['tau_fit']:.3f}s "
                          f"R2 {e['r2']:.3f}")
        print(f" SUMMARY peak_spin={r['peak_spin']:.3f} max_rms={r['max_rms']:.4f} "
              f"residual={r['max_residual_rms_2s']:.4f} "
              f"episodes={r['episodes_total']} max_ep_dur={r['max_episode_duration']:.2f} "
              f"tau_median={r['tau_median']} twist_max={r['twist_max_deg']} "
              f"twist_mean={r['twist_mean_deg']} serr={r['serr_engaged_mm']} "
              f"lat={r['cube_lat_mm']} sat={r['saturation_frac']}")
    if "--json" in argv:
        print(json.dumps(results, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
