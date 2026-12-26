#!/usr/bin/env python3
"""Independent tight-suction gate for Delta pick/transport/place logs.

Reads results/control_log_seed{7,42}.csv + run_result_seed{7,42}.json and
proves, per seed: every commanded suction episode engaged (serr < 28 mm,
the plugin latch threshold), no episode ended separated (serr >= 28 mm at
release = drop proxy), and every cube ended sorted+verified in its box.
Reports post-engagement serr (cup-target to cube-centre distance) mean/p95/
max and excursions beyond 28 mm as slip/lag evidence. Prefer the
engaged/suction_force_n columns when present (32-column log) for latch and
force-saturation evidence; this gate still reports the spring-term proxy
k*serr (k=180 N/m target/baseline law only) vs the 8 N cap, labelled as
such. Merged plugin lateral k900/c30 is DEFECT #120 pending Option A
alignment to 180/10 (Dash/A4); physical gate debt (compile + seed 7/42
serr/lateral/engaged/force, sorted/verified 6/6) remains open.

Exit codes: 0 = gate PASS, 1 = gate FAIL, 2 = no usable data.
Stdlib only. Agent 16, Issue #74.
"""
import argparse, csv, json, statistics, sys
from pathlib import Path

ENGAGE_MM = 28.0
SPRING_K = 180.0   # N/m, target/baseline law; merged lateral 900 is DEFECT #120
CAP_N = 8.0        # suction force cap at validated 50 g default
WEIGHT_N = 0.05 * 9.81

def episodes(rows):
    eps, cur = [], []
    for r in rows:
        if r.get("suction") == "1":
            cur.append(r)
        elif cur:
            eps.append(cur); cur = []
    if cur:
        eps.append(cur)
    return eps

def p95(values):
    s = sorted(values)
    return s[min(len(s) - 1, int(0.95 * len(s)))]

def analyse_seed(log_path, result_path):
    rows = list(csv.DictReader(Path(log_path).open()))
    result = json.loads(Path(result_path).read_text())
    eps = episodes(rows)
    out = {"seed": result.get("seed"), "episodes": len(eps),
           "cubes": result.get("cubes"), "sorted": result.get("sorted"),
           "verified": result.get("verified"), "per_episode": []}
    for i, ep in enumerate(eps):
        serr = [float(r["serr"]) * 1000.0 for r in ep]
        eng = next((j for j, v in enumerate(serr) if 0 <= v < ENGAGE_MM), None)
        post = serr[eng:] if eng is not None else []
        out["per_episode"].append({
            "episode": i, "engaged": eng is not None,
            "post_mean_mm": round(statistics.mean(post), 2) if post else None,
            "post_p95_mm": round(p95(post), 2) if post else None,
            "post_max_mm": round(max(post), 2) if post else None,
            "excursions_over_28mm": sum(v >= ENGAGE_MM for v in post),
            "release_serr_mm": round(serr[-1], 2),
            "spring_proxy_max_n": round(SPRING_K * max(post) / 1000.0, 2) if post else None,
        })
    out["all_engaged"] = all(e["engaged"] for e in out["per_episode"]) and bool(eps)
    out["no_drop_proxy"] = all(e["release_serr_mm"] < ENGAGE_MM for e in out["per_episode"])
    out["all_placed"] = (out["sorted"] == out["verified"] == out["cubes"]
                         and out["episodes"] == out["cubes"])
    out["pass"] = out["all_engaged"] and out["no_drop_proxy"] and out["all_placed"]
    return out

def self_test():
    import tempfile, os
    with tempfile.TemporaryDirectory() as d:
        log = Path(d) / "log.csv"; res = Path(d) / "res.json"
        log.write_text("t,suction,serr\n0,0,-1\n1,1,0.020\n2,1,0.005\n3,1,0.002\n4,0,-1\n")
        res.write_text(json.dumps({"seed": 1, "cubes": 1, "sorted": 1, "verified": 1}))
        a = analyse_seed(log, res)
        assert a["pass"] and a["episodes"] == 1 and a["per_episode"][0]["post_max_mm"] == 20.0, a
        log.write_text("t,suction,serr\n0,1,0.050\n1,1,0.040\n2,0,-1\n")
        assert not analyse_seed(log, res)["pass"]
    print("self-test PASS")
    return 0

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", default=str(Path(__file__).resolve().parent.parent / "results"))
    ap.add_argument("--seeds", default="7,42")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)
    if args.self_test:
        return self_test()
    base = Path(args.results_dir)
    reports = []
    for seed in [s.strip() for s in args.seeds.split(",") if s.strip()]:
        log, res = base / f"control_log_seed{seed}.csv", base / f"run_result_seed{seed}.json"
        if not log.exists() or not res.exists():
            print(f"seed {seed}: missing {log} or {res}", file=sys.stderr)
            return 2
        reports.append(analyse_seed(log, res))
    for r in reports:
        print(f"seed {r['seed']}: episodes={r['episodes']} cubes={r['cubes']} "
              f"sorted={r['sorted']} verified={r['verified']} "
              f"all_engaged={r['all_engaged']} no_drop_proxy={r['no_drop_proxy']}")
        for e in r["per_episode"]:
            print(f"  ep{e['episode']}: serr post-engage mean={e['post_mean_mm']}mm "
                  f"p95={e['post_p95_mm']}mm max={e['post_max_mm']}mm "
                  f">28mm={e['excursions_over_28mm']} release={e['release_serr_mm']}mm "
                  f"spring-proxy-max={e['spring_proxy_max_n']}N (cap {CAP_N}N, weight {WEIGHT_N:.2f}N)")
    ok = all(r["pass"] for r in reports)
    print("RESULT:", "PASS adhesion held every episode, no drop proxy, all cubes placed"
          if ok else "FAIL see per-seed lines above")
    print("NOTE: prefer engaged/suction_force_n columns when present (32-col log); spring proxy k=180 is target/baseline only, merged k900/c30 DEFECT #120, excludes damping+gravity-comp vectors.")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
