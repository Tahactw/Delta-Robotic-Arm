#!/usr/bin/env python3
"""Throughput / payload sweep runner for gazebo-dynamic (#6).

Two modes, kept strictly separate so analytic numbers can never be
mistaken for measurements:

  python3 scripts/sweep.py --analytic [--out results/analytic_matrix.csv]
      Analytic feasibility matrix over belt speed x cube mass x
      arrival gap (scenario.analytic_point).  No Gazebo needed.
      Every row is labelled source=analytic_model_not_gazebo.

  python3 scripts/sweep.py --gazebo [--quick] [--out results/sweep.csv]
      Real sweep on a machine with Gazebo Harmonic installed (see
      ../README.md) and the plugin built (./plugin/build.sh): for
      each point, generate the world, validate the SDF, run the
      controller headless without video, then score verified success
      from final cube poses (score_run.py) plus torque saturation /
      closure error from results/control_log.csv.  One row per point
      is written to the CSV as soon as it finishes, so a crashed
      point does not lose the rest.
      Default grid: belt 100/150/200 mm/s x mass 50/200/350/500 g,
      12 cubes, 4 colours, arrival gap 11.0 s.  The former
      recommended point (150 mm/s, 200 g, gap 4.6 s, 4 colours)
      FAILED Dash's measured gate 2026-12-24 (verified 1/20,
      dropped 19, measured cycle 7.57 s/cube vs the 4.28 s
      move-phase estimate), so it is withdrawn.  The 20-cube /
      gap 9.0 s point then verified only 16/20 measured (cycle
      8.73 s/cube, stacking past joint limits) and is also
      withdrawn.  --quick runs only the verified operating
      point (100 mm/s, 50 g, gap 11.0 s, 12 cubes, 3 colours;
      measured-verified 12/12 by Dash's gate 2026-12-25,
      cycle 10.36 s/cube, saturation 0.79%).
      Preflight (#57): every gazebo point is checked against
      scenario.analytic_point and the stacking bound before
      Gazebo launches; analytically infeasible or over-stacked
      points are recorded as skipped_infeasible_preflight
      instead of burning a measured run on a point already
      known to fail (the repair 1-3 failure mode).  --force
      overrides, for deliberately probing a boundary.
      Seed checks first:
      SEED=7 ./run.sh and SEED=42 ./run.sh must stay 6/6 verified.
"""
import argparse
import csv
import itertools
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scenario as sc_mod  # noqa: E402
import score_run  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BELTS = (0.100, 0.150, 0.200)
MASSES_G = (50, 200, 350, 500)
GAPS = (4.6, 7.57, 9.0, 11.0)  # 4.6/9.0 = measured-failed points


def write_csv(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    fields = list(rows[0].keys()) if rows else []
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def analytic(out):
    rows = [sc_mod.analytic_point(belt, mass, gap)
            for belt, mass, gap in itertools.product(BELTS, MASSES_G, GAPS)]
    write_csv(out, rows)
    feasible = [r for r in rows if r["feasible_analytic"]]
    print(f"analytic feasible: {len(feasible)}/{len(rows)} points; "
          "binding constraint below the measured 8.73 s effective "
          "cycle is the controller cycle at every belt speed/mass "
          "(4.28 s was the move-phase sum only).")
    return 0


def preflight_point(belt, mass_g, gap, cubes, n_colors):
    """Reasons a point must not launch Gazebo, [] if it may.

    Analytic feasibility (jittered gap vs measured cycle, pick
    window, suction, torque) plus the stacking bound: more than
    MAX_CLAIMED_PER_COLOR cubes/colour stacks to layer >= 2,
    whose place points command q past Q_MIN (measured 16/20,
    Dash 2026-12-25).  Scenario construction also validates
    every commanded slot point.  Pure python, no Gazebo, so the
    seed 7/42 default scene is untouched.
    """
    reasons = []
    row = sc_mod.analytic_point(belt, mass_g, gap)
    if not row["feasible_analytic"]:
        reasons.append(row["binding_constraints"])
    per_color = -(-cubes // n_colors)
    if per_color > sc_mod.MAX_CLAIMED_PER_COLOR:
        reasons.append(
            f"stacking_{per_color}_per_color_over_"
            f"{sc_mod.MAX_CLAIMED_PER_COLOR}_layer1_max")
    try:
        sc_mod.Scenario({"CUBES": str(cubes), "BELT_SPEED": str(belt),
                         "N_COLORS": str(n_colors),
                         "CUBE_MASS_G": str(mass_g),
                         "ARRIVAL_GAP_S": str(gap)})
    except ValueError as exc:
        reasons.append(f"scenario_invalid: {exc}")
    return reasons


def run_point(belt, mass_g, gap, seed, cubes, timeout_s, n_colors=4,
              force=False):
    sc = sc_mod.Scenario({"SEED": str(seed), "CUBES": str(cubes),
                          "BELT_SPEED": str(belt),
                        "N_COLORS": str(n_colors),
                          "CUBE_MASS_G": str(mass_g),
                          "ARRIVAL_GAP_S": str(gap)})
    env = dict(os.environ)
    env.update(sc.env())
    row = {"source": "gazebo_final_poses", "seed": seed,
           "belt_speed_mm_s": round(belt * 1000), "cube_mass_g": mass_g,
           "arrival_gap_s": gap, "cubes": cubes,
           "n_colors": n_colors, "status": "error",
           "verified": "", "verified_pct": "", "failures": "",
           "sim_time_s": "", "cycle_s_per_cube": "",
           "torque_saturation_pct": "", "closure_error_mm": "",
           "wall_s": ""}
    start = time.time()
    if not force:
        reasons = preflight_point(belt, mass_g, gap, cubes, n_colors)
        if reasons:
            row.update(status="skipped_infeasible_preflight",
                       failures=";".join(reasons)[:300],
                       wall_s=round(time.time() - start, 1))
            print(row, flush=True)
            return row
    try:
        manifest = sc.manifest()
        os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
        with open(os.path.join(ROOT, "results",
                               "scenario_manifest.json"), "w") as fh:
            json.dump(manifest, fh, indent=1)
        subprocess.run([sys.executable, "scripts/gen_world.py",
                        "--seed", str(seed), "--cubes", str(cubes)],
                       cwd=ROOT, env=env, check=True,
                       capture_output=True, text=True)
        subprocess.run(["gz", "sdf", "-k", "worlds/pickplace.sdf"],
                       cwd=ROOT, env=env, check=True,
                       capture_output=True, text=True)
        subprocess.run([sys.executable, "scripts/main.py",
                        "--seed", str(seed), "--cubes", str(cubes),
                        "--belt", str(belt), "--no-video"],
                       cwd=ROOT, env=env, check=True,
                       capture_output=True, text=True,
                       timeout=timeout_s)
        with open(os.path.join(ROOT, "results",
                               "run_result.json")) as fh:
            summary = json.load(fh)
        result = score_run.score(
            summary, manifest,
            os.path.join(ROOT, "results", "control_log.csv"))
        row.update(status="ok", verified=result["verified"],
                   verified_pct=result["verified_pct"],
                   failures=json.dumps(result["failures"]),
                   sim_time_s=result["sim_time_s"],
                   cycle_s_per_cube=result["cycle_s_per_cube"],
                   torque_saturation_pct=result["torque_saturation_pct"],
                   closure_error_mm=result["closure_error_mm"])
    except Exception as exc:  # keep sweeping; record honestly
        row["failures"] = f"{type(exc).__name__}: {exc}"[:300]
    row["wall_s"] = round(time.time() - start, 1)
    print(row, flush=True)
    return row


def gazebo(args):
    if args.quick:
        r = sc_mod.REGATE
        points = [(r["belt_speed"], r["mass_g"], r["arrival_gap_s"],
                   r["n_colors"], r["cubes"])]
    else:
        points = [(b, m, args.gap, args.colors, args.cubes)
                  for b, m in itertools.product(BELTS, MASSES_G)]
    rows = []
    for belt, mass, gap, colors, cubes in points:
        rows.append(run_point(belt, mass, gap, args.seed, cubes,
                              args.timeout, n_colors=colors,
                              force=args.force))
        write_csv(args.out, rows)  # checkpoint after every point
    ok = [r for r in rows if r["status"] == "ok"]
    if ok:
        best = max(ok, key=lambda r: (r["verified_pct"],
                                      r["belt_speed_mm_s"],
                                      r["cube_mass_g"]))
        print("best measured point:", best)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--analytic", action="store_true")
    ap.add_argument("--gazebo", action="store_true")
    ap.add_argument("--quick", action="store_true",
                    help="gazebo mode: only the verified operating "
                         "point (100 mm/s, 50 g, gap 11.0 s, "
                         "12 cubes, 3 colours, 12/12 measured "
                         "Dash 2026-12-25)")
    ap.add_argument("--force", action="store_true",
                    help="gazebo mode: run points even when "
                         "preflight calls them infeasible")
    ap.add_argument("--gap", type=float, default=11.0)
    ap.add_argument("--colors", type=int, default=4, choices=(3, 4))
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--cubes", type=int, default=12)
    ap.add_argument("--timeout", type=int, default=1500)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    if args.analytic == args.gazebo:
        ap.error("choose exactly one of --analytic / --gazebo")
    if args.out is None:
        args.out = os.path.join(
            ROOT, "results",
            "analytic_matrix.csv" if args.analytic else "sweep.csv")
    return analytic(args.out) if args.analytic else gazebo(args)


if __name__ == "__main__":
    sys.exit(main())
