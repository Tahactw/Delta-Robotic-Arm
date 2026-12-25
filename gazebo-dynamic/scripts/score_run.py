#!/usr/bin/env python3
"""Score a finished gazebo-dynamic run from final cube poses only (#6).

`verified` means the cube's final ground-truth pose is inside its own
colour bin (inner XY bounds, resting between the bin floor and the
top stacked layer the stream places -- main.py places two slots
per layer, so 20 cubes stack to layer 3 at 4 colours and layer 4
at 3 colours; a cube perched above that does not count).  Controller counters are never trusted: they
increment on release, wherever the cube lands.  This matches the
in-run check in main.py (0.21 < z < 0.34 at the default 40 mm size)
and extends it to any scenario size/colour count.

Failure classes: wrong_box, missed_pick (still on / past the belt),
dropped (off the belt, not in any bin), stacked_out_of_bounds (over
its bin but too high/low), missing_pose.  Torque saturation and
loop-closure error are computed from results/control_log.csv when it
is supplied; otherwise null, never invented.
"""
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scenario as sc_mod  # noqa: E402


def classify(cube, pose, boxes, layers=3):
    """cube: manifest entry; pose: [x,y,z] or None; boxes: manifest boxes."""
    if pose is None:
        return "missing_pose"
    x, y, z = pose
    size = cube["size_m"]
    for color, box in boxes.items():
        inner = box["width_m"] / 2.0 - sc_mod.BOX_WALL_T
        if abs(x - box["x"]) <= inner and abs(y - box["y"]) <= inner:
            # Layer-1 centre is floor_top + size/2; allow up to the
            # top layer this stream places (two slots/layer) plus
            # settling slack, never below the legacy third-layer hi.
            lo = sc_mod.BOX_FLOOR_TOP_Z - 0.016
            hi = sc_mod.BOX_FLOOR_TOP_Z + max(2.85, layers - 0.15) * size
            if lo <= z <= hi:
                return "verified" if color == cube["color"] else "wrong_box"
            return "stacked_out_of_bounds" if color == cube["color"] \
                else "wrong_box"
    # Not in any bin.  At belt height over the belt = never picked;
    # anything else = dropped during carry.
    if abs(y) < 0.10 and abs(z - (sc_mod.BELT_TOP_Z + size / 2.0)) < 0.02:
        return "missed_pick"
    return "dropped"


def control_log_metrics(path):
    """Torque saturation % and closure error from the plugin log."""
    if not path or not os.path.exists(path):
        return None, None
    sat = total = 0
    closure_max = 0.0
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            total += 1
            if any(abs(float(row[k])) >= 1.399
                   for k in ("tau0", "tau1", "tau2")):
                sat += 1
            closure_max = max(closure_max, float(row["closure_mm"]))
    if not total:
        return None, None
    return round(100.0 * sat / total, 2), round(closure_max, 2)


def score(summary, manifest, control_log=None):
    """summary: main.py results/run_result.json; manifest: scenario."""
    final = summary.get("final", {})
    boxes = manifest["boxes"]
    per_color = {}
    for cube in manifest["stream"]:
        per_color[cube["color"]] = per_color.get(cube["color"], 0) + 1
    layers = -(-max(per_color.values(), default=0)
               // len(sc_mod.SLOT_XY))
    per_cube, counts = {}, {}
    for cube in manifest["stream"]:
        entry = final.get(cube["name"])
        pose = entry.get("pos") if isinstance(entry, dict) else entry
        cls = classify(cube, pose, boxes, layers)
        per_cube[cube["name"]] = {"color": cube["color"], "class": cls,
                                  "final_pose": pose}
        counts[cls] = counts.get(cls, 0) + 1
    n = len(manifest["stream"])
    verified = counts.get("verified", 0)
    sim_time = summary.get("sim_time")
    sat_pct, closure_mm = control_log_metrics(control_log)
    return {
        "cubes": n,
        "verified": verified,
        "verified_pct": round(100.0 * verified / n, 1) if n else 0.0,
        "failures": {k: v for k, v in sorted(counts.items())
                     if k != "verified"},
        "sim_time_s": sim_time,
        "cycle_s_per_cube": round(sim_time / n, 2)
        if sim_time and n else None,
        "torque_saturation_pct": sat_pct,
        "closure_error_mm": closure_mm,
        "per_cube": per_cube,
    }


def main(argv):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    summary_path = argv[1] if len(argv) > 1 else \
        os.path.join(root, "results", "run_result.json")
    manifest_path = argv[2] if len(argv) > 2 else \
        os.path.join(root, "results", "scenario_manifest.json")
    log_path = argv[3] if len(argv) > 3 else \
        os.path.join(root, "results", "control_log.csv")
    with open(summary_path) as fh:
        summary = json.load(fh)
    with open(manifest_path) as fh:
        manifest = json.load(fh)
    print(json.dumps(score(summary, manifest, log_path), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
