"""Exact static contract for gazebo-dynamic/scripts/score_run.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "score_run.py"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5029
    assert hashlib.sha256(data).hexdigest() == (
        "90f1a16f1780c3d7ca5b49c796bceb18b6d9d8f53c0d98dec18d98dbdb387665"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 124
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[1] == (
        '"""Score a finished gazebo-dynamic run from final cube poses '
        "only (#6)."
    )
    assert lines[17] == '"""'
    assert lines[-2:] == [
        'if __name__ == "__main__":',
        "    sys.exit(main(sys.argv))",
    ]
    for anchor in (
        "Failure classes: wrong_box, missed_pick (still on / past the belt),",
        "dropped (off the belt, not in any bin), stacked_out_of_bounds (over",
        "is supplied; otherwise null, never invented.",
    ):
        assert anchor in text
    assert lines[18:26] == [
        "import csv",
        "import json",
        "import os",
        "import sys",
        "",
        "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))",
        "import scenario as sc_mod  # noqa: E402",
        "",
    ]
    assert re.findall(r"^def (\w+)\(([^)]*)\)", text, flags=re.MULTILINE) == [
        ("classify", "cube, pose, boxes, layers=3"),
        ("control_log_metrics", "path"),
        ("score", "summary, manifest, control_log=None"),
        ("main", "argv"),
    ]
    for anchor in (
        '        return "missing_pose"',
        '        inner = box["width_m"] / 2.0 - sc_mod.BOX_WALL_T',
        "            lo = sc_mod.BOX_FLOOR_TOP_Z - 0.016",
        "            hi = sc_mod.BOX_FLOOR_TOP_Z + max(2.85, layers - 0.15) * size",
        '                return "verified" if color == cube["color"] else "wrong_box"',
        '    if abs(y) < 0.10 and abs(z - (sc_mod.BELT_TOP_Z + size / 2.0)) < 0.02:',
        '        return "missed_pick"',
        '    return "dropped"',
        "    if not path or not os.path.exists(path):",
        "            if any(abs(float(row[k])) >= 1.399",
        '                   for k in ("tau0", "tau1", "tau2")):',
        '            closure_max = max(closure_max, float(row["closure_mm"]))',
        "    return round(100.0 * sat / total, 2), round(closure_max, 2)",
        "    layers = -(-max(per_color.values(), default=0)",
        '        per_cube[cube["name"]] = {"color": cube["color"], "class": cls,',
        "    sat_pct, closure_mm = control_log_metrics(control_log)",
        '        "verified_pct": round(100.0 * verified / n, 1) if n else 0.0,',
        '        "torque_saturation_pct": sat_pct,',
        '        "closure_error_mm": closure_mm,',
        '        os.path.join(root, "results", "run_result.json")',
        '        os.path.join(root, "results", "scenario_manifest.json")',
        '        os.path.join(root, "results", "control_log.csv")',
        "    print(json.dumps(score(summary, manifest, log_path), indent=2))",
        "    return 0",
    ):
        assert anchor in lines
    result_keys = re.findall(
        r'^        "(\w+)":', text, flags=re.MULTILINE
    )
    assert result_keys == [
        "cubes", "verified", "verified_pct", "failures", "sim_time_s",
        "cycle_s_per_cube", "torque_saturation_pct", "closure_error_mm",
        "per_cube",
    ]
