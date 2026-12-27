"""Exact static contract for gazebo-dynamic/scripts/suction_tightness.py.

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "scripts" / "suction_tightness.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5660
    assert hashlib.sha256(data).hexdigest() == (
        "8b92d1b652adf2396b56afab89f10d4f45f7bae1bba05c3b60c62054591bd553"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 115
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[1] == (
        '"""Independent tight-suction gate for Delta pick/transport/place logs.'
    )
    assert lines[18] == '"""'
    assert lines[-2:] == [
        'if __name__ == "__main__":',
        "    sys.exit(main())",
    ]
    for anchor in (
        "Reads results/control_log_seed{7,42}.csv + run_result_seed{7,42}.json and",
        "Exit codes: 0 = gate PASS, 1 = gate FAIL, 2 = no usable data.",
        "Stdlib only. Agent 16, Issue #74.",
    ):
        assert anchor in text
    assert lines[19:21] == [
        "import argparse, csv, json, statistics, sys",
        "from pathlib import Path",
    ]
    for anchor in (
        "ENGAGE_MM = 28.0",
        "SPRING_K = 180.0   # N/m, target/baseline law; merged lateral 900 is DEFECT #120",
        "CAP_N = 8.0        # suction force cap at validated 50 g default",
        "WEIGHT_N = 0.05 * 9.81",
    ):
        assert anchor in lines
    assert re.findall(r"^def (\w+)\(([^)]*)\)", text, flags=re.MULTILINE) == [
        ("episodes", "rows"),
        ("p95", "values"),
        ("analyse_seed", "log_path, result_path"),
        ("self_test", ""),
        ("main", "argv=None"),
    ]
    for anchor in (
        '        if r.get("suction") == "1":',
        "    return s[min(len(s) - 1, int(0.95 * len(s)))]",
        "        eng = next((j for j, v in enumerate(serr) if 0 <= v < ENGAGE_MM), None)",
        '            "excursions_over_28mm": sum(v >= ENGAGE_MM for v in post),',
        '    out["pass"] = out["all_engaged"] and out["no_drop_proxy"] and out["all_placed"]',
        '    print("self-test PASS")',
        '    ap.add_argument("--seeds", default="7,42")',
        '    ap.add_argument("--self-test", action="store_true")',
        "            return 2",
        "    return 0 if ok else 1",
    ):
        assert anchor in lines
