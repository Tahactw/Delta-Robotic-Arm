"""Exact static contract for gazebo-dynamic/scripts/pid_compare.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "scripts" / "pid_compare.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 7369
    assert hashlib.sha256(data).hexdigest() == (
        "d69aa417514b13c060c02f9c3f114b81218ce88230369977c90bd3445cc5acf6"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 169
    assert lines[0] == '"""PID vs PD comparison (PID-A, issue #73).'
    assert lines[21] == '"""'
    assert lines[-2:] == ['if __name__ == "__main__":', "    main()"]
    for anchor in (
        "Two layers, same gains everywhere (kp=8, kd=0.55; PID ki=1.2, PD ki=0;",
        "cap 1.40 N*m, integral clamp/conditional integration as in plugin):",
        "1. Deterministic single-joint step bench (this script, no Gazebo):",
        "2. Gazebo control_log.csv parsing (--log LABEL=path): per-run and",
        "Outputs: results/pid_compare.json, results/pid_compare.csv,",
    ):
        assert anchor in text
    assert lines[22:25] == [
        "import argparse, csv, json, math, os, sys",
        "sys.path.insert(0, os.path.dirname(__file__))",
        "from control import TorqueController, FeedforwardParams, TORQUE_CAP_NM",
    ]
    for anchor in (
        "KP, KD, KI_PID = 8.0, 0.55, 1.2",
        "DAMPING, FRICTION = 0.02, 0.011      # gen_world motor axis dynamics",
        "Q_START, Q_STEP, T_END, DT = 0.24, 0.20, 3.0, 0.001",
        "INTEGRAL_CLAMP = 0.03                # plugin integ_ clamp",
    ):
        assert anchor in lines
    assert re.findall(r"^def (\w+)\(([^)]*)\)", text, flags=re.MULTILINE) == [
        ("plant_coeffs", "payload_kg"),
        ("run_step", "ki, payload_kg"),
        ("parse_gazebo_log", "path"),
        ("main", ""),
    ]
    assert "    def stats(sel):" in lines
    for key in (
        '"ki"', '"payload_kg"', '"overshoot_pct"', '"settling_s"',
        '"ss_error_mrad"', '"rms_error_mrad"', '"peak_torque_nm"',
        '"rms_torque_nm"', '"saturation_pct"',
        '"samples"', '"track_err_mean_mrad"', '"track_err_max_mrad"',
        '"torque_peak_nm"', '"torque_rms_nm"', '"closure_mean_mm"',
        '"closure_max_mm"', '"all"', '"no_payload"', '"payload"',
        '"gains"', '"bench_step"', '"ki_sweep_payload"', '"gazebo"',
    ):
        assert key in text
    for anchor in (
        "    ctl = TorqueController(KP, KD, ki=ki, cap=TORQUE_CAP_NM)",
        "        tau = ctl.step(err, -qd, ff, DT)",
        "    band = 0.02 * Q_STEP",
        '    ap.add_argument("--log", action="append", default=[],',
        '    ap.add_argument("--out-dir", default="results")',
        "    for name, ki in ((\"PD\", 0.0), (\"PID\", KI_PID)):",
        "             for ki in (0.0, 0.3, 0.6, 1.2, 2.4, 4.8)]",
        '    with open(os.path.join(args.out_dir, "pid_compare.json"), "w") as f:',
        '    with open(os.path.join(args.out_dir, "pid_compare.csv"), "w",',
        "    matplotlib.use(\"Agg\")",
        "    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)",
        '    fig.savefig(os.path.join(args.out_dir, "pid_compare.png"), dpi=130)',
        "    print(json.dumps(out, indent=2))",
    ):
        assert anchor in lines
