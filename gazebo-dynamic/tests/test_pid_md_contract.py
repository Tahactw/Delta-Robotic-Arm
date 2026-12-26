"""Static contract for gazebo-dynamic/PID.md vs pid_compare.json (#388).

Read-only text/JSON parsing. No Octave, no Gazebo, no simulation.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PID_MD = ROOT / "gazebo-dynamic/PID.md"
SRC = ROOT / "gazebo-dynamic/results/pid_compare.json"


def _text():
    return PID_MD.read_text(encoding="utf-8")


def test_tuning_identical_except_ki():
    t = _text()
    gains = json.loads(SRC.read_text())["gains"]
    assert gains == {"kp": 8.0, "kd": 0.55, "ki_pid": 1.2,
                     "ki_pd": 0.0, "cap_nm": 1.4}
    assert "`kp=8, kd=0.55, ki=1.2`" in t
    assert "**PD = same everything, `ki=0`**" in t
    assert "integral clamp ±0.03" in t
    assert "hard cap 1.40 N·m" in t


def test_ki_sweep_series_exact():
    t = _text()
    sweep = json.loads(SRC.read_text())["ki_sweep_payload"]
    assert [s["ki"] for s in sweep] == [0.0, 0.3, 0.6, 1.2, 2.4, 4.8]
    overshoot = " / ".join(f"{s['overshoot_pct']:.2f}" for s in sweep)
    settling = " / ".join(f"{s['settling_s']:.3f}" for s in sweep)
    assert overshoot in t, overshoot
    assert settling in t, settling


def test_bench_vs_measured_distinction():
    t = _text()
    assert "deterministic step bench" in t
    assert "treat as a controller bench" in t
    assert "PD seed 42 | interrupted by VM restart, not claimed" in t
    # bench numbers must not be presented as Gazebo-measured
    assert "bench Gazebo-measured" not in t
