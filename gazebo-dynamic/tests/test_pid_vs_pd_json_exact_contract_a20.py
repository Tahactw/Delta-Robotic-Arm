"""Exact static contract for gazebo-dynamic/results/pid_pd/pid_vs_pd.json (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import json
import pathlib

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "results" / "pid_pd" / "pid_vs_pd.json"
)

METRIC_KEYS = [
    "samples",
    "error_rms_rad",
    "error_mean_abs_rad",
    "error_max_abs_rad",
    "error_final_rad",
    "torque_rms_nm",
    "torque_peak_nm",
    "torque_integral_abs_nm_s",
    "saturation_percent",
    "settling_time_s",
    "overshoot_percent",
]


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 962
    assert hashlib.sha256(data).hexdigest() == (
        "917b4f915caa2d9dc2fcfc1264d1c0d3188520917d5248adcbfa7d06574e8a68"
    )


def test_ordered_keys_and_note():
    doc = json.loads(SRC.read_text(encoding="utf-8"))
    assert list(doc.keys()) == ["note", "pid", "pd"]
    assert list(doc["pid"].keys()) == METRIC_KEYS
    assert list(doc["pd"].keys()) == METRIC_KEYS
    assert doc["note"] == (
        "ANALYTIC step 0.2 rad, disturbance 0.1 N*m, kp=8.0 kd=0.55 "
        "cap=1.4 — not Gazebo-measured"
    )
