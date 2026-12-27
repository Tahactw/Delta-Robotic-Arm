"""Exact static contract for gazebo-dynamic/results/pid_compare.csv (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "results" / "pid_compare.csv"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 371
    assert hashlib.sha256(data).hexdigest() == (
        "2076046d14dd56f7633c101c30c2cb5d2a3f72e5baaae290ac57f74198ebfc7c"
    )


def test_header_and_ordered_rows():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines == [
        "case,overshoot_pct,settling_s,ss_error_mrad,rms_error_mrad,peak_torque_nm,rms_torque_nm,saturation_pct",
        "PD_payload0.0,0.0000,0.2950,0.0000,22.4591,1.4000,0.1336,0.0333",
        "PD_payload0.05,1.1996,0.2510,-2.3992,22.3790,1.4000,0.1526,0.0333",
        "PID_payload0.0,0.9606,0.2590,-1.5431,22.4057,1.4000,0.1337,0.0333",
        "PID_payload0.05,2.0283,1.1940,-3.1812,22.4455,1.4000,0.1529,0.0333",
    ]
