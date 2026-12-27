"""Exact static contract for gazebo-dynamic/results/control_log_seed7.csv (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "results" / "control_log_seed7.csv"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 352439
    assert hashlib.sha256(data).hexdigest() == (
        "a8de3be0240078f321aba99edada4c74fa57724f42d21262f50aa175aff50940"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3143
    assert lines[0] == "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm"
    assert lines[1] == (
        "0.001,0.103656,0.103656,0.103656,-0.29839,-0.29839,-0.29839,"
        "0,0,0.3539,0,-1,1.38778e-14"
    )
    assert lines[-1] == (
        "33.542,0.078433,0.0801423,0.0843811,-0.160859,-0.143205,"
        "-0.123319,-0.000436519,0.00042944,0.343085,0,-1,0.0815941"
    )
