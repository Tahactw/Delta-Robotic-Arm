"""Exact static contract for scripts/drive.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "drive.py"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 3009
    assert hashlib.sha256(data).hexdigest() == (
        "9ef1cad2f1caa6e69fcc14edc0784fceaf978fdbecd2a7b4ea6724aa93bc8a83"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 78
    assert lines[0] == (
        '"""Drive the three motor joints through a smooth delta trajectory.'
    )
    assert lines[16] == '"""'
    assert lines[-1] == '    print("drive done", flush=True)'
    for claim in (
        "Joint position = upper-arm pitch below horizontal (home = 8.83 deg,",
        "pivot/effector radii 259.04/(2*sqrt3)=74.8, 120/(2*sqrt3)=34.6 mm",
        "Trajectory: hold home -> two circular loops (r=40 mm) with vertical",
        "Peak speed 63 mm/s and peak accel ~100 mm/s^2,",
    ):
        assert claim in text
    assert lines[17] == "import math, os, subprocess, sys, time"
    assert lines[18] == (
        "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))"
    )
    assert lines[19] == (
        "from delta_kinematics import inverse_kinematics, EFF_HOME_Z"
    )
    constants = re.findall(r"^([A-Z0-9_]+) = (.+)$", text, flags=re.MULTILINE)
    assert constants == [
        ("HOME", "(0.0, 0.0, EFF_HOME_Z)"),
        ("THETA0", "inverse_kinematics(HOME)[0]"),
        ("DURATION", "12.0"),
        ("RATE", "30.0"),
    ]
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == [
        "_smoothstep", "target", "joint_commands",
    ]
    for anchor in (
        "if t < 1.0:",
        "if t < 9.0:",
        "amp = _smoothstep((t - 1.0) / 1.5) * _smoothstep((9.0 - t) / 1.5)",
        "ang = 2 * math.pi * 2 * u",
        "amp * 0.040 * math.cos(ang)",
        "HOME[2] + amp * 0.015 * math.sin(2 * ang)",
        "class Publisher:",
        'self.topics = [f"/delta/motor_{i}/cmd_pos" for i in (1, 2, 3)]',
        "from gz.transport13 import Node",
        "from gz.msgs10.double_pb2 import Double",
        "self.pubs = [self.node.advertise(t, Double) for t in self.topics]",
        'print(f"gz-transport bindings unavailable ({e}); using gz topic CLI", flush=True)',
        'subprocess.Popen(["gz", "topic", "-t", topic, "-m", "gz.msgs.Double",',
        '"-p", f"data: {c:.6f}"],',
        "stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)",
        'if __name__ == "__main__":',
        "if t > DURATION:",
        "pub.publish(joint_commands(t))",
        "time.sleep(max(0.0, start + (int(t * RATE) + 1) / RATE - time.time()))",
    ):
        assert anchor in text
