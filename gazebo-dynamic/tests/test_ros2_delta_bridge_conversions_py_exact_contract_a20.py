"""Exact static contract for ros2/delta_bridge/delta_bridge/conversions.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "ros2" / "delta_bridge" / "delta_bridge" / "conversions.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5947
    assert hashlib.sha256(data).hexdigest() == (
        "6f81e4a4d768351a3f56bbd7bb37d8b91c0240e857f36ecad4800ee6c3c45ab4"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 143
    assert lines[0] == (
        '"""Pure ROS2<->Gazebo bridge conversions for the Delta robot (#85).'
    )
    assert lines[-1] == "    return v"
    anchors = [
        "import math",
        'JOINT_NAMES = ("motor0", "motor1", "motor2")',
        "Q_MIN, Q_MAX = -0.9, 1.9",
        "TORQUE_CAP_NM = 1.40",
        "MAX_NAME_LEN = 64",
        "BELT_MIN, BELT_MAX = -1.0, 1.0",
        'BELT_GZ_TOPIC = "/model/conveyor/link/belt/track_cmd_vel"',
    ]
    positions = [text.index(anchor) for anchor in anchors]
    assert positions == sorted(positions)
    functions = re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE)
    assert functions == [
        "validate_joint_cmd", "trajectory_point_cmd", "sanitize_label",
        "joint_cmd_vector3d", "clamp_torque", "suction_cmd",
        "phase_cmd", "validate_belt_cmd",
    ]
