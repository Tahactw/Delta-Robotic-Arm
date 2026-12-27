"""Exact static contract for ros2/delta_bridge/delta_bridge/bridge_node.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "ros2" / "delta_bridge" / "delta_bridge" / "bridge_node.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5174
    assert hashlib.sha256(data).hexdigest() == (
        "6ea555d8f190cdb54066ec6e489608e892faf24507f8fc87524cd544db306780"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 120
    assert lines[0] == (
        '"""ROS2 -> Gazebo transport bridge node for the Delta robot (#85).'
    )
    assert lines[-1] == "    main()"
    assert lines[-2] == 'if __name__ == "__main__":'
    top_imports = [line for line in lines if line.startswith("from .conversions")]
    assert len(top_imports) == 2
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == ["main"]
    assert re.findall(r"^    class (\w+)\(", text, flags=re.MULTILINE) == [
        "DeltaBridge"
    ]
    topics = re.findall(
        r'(?:advertise|create_subscription)\([^)]*?"([^"]+)"', text
    )
    assert topics == [
        "/delta/joint_cmd", "/delta/suction", "/delta/phase", "/delta/estop",
        "/delta/joint_cmd", "/delta/trajectory", "/delta/suction_cmd",
        "/delta/phase_cmd", "/delta/estop", "/delta/belt_cmd_vel",
    ]
    for guard in (
        "validate_joint_cmd(msg.data)",
        "trajectory_point_cmd(",
        "suction_cmd(msg.data)",
        "phase_cmd(msg.data)",
        "validate_belt_cmd(msg.data)",
    ):
        assert guard in text
    assert text.count("except ValueError as e:") == 5
