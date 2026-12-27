"""Exact static contract for ros2/delta_description/urdf/delta.urdf.xacro (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "ros2" / "delta_description" / "urdf" / "delta.urdf.xacro"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 4810
    assert hashlib.sha256(data).hexdigest() == (
        "e315734df3cfc7d959802a9d47cc6bdc45998e2c1b4f8e2c0015f1ed81b6eb65"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 109
    assert lines[0] == '<?xml version="1.0"?>'
    assert lines[-1] == "</robot>"
    props = re.findall(r'<xacro:property name="(\w+)" value="([^"]+)"/>', text)
    assert props == [
        ("Rb", "0.07465"), ("Rp", "0.0347"), ("L1", "0.1299"),
        ("L2", "0.3157"), ("ZB", "0.62"),
    ]
    arms = re.findall(r'<xacro:arm i="(\d)" phi="([^"]+)"/>', text)
    assert arms == [
        ("0", "1.5707963"), ("1", "3.6651914"), ("2", "5.7595865"),
    ]
    assert '<limit lower="-0.9" upper="1.9" effort="1.40" velocity="8.0"/>' in text
    motors = re.findall(r'<joint name="(motor\d)">', text)
    assert motors == ["motor0", "motor1", "motor2"]
