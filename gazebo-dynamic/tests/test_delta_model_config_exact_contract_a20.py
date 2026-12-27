"""Exact static contract for models/Delta/model.config (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import xml.etree.ElementTree as ET

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "Delta" / "model.config"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 250
    assert hashlib.sha256(data).hexdigest() == (
        "0cabe383f69bbf551bffa678d3e7e7ec6e30362c33e43a71c94d64c681c51667"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 8
    assert lines[0] == "<?xml version='1.0' encoding='utf-8'?>"
    assert lines[1] == "<model>"
    assert lines[-1] == "</model>"
    root = ET.fromstring(SRC.read_bytes())
    assert root.tag == "model"
    assert [child.tag for child in root] == [
        "name", "author", "version", "sdf", "description",
    ]
    values = {child.tag: child.text for child in root}
    assert values == {
        "name": "Delta",
        "author": "ACDC4Robot",
        "version": "1.0.0",
        "sdf": "Delta.sdf",
        "description": "Description about the robot model",
    }
    assert root.find("sdf").attrib == {"version": "1.7"}
