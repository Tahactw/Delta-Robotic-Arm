"""Exact static contract for models/DeltaFixed/model.config (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import xml.etree.ElementTree as ET

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "DeltaFixed" / "model.config"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 487
    assert hashlib.sha256(data).hexdigest() == (
        "9d3046a8ae4f79f806ca1055bbf964c8f0be3098a273687c4fa01f68e2f509db"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 8
    assert lines[0] == '<?xml version="1.0"?>'
    assert lines[1] == "<model>"
    assert lines[-1] == "</model>"
    root = ET.fromstring(SRC.read_bytes())
    assert root.tag == "model"
    assert [child.tag for child in root] == [
        "name", "version", "sdf", "author", "description",
    ]
    assert root.findtext("name") == "DeltaFixed"
    assert root.findtext("version") == "3.0.0"
    sdf = root.find("sdf")
    assert sdf.attrib == {"version": "1.10"}
    assert sdf.text == "model.sdf"
    assert root.findtext("author/name") == "Dash — Squad 1 Leader"
    assert root.findtext("description") == (
        "Delta robot built from the STEP assembly (Delta X 1.STEP): "
        "meshes tessellated from STEP solids (static frame/MainBox/"
        "gearboxes/steppers, Outer Arms, OuterArm1 rods, MovingBase), "
        "anchors measured from the STEP, 3 actuated revolute joints, "
        "6 universal-jointed forearm rods."
    )
