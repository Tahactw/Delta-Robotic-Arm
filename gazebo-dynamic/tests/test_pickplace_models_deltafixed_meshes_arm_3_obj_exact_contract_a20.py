"""Exact contract for pickplace/models/DeltaFixed/meshes/arm_3.obj (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes/text only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "pickplace" / "models" / "DeltaFixed" / "meshes" / "arm_3.obj"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 3823183
    assert hashlib.sha256(data).hexdigest() == (
        "956dd54931cae5df22ea6bab43822fbd3c2ccadea5272a8e99a1ff516af5ee5b"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 119125
    assert lines[0] == (
        "# Delta Robot link mesh, STEP per-component tessellation "
        "(fine 0.6mm/0.25rad), smooth normals crease 45deg"
    )
    assert lines[-1] == "f 9951//9951 9807//9807 9883//9883"
    counts = {"#": 0, "v": 0, "vn": 0, "f": 0}
    for line in lines:
        counts[line.split(" ")[0]] += 1
    assert counts == {"#": 1, "v": 36820, "vn": 36820, "f": 45484}
