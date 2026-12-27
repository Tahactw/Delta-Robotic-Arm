"""Exact contract for pickplace/models/DeltaFixed/meshes/rod_3_2.obj (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes/text only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "pickplace" / "models" / "DeltaFixed" / "meshes" / "rod_3_2.obj"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 667183
    assert hashlib.sha256(data).hexdigest() == (
        "759b70fd068e511909d42083da7508afdb1a1d04167d40d3834582f180d93981"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 21993
    assert lines[0] == (
        "# Delta Robot link mesh, STEP per-component tessellation "
        "(fine 0.6mm/0.25rad), smooth normals crease 45deg"
    )
    assert lines[-1] == "f 2650//2650 2639//2639 2611//2611"
    counts = {"#": 0, "v": 0, "vn": 0, "f": 0}
    for line in lines:
        counts[line.split(" ")[0]] += 1
    assert counts == {"#": 1, "v": 6264, "vn": 6264, "f": 9464}
