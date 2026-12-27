"""Exact static contract for scripts/extract_step_meshes.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "scripts" / "extract_step_meshes.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 5992
    assert hashlib.sha256(data).hexdigest() == (
        "f3eb784378e51eb3499dd4018e827fd413d0b13d80373ffcdc446598dd9cf5aa"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 160
    assert lines[0] == (
        '"""Extract per-link meshes from Taha\'s STEP assembly '
        "(Delta X 1.STEP)."
    )
    assert lines[20] == '"""'
    assert lines[-2] == "if __name__ == '__main__':"
    assert lines[-1] == "    main()"
    for anchor in (
        "The STEP file is the ground truth (SolidWorks 2020, AP214, Y-up, mm,",
        "  static    everything else (MainBox, lid, frame connectors, 2020",
        "  arm_i     Outer Arm + GT2_60T_8 pulley + top ArmSpring",
        "  rod_i_j   OuterArm1 (the six forearm rods)",
        "  effector  MovingBase + three bottom ArmSprings",
        "Meshes are tessellated from the STEP solids (4 mm deflection), converted",
        "to Gazebo axes (x, -z, y), centred on the delta axis (STEP x=154,",
    ):
        assert anchor in text
    imports = [
        line for line in lines
        if line.startswith(("import ", "from OCP"))
    ]
    assert imports == [
        "import math, os, struct, sys",
        "import numpy as np",
        "from OCP.STEPCAFControl import STEPCAFControl_Reader",
        "from OCP.TDocStd import TDocStd_Document",
        "from OCP.TCollection import TCollection_ExtendedString",
        "from OCP.XCAFDoc import XCAFDoc_DocumentTool",
        "from OCP.collections import Sequence_TDF_Label",
        "from OCP.TDataStd import TDataStd_Name",
        "from OCP.TDF import TDF_Label",
        "from OCP.TopAbs import TopAbs_FACE",
        "from OCP.TopExp import TopExp_Explorer",
        "from OCP.BRepMesh import BRepMesh_IncrementalMesh",
        "from OCP.BRep import BRep_Tool",
        "from OCP.TopLoc import TopLoc_Location",
        "from OCP.TopoDS import TopoDS",
    ]
    for anchor in (
        "AXIS_X, AXIS_Z, ZOFF = 154.0, 138.5, 300.0",
        "ARMS = [-60.0, 60.0, 180.0]          # Gazebo azimuths (deg)",
        "PIVOT_R, PIVOT_Z = 75.0, 58.0 + ZOFF",
        "TIP_R, TIP_Z = 203.4, 38.0 + ZOFF",
        "EFF_Z = -229.7 + ZOFF",
        '"models/DeltaFixed/meshes")',
    ):
        assert anchor in text
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == [
        "load_components", "gz", "arm_index", "origins", "write_stl", "main",
    ]
    assert re.findall(r"^    def (\w+)\(", text, flags=re.MULTILINE) == [
        "name_of", "tris_of",
    ]
    for name in ("Outer Arm", "GT2_60T_8", "ArmSpring", "OuterArm1", "MovingBase"):
        assert name in text
    for anchor in (
        "def write_stl(path, tris_mm):",
        "rec['n'] = (n / ln[:, None]).astype(np.float32); rec['v'] = T",
        "f.write(b'\\0' * 80); f.write(struct.pack('<I', len(T)))",
        "f.write(rec.tobytes())",
        "write_stl(os.path.join(OUT, k + '.stl'), T)",
    ):
        assert anchor in text
