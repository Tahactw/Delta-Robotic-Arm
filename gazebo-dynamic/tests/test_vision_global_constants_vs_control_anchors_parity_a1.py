"""Static parity contract (#1310): vision.py global constant names vs
CONTROL.md vision anchors.

CONTROL.md documents the control layer and anchors none of vision.py's
module-level constants by name.  This pins that divergence exactly --
the 13 global constant names in vision.py and their empty intersection
with CONTROL.md -- so naming one in CONTROL.md (or renaming a constant)
fails here first and forces a deliberate doc/code reconciliation.
Stdlib only; target code is parsed as AST/text, never imported.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VISION = ROOT / "scripts" / "vision.py"
CONTROL = ROOT / "CONTROL.md"

EXPECTED_VISION_CONSTANTS = [
    "CAM_POS", "FX", "FY", "CUBE_TOP_Z", "CUBE_SIZE_M", "M_PER_PX",
    "HSV_RANGES", "MIN_SIDE_M", "MAX_SIDE_M", "MAX_ASPECT", "MIN_EXTENT",
    "MIN_SOLIDITY", "MERGED_AREA_FACTOR",
]


def vision_global_constants():
    tree = ast.parse(VISION.read_text())
    names = []
    for node in tree.body:
        if isinstance(node, ast.Assign):
            names.extend(
                target.id for target in node.targets
                if isinstance(target, ast.Name)
            )
        elif isinstance(node, ast.AnnAssign) and isinstance(
            node.target, ast.Name
        ):
            names.append(node.target.id)
    return names


def test_vision_global_constants_exact():
    names = vision_global_constants()
    assert names == EXPECTED_VISION_CONSTANTS
    assert len(set(names)) == 13


def test_control_md_anchors_no_vision_constant():
    # Pinned divergence: CONTROL.md names no vision.py constant.
    text = CONTROL.read_text()
    anchored = {
        name for name in EXPECTED_VISION_CONSTANTS
        if re.search(rf"\b{re.escape(name)}\b", text)
    }
    assert anchored == set()


def test_control_md_vision_mention_is_not_an_anchor():
    # The single "Vision" mention is prose ("Vision port, plugin
    # feedforward / ..."), not a constant or file anchor.
    text = CONTROL.read_text()
    assert len(re.findall(r"\bvision\b", text, flags=re.IGNORECASE)) == 1
    assert "vision.py" not in text
