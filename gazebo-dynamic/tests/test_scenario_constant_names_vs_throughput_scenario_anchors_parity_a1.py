"""Static parity contract (#1228): scripts/scenario.py constant names
vs THROUGHPUT.md scenario anchors.

Pins the exact ordered top-level constant names (uppercase assignment
targets) in scenario.py, and exactly which of those names appear as
whole words in THROUGHPUT.md (the doc-anchored subset) versus which
do not (the pinned divergence).  Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "scenario.py"
DOC = ROOT / "THROUGHPUT.md"

EXPECTED_CONSTANTS = [
    "COLORS",
    "COLOR_ORDER",
    "BELT_TOP_Z",
    "BOX_Y",
    "BOX_Z",
    "BOX_WALL_H",
    "BOX_WALL_T",
    "BOX_FLOOR_TOP_Z",
    "PLACE_Z",
    "SLOT_XY",
    "CARRY_Z_MAX",
    "PLACE_Z_MAX",
    "MAX_CLAIMED_PER_COLOR",
    "SPAWN_X0",
    "LEGACY_SPACING_M",
    "BELT_DOWNSTREAM_X",
    "LEGACY_BELT_LENGTH_M",
    "Q_MIN",
    "Q_MAX",
    "MOVE_S",
    "DWELL_S",
    "MOVE_CYCLE_S",
    "MEASURED_CYCLE_S",
    "CYCLE_S",
    "REGATE",
    "TORQUE_CAP_NM",
    "G",
    "PICK_WINDOW_M",
]
EXPECTED_DOC_ANCHORED = [
    "PLACE_Z",
    "CARRY_Z_MAX",
    "PLACE_Z_MAX",
    "Q_MIN",
    "MOVE_CYCLE_S",
    "MEASURED_CYCLE_S",
    "REGATE",
]
EXPECTED_NOT_DOC_ANCHORED = [
    "COLORS",
    "COLOR_ORDER",
    "BELT_TOP_Z",
    "BOX_Y",
    "BOX_Z",
    "BOX_WALL_H",
    "BOX_WALL_T",
    "BOX_FLOOR_TOP_Z",
    "SLOT_XY",
    "MAX_CLAIMED_PER_COLOR",
    "SPAWN_X0",
    "LEGACY_SPACING_M",
    "BELT_DOWNSTREAM_X",
    "LEGACY_BELT_LENGTH_M",
    "Q_MAX",
    "MOVE_S",
    "DWELL_S",
    "CYCLE_S",
    "TORQUE_CAP_NM",
    "G",
    "PICK_WINDOW_M",
]


def constant_names():
    tree = ast.parse(SCRIPT.read_text())
    names = []
    for node in tree.body:
        targets = []
        if isinstance(node, ast.Assign):
            targets = node.targets
        elif isinstance(node, ast.AnnAssign):
            targets = [node.target]
        for target in targets:
            elts = (
                target.elts
                if isinstance(target, (ast.Tuple, ast.List))
                else [target]
            )
            for elt in elts:
                if (
                    isinstance(elt, ast.Name)
                    and re.fullmatch(r"[A-Z][A-Z0-9_]*", elt.id)
                    and elt.id not in names
                ):
                    names.append(elt.id)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_scenario_constant_names_exact():
    assert constant_names() == EXPECTED_CONSTANTS


def test_scenario_constants_doc_anchored_subset():
    assert doc_anchored(constant_names()) == EXPECTED_DOC_ANCHORED


def test_scenario_constants_not_doc_anchored_divergence():
    anchored = doc_anchored(constant_names())
    missing = [name for name in constant_names() if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
