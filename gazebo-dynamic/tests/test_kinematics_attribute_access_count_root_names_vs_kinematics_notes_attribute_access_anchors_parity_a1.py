"""Static parity contract (#2621): scripts/kinematics.py attribute-access
count/root names vs KINEMATICS_NOTES.md kinematics attribute-access anchors.

Pins the exact AST Attribute node count, positions, attribute names,
contexts and root names (leftmost Name id at the base of each attribute
chain, e.g. ``self`` for ``self.x.y``, in source order) in
kinematics.py, and the documented ``kinematics attribute-access`` anchor
occurrences in KINEMATICS_NOTES.md (exact empty set: the doc carries no such anchor,
and no ``attribute-access`` occurrence at all), so the code/doc state
is pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_ATTRIBUTE_COUNT = 31
EXPECTED_ATTRIBUTE_POSITIONS = [(4, 7), (11, 8), (12, 7), (12, 30), (12, 37), (16, 12), (16, 22), (16, 35), (17, 19), (23, 12), (23, 23), (23, 36), (28, 14), (35, 12), (37, 17), (38, 17), (42, 8), (42, 18), (43, 8), (43, 38), (44, 9), (45, 11), (45, 18), (49, 28), (49, 28), (51, 14), (51, 24), (51, 36), (51, 55), (52, 27), (52, 27)]
EXPECTED_ATTRIBUTE_NAMES = ['deg2rad', 'asarray', 'shape', 'all', 'isfinite', 'array', 'cos', 'sin', 'array', 'array', 'sin', 'cos', 'sqrt', 'sqrt', 'array', 'array', 'append', 'arctan2', 'append', 'array', 'array', 'all', 'isfinite', 'round', 'rad2deg', 'array', 'cos', 'sin', 'array', 'norm', 'linalg']
EXPECTED_ATTRIBUTE_CONTEXTS = ['Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load']
EXPECTED_ATTRIBUTE_ROOT_NAMES = ['np', 'np', 'p', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'np', 'qs', 'np', 'elbows', 'np', 'np', 'np', 'np', 'Call', 'np', 'np', 'np', 'np', 'np', 'np', 'np']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 31


def attribute_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Attribute)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def root_name(node):
    base = node
    while isinstance(base, ast.Attribute):
        base = base.value
    return base.id if isinstance(base, ast.Name) else type(base).__name__


def attribute_positions():
    return [(node.lineno, node.col_offset) for node in attribute_nodes()]


def attribute_names():
    return [node.attr for node in attribute_nodes()]


def attribute_contexts():
    return [type(node.ctx).__name__ for node in attribute_nodes()]


def attribute_root_names():
    return [root_name(node) for node in attribute_nodes()]


def doc_anchors():
    return re.findall(r"kinematics attribute-access", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_attribute_access_occurrences():
    return len(re.findall(r"attribute-access", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_attribute_access_count_exact():
    assert len(attribute_nodes()) == EXPECTED_ATTRIBUTE_COUNT


def test_kinematics_attribute_access_positions_exact():
    assert attribute_positions() == EXPECTED_ATTRIBUTE_POSITIONS


def test_kinematics_attribute_access_names_exact():
    assert attribute_names() == EXPECTED_ATTRIBUTE_NAMES


def test_kinematics_attribute_access_contexts_exact():
    assert attribute_contexts() == EXPECTED_ATTRIBUTE_CONTEXTS


def test_kinematics_attribute_access_root_names_exact():
    assert attribute_root_names() == EXPECTED_ATTRIBUTE_ROOT_NAMES


def test_kinematics_doc_attribute_access_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_attribute_access_occurrences_zero():
    assert (doc_attribute_access_occurrences()
            == EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES)


def test_kinematics_attribute_access_parity_gap_pinned():
    assert len(attribute_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
