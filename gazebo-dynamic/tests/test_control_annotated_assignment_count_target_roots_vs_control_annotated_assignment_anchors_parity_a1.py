"""Static parity contract (#2410): scripts/control.py annotated-assignment
count/target roots vs CONTROL.md control annotated-assignment anchors.

Pins the exact AST AnnAssign node count, positions and target root names
in control.py, and the documented ``control annotated-assignment``
anchor occurrences in CONTROL.md (exact empty set: the doc carries no such
anchor, and no ``annotated-assignment`` occurrence at all), so the
code/doc state is pinned exactly as it stands. Stdlib only; parsed as
AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ANNASSIGN_COUNT = 10
EXPECTED_ANNASSIGN_POSITIONS = [(188, 4), (189, 4), (190, 4), (191, 4), (192, 4), (193, 4), (194, 4), (195, 4), (355, 4), (356, 4)]
EXPECTED_ANNASSIGN_TARGET_ROOTS = ['upper_arm_mass', 'upper_arm_com', 'upper_arm_inertia', 'rod_mass', 'effector_mass', 'payload_mass', 'l_upper', 'gravity', 'cap', '_samples']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_ANNOTATED_ASSIGNMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 10


def _roots(node):
    if isinstance(node, ast.Name):
        return [node.id]
    if isinstance(node, (ast.Attribute, ast.Subscript)):
        return _roots(node.value)
    if isinstance(node, (ast.Tuple, ast.List)):
        out = []
        for elt in node.elts:
            out += _roots(elt)
        return out
    if isinstance(node, ast.Starred):
        return _roots(node.value)
    return [type(node).__name__]


def annassign_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree) if isinstance(node, ast.AnnAssign)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def annassign_positions():
    return [(node.lineno, node.col_offset) for node in annassign_nodes()]


def annassign_target_roots():
    roots = []
    for node in annassign_nodes():
        roots += _roots(node.target)
    return roots


def doc_anchors():
    text = DOC.read_text()
    return re.findall(r"control annotated-assignment", text, flags=re.IGNORECASE)


def doc_annotated_assignment_occurrences():
    return len(re.findall(r"annotated-assignment", DOC.read_text(), flags=re.IGNORECASE))


def test_control_annotated_assignment_count_exact():
    assert len(annassign_nodes()) == EXPECTED_ANNASSIGN_COUNT


def test_control_annotated_assignment_positions_exact():
    assert annassign_positions() == EXPECTED_ANNASSIGN_POSITIONS


def test_control_annotated_assignment_target_roots_exact():
    assert annassign_target_roots() == EXPECTED_ANNASSIGN_TARGET_ROOTS


def test_control_doc_annotated_assignment_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_annotated_assignment_occurrences_zero():
    assert doc_annotated_assignment_occurrences() == EXPECTED_DOC_ANNOTATED_ASSIGNMENT_OCCURRENCES


def test_control_annotated_assignment_parity_gap_pinned():
    assert len(annassign_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
