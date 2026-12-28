"""Static parity contract (#2471): scripts/kinematics.py for-loop
count/target roots vs KINEMATICS_NOTES.md kinematics for-loop anchors.

Pins the exact AST For/AsyncFor node count, positions, kinds and loop
target root names in kinematics.py, and the documented
``kinematics for-loop`` anchor occurrences in KINEMATICS_NOTES.md (exact empty
set: the doc carries no such anchor, and no ``for-loop``
occurrence at all), so the code/doc state is pinned exactly as it
stands. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_FOR_LOOP_COUNT = 3
EXPECTED_FOR_LOOP_POSITIONS = [(15, 4), (48, 4), (50, 8)]
EXPECTED_FOR_LOOP_KINDS = ['For', 'For', 'For']
EXPECTED_TARGET_ROOTS = ['phi', 'p', 'i', 'phi']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FOR_LOOP_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3


def for_loop_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, (ast.For, ast.AsyncFor))),
        key=lambda node: (node.lineno, node.col_offset),
    )


def for_loop_positions():
    return [(node.lineno, node.col_offset) for node in for_loop_nodes()]


def for_loop_kinds():
    return [type(node).__name__ for node in for_loop_nodes()]


def target_roots_of(target):
    if isinstance(target, ast.Name):
        return [target.id]
    if isinstance(target, (ast.Tuple, ast.List)):
        roots = []
        for elt in target.elts:
            roots += target_roots_of(elt)
        return roots
    if isinstance(target, ast.Starred):
        return target_roots_of(target.value)
    if isinstance(target, (ast.Attribute, ast.Subscript)):
        return target_roots_of(target.value)
    return [type(target).__name__]


def target_roots():
    roots = []
    for node in for_loop_nodes():
        roots += target_roots_of(node.target)
    return roots


def doc_anchors():
    return re.findall(r"kinematics for-loop", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_for_loop_occurrences():
    return len(re.findall(r"for-loop", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_for_loop_count_exact():
    assert len(for_loop_nodes()) == EXPECTED_FOR_LOOP_COUNT


def test_kinematics_for_loop_positions_exact():
    assert for_loop_positions() == EXPECTED_FOR_LOOP_POSITIONS


def test_kinematics_for_loop_kinds_exact():
    assert for_loop_kinds() == EXPECTED_FOR_LOOP_KINDS


def test_kinematics_for_loop_target_roots_exact():
    assert target_roots() == EXPECTED_TARGET_ROOTS


def test_kinematics_doc_for_loop_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_for_loop_occurrences_zero():
    assert (doc_for_loop_occurrences()
            == EXPECTED_DOC_FOR_LOOP_OCCURRENCES)


def test_kinematics_for_loop_parity_gap_pinned():
    assert len(for_loop_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
