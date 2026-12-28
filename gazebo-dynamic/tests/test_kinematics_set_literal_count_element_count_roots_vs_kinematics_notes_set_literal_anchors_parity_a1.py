"""Static parity contract (#2771): scripts/kinematics.py set-literal
count/element-count roots vs KINEMATICS_NOTES.md kinematics set-literal anchors.

Pins the exact AST Set node count, positions, element counts,
element-count roots (each Set node's key count, in source order),
element type roots and element type roots in kinematics.py, and the
documented ``kinematics set-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``set-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_SET_LITERAL_COUNT = 0
EXPECTED_SET_LITERAL_POSITIONS = []
EXPECTED_SET_LITERAL_ELEMENT_COUNTS = []
EXPECTED_SET_LITERAL_ELEMENT_COUNT_ROOTS = []
EXPECTED_SET_LITERAL_ELEMENT_TYPE_ROOTS = []
EXPECTED_SET_LITERAL_ELEMENT_TYPE_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_SET_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


def set_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Set)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return len(node.elts)


def set_literal_positions():
    return [(node.lineno, node.col_offset) for node in set_literal_nodes()]


def set_literal_element_counts():
    return [len(node.elts) for node in set_literal_nodes()]


def set_literal_element_count_roots():
    return [element_count_root(node) for node in set_literal_nodes()]


def set_literal_element_type_roots():
    return [[type(key).__name__ if key is not None else None
             for key in node.elts]
            for node in set_literal_nodes()]


def set_literal_element_type_roots_b():
    return [[type(value).__name__ for value in node.elts]
            for node in set_literal_nodes()]


def doc_anchors():
    return re.findall(r"kinematics set-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_set_literal_occurrences():
    return len(re.findall(r"set-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_set_literal_count_exact():
    assert len(set_literal_nodes()) == EXPECTED_SET_LITERAL_COUNT


def test_kinematics_set_literal_positions_exact():
    assert set_literal_positions() == EXPECTED_SET_LITERAL_POSITIONS


def test_kinematics_set_literal_element_counts_exact():
    assert (set_literal_element_counts()
            == EXPECTED_SET_LITERAL_ELEMENT_COUNTS)


def test_kinematics_set_literal_element_count_roots_exact():
    assert (set_literal_element_count_roots()
            == EXPECTED_SET_LITERAL_ELEMENT_COUNT_ROOTS)


def test_kinematics_set_literal_element_type_roots_exact():
    assert (set_literal_element_type_roots()
            == EXPECTED_SET_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_set_literal_element_type_roots_exact():
    assert (set_literal_element_type_roots()
            == EXPECTED_SET_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_set_literal_element_type_roots_b_exact():
    assert (set_literal_element_type_roots_b()
            == EXPECTED_SET_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_doc_set_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_set_literal_occurrences_zero():
    assert (doc_set_literal_occurrences()
            == EXPECTED_DOC_SET_LITERAL_OCCURRENCES)


def test_kinematics_set_literal_parity_gap_pinned():
    assert len(set_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
