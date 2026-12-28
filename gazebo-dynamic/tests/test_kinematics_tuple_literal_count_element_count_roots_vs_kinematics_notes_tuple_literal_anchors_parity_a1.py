"""Static parity contract (#2681): scripts/kinematics.py tuple-literal
count/element-count roots vs KINEMATICS_NOTES.md kinematics tuple-literal anchors.

Pins the exact AST Tuple node count, positions, element counts,
contexts, element-count roots (each Tuple node's element count, in
source order) and element type roots in kinematics.py, and the
documented ``kinematics tuple-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``tuple-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TUPLE_LITERAL_COUNT = 13
EXPECTED_TUPLE_LITERAL_POSITIONS = [(2, 0), (2, 17), (12, 18), (22, 8), (22, 17), (41, 8), (46, 11), (48, 14), (48, 25), (48, 39), (48, 57), (49, 8), (50, 12)]
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS = [4, 4, 1, 2, 2, 2, 2, 3, 3, 3, 3, 2, 2]
EXPECTED_TUPLE_LITERAL_CONTEXTS = ['Store', 'Load', 'Load', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store']
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS = [4, 4, 1, 2, 2, 2, 2, 3, 3, 3, 3, 2, 2]
EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS = [['Name', 'Name', 'Name', 'Name'], ['Constant', 'Constant', 'Constant', 'Constant'], ['Constant'], ['Name', 'Name'], ['BinOp', 'Subscript'], ['Name', 'Name'], ['Name', 'Name'], ['Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['UnaryOp', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['Name', 'Name'], ['Name', 'Name']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 13


def tuple_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Tuple)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return len(node.elts)


def tuple_literal_positions():
    return [(node.lineno, node.col_offset) for node in tuple_literal_nodes()]


def tuple_literal_element_counts():
    return [len(node.elts) for node in tuple_literal_nodes()]


def tuple_literal_contexts():
    return [type(node.ctx).__name__ for node in tuple_literal_nodes()]


def tuple_literal_element_count_roots():
    return [element_count_root(node) for node in tuple_literal_nodes()]


def tuple_literal_element_type_roots():
    return [[type(elt).__name__ for elt in node.elts]
            for node in tuple_literal_nodes()]


def doc_anchors():
    return re.findall(r"kinematics tuple-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_tuple_literal_occurrences():
    return len(re.findall(r"tuple-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_tuple_literal_count_exact():
    assert len(tuple_literal_nodes()) == EXPECTED_TUPLE_LITERAL_COUNT


def test_kinematics_tuple_literal_positions_exact():
    assert tuple_literal_positions() == EXPECTED_TUPLE_LITERAL_POSITIONS


def test_kinematics_tuple_literal_element_counts_exact():
    assert (tuple_literal_element_counts()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS)


def test_kinematics_tuple_literal_contexts_exact():
    assert tuple_literal_contexts() == EXPECTED_TUPLE_LITERAL_CONTEXTS


def test_kinematics_tuple_literal_element_count_roots_exact():
    assert (tuple_literal_element_count_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS)


def test_kinematics_tuple_literal_element_type_roots_exact():
    assert (tuple_literal_element_type_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_doc_tuple_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_tuple_literal_occurrences_zero():
    assert (doc_tuple_literal_occurrences()
            == EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES)


def test_kinematics_tuple_literal_parity_gap_pinned():
    assert len(tuple_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
