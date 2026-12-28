"""Static parity contract (#2711): scripts/kinematics.py list-literal
count/element-count roots vs KINEMATICS_NOTES.md kinematics list-literal anchors.

Pins the exact AST List node count, positions, element counts,
contexts, element-count roots (each List node's element count, in
source order) and element type roots in kinematics.py, and the
documented ``kinematics list-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``list-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_LIST_LITERAL_COUNT = 12
EXPECTED_LIST_LITERAL_POSITIONS = [(4, 18), (14, 7), (14, 18), (16, 21), (17, 28), (23, 21), (37, 26), (38, 26), (39, 14), (43, 47), (48, 13), (51, 23)]
EXPECTED_LIST_LITERAL_ELEMENT_COUNTS = [3, 0, 0, 3, 3, 3, 2, 2, 2, 3, 4, 3]
EXPECTED_LIST_LITERAL_CONTEXTS = ['Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load']
EXPECTED_LIST_LITERAL_ELEMENT_COUNT_ROOTS = [3, 0, 0, 3, 3, 3, 2, 2, 2, 3, 4, 3]
EXPECTED_LIST_LITERAL_ELEMENT_TYPE_ROOTS = [['Constant', 'Constant', 'Constant'], [], [], ['Call', 'Call', 'Constant'], ['Constant', 'Constant', 'Name'], ['UnaryOp', 'Call', 'Constant'], ['Name', 'Name'], ['UnaryOp', 'Name'], ['BinOp', 'BinOp'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple', 'Tuple', 'Tuple'], ['Call', 'Call', 'Constant']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_LIST_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 12


def list_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.List)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return len(node.elts)


def list_literal_positions():
    return [(node.lineno, node.col_offset) for node in list_literal_nodes()]


def list_literal_element_counts():
    return [len(node.elts) for node in list_literal_nodes()]


def list_literal_contexts():
    return [type(node.ctx).__name__ for node in list_literal_nodes()]


def list_literal_element_count_roots():
    return [element_count_root(node) for node in list_literal_nodes()]


def list_literal_element_type_roots():
    return [[type(elt).__name__ for elt in node.elts]
            for node in list_literal_nodes()]


def doc_anchors():
    return re.findall(r"kinematics list-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_list_literal_occurrences():
    return len(re.findall(r"list-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_list_literal_count_exact():
    assert len(list_literal_nodes()) == EXPECTED_LIST_LITERAL_COUNT


def test_kinematics_list_literal_positions_exact():
    assert list_literal_positions() == EXPECTED_LIST_LITERAL_POSITIONS


def test_kinematics_list_literal_element_counts_exact():
    assert (list_literal_element_counts()
            == EXPECTED_LIST_LITERAL_ELEMENT_COUNTS)


def test_kinematics_list_literal_contexts_exact():
    assert list_literal_contexts() == EXPECTED_LIST_LITERAL_CONTEXTS


def test_kinematics_list_literal_element_count_roots_exact():
    assert (list_literal_element_count_roots()
            == EXPECTED_LIST_LITERAL_ELEMENT_COUNT_ROOTS)


def test_kinematics_list_literal_element_type_roots_exact():
    assert (list_literal_element_type_roots()
            == EXPECTED_LIST_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_doc_list_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_list_literal_occurrences_zero():
    assert (doc_list_literal_occurrences()
            == EXPECTED_DOC_LIST_LITERAL_OCCURRENCES)


def test_kinematics_list_literal_parity_gap_pinned():
    assert len(list_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
