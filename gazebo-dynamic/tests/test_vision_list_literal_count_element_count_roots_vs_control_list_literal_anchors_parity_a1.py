"""Static parity contract (#2712): scripts/vision.py list-literal
count/element-count roots vs CONTROL.md vision list-literal anchors.

Pins the exact AST List node count, positions, element counts,
contexts, element-count roots (each List node's element count, in
source order) and element type roots in vision.py, and the
documented ``vision list-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``list-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_LIST_LITERAL_COUNT = 21
EXPECTED_LIST_LITERAL_POSITIONS = [(51, 19), (69, 13), (70, 13), (71, 13), (114, 17), (164, 28), (167, 28), (170, 28), (178, 10), (257, 10), (348, 22), (366, 16), (401, 16), (443, 24), (478, 12), (512, 12), (521, 43), (554, 16), (585, 26), (587, 29), (588, 24)]
EXPECTED_LIST_LITERAL_ELEMENT_COUNTS = [3, 2, 1, 1, 3, 2, 2, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0]
EXPECTED_LIST_LITERAL_CONTEXTS = ['Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load']
EXPECTED_LIST_LITERAL_ELEMENT_COUNT_ROOTS = [3, 2, 1, 1, 3, 2, 2, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0]
EXPECTED_LIST_LITERAL_ELEMENT_TYPE_ROOTS = [['UnaryOp', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Tuple'], ['Tuple'], ['UnaryOp', 'UnaryOp', 'UnaryOp'], ['Tuple', 'Tuple'], ['Tuple', 'Tuple'], ['Tuple'], [], [], [], [], [], ['Tuple'], [], [], [], [], [], [], []]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_LIST_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 21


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
    return re.findall(r"vision list-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_list_literal_occurrences():
    return len(re.findall(r"list-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_list_literal_count_exact():
    assert len(list_literal_nodes()) == EXPECTED_LIST_LITERAL_COUNT


def test_vision_list_literal_positions_exact():
    assert list_literal_positions() == EXPECTED_LIST_LITERAL_POSITIONS


def test_vision_list_literal_element_counts_exact():
    assert (list_literal_element_counts()
            == EXPECTED_LIST_LITERAL_ELEMENT_COUNTS)


def test_vision_list_literal_contexts_exact():
    assert list_literal_contexts() == EXPECTED_LIST_LITERAL_CONTEXTS


def test_vision_list_literal_element_count_roots_exact():
    assert (list_literal_element_count_roots()
            == EXPECTED_LIST_LITERAL_ELEMENT_COUNT_ROOTS)


def test_vision_list_literal_element_type_roots_exact():
    assert (list_literal_element_type_roots()
            == EXPECTED_LIST_LITERAL_ELEMENT_TYPE_ROOTS)


def test_vision_doc_list_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_list_literal_occurrences_zero():
    assert (doc_list_literal_occurrences()
            == EXPECTED_DOC_LIST_LITERAL_OCCURRENCES)


def test_vision_list_literal_parity_gap_pinned():
    assert len(list_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
