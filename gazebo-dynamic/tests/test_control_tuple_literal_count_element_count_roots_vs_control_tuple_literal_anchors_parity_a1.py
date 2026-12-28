"""Static parity contract (#2680): scripts/control.py tuple-literal
count/element-count roots vs CONTROL.md control tuple-literal anchors.

Pins the exact AST Tuple node count, positions, element counts,
contexts, element-count roots (each Tuple node's element count, in
source order) and element type roots in control.py, and the
documented ``control tuple-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``tuple-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TUPLE_LITERAL_COUNT = 43
EXPECTED_TUPLE_LITERAL_POSITIONS = [(77, 8), (77, 42), (83, 8), (86, 24), (86, 33), (86, 44), (86, 54), (87, 24), (87, 34), (87, 45), (88, 24), (88, 37), (89, 35), (95, 8), (95, 24), (105, 19), (115, 19), (118, 15), (122, 19), (124, 19), (127, 12), (134, 23), (136, 15), (163, 32), (166, 45), (171, 8), (172, 34), (175, 15), (214, 8), (325, 20), (332, 36), (344, 8), (346, 15), (359, 29), (364, 12), (373, 16), (373, 30), (373, 31), (374, 31), (429, 15), (457, 28), (463, 12), (471, 12)]
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS = [3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 2, 4, 4, 2, 3, 4, 2, 3, 2, 2, 2, 2, 3, 4, 4, 2, 2, 2, 2, 2, 2, 2, 2]
EXPECTED_TUPLE_LITERAL_CONTEXTS = ['Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Store', 'Load', 'Store', 'Store', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store']
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS = [3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 2, 4, 4, 2, 3, 4, 2, 3, 2, 2, 2, 2, 3, 4, 4, 2, 2, 2, 2, 2, 2, 2, 2]
EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS = [['Attribute', 'Attribute', 'Attribute'], ['Call', 'Call', 'Call'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Constant'], ['Name', 'UnaryOp'], ['Name', 'Constant'], ['Name', 'UnaryOp'], ['Name', 'Constant'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name'], ['Attribute', 'Attribute', 'Attribute'], ['Name', 'Name', 'BinOp'], ['Name', 'Call', 'Constant'], ['BinOp', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant'], ['Attribute', 'Constant', 'Constant', 'Constant'], ['Name', 'Name'], ['BinOp', 'BinOp', 'BinOp', 'BinOp'], ['Attribute', 'Constant', 'Constant', 'Constant'], ['Name', 'Name'], ['Constant', 'Constant', 'Constant'], ['Name', 'Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['BinOp', 'BinOp'], ['Name', 'Name'], ['Name', 'Name', 'BinOp'], ['Name', 'Call', 'Name', 'Name'], ['Name', 'Name', 'Name', 'Name'], ['Name', 'Name'], ['Tuple', 'Tuple'], ['Constant', 'Name'], ['Constant', 'Name'], ['Name', 'Name'], ['BinOp', 'Name'], ['Name', 'Name'], ['Name', 'Name']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 43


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
    return re.findall(r"control tuple-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_tuple_literal_occurrences():
    return len(re.findall(r"tuple-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_tuple_literal_count_exact():
    assert len(tuple_literal_nodes()) == EXPECTED_TUPLE_LITERAL_COUNT


def test_control_tuple_literal_positions_exact():
    assert tuple_literal_positions() == EXPECTED_TUPLE_LITERAL_POSITIONS


def test_control_tuple_literal_element_counts_exact():
    assert (tuple_literal_element_counts()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS)


def test_control_tuple_literal_contexts_exact():
    assert tuple_literal_contexts() == EXPECTED_TUPLE_LITERAL_CONTEXTS


def test_control_tuple_literal_element_count_roots_exact():
    assert (tuple_literal_element_count_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS)


def test_control_tuple_literal_element_type_roots_exact():
    assert (tuple_literal_element_type_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_doc_tuple_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_tuple_literal_occurrences_zero():
    assert (doc_tuple_literal_occurrences()
            == EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES)


def test_control_tuple_literal_parity_gap_pinned():
    assert len(tuple_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
