"""Static parity contract (#2682): scripts/vision.py tuple-literal
count/element-count roots vs CONTROL.md vision tuple-literal anchors.

Pins the exact AST Tuple node count, positions, element counts,
contexts, element-count roots (each Tuple node's element count, in
source order) and element type roots in vision.py, and the
documented ``vision tuple-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``tuple-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TUPLE_LITERAL_COUNT = 92
EXPECTED_TUPLE_LITERAL_POSITIONS = [(52, 0), (52, 13), (69, 14), (69, 15), (69, 28), (69, 44), (69, 45), (69, 60), (70, 14), (70, 15), (70, 29), (71, 14), (71, 15), (71, 29), (118, 11), (127, 11), (140, 11), (153, 29), (154, 8), (158, 8), (158, 49), (160, 34), (161, 34), (162, 8), (162, 17), (164, 29), (164, 30), (164, 53), (165, 29), (165, 30), (165, 65), (167, 29), (167, 30), (167, 59), (168, 29), (168, 30), (168, 53), (170, 29), (170, 30), (171, 30), (179, 8), (182, 45), (210, 8), (211, 8), (211, 26), (213, 69), (220, 36), (235, 4), (235, 4), (235, 12), (236, 4), (236, 28), (256, 4), (258, 8), (269, 16), (270, 23), (278, 62), (279, 8), (285, 12), (294, 12), (316, 46), (327, 11), (391, 8), (391, 29), (402, 12), (403, 12), (405, 16), (410, 33), (412, 8), (412, 39), (413, 12), (419, 12), (422, 34), (436, 12), (443, 25), (452, 15), (458, 50), (477, 4), (482, 8), (484, 25), (486, 8), (513, 8), (514, 12), (519, 29), (521, 4), (521, 29), (522, 8), (553, 8), (561, 33), (563, 8), (563, 25), (564, 12)]
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS = [3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 2, 2, 2, 2, 2, 2, 3, 2, 2, 2, 2, 2, 2, 2, 3, 2, 2, 4, 2, 4, 2, 2, 2, 2, 2, 2, 3, 2, 2, 3, 2, 3, 2, 3, 2, 2, 2, 2, 3, 3, 2, 2, 3, 3, 3, 3, 2, 3, 2, 2, 3]
EXPECTED_TUPLE_LITERAL_CONTEXTS = ['Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Store', 'Store', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Load', 'Store', 'Store', 'Store', 'Load', 'Store', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Store', 'Store', 'Load', 'Store', 'Store', 'Store', 'Load', 'Store', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Store']
EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS = [3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 2, 2, 2, 2, 2, 2, 3, 2, 2, 2, 2, 2, 2, 2, 3, 2, 2, 4, 2, 4, 2, 2, 2, 2, 2, 2, 3, 2, 2, 3, 2, 3, 2, 3, 2, 2, 2, 2, 3, 3, 2, 2, 3, 3, 3, 3, 2, 3, 2, 2, 3]
EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS = [['Name', 'Name', 'Name'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant'], ['Call', 'Call'], ['BinOp', 'BinOp'], ['Name', 'IfExp'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Slice', 'Constant'], ['Slice', 'Constant'], ['Slice', 'Constant'], ['Name', 'Name'], ['BinOp', 'BinOp'], ['Tuple', 'Tuple'], ['Constant', 'Name', 'Name'], ['Call', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['BinOp', 'Name', 'Name'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Call', 'Name', 'Name'], ['Constant', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Constant', 'Name', 'Name'], ['BinOp', 'Constant', 'Constant'], ['Tuple', 'Tuple'], ['Call', 'Name', 'Name'], ['Call', 'Constant', 'Constant'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Slice', 'Slice'], ['Constant', 'Constant'], ['Name', 'Name'], ['Tuple', 'Tuple', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Call', 'Call'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Subscript', 'Call', 'Call'], ['Constant', 'Constant'], ['Name', 'Name'], ['Name', 'Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name', 'Name'], ['Name', 'BinOp'], ['Subscript', 'Subscript'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Dict', 'Call'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Subscript', 'Subscript'], ['Name', 'Name'], ['Name', 'Subscript', 'Subscript'], ['BinOp', 'BinOp'], ['UnaryOp', 'Constant'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Name'], ['Name', 'Name', 'Name'], ['Name', 'Name', 'Name'], ['Call', 'Call', 'List'], ['Name', 'Name', 'Name'], ['Name', 'Name'], ['Name', 'Subscript', 'Subscript'], ['Name', 'Name'], ['Call', 'Call'], ['Name', 'Name', 'Name']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 92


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
    return re.findall(r"vision tuple-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_tuple_literal_occurrences():
    return len(re.findall(r"tuple-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_tuple_literal_count_exact():
    assert len(tuple_literal_nodes()) == EXPECTED_TUPLE_LITERAL_COUNT


def test_vision_tuple_literal_positions_exact():
    assert tuple_literal_positions() == EXPECTED_TUPLE_LITERAL_POSITIONS


def test_vision_tuple_literal_element_counts_exact():
    assert (tuple_literal_element_counts()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNTS)


def test_vision_tuple_literal_contexts_exact():
    assert tuple_literal_contexts() == EXPECTED_TUPLE_LITERAL_CONTEXTS


def test_vision_tuple_literal_element_count_roots_exact():
    assert (tuple_literal_element_count_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_COUNT_ROOTS)


def test_vision_tuple_literal_element_type_roots_exact():
    assert (tuple_literal_element_type_roots()
            == EXPECTED_TUPLE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_vision_doc_tuple_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_tuple_literal_occurrences_zero():
    assert (doc_tuple_literal_occurrences()
            == EXPECTED_DOC_TUPLE_LITERAL_OCCURRENCES)


def test_vision_tuple_literal_parity_gap_pinned():
    assert len(tuple_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
