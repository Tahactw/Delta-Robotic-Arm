"""Static parity contract (#2742): scripts/vision.py dict-literal
count/key-count roots vs CONTROL.md vision dict-literal anchors.

Pins the exact AST Dict node count, positions, key counts,
key-count roots (each Dict node's key count, in source order),
key type roots and value type roots in vision.py, and the
documented ``vision dict-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``dict-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DICT_LITERAL_COUNT = 13
EXPECTED_DICT_LITERAL_POSITIONS = [(68, 13), (154, 34), (242, 11), (315, 23), (355, 21), (412, 39), (439, 31), (489, 15), (494, 15), (531, 11), (551, 21), (603, 37), (609, 14)]
EXPECTED_DICT_LITERAL_KEY_COUNTS = [3, 0, 4, 12, 6, 0, 13, 6, 6, 9, 0, 5, 11]
EXPECTED_DICT_LITERAL_KEY_COUNT_ROOTS = [3, 0, 4, 12, 6, 0, 13, 6, 6, 9, 0, 5, 11]
EXPECTED_DICT_LITERAL_KEY_TYPE_ROOTS = [['Constant', 'Constant', 'Constant'], [], ['Constant', 'Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', None], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], [], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], [], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant']]
EXPECTED_DICT_LITERAL_VALUE_TYPE_ROOTS = [['List', 'List', 'List'], [], ['Name', 'Name', 'Name', 'Name'], ['Name', 'Name', 'Name', 'Name', 'Name', 'Name', 'Tuple', 'Call', 'Call', 'Call', 'Call', 'Name'], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'], [], ['Attribute', 'Subscript', 'Subscript', 'Subscript', 'Attribute', 'Constant', 'List', 'Name', 'Constant', 'Constant', 'Call', 'Call', 'Call'], ['Name', 'Name', 'Name', 'Name', 'Subscript', 'Constant'], ['Name', 'Subscript', 'Subscript', 'Constant', 'Constant', 'Constant'], ['Name', 'Name', 'Name', 'IfExp', 'IfExp', 'IfExp', 'IfExp', 'BinOp', 'ListComp'], [], ['Name', 'Subscript', 'Subscript', 'Subscript', 'Constant'], ['Attribute', 'IfExp', 'IfExp', 'Attribute', 'Attribute', 'Attribute', 'Attribute', 'IfExp', 'IfExp', 'IfExp', 'Call']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DICT_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 13


def dict_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Dict)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def key_count_root(node):
    return len(node.keys)


def dict_literal_positions():
    return [(node.lineno, node.col_offset) for node in dict_literal_nodes()]


def dict_literal_key_counts():
    return [len(node.keys) for node in dict_literal_nodes()]


def dict_literal_key_count_roots():
    return [key_count_root(node) for node in dict_literal_nodes()]


def dict_literal_key_type_roots():
    return [[type(key).__name__ if key is not None else None
             for key in node.keys]
            for node in dict_literal_nodes()]


def dict_literal_value_type_roots():
    return [[type(value).__name__ for value in node.values]
            for node in dict_literal_nodes()]


def doc_anchors():
    return re.findall(r"vision dict-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_dict_literal_occurrences():
    return len(re.findall(r"dict-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_dict_literal_count_exact():
    assert len(dict_literal_nodes()) == EXPECTED_DICT_LITERAL_COUNT


def test_vision_dict_literal_positions_exact():
    assert dict_literal_positions() == EXPECTED_DICT_LITERAL_POSITIONS


def test_vision_dict_literal_key_counts_exact():
    assert (dict_literal_key_counts()
            == EXPECTED_DICT_LITERAL_KEY_COUNTS)


def test_vision_dict_literal_key_count_roots_exact():
    assert (dict_literal_key_count_roots()
            == EXPECTED_DICT_LITERAL_KEY_COUNT_ROOTS)


def test_vision_dict_literal_key_type_roots_exact():
    assert (dict_literal_key_type_roots()
            == EXPECTED_DICT_LITERAL_KEY_TYPE_ROOTS)


def test_vision_dict_literal_value_type_roots_exact():
    assert (dict_literal_value_type_roots()
            == EXPECTED_DICT_LITERAL_VALUE_TYPE_ROOTS)


def test_vision_doc_dict_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_dict_literal_occurrences_zero():
    assert (doc_dict_literal_occurrences()
            == EXPECTED_DOC_DICT_LITERAL_OCCURRENCES)


def test_vision_dict_literal_parity_gap_pinned():
    assert len(dict_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
