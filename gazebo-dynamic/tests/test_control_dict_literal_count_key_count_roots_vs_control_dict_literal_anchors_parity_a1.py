"""Static parity contract (#2740): scripts/control.py dict-literal
count/key-count roots vs CONTROL.md control dict-literal anchors.

Pins the exact AST Dict node count, positions, key counts,
key-count roots (each Dict node's key count, in source order),
key type roots and value type roots in control.py, and the
documented ``control dict-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``dict-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DICT_LITERAL_COUNT = 2
EXPECTED_DICT_LITERAL_POSITIONS = [(363, 17), (365, 45)]
EXPECTED_DICT_LITERAL_KEY_COUNTS = [0, 5]
EXPECTED_DICT_LITERAL_KEY_COUNT_ROOTS = [0, 5]
EXPECTED_DICT_LITERAL_KEY_TYPE_ROOTS = [[], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant']]
EXPECTED_DICT_LITERAL_VALUE_TYPE_ROOTS = [[], ['Constant', 'Constant', 'Constant', 'Constant', 'Constant']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DICT_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 2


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
    return re.findall(r"control dict-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_dict_literal_occurrences():
    return len(re.findall(r"dict-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_dict_literal_count_exact():
    assert len(dict_literal_nodes()) == EXPECTED_DICT_LITERAL_COUNT


def test_control_dict_literal_positions_exact():
    assert dict_literal_positions() == EXPECTED_DICT_LITERAL_POSITIONS


def test_control_dict_literal_key_counts_exact():
    assert (dict_literal_key_counts()
            == EXPECTED_DICT_LITERAL_KEY_COUNTS)


def test_control_dict_literal_key_count_roots_exact():
    assert (dict_literal_key_count_roots()
            == EXPECTED_DICT_LITERAL_KEY_COUNT_ROOTS)


def test_control_dict_literal_key_type_roots_exact():
    assert (dict_literal_key_type_roots()
            == EXPECTED_DICT_LITERAL_KEY_TYPE_ROOTS)


def test_control_dict_literal_value_type_roots_exact():
    assert (dict_literal_value_type_roots()
            == EXPECTED_DICT_LITERAL_VALUE_TYPE_ROOTS)


def test_control_doc_dict_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_dict_literal_occurrences_zero():
    assert (doc_dict_literal_occurrences()
            == EXPECTED_DOC_DICT_LITERAL_OCCURRENCES)


def test_control_dict_literal_parity_gap_pinned():
    assert len(dict_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
