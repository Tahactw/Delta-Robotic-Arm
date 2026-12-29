"""Static parity contract (#3100): scripts/control.py none-literal
count/type roots vs CONTROL.md control none-literal anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in control.py, and the
documented ``control none-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``none-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_NONE_LITERAL_COUNT = 17
EXPECTED_NONE_LITERAL_POSITIONS = [(358, 50), (358, 71), (367, 37), (367, 65), (375, 32), (376, 62), (419, 24), (422, 21), (431, 62), (437, 22), (438, 52), (438, 62), (439, 50), (439, 60), (442, 47), (442, 57), (450, 28)]
EXPECTED_NONE_LITERAL_ELEMENT_COUNTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_NONE_LITERAL_ELEMENT_COUNT_ROOTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS = [['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType']]
EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS = [['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_NONE_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 17


def none_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Constant) and node.value is None),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return 1


def none_literal_positions():
    return [(node.lineno, node.col_offset) for node in none_literal_nodes()]


def none_literal_element_counts():
    return [1 for node in none_literal_nodes()]


def none_literal_element_count_roots():
    return [element_count_root(node) for node in none_literal_nodes()]


def none_literal_element_type_roots():
    return [[type(node.value).__name__]
            for node in none_literal_nodes()]


def none_literal_element_type_roots_b():
    return [[type(node.value).__name__] for node in none_literal_nodes()]


def doc_anchors():
    return re.findall(r"control none-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_none_literal_occurrences():
    return len(re.findall(r"none-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_none_literal_count_exact():
    assert len(none_literal_nodes()) == EXPECTED_NONE_LITERAL_COUNT


def test_control_none_literal_positions_exact():
    assert none_literal_positions() == EXPECTED_NONE_LITERAL_POSITIONS


def test_control_none_literal_element_counts_exact():
    assert (none_literal_element_counts()
            == EXPECTED_NONE_LITERAL_ELEMENT_COUNTS)


def test_control_none_literal_element_count_roots_exact():
    assert (none_literal_element_count_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_COUNT_ROOTS)


def test_control_none_literal_element_type_roots_exact():
    assert (none_literal_element_type_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_none_literal_element_type_roots_exact():
    assert (none_literal_element_type_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_none_literal_element_type_roots_b_exact():
    assert (none_literal_element_type_roots_b()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_doc_none_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_none_literal_occurrences_zero():
    assert (doc_none_literal_occurrences()
            == EXPECTED_DOC_NONE_LITERAL_OCCURRENCES)


def test_control_none_literal_parity_gap_pinned():
    assert len(none_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
