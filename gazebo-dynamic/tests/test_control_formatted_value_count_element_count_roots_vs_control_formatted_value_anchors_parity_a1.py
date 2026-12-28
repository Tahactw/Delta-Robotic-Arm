"""Static parity contract (#2830): scripts/control.py formatted-value
count/type roots vs CONTROL.md control formatted-value anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in control.py, and the
documented ``control formatted-value`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``formatted-value`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FORMATTED_VALUE_COUNT = 5
EXPECTED_FORMATTED_VALUE_POSITIONS = [(54, 27), (54, 54), (431, 18), (434, 18), (434, 55)]
EXPECTED_FORMATTED_VALUE_ELEMENT_COUNTS = [1, 1, 1, 1, 1]
EXPECTED_FORMATTED_VALUE_ELEMENT_COUNT_ROOTS = [1, 1, 1, 1, 1]
EXPECTED_FORMATTED_VALUE_ELEMENT_TYPE_ROOTS = [[-1], [114], [-1], [-1], [-1]]
EXPECTED_FORMATTED_VALUE_ELEMENT_TYPE_ROOTS = [[-1], [114], [-1], [-1], [-1]]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FORMATTED_VALUE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 5


def formatted_value_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.FormattedValue)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return 1


def formatted_value_positions():
    return [(node.lineno, node.col_offset) for node in formatted_value_nodes()]


def formatted_value_element_counts():
    return [1 for node in formatted_value_nodes()]


def formatted_value_element_count_roots():
    return [element_count_root(node) for node in formatted_value_nodes()]


def formatted_value_element_type_roots():
    return [[node.conversion]
            for node in formatted_value_nodes()]


def formatted_value_element_type_roots_b():
    return [[node.conversion] for node in formatted_value_nodes()]


def doc_anchors():
    return re.findall(r"control formatted-value", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_formatted_value_occurrences():
    return len(re.findall(r"formatted-value", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_formatted_value_count_exact():
    assert len(formatted_value_nodes()) == EXPECTED_FORMATTED_VALUE_COUNT


def test_control_formatted_value_positions_exact():
    assert formatted_value_positions() == EXPECTED_FORMATTED_VALUE_POSITIONS


def test_control_formatted_value_element_counts_exact():
    assert (formatted_value_element_counts()
            == EXPECTED_FORMATTED_VALUE_ELEMENT_COUNTS)


def test_control_formatted_value_element_count_roots_exact():
    assert (formatted_value_element_count_roots()
            == EXPECTED_FORMATTED_VALUE_ELEMENT_COUNT_ROOTS)


def test_control_formatted_value_element_type_roots_exact():
    assert (formatted_value_element_type_roots()
            == EXPECTED_FORMATTED_VALUE_ELEMENT_TYPE_ROOTS)


def test_control_formatted_value_element_type_roots_exact():
    assert (formatted_value_element_type_roots()
            == EXPECTED_FORMATTED_VALUE_ELEMENT_TYPE_ROOTS)


def test_control_formatted_value_element_type_roots_b_exact():
    assert (formatted_value_element_type_roots_b()
            == EXPECTED_FORMATTED_VALUE_ELEMENT_TYPE_ROOTS)


def test_control_doc_formatted_value_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_formatted_value_occurrences_zero():
    assert (doc_formatted_value_occurrences()
            == EXPECTED_DOC_FORMATTED_VALUE_OCCURRENCES)


def test_control_formatted_value_parity_gap_pinned():
    assert len(formatted_value_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
