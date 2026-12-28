"""Static parity contract (#3072): scripts/vision.py boolean-literal
count/value roots vs CONTROL.md vision boolean-literal anchors.

Pins the exact AST Constant bool count, True count, False count,
value roots (line, column, value in source order), True roots and
False roots in vision.py, and the documented
``vision boolean-literal`` anchor occurrences in CONTROL.md (exact set
as it stands), so the code/doc state is pinned exactly. Stdlib only;
parsed as AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL = 3
EXPECTED_TRUE_COUNT = 2
EXPECTED_FALSE_COUNT = 1
EXPECTED_VALUE_ROOTS = [(265, 18, False), (267, 14, True), (277, 22, True)]
EXPECTED_TRUE_ROOTS = [(267, 14, True), (277, 22, True)]
EXPECTED_FALSE_ROOTS = [(265, 18, False)]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_BOOLEAN_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3


def boolean_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Constant)
         and isinstance(node.value, bool)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def value_roots():
    return [(node.lineno, node.col_offset, node.value)
            for node in boolean_literal_nodes()]


def true_roots():
    return [root for root in value_roots() if root[2] is True]


def false_roots():
    return [root for root in value_roots() if root[2] is False]


def doc_anchors():
    return re.findall(r"vision boolean-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_boolean_literal_occurrences():
    return len(re.findall(r"boolean-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_boolean_literal_total_exact():
    assert len(boolean_literal_nodes()) == EXPECTED_TOTAL


def test_vision_boolean_literal_true_count_exact():
    assert len(true_roots()) == EXPECTED_TRUE_COUNT


def test_vision_boolean_literal_false_count_exact():
    assert len(false_roots()) == EXPECTED_FALSE_COUNT


def test_vision_boolean_literal_value_roots_exact():
    assert value_roots() == EXPECTED_VALUE_ROOTS


def test_vision_boolean_literal_true_roots_exact():
    assert true_roots() == EXPECTED_TRUE_ROOTS


def test_vision_boolean_literal_false_roots_exact():
    assert false_roots() == EXPECTED_FALSE_ROOTS


def test_vision_doc_boolean_literal_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_boolean_literal_occurrences_exact():
    assert (doc_boolean_literal_occurrences()
            == EXPECTED_DOC_BOOLEAN_LITERAL_OCCURRENCES)


def test_vision_boolean_literal_parity_gap_pinned():
    assert len(boolean_literal_nodes()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
