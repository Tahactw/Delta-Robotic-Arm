"""Static parity contract (#3101): scripts/kinematics.py none-literal
count/type roots vs KINEMATICS_NOTES.md kinematics none-literal anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in kinematics.py, and the
documented ``kinematics none-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``none-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_NONE_LITERAL_COUNT = 0
EXPECTED_NONE_LITERAL_POSITIONS = []
EXPECTED_NONE_LITERAL_ELEMENT_COUNTS = []
EXPECTED_NONE_LITERAL_ELEMENT_COUNT_ROOTS = []
EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS = []
EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_NONE_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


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
    return re.findall(r"kinematics none-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_none_literal_occurrences():
    return len(re.findall(r"none-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_none_literal_count_exact():
    assert len(none_literal_nodes()) == EXPECTED_NONE_LITERAL_COUNT


def test_kinematics_none_literal_positions_exact():
    assert none_literal_positions() == EXPECTED_NONE_LITERAL_POSITIONS


def test_kinematics_none_literal_element_counts_exact():
    assert (none_literal_element_counts()
            == EXPECTED_NONE_LITERAL_ELEMENT_COUNTS)


def test_kinematics_none_literal_element_count_roots_exact():
    assert (none_literal_element_count_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_COUNT_ROOTS)


def test_kinematics_none_literal_element_type_roots_exact():
    assert (none_literal_element_type_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_none_literal_element_type_roots_exact():
    assert (none_literal_element_type_roots()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_none_literal_element_type_roots_b_exact():
    assert (none_literal_element_type_roots_b()
            == EXPECTED_NONE_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_doc_none_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_none_literal_occurrences_zero():
    assert (doc_none_literal_occurrences()
            == EXPECTED_DOC_NONE_LITERAL_OCCURRENCES)


def test_kinematics_none_literal_parity_gap_pinned():
    assert len(none_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
