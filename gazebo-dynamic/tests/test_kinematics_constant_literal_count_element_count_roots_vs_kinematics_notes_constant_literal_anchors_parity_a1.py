"""Static parity contract (#2801): scripts/kinematics.py constant-literal
count/type roots vs KINEMATICS_NOTES.md kinematics constant-literal anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in kinematics.py, and the
documented ``kinematics constant-literal`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``constant-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_CONSTANT_LITERAL_COUNT = 55
EXPECTED_CONSTANT_LITERAL_POSITIONS = [(2, 17), (2, 26), (2, 34), (2, 42), (3, 5), (4, 19), (4, 24), (4, 30), (6, 4), (12, 19), (13, 27), (13, 44), (16, 48), (17, 29), (17, 31), (22, 24), (23, 49), (27, 44), (28, 30), (28, 38), (28, 41), (29, 17), (29, 25), (29, 33), (29, 42), (29, 48), (30, 17), (30, 25), (31, 16), (31, 42), (32, 21), (33, 17), (33, 43), (34, 21), (40, 39), (43, 48), (43, 50), (43, 52), (45, 55), (47, 13), (48, 15), (48, 17), (48, 19), (48, 26), (48, 31), (48, 33), (48, 41), (48, 46), (48, 51), (48, 58), (48, 60), (48, 62), (49, 48), (51, 48), (52, 50)]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['str'], ['str'], ['float'], ['int'], ['int'], ['int'], ['float'], ['str'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['str'], ['int'], ['float'], ['str'], ['float'], ['int'], ['int'], ['int'], ['float'], ['str'], ['str'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int']]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['str'], ['str'], ['float'], ['int'], ['int'], ['int'], ['float'], ['str'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['str'], ['int'], ['float'], ['str'], ['float'], ['int'], ['int'], ['int'], ['float'], ['str'], ['str'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 55


def constant_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Constant)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return 1


def constant_literal_positions():
    return [(node.lineno, node.col_offset) for node in constant_literal_nodes()]


def constant_literal_element_counts():
    return [1 for node in constant_literal_nodes()]


def constant_literal_element_count_roots():
    return [element_count_root(node) for node in constant_literal_nodes()]


def constant_literal_element_type_roots():
    return [[type(node.value).__name__]
            for node in constant_literal_nodes()]


def constant_literal_element_type_roots_b():
    return [[type(node.value).__name__] for node in constant_literal_nodes()]


def doc_anchors():
    return re.findall(r"kinematics constant-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_constant_literal_occurrences():
    return len(re.findall(r"constant-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_constant_literal_count_exact():
    assert len(constant_literal_nodes()) == EXPECTED_CONSTANT_LITERAL_COUNT


def test_kinematics_constant_literal_positions_exact():
    assert constant_literal_positions() == EXPECTED_CONSTANT_LITERAL_POSITIONS


def test_kinematics_constant_literal_element_counts_exact():
    assert (constant_literal_element_counts()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS)


def test_kinematics_constant_literal_element_count_roots_exact():
    assert (constant_literal_element_count_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS)


def test_kinematics_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_constant_literal_element_type_roots_b_exact():
    assert (constant_literal_element_type_roots_b()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_kinematics_doc_constant_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_constant_literal_occurrences_zero():
    assert (doc_constant_literal_occurrences()
            == EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES)


def test_kinematics_constant_literal_parity_gap_pinned():
    assert len(constant_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
