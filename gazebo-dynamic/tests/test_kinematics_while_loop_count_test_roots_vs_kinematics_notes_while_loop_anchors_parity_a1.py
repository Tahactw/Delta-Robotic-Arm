"""Static parity contract (#2531): scripts/kinematics.py while-loop
count/test roots vs KINEMATICS_NOTES.md kinematics while-loop anchors.

Pins the exact AST While node count, positions and test-expression
root names (Name ids in each test, in source order, flattened across
while loops; attribute roots included) in kinematics.py, and the
documented ``kinematics while-loop`` anchor occurrences in KINEMATICS_NOTES.md
(exact empty set: the doc carries no such anchor, and no
``while-loop`` occurrence at all), so the code/doc state is pinned
exactly as it stands. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_WHILE_COUNT = 0
EXPECTED_WHILE_POSITIONS = []
EXPECTED_TEST_ROOTS = []
EXPECTED_TEST_ROOTS_PER_WHILE = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_WHILE_LOOP_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


def while_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree) if isinstance(node, ast.While)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def while_positions():
    return [(node.lineno, node.col_offset) for node in while_nodes()]


def while_test_roots_per_while():
    per_while = []
    for node in while_nodes():
        names = sorted(
            (x for x in ast.walk(node.test) if isinstance(x, ast.Name)),
            key=lambda x: (x.lineno, x.col_offset),
        )
        per_while.append([x.id for x in names])
    return per_while


def while_test_roots():
    roots = []
    for names in while_test_roots_per_while():
        roots += names
    return roots


def doc_anchors():
    return re.findall(r"kinematics while-loop", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_while_loop_occurrences():
    return len(re.findall(r"while-loop", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_while_loop_count_exact():
    assert len(while_nodes()) == EXPECTED_WHILE_COUNT


def test_kinematics_while_loop_positions_exact():
    assert while_positions() == EXPECTED_WHILE_POSITIONS


def test_kinematics_while_loop_test_roots_exact():
    assert while_test_roots() == EXPECTED_TEST_ROOTS


def test_kinematics_while_loop_test_roots_per_while_exact():
    assert while_test_roots_per_while() == EXPECTED_TEST_ROOTS_PER_WHILE


def test_kinematics_doc_while_loop_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_while_loop_occurrences_zero():
    assert (doc_while_loop_occurrences()
            == EXPECTED_DOC_WHILE_LOOP_OCCURRENCES)


def test_kinematics_while_loop_parity_gap_pinned():
    assert len(while_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
