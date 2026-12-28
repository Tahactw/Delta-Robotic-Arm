"""Static parity contract (#2501): scripts/kinematics.py if-statement
count/test roots vs KINEMATICS_NOTES.md kinematics if-statement anchors.

Pins the exact AST If node count, positions and test-expression root
names (Name ids in each test, in source order, flattened across ifs;
attribute roots included) in kinematics.py, and the documented
``kinematics if-statement`` anchor occurrences in KINEMATICS_NOTES.md (exact empty
set: the doc carries no such anchor, and no ``if-statement``
occurrence at all), so the code/doc state is pinned exactly as it
stands. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_IF_COUNT = 6
EXPECTED_IF_POSITIONS = [(12, 4), (27, 8), (31, 8), (33, 8), (45, 4), (47, 0)]
EXPECTED_TEST_ROOTS = ['p', 'np', 'np', 'p', 'abs', 'dt', 'L2', 'r2', 'h2', 'np', 'np', 'qs', '__name__']
EXPECTED_TEST_ROOTS_PER_IF = [['p', 'np', 'np', 'p'], ['abs', 'dt', 'L2'], ['r2'], ['h2'], ['np', 'np', 'qs'], ['__name__']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_IF_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 6


def if_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree) if isinstance(node, ast.If)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def if_positions():
    return [(node.lineno, node.col_offset) for node in if_nodes()]


def if_test_roots_per_if():
    per_if = []
    for node in if_nodes():
        names = sorted(
            (x for x in ast.walk(node.test) if isinstance(x, ast.Name)),
            key=lambda x: (x.lineno, x.col_offset),
        )
        per_if.append([x.id for x in names])
    return per_if


def if_test_roots():
    roots = []
    for names in if_test_roots_per_if():
        roots += names
    return roots


def doc_anchors():
    return re.findall(r"kinematics if-statement", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_if_statement_occurrences():
    return len(re.findall(r"if-statement", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_if_statement_count_exact():
    assert len(if_nodes()) == EXPECTED_IF_COUNT


def test_kinematics_if_statement_positions_exact():
    assert if_positions() == EXPECTED_IF_POSITIONS


def test_kinematics_if_statement_test_roots_exact():
    assert if_test_roots() == EXPECTED_TEST_ROOTS


def test_kinematics_if_statement_test_roots_per_if_exact():
    assert if_test_roots_per_if() == EXPECTED_TEST_ROOTS_PER_IF


def test_kinematics_doc_if_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_if_statement_occurrences_zero():
    assert (doc_if_statement_occurrences()
            == EXPECTED_DOC_IF_STATEMENT_OCCURRENCES)


def test_kinematics_if_statement_parity_gap_pinned():
    assert len(if_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
