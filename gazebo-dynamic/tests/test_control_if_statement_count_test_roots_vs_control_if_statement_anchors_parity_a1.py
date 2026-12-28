"""Static parity contract (#2500): scripts/control.py if-statement
count/test roots vs CONTROL.md control if-statement anchors.

Pins the exact AST If node count, positions and test-expression root
names (Name ids in each test, in source order, flattened across ifs;
attribute roots included) in control.py, and the documented
``control if-statement`` anchor occurrences in CONTROL.md (exact empty
set: the doc carries no such anchor, and no ``if-statement``
occurrence at all), so the code/doc state is pinned exactly as it
stands. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_IF_COUNT = 30
EXPECTED_IF_POSITIONS = [(53, 4), (72, 8), (78, 8), (97, 8), (104, 8), (109, 8), (121, 8), (123, 8), (133, 12), (148, 4), (240, 8), (251, 8), (258, 8), (261, 8), (285, 8), (293, 8), (295, 8), (318, 8), (326, 20), (342, 8), (369, 12), (375, 16), (415, 8), (432, 8), (448, 8), (450, 8), (466, 8), (475, 12), (481, 16), (483, 16)]
EXPECTED_TEST_ROOTS = ['math', 'value', 'vmax', 'amax', 'jmax', 'd', 'vmax', 'amax', 'amax', 'j', 'accel_dist', 'd', 'd', 'amax', 'tj_full', 'self', 't', 't', 'self', 'remaining', 'vmax', 'self', 'dt', 'saturated', 'saturated', 'error', 'raw', 'self', 'delta', 'delta', 'min', 'usable', 'count', 'index', 'abs', 'torque', 'self', 'value', 'self', 'self', 'self', 'self', 'self', 'len', 'values', 'dt', 'self', 'dt', 'self', 'val', 'cur', 'max_step', 'val', 'cur', 'max_step']
EXPECTED_TEST_ROOTS_PER_IF = [['math', 'value'], ['vmax', 'amax', 'jmax'], ['d'], ['vmax', 'amax', 'amax', 'j'], ['accel_dist', 'd'], ['d', 'amax', 'tj_full'], ['self', 't'], ['t', 'self'], ['remaining'], ['vmax'], ['self'], ['dt'], ['saturated'], ['saturated', 'error', 'raw'], ['self'], ['delta'], ['delta'], ['min', 'usable'], ['count'], ['index'], ['abs', 'torque', 'self'], ['value'], ['self', 'self', 'self', 'self', 'self'], ['len', 'values'], ['dt'], ['self'], ['dt'], ['self'], ['val', 'cur', 'max_step'], ['val', 'cur', 'max_step']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_IF_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 30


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
    return re.findall(r"control if-statement", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_if_statement_occurrences():
    return len(re.findall(r"if-statement", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_if_statement_count_exact():
    assert len(if_nodes()) == EXPECTED_IF_COUNT


def test_control_if_statement_positions_exact():
    assert if_positions() == EXPECTED_IF_POSITIONS


def test_control_if_statement_test_roots_exact():
    assert if_test_roots() == EXPECTED_TEST_ROOTS


def test_control_if_statement_test_roots_per_if_exact():
    assert if_test_roots_per_if() == EXPECTED_TEST_ROOTS_PER_IF


def test_control_doc_if_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_if_statement_occurrences_zero():
    assert (doc_if_statement_occurrences()
            == EXPECTED_DOC_IF_STATEMENT_OCCURRENCES)


def test_control_if_statement_parity_gap_pinned():
    assert len(if_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
