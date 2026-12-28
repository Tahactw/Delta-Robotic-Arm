"""Static parity contract (#2380): scripts/control.py del-statement
count/target roots vs CONTROL.md control del-statement anchors.

Pins the exact AST Delete node count, positions and target root names
in control.py (exact empty set: the script carries no del statement),
and the documented ``control del-statement`` anchor occurrences in
CONTROL.md (exact empty set: the doc carries no such anchor, and no
``del-statement`` occurrence at all), so the code/doc state is pinned
exactly as it stands. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DEL_COUNT = 0
EXPECTED_DEL_POSITIONS = []
EXPECTED_DEL_TARGET_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_DEL_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


def _roots(node):
    if isinstance(node, ast.Name):
        return [node.id]
    if isinstance(node, (ast.Attribute, ast.Subscript)):
        return _roots(node.value)
    if isinstance(node, (ast.Tuple, ast.List)):
        out = []
        for elt in node.elts:
            out += _roots(elt)
        return out
    if isinstance(node, ast.Starred):
        return _roots(node.value)
    return [type(node).__name__]


def del_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree) if isinstance(node, ast.Delete)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def del_positions():
    return [(node.lineno, node.col_offset) for node in del_nodes()]


def del_target_roots():
    roots = []
    for node in del_nodes():
        for target in node.targets:
            roots += _roots(target)
    return roots


def doc_anchors():
    text = DOC.read_text()
    return re.findall(r"control del-statement", text, flags=re.IGNORECASE)


def doc_del_statement_occurrences():
    return len(re.findall(r"del-statement", DOC.read_text(), flags=re.IGNORECASE))


def test_control_del_statement_count_exact():
    assert len(del_nodes()) == EXPECTED_DEL_COUNT


def test_control_del_statement_positions_exact():
    assert del_positions() == EXPECTED_DEL_POSITIONS


def test_control_del_statement_target_roots_exact():
    assert del_target_roots() == EXPECTED_DEL_TARGET_ROOTS


def test_control_doc_del_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_del_statement_occurrences_zero():
    assert doc_del_statement_occurrences() == EXPECTED_DOC_DEL_STATEMENT_OCCURRENCES


def test_control_del_statement_parity_gap_pinned():
    assert len(del_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
