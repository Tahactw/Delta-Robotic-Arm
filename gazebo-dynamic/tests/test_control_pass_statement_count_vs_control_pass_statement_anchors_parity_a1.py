"""Static parity contract (#2349): scripts/control.py pass-statement
count vs CONTROL.md control pass-statement anchors.

Pins the exact AST Pass node count and positions in control.py, and
the documented ``control pass-statement`` anchor occurrences in
CONTROL.md (exact empty set: the doc carries no such anchor, and no
``pass-statement`` occurrence at all), so the code/doc divergence is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_PASS_COUNT = 0
EXPECTED_PASS_POSITIONS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PASS_STATEMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


def pass_positions():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node.lineno, node.col_offset)
        for node in ast.walk(tree)
        if isinstance(node, ast.Pass)
    )


def doc_anchors():
    text = DOC.read_text()
    return re.findall(r"control pass-statement", text, flags=re.IGNORECASE)


def doc_pass_statement_occurrences():
    return len(re.findall(r"pass-statement", DOC.read_text(), flags=re.IGNORECASE))


def test_control_pass_statement_count_exact():
    assert len(pass_positions()) == EXPECTED_PASS_COUNT


def test_control_pass_statement_positions_exact():
    assert pass_positions() == EXPECTED_PASS_POSITIONS


def test_control_doc_pass_statement_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_pass_statement_occurrences_zero():
    assert doc_pass_statement_occurrences() == EXPECTED_DOC_PASS_STATEMENT_OCCURRENCES


def test_control_documented_set_empty():
    assert set(doc_anchors()) == set()


def test_control_pass_statement_parity_gap_pinned():
    assert len(pass_positions()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
