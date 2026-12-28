"""Static parity contract (#2321): scripts/vision.py loop-control break/continue statement counts vs CONTROL.md vision loop-control anchors.

Pins the exact ordered Break/Continue AST node type names in
vision.py, in source order, the exact Break count, Continue
count and total, the ordered unique kinds, the exact count of
the documented "vision loop-control" anchor phrase in CONTROL.md
(the documented set, empty when that count is zero), and the
exact whole-word break/continue occurrence counts in CONTROL.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_KINDS = ['Continue', 'Break', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue', 'Continue']
EXPECTED_UNIQUE_KINDS = ['Continue', 'Break']
EXPECTED_BREAK_COUNT = 1
EXPECTED_CONTINUE_COUNT = 14
EXPECTED_TOTAL_COUNT = 15
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_BREAK_WORD_COUNT = 0
EXPECTED_DOC_CONTINUE_WORD_COUNT = 0
EXPECTED_DOC_LOOP_CONTROL_WORD_COUNT = 0


def loop_control_kinds():
    tree = ast.parse(SCRIPT.read_text())
    nodes = sorted(
        [n for n in ast.walk(tree)
         if isinstance(n, (ast.Break, ast.Continue))],
        key=lambda n: (n.lineno, n.col_offset),
    )
    return [type(n).__name__ for n in nodes]


def unique(values):
    out = []
    for value in values:
        if value not in out:
            out.append(value)
    return out


def test_vision_loop_control_kinds_exact():
    assert loop_control_kinds() == EXPECTED_KINDS


def test_vision_loop_control_unique_kinds_exact():
    assert unique(loop_control_kinds()) == EXPECTED_UNIQUE_KINDS


def test_vision_break_count_exact():
    assert loop_control_kinds().count("Break") == EXPECTED_BREAK_COUNT


def test_vision_continue_count_exact():
    kinds = loop_control_kinds()
    assert kinds.count("Continue") == EXPECTED_CONTINUE_COUNT


def test_vision_loop_control_total_count_exact():
    assert len(loop_control_kinds()) == EXPECTED_TOTAL_COUNT


def test_vision_doc_loop_control_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"vision loop-control", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_vision_doc_break_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\bbreak\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BREAK_WORD_COUNT


def test_vision_doc_continue_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\bcontinue\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_CONTINUE_WORD_COUNT


def test_vision_doc_loop_control_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"loop-control", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_LOOP_CONTROL_WORD_COUNT
