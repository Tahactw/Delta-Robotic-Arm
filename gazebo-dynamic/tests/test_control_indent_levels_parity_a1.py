"""Static parity contract (#3190): scripts/control.py indent-level count/roots vs CONTROL.md control indent-level anchors.

Pins exact indent-level stats for control.py (leading spaces
on non-blank lines): non-blank count, maximum indent and
its first line, non-multiple-of-4 indent count (zero pinned
explicitly), tab character count (zero pinned explicitly),
and the exact indent distribution. Also pins the exact
count of the documented "control indent-level" anchor phrase
in CONTROL.md (the documented set, empty when that count is
zero) and exact indent-level / indent level occurrence
counts in CONTROL.md. Stdlib only; read as text, the target
script is never imported or executed.
"""
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_NONBLANK_COUNT = 434
EXPECTED_MAX_INDENT = 44
EXPECTED_FIRST_MAX_LINE = 413
EXPECTED_NON_MULTIPLE_OF_4_COUNT = 31
EXPECTED_TAB_COUNT = 0
EXPECTED_DISTRIBUTION = {0: 55, 3: 16, 4: 117, 8: 141, 12: 59, 15: 3, 16: 21, 17: 2, 20: 5, 21: 1, 24: 4, 29: 1, 30: 1, 31: 1, 34: 1, 37: 1, 39: 2, 42: 2, 44: 1}
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT = 0


def indents():
    lines = SCRIPT.read_text().splitlines()
    return [(i + 1, len(line) - len(line.lstrip(" ")))
            for i, line in enumerate(lines) if line.strip() != ""]


def test_control_nonblank_count_exact():
    assert len(indents()) == EXPECTED_NONBLANK_COUNT


def test_control_max_indent_exact():
    assert max(v for _, v in indents()) == EXPECTED_MAX_INDENT


def test_control_first_max_indent_line_exact():
    pairs = indents()
    mx = max(v for _, v in pairs)
    assert next(n for n, v in pairs if v == mx) == EXPECTED_FIRST_MAX_LINE


def test_control_non_multiple_of_4_count_exact():
    count = sum(1 for _, v in indents() if v % 4 != 0)
    assert count == EXPECTED_NON_MULTIPLE_OF_4_COUNT


def test_control_tab_count_exact():
    assert SCRIPT.read_text().count("\t") == EXPECTED_TAB_COUNT


def test_control_indent_distribution_exact():
    assert dict(sorted(Counter(v for _, v in indents()).items())) == EXPECTED_DISTRIBUTION


def test_control_distribution_sums_to_nonblank():
    assert sum(EXPECTED_DISTRIBUTION.values()) == EXPECTED_NONBLANK_COUNT


def test_control_doc_indent_level_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"control indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_control_doc_indent_level_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_COUNT


def test_control_doc_indent_level_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT
