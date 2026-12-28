"""Static parity contract (#3192): scripts/vision.py indent-level count/roots vs CONTROL.md vision indent-level anchors.

Pins exact indent-level stats for vision.py (leading spaces
on non-blank lines): non-blank count, maximum indent and
its first line, non-multiple-of-4 indent count (zero pinned
explicitly), tab character count (zero pinned explicitly),
and the exact indent distribution. Also pins the exact
count of the documented "vision indent-level" anchor phrase
in CONTROL.md (the documented set, empty when that count is
zero) and exact indent-level / indent level occurrence
counts in CONTROL.md. Stdlib only; read as text, the target
script is never imported or executed.
"""
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_NONBLANK_COUNT = 561
EXPECTED_MAX_INDENT = 39
EXPECTED_FIRST_MAX_LINE = 105
EXPECTED_NON_MULTIPLE_OF_4_COUNT = 45
EXPECTED_TAB_COUNT = 0
EXPECTED_DISTRIBUTION = {0: 91, 2: 3, 4: 169, 5: 16, 8: 115, 12: 82, 16: 48, 17: 1, 18: 1, 19: 1, 20: 7, 22: 2, 23: 1, 24: 4, 25: 1, 26: 4, 29: 2, 30: 3, 31: 1, 34: 4, 35: 1, 38: 2, 39: 2}
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT = 0


def indents():
    lines = SCRIPT.read_text().splitlines()
    return [(i + 1, len(line) - len(line.lstrip(" ")))
            for i, line in enumerate(lines) if line.strip() != ""]


def test_vision_nonblank_count_exact():
    assert len(indents()) == EXPECTED_NONBLANK_COUNT


def test_vision_max_indent_exact():
    assert max(v for _, v in indents()) == EXPECTED_MAX_INDENT


def test_vision_first_max_indent_line_exact():
    pairs = indents()
    mx = max(v for _, v in pairs)
    assert next(n for n, v in pairs if v == mx) == EXPECTED_FIRST_MAX_LINE


def test_vision_non_multiple_of_4_count_exact():
    count = sum(1 for _, v in indents() if v % 4 != 0)
    assert count == EXPECTED_NON_MULTIPLE_OF_4_COUNT


def test_vision_tab_count_exact():
    assert SCRIPT.read_text().count("\t") == EXPECTED_TAB_COUNT


def test_vision_indent_distribution_exact():
    assert dict(sorted(Counter(v for _, v in indents()).items())) == EXPECTED_DISTRIBUTION


def test_vision_distribution_sums_to_nonblank():
    assert sum(EXPECTED_DISTRIBUTION.values()) == EXPECTED_NONBLANK_COUNT


def test_vision_doc_indent_level_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"vision indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_vision_doc_indent_level_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_COUNT


def test_vision_doc_indent_level_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT
