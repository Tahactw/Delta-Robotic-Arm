"""Static parity contract (#3191): scripts/kinematics.py indent-level count/roots vs KINEMATICS_NOTES.md kinematics indent-level anchors.

Pins exact indent-level stats for kinematics.py (leading spaces
on non-blank lines): non-blank count, maximum indent and
its first line, non-multiple-of-4 indent count (zero pinned
explicitly), tab character count (zero pinned explicitly),
and the exact indent distribution. Also pins the exact
count of the documented "kinematics indent-level" anchor phrase
in KINEMATICS_NOTES.md (the documented set, empty when that count is
zero) and exact indent-level / indent level occurrence
counts in KINEMATICS_NOTES.md. Stdlib only; read as text, the target
script is never imported or executed.
"""
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_NONBLANK_COUNT = 52
EXPECTED_MAX_INDENT = 12
EXPECTED_FIRST_MAX_LINE = 51
EXPECTED_NON_MULTIPLE_OF_4_COUNT = 0
EXPECTED_TAB_COUNT = 0
EXPECTED_DISTRIBUTION = {0: 6, 4: 13, 8: 31, 12: 2}
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_COUNT = 0
EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT = 0


def indents():
    lines = SCRIPT.read_text().splitlines()
    return [(i + 1, len(line) - len(line.lstrip(" ")))
            for i, line in enumerate(lines) if line.strip() != ""]


def test_kinematics_nonblank_count_exact():
    assert len(indents()) == EXPECTED_NONBLANK_COUNT


def test_kinematics_max_indent_exact():
    assert max(v for _, v in indents()) == EXPECTED_MAX_INDENT


def test_kinematics_first_max_indent_line_exact():
    pairs = indents()
    mx = max(v for _, v in pairs)
    assert next(n for n, v in pairs if v == mx) == EXPECTED_FIRST_MAX_LINE


def test_kinematics_non_multiple_of_4_count_exact():
    count = sum(1 for _, v in indents() if v % 4 != 0)
    assert count == EXPECTED_NON_MULTIPLE_OF_4_COUNT


def test_kinematics_tab_count_exact():
    assert SCRIPT.read_text().count("\t") == EXPECTED_TAB_COUNT


def test_kinematics_indent_distribution_exact():
    assert dict(sorted(Counter(v for _, v in indents()).items())) == EXPECTED_DISTRIBUTION


def test_kinematics_distribution_sums_to_nonblank():
    assert sum(EXPECTED_DISTRIBUTION.values()) == EXPECTED_NONBLANK_COUNT


def test_kinematics_doc_indent_level_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"kinematics indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_kinematics_doc_indent_level_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent-level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_COUNT


def test_kinematics_doc_indent_level_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"indent level", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_INDENT_LEVEL_SPACED_COUNT
