"""Static parity contract (#3161): scripts/kinematics.py blank-line count/roots vs KINEMATICS_NOTES.md kinematics blank-line anchors.

Pins the exact blank-line count in kinematics.py (lines where
strip() == ""), total and non-blank line counts, the maximum
consecutive blank run, the whitespace-only blank-line count
(pinned explicitly, zero included), the first and last blank
line numbers (zero when there is none), the exact count of
the documented "kinematics blank-line" anchor phrase in KINEMATICS_NOTES.md
(the documented set, empty when that count is zero), and
the exact blank-line / blank line occurrence counts in
KINEMATICS_NOTES.md. Stdlib only; read as text, the target script is
never imported or executed.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_BLANK_COUNT = 0
EXPECTED_TOTAL_COUNT = 52
EXPECTED_NONBLANK_COUNT = 52
EXPECTED_MAX_BLANK_RUN = 0
EXPECTED_WHITESPACE_ONLY_COUNT = 0
EXPECTED_FIRST_BLANK_LINE = 0
EXPECTED_LAST_BLANK_LINE = 0
EXPECTED_DOC_ANCHOR_COUNT = 0
EXPECTED_DOC_BLANK_LINE_COUNT = 0
EXPECTED_DOC_BLANK_LINE_SPACED_COUNT = 0


def lines():
    return SCRIPT.read_text().splitlines()


def blank_numbers():
    return [i + 1 for i, line in enumerate(lines()) if line.strip() == ""]


def test_kinematics_blank_line_count_exact():
    assert len(blank_numbers()) == EXPECTED_BLANK_COUNT


def test_kinematics_total_line_count_exact():
    assert len(lines()) == EXPECTED_TOTAL_COUNT


def test_kinematics_nonblank_line_count_exact():
    assert len(lines()) - len(blank_numbers()) == EXPECTED_NONBLANK_COUNT


def test_kinematics_max_consecutive_blank_run_exact():
    longest = run = 0
    for line in lines():
        run = run + 1 if line.strip() == "" else 0
        longest = max(longest, run)
    assert longest == EXPECTED_MAX_BLANK_RUN


def test_kinematics_whitespace_only_blank_count_exact():
    count = sum(1 for line in lines() if line != "" and line.strip() == "")
    assert count == EXPECTED_WHITESPACE_ONLY_COUNT


def test_kinematics_first_blank_line_exact():
    numbers = blank_numbers()
    assert (numbers[0] if numbers else 0) == EXPECTED_FIRST_BLANK_LINE


def test_kinematics_last_blank_line_exact():
    numbers = blank_numbers()
    assert (numbers[-1] if numbers else 0) == EXPECTED_LAST_BLANK_LINE


def test_kinematics_doc_blank_line_anchor_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"kinematics blank-line", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ANCHOR_COUNT


def test_kinematics_doc_blank_line_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"blank-line", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BLANK_LINE_COUNT


def test_kinematics_doc_blank_line_spaced_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"blank line", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BLANK_LINE_SPACED_COUNT
