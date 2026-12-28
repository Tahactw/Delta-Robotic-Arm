"""Static parity contract (#3041): scripts/kinematics.py physical-line
count/length roots vs KINEMATICS_NOTES.md kinematics physical-line anchors.

Pins the exact physical-line count, blank-line count, comment-only
count, max line length, over-80 count, trailing-whitespace count,
ends-with-newline flag and per-line roots (blank, comment-only,
over-80 with lengths, max-length and trailing-whitespace line
numbers) in kinematics.py, and the documented ``kinematics physical-line``
anchor occurrences in KINEMATICS_NOTES.md (exact set as it stands), so the code/doc
state is pinned exactly. Stdlib only; read as text, the target script
is never imported or executed.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TOTAL_LINES = 52
EXPECTED_BLANK_COUNT = 0
EXPECTED_COMMENT_ONLY_COUNT = 5
EXPECTED_MAX_LENGTH = 90
EXPECTED_OVER_80_COUNT = 2
EXPECTED_TRAILING_WS_COUNT = 0
EXPECTED_ENDS_WITH_NEWLINE = True
EXPECTED_BLANK_ROOTS = []
EXPECTED_COMMENT_ONLY_ROOTS = [20, 21, 25, 26, 36]
EXPECTED_OVER_80_ROOTS = [(13, 81), (36, 90)]
EXPECTED_MAX_LENGTH_ROOTS = [(36, 90)]
EXPECTED_TRAILING_WS_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 52


def physical_lines():
    return SCRIPT.read_text().splitlines()


def blank_roots():
    return [n for n, line in enumerate(physical_lines(), 1)
            if not line.strip()]


def comment_only_roots():
    return [n for n, line in enumerate(physical_lines(), 1)
            if line.lstrip().startswith("#")]


def over_80_roots():
    return [(n, len(line))
            for n, line in enumerate(physical_lines(), 1)
            if len(line) > 80]


def max_length_roots():
    lines = physical_lines()
    top = max((len(line) for line in lines), default=0)
    return [(n, len(line)) for n, line in enumerate(lines, 1)
            if len(line) == top]


def trailing_ws_roots():
    return [n for n, line in enumerate(physical_lines(), 1)
            if line != line.rstrip()]


def doc_anchors():
    return re.findall(r"kinematics physical-line", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_physical_line_occurrences():
    return len(re.findall(r"physical-line", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_physical_line_total_exact():
    assert len(physical_lines()) == EXPECTED_TOTAL_LINES


def test_kinematics_physical_line_blank_exact():
    assert len(blank_roots()) == EXPECTED_BLANK_COUNT
    assert blank_roots() == EXPECTED_BLANK_ROOTS


def test_kinematics_physical_line_comment_only_exact():
    assert len(comment_only_roots()) == EXPECTED_COMMENT_ONLY_COUNT
    assert comment_only_roots() == EXPECTED_COMMENT_ONLY_ROOTS


def test_kinematics_physical_line_max_length_exact():
    assert max((len(line) for line in physical_lines()),
               default=0) == EXPECTED_MAX_LENGTH
    assert max_length_roots() == EXPECTED_MAX_LENGTH_ROOTS


def test_kinematics_physical_line_over_80_exact():
    assert len(over_80_roots()) == EXPECTED_OVER_80_COUNT
    assert over_80_roots() == EXPECTED_OVER_80_ROOTS


def test_kinematics_physical_line_trailing_ws_exact():
    assert len(trailing_ws_roots()) == EXPECTED_TRAILING_WS_COUNT
    assert trailing_ws_roots() == EXPECTED_TRAILING_WS_ROOTS


def test_kinematics_physical_line_ends_with_newline_exact():
    assert SCRIPT.read_text().endswith("\n") == \
        EXPECTED_ENDS_WITH_NEWLINE


def test_kinematics_doc_physical_line_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_physical_line_occurrences() == \
        EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES


def test_kinematics_physical_line_parity_gap_pinned():
    assert len(physical_lines()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
