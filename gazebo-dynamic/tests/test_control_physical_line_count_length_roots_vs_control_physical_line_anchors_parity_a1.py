"""Static parity contract (#3040): scripts/control.py physical-line
count/length roots vs CONTROL.md control physical-line anchors.

Pins the exact physical-line count, blank-line count, comment-only
count, max line length, over-80 count, trailing-whitespace count,
ends-with-newline flag and per-line roots (blank, comment-only,
over-80 with lengths, max-length and trailing-whitespace line
numbers) in control.py, and the documented ``control physical-line``
anchor occurrences in CONTROL.md (exact set as it stands), so the code/doc
state is pinned exactly. Stdlib only; read as text, the target script
is never imported or executed.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL_LINES = 488
EXPECTED_BLANK_COUNT = 54
EXPECTED_COMMENT_ONLY_COUNT = 38
EXPECTED_MAX_LENGTH = 84
EXPECTED_OVER_80_COUNT = 2
EXPECTED_TRAILING_WS_COUNT = 0
EXPECTED_ENDS_WITH_NEWLINE = True
EXPECTED_BLANK_ROOTS = [2, 8, 32, 40, 42, 43, 46, 56, 57, 63, 70, 92, 119, 137, 138, 141, 151, 152, 155, 159, 169, 176, 177, 196, 197, 200, 221, 222, 228, 234, 245, 264, 269, 270, 276, 282, 288, 298, 299, 305, 314, 336, 340, 347, 348, 357, 361, 382, 383, 389, 404, 423, 436, 443]
EXPECTED_COMMENT_ONLY_ROOTS = [58, 59, 60, 85, 96, 106, 107, 110, 111, 116, 117, 178, 179, 180, 223, 224, 225, 260, 271, 272, 273, 300, 301, 302, 349, 350, 351, 384, 385, 386, 407, 451, 452, 461, 477, 478, 479, 480]
EXPECTED_OVER_80_ROOTS = [(41, 84), (198, 81)]
EXPECTED_MAX_LENGTH_ROOTS = [(41, 84)]
EXPECTED_TRAILING_WS_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 488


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
    return re.findall(r"control physical-line", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_physical_line_occurrences():
    return len(re.findall(r"physical-line", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_physical_line_total_exact():
    assert len(physical_lines()) == EXPECTED_TOTAL_LINES


def test_control_physical_line_blank_exact():
    assert len(blank_roots()) == EXPECTED_BLANK_COUNT
    assert blank_roots() == EXPECTED_BLANK_ROOTS


def test_control_physical_line_comment_only_exact():
    assert len(comment_only_roots()) == EXPECTED_COMMENT_ONLY_COUNT
    assert comment_only_roots() == EXPECTED_COMMENT_ONLY_ROOTS


def test_control_physical_line_max_length_exact():
    assert max((len(line) for line in physical_lines()),
               default=0) == EXPECTED_MAX_LENGTH
    assert max_length_roots() == EXPECTED_MAX_LENGTH_ROOTS


def test_control_physical_line_over_80_exact():
    assert len(over_80_roots()) == EXPECTED_OVER_80_COUNT
    assert over_80_roots() == EXPECTED_OVER_80_ROOTS


def test_control_physical_line_trailing_ws_exact():
    assert len(trailing_ws_roots()) == EXPECTED_TRAILING_WS_COUNT
    assert trailing_ws_roots() == EXPECTED_TRAILING_WS_ROOTS


def test_control_physical_line_ends_with_newline_exact():
    assert SCRIPT.read_text().endswith("\n") == \
        EXPECTED_ENDS_WITH_NEWLINE


def test_control_doc_physical_line_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_physical_line_occurrences() == \
        EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES


def test_control_physical_line_parity_gap_pinned():
    assert len(physical_lines()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
