"""Static parity contract (#3042): scripts/vision.py physical-line
count/length roots vs CONTROL.md vision physical-line anchors.

Pins the exact physical-line count, blank-line count, comment-only
count, max line length, over-80 count, trailing-whitespace count,
ends-with-newline flag and per-line roots (blank, comment-only,
over-80 with lengths, max-length and trailing-whitespace line
numbers) in vision.py, and the documented ``vision physical-line``
anchor occurrences in CONTROL.md (exact set as it stands), so the code/doc
state is pinned exactly. Stdlib only; read as text, the target script
is never imported or executed.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL_LINES = 626
EXPECTED_BLANK_COUNT = 65
EXPECTED_COMMENT_ONLY_COUNT = 57
EXPECTED_MAX_LENGTH = 114
EXPECTED_OVER_80_COUNT = 6
EXPECTED_TRAILING_WS_COUNT = 0
EXPECTED_ENDS_WITH_NEWLINE = True
EXPECTED_BLANK_ROOTS = [3, 10, 31, 39, 47, 50, 57, 62, 73, 95, 96, 107, 108, 119, 120, 128, 129, 133, 141, 142, 145, 173, 174, 184, 185, 189, 193, 227, 228, 232, 244, 245, 248, 321, 322, 328, 329, 333, 336, 345, 358, 364, 376, 392, 397, 418, 435, 449, 453, 456, 457, 461, 497, 498, 502, 505, 541, 542, 545, 573, 574, 577, 582, 589, 606]
EXPECTED_COMMENT_ONLY_ROOTS = [58, 59, 60, 63, 64, 65, 66, 67, 74, 75, 76, 79, 80, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 123, 130, 131, 132, 186, 187, 188, 206, 208, 215, 221, 229, 230, 231, 259, 260, 261, 262, 263, 264, 299, 307, 308, 330, 331, 332, 360, 361, 398, 399, 400, 499, 500, 501]
EXPECTED_OVER_80_ROOTS = [(82, 114), (139, 82), (165, 82), (212, 82), (611, 86), (612, 83)]
EXPECTED_MAX_LENGTH_ROOTS = [(82, 114)]
EXPECTED_TRAILING_WS_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 626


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
    return re.findall(r"vision physical-line", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_physical_line_occurrences():
    return len(re.findall(r"physical-line", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_physical_line_total_exact():
    assert len(physical_lines()) == EXPECTED_TOTAL_LINES


def test_vision_physical_line_blank_exact():
    assert len(blank_roots()) == EXPECTED_BLANK_COUNT
    assert blank_roots() == EXPECTED_BLANK_ROOTS


def test_vision_physical_line_comment_only_exact():
    assert len(comment_only_roots()) == EXPECTED_COMMENT_ONLY_COUNT
    assert comment_only_roots() == EXPECTED_COMMENT_ONLY_ROOTS


def test_vision_physical_line_max_length_exact():
    assert max((len(line) for line in physical_lines()),
               default=0) == EXPECTED_MAX_LENGTH
    assert max_length_roots() == EXPECTED_MAX_LENGTH_ROOTS


def test_vision_physical_line_over_80_exact():
    assert len(over_80_roots()) == EXPECTED_OVER_80_COUNT
    assert over_80_roots() == EXPECTED_OVER_80_ROOTS


def test_vision_physical_line_trailing_ws_exact():
    assert len(trailing_ws_roots()) == EXPECTED_TRAILING_WS_COUNT
    assert trailing_ws_roots() == EXPECTED_TRAILING_WS_ROOTS


def test_vision_physical_line_ends_with_newline_exact():
    assert SCRIPT.read_text().endswith("\n") == \
        EXPECTED_ENDS_WITH_NEWLINE


def test_vision_doc_physical_line_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_physical_line_occurrences() == \
        EXPECTED_DOC_PHYSICAL_LINE_OCCURRENCES


def test_vision_physical_line_parity_gap_pinned():
    assert len(physical_lines()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
