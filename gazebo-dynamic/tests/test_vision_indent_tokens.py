"""Static parity contract (#3375): scripts/vision.py indent-token
count/roots vs documented indent-token anchors.

Pins exact tokenize INDENT/DEDENT tokens (INDENT width = len of the
INDENT string with tabs expanded to 8; step = width minus previous
stack width): INDENT/DEDENT counts, max/final depth, distinct widths,
width histogram and step histogram (absent classes pinned zero),
tab-containing INDENT strings, positions/roots in source order, and
documented ``indent-token`` anchors in Markdown under gazebo-dynamic/
(exact empty set; no ``indent-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_INDENT = 93
EXPECTED_DEDENT = 93
EXPECTED_MAX_DEPTH = 5
EXPECTED_FINAL_DEPTH = 0
EXPECTED_DISTINCT_WIDTHS = 5
EXPECTED_WIDTHS = {0: 0, 4: 15, 8: 23, 12: 24, 16: 24, 20: 7, 24: 0, 28: 0, 32: 0}
EXPECTED_STEPS = {0: 0, 1: 0, 2: 0, 3: 0, 4: 93, 5: 0, 6: 0, 7: 0, 8: 0, 12: 0, 16: 0}
EXPECTED_TAB_INDENTS = 0
EXPECTED_POSITIONS = [(98, 0), (110, 0), (122, 0), (135, 0), (144, 0), (155, 0), (156, 0), (164, 0), (167, 0), (170, 0), (176, 0), (180, 0), (192, 0), (204, 0), (210, 0), (218, 0), (219, 0), (223, 0), (234, 0), (247, 0), (265, 0), (268, 0), (270, 0), (275, 0), (282, 0), (284, 0), (291, 0), (296, 0), (300, 0), (302, 0), (306, 0), (312, 0), (314, 0), (324, 0), (335, 0), (348, 0), (362, 0), (366, 0), (368, 0), (369, 0), (370, 0), (372, 0), (374, 0), (378, 0), (380, 0), (384, 0), (389, 0), (394, 0), (403, 0), (406, 0), (407, 0), (410, 0), (414, 0), (415, 0), (420, 0), (421, 0), (431, 0), (434, 0), (437, 0), (438, 0), (451, 0), (455, 0), (460, 0), (480, 0), (481, 0), (484, 0), (486, 0), (493, 0), (504, 0), (514, 0), (515, 0), (516, 0), (519, 0), (523, 0), (524, 0), (544, 0), (554, 0), (556, 0), (557, 0), (558, 0), (561, 0), (565, 0), (566, 0), (570, 0), (576, 0), (584, 0), (591, 0), (593, 0), (595, 0), (601, 0), (603, 0), (608, 0), (625, 0)]
EXPECTED_ROOTS = [('INDENT', 4, (98, 0)), ('DEDENT', 4, (109, 0)), ('INDENT', 4, (110, 0)), ('DEDENT', 4, (121, 0)), ('INDENT', 4, (122, 0)), ('DEDENT', 4, (134, 0)), ('INDENT', 4, (135, 0)), ('DEDENT', 4, (143, 0)), ('INDENT', 4, (144, 0)), ('INDENT', 8, (155, 0)), ('INDENT', 12, (156, 0)), ('DEDENT', 12, (157, 8)), ('INDENT', 12, (164, 0)), ('DEDENT', 12, (166, 8)), ('INDENT', 12, (167, 0)), ('DEDENT', 12, (169, 8)), ('INDENT', 12, (170, 0)), ('DEDENT', 12, (172, 4)), ('DEDENT', 8, (172, 4)), ('DEDENT', 4, (175, 0)), ('INDENT', 4, (176, 0)), ('INDENT', 8, (180, 0)), ('DEDENT', 8, (183, 4)), ('DEDENT', 4, (190, 0)), ('INDENT', 4, (192, 0)), ('INDENT', 8, (204, 0)), ('DEDENT', 8, (205, 4)), ('INDENT', 8, (210, 0)), ('DEDENT', 8, (214, 4)), ('INDENT', 8, (218, 0)), ('INDENT', 12, (219, 0)), ('DEDENT', 12, (220, 8)), ('DEDENT', 8, (222, 4)), ('INDENT', 8, (223, 0)), ('DEDENT', 8, (226, 4)), ('DEDENT', 4, (233, 0)), ('INDENT', 4, (234, 0)), ('DEDENT', 4, (246, 0)), ('INDENT', 4, (247, 0)), ('INDENT', 8, (265, 0)), ('INDENT', 12, (268, 0)), ('INDENT', 16, (270, 0)), ('DEDENT', 16, (273, 12)), ('INDENT', 16, (275, 0)), ('DEDENT', 16, (276, 12)), ('DEDENT', 12, (278, 8)), ('INDENT', 12, (282, 0)), ('INDENT', 16, (284, 0)), ('DEDENT', 16, (285, 12)), ('INDENT', 16, (291, 0)), ('DEDENT', 16, (292, 12)), ('INDENT', 16, (296, 0)), ('DEDENT', 16, (297, 12)), ('INDENT', 16, (300, 0)), ('DEDENT', 16, (301, 12)), ('INDENT', 16, (302, 0)), ('DEDENT', 16, (303, 12)), ('INDENT', 16, (306, 0)), ('DEDENT', 16, (309, 12)), ('INDENT', 16, (312, 0)), ('DEDENT', 16, (313, 12)), ('INDENT', 16, (314, 0)), ('DEDENT', 16, (315, 12)), ('DEDENT', 12, (320, 4)), ('DEDENT', 8, (320, 4)), ('DEDENT', 4, (323, 0)), ('INDENT', 4, (324, 0)), ('DEDENT', 4, (334, 0)), ('INDENT', 4, (335, 0)), ('INDENT', 8, (348, 0)), ('DEDENT', 8, (359, 4)), ('INDENT', 8, (362, 0)), ('DEDENT', 8, (365, 4)), ('INDENT', 8, (366, 0)), ('INDENT', 12, (368, 0)), ('INDENT', 16, (369, 0)), ('INDENT', 20, (370, 0)), ('DEDENT', 20, (371, 16)), ('INDENT', 20, (372, 0)), ('DEDENT', 20, (373, 12)), ('DEDENT', 16, (373, 12)), ('INDENT', 16, (374, 0)), ('DEDENT', 16, (375, 8)), ('DEDENT', 12, (375, 8)), ('DEDENT', 8, (377, 4)), ('INDENT', 8, (378, 0)), ('INDENT', 12, (380, 0)), ('DEDENT', 12, (381, 8)), ('INDENT', 12, (384, 0)), ('DEDENT', 12, (385, 8)), ('INDENT', 12, (389, 0)), ('DEDENT', 12, (391, 8)), ('DEDENT', 8, (393, 4)), ('INDENT', 8, (394, 0)), ('INDENT', 12, (403, 0)), ('INDENT', 16, (406, 0)), ('INDENT', 20, (407, 0)), ('DEDENT', 20, (408, 16)), ('INDENT', 20, (410, 0)), ('DEDENT', 20, (411, 8)), ('DEDENT', 16, (411, 8)), ('DEDENT', 12, (411, 8)), ('INDENT', 12, (414, 0)), ('INDENT', 16, (415, 0)), ('DEDENT', 16, (416, 12)), ('DEDENT', 12, (419, 8)), ('INDENT', 12, (420, 0)), ('INDENT', 16, (421, 0)), ('INDENT', 20, (431, 0)), ('DEDENT', 20, (432, 16)), ('DEDENT', 16, (433, 12)), ('INDENT', 16, (434, 0)), ('DEDENT', 16, (436, 8)), ('DEDENT', 12, (436, 8)), ('INDENT', 12, (437, 0)), ('INDENT', 16, (438, 0)), ('DEDENT', 16, (439, 12)), ('DEDENT', 12, (448, 8)), ('DEDENT', 8, (450, 4)), ('INDENT', 8, (451, 0)), ('DEDENT', 8, (454, 4)), ('INDENT', 8, (455, 0)), ('DEDENT', 8, (458, 0)), ('DEDENT', 4, (458, 0)), ('INDENT', 4, (460, 0)), ('INDENT', 8, (480, 0)), ('INDENT', 12, (481, 0)), ('DEDENT', 12, (482, 8)), ('INDENT', 12, (484, 0)), ('DEDENT', 12, (485, 4)), ('DEDENT', 8, (485, 4)), ('INDENT', 8, (486, 0)), ('DEDENT', 8, (491, 4)), ('INDENT', 8, (493, 0)), ('DEDENT', 8, (496, 4)), ('DEDENT', 4, (503, 0)), ('INDENT', 4, (504, 0)), ('INDENT', 8, (514, 0)), ('INDENT', 12, (515, 0)), ('INDENT', 16, (516, 0)), ('DEDENT', 16, (517, 12)), ('INDENT', 16, (519, 0)), ('DEDENT', 16, (520, 4)), ('DEDENT', 12, (520, 4)), ('DEDENT', 8, (520, 4)), ('INDENT', 8, (523, 0)), ('INDENT', 12, (524, 0)), ('DEDENT', 12, (525, 8)), ('DEDENT', 8, (528, 4)), ('DEDENT', 4, (543, 0)), ('INDENT', 4, (544, 0)), ('INDENT', 8, (554, 0)), ('INDENT', 12, (556, 0)), ('INDENT', 16, (557, 0)), ('INDENT', 20, (558, 0)), ('DEDENT', 20, (559, 16)), ('INDENT', 20, (561, 0)), ('DEDENT', 20, (562, 8)), ('DEDENT', 16, (562, 8)), ('DEDENT', 12, (562, 8)), ('INDENT', 12, (565, 0)), ('INDENT', 16, (566, 0)), ('DEDENT', 16, (567, 12)), ('INDENT', 16, (570, 0)), ('DEDENT', 16, (571, 12)), ('DEDENT', 12, (572, 4)), ('DEDENT', 8, (572, 4)), ('DEDENT', 4, (575, 0)), ('INDENT', 4, (576, 0)), ('INDENT', 8, (584, 0)), ('DEDENT', 8, (590, 4)), ('INDENT', 8, (591, 0)), ('INDENT', 12, (593, 0)), ('DEDENT', 12, (594, 8)), ('INDENT', 12, (595, 0)), ('INDENT', 16, (601, 0)), ('DEDENT', 16, (602, 12)), ('INDENT', 16, (603, 0)), ('DEDENT', 16, (607, 4)), ('DEDENT', 12, (607, 4)), ('DEDENT', 8, (607, 4)), ('INDENT', 8, (608, 0)), ('INDENT', 12, (625, 0)), ('DEDENT', 12, (626, 8)), ('DEDENT', 8, (627, 0)), ('DEDENT', 4, (627, 0))]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 93

WIDTH_CLASSES = [0, 4, 8, 12, 16, 20, 24, 28, 32]
STEP_CLASSES = [0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 16]


def indent_data():
    toks = list(tokenize.generate_tokens(
        io.StringIO(SCRIPT.read_text()).readline))
    widths, steps, stack, roots = [], [], [0], []
    depth = max_depth = tabs = 0
    indent = dedent = 0
    positions = []
    for t in toks:
        if t.type == tokenize.INDENT:
            indent += 1
            positions.append(t.start)
            if "\t" in t.string:
                tabs += 1
            w = len(t.string.expandtabs(8))
            steps.append(w - stack[-1])
            widths.append(w)
            stack.append(w)
            depth += 1
            max_depth = max(max_depth, depth)
            roots.append(("INDENT", w, t.start))
        elif t.type == tokenize.DEDENT:
            dedent += 1
            w = stack.pop()
            depth -= 1
            roots.append(("DEDENT", w, t.start))
    return (indent, dedent, max_depth, depth, widths, steps, tabs,
            positions, roots)


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision indent-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"indent-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_indent_dedent_counts_exact():
    indent, dedent = indent_data()[:2]
    assert indent == EXPECTED_INDENT
    assert dedent == EXPECTED_DEDENT


def test_vision_indent_depth_exact():
    _, _, max_depth, final_depth = indent_data()[:4]
    assert max_depth == EXPECTED_MAX_DEPTH
    assert final_depth == EXPECTED_FINAL_DEPTH


def test_vision_indent_widths_exact():
    widths = indent_data()[4]
    counts = Counter(widths)
    assert len(set(widths)) == EXPECTED_DISTINCT_WIDTHS
    assert {w: counts.get(w, 0) for w in WIDTH_CLASSES} == EXPECTED_WIDTHS
    assert set(counts) <= set(WIDTH_CLASSES)


def test_vision_indent_steps_exact():
    steps = indent_data()[5]
    counts = Counter(steps)
    assert {s: counts.get(s, 0) for s in STEP_CLASSES} == EXPECTED_STEPS
    assert set(counts) <= set(STEP_CLASSES)


def test_vision_indent_tab_strings_exact():
    assert indent_data()[6] == EXPECTED_TAB_INDENTS


def test_vision_indent_positions_exact():
    assert indent_data()[7] == EXPECTED_POSITIONS


def test_vision_indent_roots_exact():
    assert indent_data()[8] == EXPECTED_ROOTS


def test_vision_indent_stack_balanced():
    roots = indent_data()[8]
    assert sum(1 for k, _, _ in roots if k == "INDENT") == EXPECTED_INDENT
    assert sum(1 for k, _, _ in roots if k == "DEDENT") == EXPECTED_DEDENT
    assert EXPECTED_INDENT == EXPECTED_DEDENT


def test_vision_doc_indent_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert indent_data()[0] - len(doc_anchors()) == EXPECTED_PARITY_GAP
