"""Static parity contract (#3373): scripts/control.py indent-token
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
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_INDENT = 75
EXPECTED_DEDENT = 75
EXPECTED_MAX_DEPTH = 6
EXPECTED_FINAL_DEPTH = 0
EXPECTED_DISTINCT_WIDTHS = 6
EXPECTED_WIDTHS = {0: 0, 4: 11, 8: 22, 12: 31, 16: 5, 20: 4, 24: 2, 28: 0, 32: 0}
EXPECTED_STEPS = {0: 0, 1: 0, 2: 0, 3: 0, 4: 75, 5: 0, 6: 0, 7: 0, 8: 0, 12: 0, 16: 0}
EXPECTED_TAB_INDENTS = 0
EXPECTED_POSITIONS = [(45, 0), (54, 0), (62, 0), (72, 0), (73, 0), (79, 0), (94, 0), (98, 0), (101, 0), (105, 0), (112, 0), (121, 0), (122, 0), (124, 0), (128, 0), (134, 0), (140, 0), (149, 0), (154, 0), (161, 0), (171, 0), (183, 0), (199, 0), (215, 0), (227, 0), (236, 0), (241, 0), (247, 0), (252, 0), (259, 0), (262, 0), (267, 0), (275, 0), (284, 0), (286, 0), (290, 0), (294, 0), (296, 0), (304, 0), (317, 0), (319, 0), (323, 0), (324, 0), (326, 0), (327, 0), (329, 0), (339, 0), (342, 0), (343, 0), (354, 0), (359, 0), (363, 0), (365, 0), (370, 0), (375, 0), (376, 0), (379, 0), (388, 0), (408, 0), (417, 0), (426, 0), (428, 0), (430, 0), (433, 0), (438, 0), (445, 0), (449, 0), (453, 0), (460, 0), (464, 0), (467, 0), (472, 0), (476, 0), (482, 0), (484, 0)]
EXPECTED_ROOTS = [('INDENT', 4, (45, 0)), ('INDENT', 8, (54, 0)), ('DEDENT', 8, (55, 4)), ('DEDENT', 4, (61, 0)), ('INDENT', 4, (62, 0)), ('INDENT', 8, (72, 0)), ('INDENT', 12, (73, 0)), ('DEDENT', 12, (74, 8)), ('INDENT', 12, (79, 0)), ('DEDENT', 12, (83, 8)), ('DEDENT', 8, (93, 4)), ('INDENT', 8, (94, 0)), ('INDENT', 12, (98, 0)), ('DEDENT', 12, (100, 8)), ('INDENT', 12, (101, 0)), ('DEDENT', 12, (103, 8)), ('INDENT', 12, (105, 0)), ('DEDENT', 12, (108, 8)), ('INDENT', 12, (112, 0)), ('DEDENT', 12, (118, 8)), ('DEDENT', 8, (120, 4)), ('INDENT', 8, (121, 0)), ('INDENT', 12, (122, 0)), ('DEDENT', 12, (123, 8)), ('INDENT', 12, (124, 0)), ('DEDENT', 12, (125, 8)), ('INDENT', 12, (128, 0)), ('INDENT', 16, (134, 0)), ('DEDENT', 16, (136, 8)), ('DEDENT', 12, (136, 8)), ('DEDENT', 8, (139, 0)), ('DEDENT', 4, (139, 0)), ('INDENT', 4, (140, 0)), ('INDENT', 8, (149, 0)), ('DEDENT', 8, (150, 4)), ('DEDENT', 4, (153, 0)), ('INDENT', 4, (154, 0)), ('INDENT', 8, (161, 0)), ('DEDENT', 8, (170, 4)), ('INDENT', 8, (171, 0)), ('DEDENT', 8, (181, 0)), ('DEDENT', 4, (181, 0)), ('INDENT', 4, (183, 0)), ('DEDENT', 4, (198, 0)), ('INDENT', 4, (199, 0)), ('INDENT', 8, (215, 0)), ('DEDENT', 8, (220, 4)), ('DEDENT', 4, (226, 0)), ('INDENT', 4, (227, 0)), ('INDENT', 8, (236, 0)), ('INDENT', 12, (241, 0)), ('DEDENT', 12, (242, 8)), ('DEDENT', 8, (246, 4)), ('INDENT', 8, (247, 0)), ('INDENT', 12, (252, 0)), ('DEDENT', 12, (253, 8)), ('INDENT', 12, (259, 0)), ('DEDENT', 12, (261, 8)), ('INDENT', 12, (262, 0)), ('DEDENT', 12, (263, 8)), ('DEDENT', 8, (265, 4)), ('INDENT', 8, (267, 0)), ('DEDENT', 8, (274, 0)), ('DEDENT', 4, (274, 0)), ('INDENT', 4, (275, 0)), ('INDENT', 8, (284, 0)), ('INDENT', 12, (286, 0)), ('DEDENT', 12, (287, 8)), ('DEDENT', 8, (289, 4)), ('INDENT', 8, (290, 0)), ('INDENT', 12, (294, 0)), ('DEDENT', 12, (295, 8)), ('INDENT', 12, (296, 0)), ('DEDENT', 12, (297, 8)), ('DEDENT', 8, (303, 0)), ('DEDENT', 4, (303, 0)), ('INDENT', 4, (304, 0)), ('INDENT', 8, (317, 0)), ('INDENT', 12, (319, 0)), ('DEDENT', 12, (320, 8)), ('INDENT', 12, (323, 0)), ('INDENT', 16, (324, 0)), ('INDENT', 20, (326, 0)), ('INDENT', 24, (327, 0)), ('DEDENT', 24, (328, 20)), ('INDENT', 24, (329, 0)), ('DEDENT', 24, (332, 16)), ('DEDENT', 20, (332, 16)), ('DEDENT', 16, (334, 8)), ('DEDENT', 12, (334, 8)), ('DEDENT', 8, (337, 4)), ('INDENT', 8, (339, 0)), ('DEDENT', 8, (341, 4)), ('INDENT', 8, (342, 0)), ('INDENT', 12, (343, 0)), ('DEDENT', 12, (344, 8)), ('DEDENT', 8, (352, 0)), ('DEDENT', 4, (352, 0)), ('INDENT', 4, (354, 0)), ('INDENT', 8, (359, 0)), ('DEDENT', 8, (362, 4)), ('INDENT', 8, (363, 0)), ('INDENT', 12, (365, 0)), ('INDENT', 16, (370, 0)), ('DEDENT', 16, (371, 12)), ('INDENT', 16, (375, 0)), ('INDENT', 20, (376, 0)), ('DEDENT', 20, (378, 8)), ('DEDENT', 16, (378, 8)), ('DEDENT', 12, (378, 8)), ('INDENT', 12, (379, 0)), ('DEDENT', 12, (381, 8)), ('DEDENT', 8, (387, 0)), ('DEDENT', 4, (387, 0)), ('INDENT', 4, (388, 0)), ('INDENT', 8, (408, 0)), ('INDENT', 12, (417, 0)), ('DEDENT', 12, (419, 8)), ('DEDENT', 8, (424, 4)), ('INDENT', 8, (426, 0)), ('INDENT', 12, (428, 0)), ('DEDENT', 12, (429, 8)), ('INDENT', 12, (430, 0)), ('DEDENT', 12, (432, 8)), ('INDENT', 12, (433, 0)), ('DEDENT', 12, (435, 8)), ('DEDENT', 8, (437, 4)), ('INDENT', 8, (438, 0)), ('DEDENT', 8, (444, 4)), ('INDENT', 8, (445, 0)), ('INDENT', 12, (449, 0)), ('DEDENT', 12, (450, 8)), ('INDENT', 12, (453, 0)), ('DEDENT', 12, (456, 8)), ('INDENT', 12, (460, 0)), ('DEDENT', 12, (462, 8)), ('INDENT', 12, (464, 0)), ('DEDENT', 12, (465, 8)), ('INDENT', 12, (467, 0)), ('DEDENT', 12, (468, 8)), ('INDENT', 12, (472, 0)), ('INDENT', 16, (476, 0)), ('INDENT', 20, (482, 0)), ('DEDENT', 20, (483, 16)), ('INDENT', 20, (484, 0)), ('DEDENT', 20, (485, 16)), ('DEDENT', 16, (486, 12)), ('DEDENT', 12, (487, 8)), ('DEDENT', 8, (489, 0)), ('DEDENT', 4, (489, 0))]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 75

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
        out += re.findall(r"control indent-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"indent-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_indent_dedent_counts_exact():
    indent, dedent = indent_data()[:2]
    assert indent == EXPECTED_INDENT
    assert dedent == EXPECTED_DEDENT


def test_control_indent_depth_exact():
    _, _, max_depth, final_depth = indent_data()[:4]
    assert max_depth == EXPECTED_MAX_DEPTH
    assert final_depth == EXPECTED_FINAL_DEPTH


def test_control_indent_widths_exact():
    widths = indent_data()[4]
    counts = Counter(widths)
    assert len(set(widths)) == EXPECTED_DISTINCT_WIDTHS
    assert {w: counts.get(w, 0) for w in WIDTH_CLASSES} == EXPECTED_WIDTHS
    assert set(counts) <= set(WIDTH_CLASSES)


def test_control_indent_steps_exact():
    steps = indent_data()[5]
    counts = Counter(steps)
    assert {s: counts.get(s, 0) for s in STEP_CLASSES} == EXPECTED_STEPS
    assert set(counts) <= set(STEP_CLASSES)


def test_control_indent_tab_strings_exact():
    assert indent_data()[6] == EXPECTED_TAB_INDENTS


def test_control_indent_positions_exact():
    assert indent_data()[7] == EXPECTED_POSITIONS


def test_control_indent_roots_exact():
    assert indent_data()[8] == EXPECTED_ROOTS


def test_control_indent_stack_balanced():
    roots = indent_data()[8]
    assert sum(1 for k, _, _ in roots if k == "INDENT") == EXPECTED_INDENT
    assert sum(1 for k, _, _ in roots if k == "DEDENT") == EXPECTED_DEDENT
    assert EXPECTED_INDENT == EXPECTED_DEDENT


def test_control_doc_indent_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert indent_data()[0] - len(doc_anchors()) == EXPECTED_PARITY_GAP
