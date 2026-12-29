"""Static parity contract (#3374): scripts/kinematics.py indent-token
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_INDENT = 6
EXPECTED_DEDENT = 6
EXPECTED_MAX_DEPTH = 3
EXPECTED_FINAL_DEPTH = 0
EXPECTED_DISTINCT_WIDTHS = 3
EXPECTED_WIDTHS = {0: 0, 4: 2, 8: 3, 12: 1, 16: 0, 20: 0, 24: 0, 28: 0, 32: 0}
EXPECTED_STEPS = {0: 0, 1: 0, 2: 0, 3: 0, 4: 6, 5: 0, 6: 0, 7: 0, 8: 0, 12: 0, 16: 0}
EXPECTED_TAB_INDENTS = 0
EXPECTED_POSITIONS = [(6, 0), (13, 0), (16, 0), (48, 0), (49, 0), (51, 0)]
EXPECTED_ROOTS = [('INDENT', 4, (6, 0)), ('INDENT', 8, (13, 0)), ('DEDENT', 8, (14, 4)), ('INDENT', 8, (16, 0)), ('DEDENT', 8, (44, 4)), ('DEDENT', 4, (47, 0)), ('INDENT', 4, (48, 0)), ('INDENT', 8, (49, 0)), ('INDENT', 12, (51, 0)), ('DEDENT', 12, (53, 0)), ('DEDENT', 8, (53, 0)), ('DEDENT', 4, (53, 0))]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 6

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
        out += re.findall(r"kinematics indent-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"indent-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_indent_dedent_counts_exact():
    indent, dedent = indent_data()[:2]
    assert indent == EXPECTED_INDENT
    assert dedent == EXPECTED_DEDENT


def test_kinematics_indent_depth_exact():
    _, _, max_depth, final_depth = indent_data()[:4]
    assert max_depth == EXPECTED_MAX_DEPTH
    assert final_depth == EXPECTED_FINAL_DEPTH


def test_kinematics_indent_widths_exact():
    widths = indent_data()[4]
    counts = Counter(widths)
    assert len(set(widths)) == EXPECTED_DISTINCT_WIDTHS
    assert {w: counts.get(w, 0) for w in WIDTH_CLASSES} == EXPECTED_WIDTHS
    assert set(counts) <= set(WIDTH_CLASSES)


def test_kinematics_indent_steps_exact():
    steps = indent_data()[5]
    counts = Counter(steps)
    assert {s: counts.get(s, 0) for s in STEP_CLASSES} == EXPECTED_STEPS
    assert set(counts) <= set(STEP_CLASSES)


def test_kinematics_indent_tab_strings_exact():
    assert indent_data()[6] == EXPECTED_TAB_INDENTS


def test_kinematics_indent_positions_exact():
    assert indent_data()[7] == EXPECTED_POSITIONS


def test_kinematics_indent_roots_exact():
    assert indent_data()[8] == EXPECTED_ROOTS


def test_kinematics_indent_stack_balanced():
    roots = indent_data()[8]
    assert sum(1 for k, _, _ in roots if k == "INDENT") == EXPECTED_INDENT
    assert sum(1 for k, _, _ in roots if k == "DEDENT") == EXPECTED_DEDENT
    assert EXPECTED_INDENT == EXPECTED_DEDENT


def test_kinematics_doc_indent_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert indent_data()[0] - len(doc_anchors()) == EXPECTED_PARITY_GAP
