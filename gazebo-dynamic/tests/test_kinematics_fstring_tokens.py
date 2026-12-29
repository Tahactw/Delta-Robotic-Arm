"""Static parity contract (#3434): scripts/kinematics.py fstring-token
count/roots vs documented fstring-token anchors.

Pins exact Python 3.12 tokenize FSTRING_START / FSTRING_MIDDLE /
FSTRING_END tokens: counts, combined total, distinct START/END string
histograms (absent classes pinned zero), empty MIDDLE, MIDDLE total
chars, max MIDDLE length, MIDDLE with escaped braces, max nesting
depth, multiline f-strings, roots in source order, and documented
``fstring-token`` anchors in Markdown under gazebo-dynamic/ (exact
empty set; no ``fstring-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_START = 5
EXPECTED_MIDDLE = 6
EXPECTED_END = 5
EXPECTED_COMBINED = 16
EXPECTED_START_STRINGS = {'f"': 5, "f'": 0, 'f"""': 0, "f'''": 0, 'F"': 0, "F'": 0, 'rf"': 0, "rf'": 0, 'fr"': 0, "fr'": 0}
EXPECTED_END_STRINGS = {'"': 5, "'": 0, '"""': 0, "'''": 0}
EXPECTED_EMPTY_MIDDLE = 0
EXPECTED_MIDDLE_CHARS = 97
EXPECTED_MAX_MIDDLE = 35
EXPECTED_ESCAPED_BRACES = 0
EXPECTED_MAX_DEPTH = 1
EXPECTED_MULTILINE = 0
EXPECTED_ROOTS = [('FSTRING_START', (13, 25), (13, 27), 'f"'), ('FSTRING_MIDDLE', (13, 27), (13, 41), 'invalid point '), ('FSTRING_MIDDLE', (13, 44), (13, 79), ': expected three finite coordinates'), ('FSTRING_END', (13, 79), (13, 80), '"'), ('FSTRING_START', (27, 42), (27, 44), 'f"'), ('FSTRING_MIDDLE', (27, 44), (27, 56), 'unreachable '), ('FSTRING_END', (27, 59), (27, 60), '"'), ('FSTRING_START', (31, 40), (31, 42), 'f"'), ('FSTRING_MIDDLE', (31, 42), (31, 54), 'unreachable '), ('FSTRING_END', (31, 57), (31, 58), '"'), ('FSTRING_START', (33, 41), (33, 43), 'f"'), ('FSTRING_MIDDLE', (33, 43), (33, 55), 'unreachable '), ('FSTRING_END', (33, 58), (33, 59), '"'), ('FSTRING_START', (45, 53), (45, 55), 'f"'), ('FSTRING_MIDDLE', (45, 55), (45, 67), 'unreachable '), ('FSTRING_END', (45, 70), (45, 71), '"')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 5
START_CLASSES = ['f"', "f'", 'f"""', "f'''", 'F"', "F'", 'rf"', "rf'", 'fr"', "fr'"]
END_CLASSES = ['"', "'", '"""', "'''"]


def fstring_data():
    src = SCRIPT.read_text()
    toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    roots = []
    depth = max_depth = multiline = 0
    stack = []
    for t in toks:
        if t.type == tokenize.FSTRING_START:
            depth += 1
            max_depth = max(max_depth, depth)
            stack.append(t)
            roots.append(("FSTRING_START", t.start, t.end, t.string))
        elif t.type == tokenize.FSTRING_MIDDLE:
            roots.append(("FSTRING_MIDDLE", t.start, t.end, t.string))
        elif t.type == tokenize.FSTRING_END:
            s = stack.pop()
            depth -= 1
            if s.start[0] != t.end[0]:
                multiline += 1
            roots.append(("FSTRING_END", t.start, t.end, t.string))
    return roots, max_depth, multiline


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics fstring-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"fstring-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_fstring_counts_exact():
    roots, _, _ = fstring_data()
    assert sum(1 for k, _, _, _ in roots if k == "FSTRING_START") == EXPECTED_START
    assert sum(1 for k, _, _, _ in roots if k == "FSTRING_MIDDLE") == EXPECTED_MIDDLE
    assert sum(1 for k, _, _, _ in roots if k == "FSTRING_END") == EXPECTED_END
    assert len(roots) == EXPECTED_COMBINED


def test_kinematics_start_strings_exact():
    roots, _, _ = fstring_data()
    counts = Counter(s for k, _, _, s in roots if k == "FSTRING_START")
    assert {s: counts.get(s, 0) for s in START_CLASSES} == EXPECTED_START_STRINGS
    assert set(counts) <= set(START_CLASSES)


def test_kinematics_end_strings_exact():
    roots, _, _ = fstring_data()
    counts = Counter(s for k, _, _, s in roots if k == "FSTRING_END")
    assert {s: counts.get(s, 0) for s in END_CLASSES} == EXPECTED_END_STRINGS
    assert set(counts) <= set(END_CLASSES)


def test_kinematics_middle_stats_exact():
    roots, _, _ = fstring_data()
    middles = [s for k, _, _, s in roots if k == "FSTRING_MIDDLE"]
    assert sum(1 for s in middles if s == "") == EXPECTED_EMPTY_MIDDLE
    assert sum(len(s) for s in middles) == EXPECTED_MIDDLE_CHARS
    assert max((len(s) for s in middles), default=0) == EXPECTED_MAX_MIDDLE
    assert sum(1 for s in middles if "{{" in s or "}}" in s) == EXPECTED_ESCAPED_BRACES


def test_kinematics_depth_and_multiline_exact():
    _, max_depth, multiline = fstring_data()
    assert max_depth == EXPECTED_MAX_DEPTH
    assert multiline == EXPECTED_MULTILINE


def test_kinematics_roots_exact():
    roots, _, _ = fstring_data()
    assert roots == EXPECTED_ROOTS


def test_kinematics_positions_sorted():
    roots, _, _ = fstring_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_kinematics_doc_fstring_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    roots, _, _ = fstring_data()
    assert sum(1 for k, _, _, _ in roots if k == "FSTRING_START") - len(doc_anchors()) == EXPECTED_PARITY_GAP
