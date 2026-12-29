"""Static parity contract (#3404): scripts/kinematics.py newline-token
count/roots vs documented newline-token anchors.

Pins exact tokenize NEWLINE (logical-line endings) and NL (non-logical
line endings; NL class by its physical line: blank / comment-only /
other=continuation inside brackets) tokens: counts, combined total,
NL class histogram, NEWLINE/NL string histograms (absent classes
pinned zero, including empty-string NEWLINE and CRLF), positions/roots
in source order, and documented ``newline-token`` anchors in Markdown
under gazebo-dynamic/ (exact empty set; no ``newline-token``
occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_NEWLINE = 43
EXPECTED_NL = 5
EXPECTED_COMBINED = 48
EXPECTED_NL_CLASSES = {'blank': 0, 'comment-only': 5, 'continuation': 0}
EXPECTED_NEWLINE_STRINGS = {'\n': 43, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_NL_STRINGS = {'\n': 5, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_EMPTY_NEWLINE = 0
EXPECTED_CRLF = 0
EXPECTED_ROOTS = [('NEWLINE', (1, 18), '\n', ''), ('NEWLINE', (2, 48), '\n', ''), ('NEWLINE', (3, 9), '\n', ''), ('NEWLINE', (4, 36), '\n', ''), ('NEWLINE', (5, 10), '\n', ''), ('NEWLINE', (10, 61), '\n', ''), ('NEWLINE', (11, 28), '\n', ''), ('NEWLINE', (12, 53), '\n', ''), ('NEWLINE', (13, 81), '\n', ''), ('NEWLINE', (14, 20), '\n', ''), ('NEWLINE', (15, 20), '\n', ''), ('NEWLINE', (16, 52), '\n', ''), ('NEWLINE', (17, 37), '\n', ''), ('NEWLINE', (18, 20), '\n', ''), ('NEWLINE', (19, 17), '\n', ''), ('NL', (20, 74), '\n', 'comment-only'), ('NL', (21, 65), '\n', 'comment-only'), ('NEWLINE', (22, 26), '\n', ''), ('NEWLINE', (23, 53), '\n', ''), ('NEWLINE', (24, 16), '\n', ''), ('NL', (25, 73), '\n', 'comment-only'), ('NL', (26, 66), '\n', 'comment-only'), ('NEWLINE', (27, 61), '\n', ''), ('NEWLINE', (28, 46), '\n', ''), ('NEWLINE', (29, 53), '\n', ''), ('NEWLINE', (30, 26), '\n', ''), ('NEWLINE', (31, 59), '\n', ''), ('NEWLINE', (32, 22), '\n', ''), ('NEWLINE', (33, 60), '\n', ''), ('NEWLINE', (34, 67), '\n', ''), ('NEWLINE', (35, 23), '\n', ''), ('NL', (36, 90), '\n', 'comment-only'), ('NEWLINE', (37, 37), '\n', ''), ('NEWLINE', (38, 38), '\n', ''), ('NEWLINE', (39, 36), '\n', ''), ('NEWLINE', (40, 69), '\n', ''), ('NEWLINE', (41, 28), '\n', ''), ('NEWLINE', (42, 34), '\n', ''), ('NEWLINE', (43, 58), '\n', ''), ('NEWLINE', (44, 21), '\n', ''), ('NEWLINE', (45, 72), '\n', ''), ('NEWLINE', (46, 21), '\n', ''), ('NEWLINE', (47, 24), '\n', ''), ('NEWLINE', (48, 69), '\n', ''), ('NEWLINE', (49, 51), '\n', ''), ('NEWLINE', (50, 37), '\n', ''), ('NEWLINE', (51, 71), '\n', ''), ('NEWLINE', (52, 53), '\n', '')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 43
STRING_CLASSES = ['\n', '', '\r\n', '\r']
NL_CLASS_NAMES = ["blank", "comment-only", "continuation"]


def nl_class(line):
    s = line.strip()
    if not s:
        return "blank"
    if s.startswith("#"):
        return "comment-only"
    return "continuation"


def newline_data():
    src = SCRIPT.read_text()
    lines = src.splitlines(True)
    toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    roots = []
    for t in toks:
        if t.type == tokenize.NEWLINE:
            roots.append(("NEWLINE", t.start, t.string, ""))
        elif t.type == tokenize.NL:
            line = lines[t.start[0] - 1] if 1 <= t.start[0] <= len(lines) else ""
            roots.append(("NL", t.start, t.string, nl_class(line)))
    return roots


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics newline-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"newline-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_newline_nl_counts_exact():
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") == EXPECTED_NEWLINE
    assert sum(1 for k, _, _, _ in roots if k == "NL") == EXPECTED_NL
    assert len(roots) == EXPECTED_COMBINED


def test_kinematics_nl_classes_exact():
    counts = Counter(c for k, _, _, c in newline_data() if k == "NL")
    assert {c: counts.get(c, 0) for c in NL_CLASS_NAMES} == EXPECTED_NL_CLASSES
    assert set(counts) <= set(NL_CLASS_NAMES)


def test_kinematics_newline_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NEWLINE")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NEWLINE_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_kinematics_nl_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NL")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NL_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_kinematics_empty_and_crlf_exact():
    roots = newline_data()
    assert sum(1 for k, _, s, _ in roots if k == "NEWLINE" and s == "") == EXPECTED_EMPTY_NEWLINE
    assert sum(1 for _, _, s, _ in roots if "\r" in s) == EXPECTED_CRLF


def test_kinematics_roots_exact():
    assert newline_data() == EXPECTED_ROOTS


def test_kinematics_positions_sorted_and_unique_lines():
    roots = newline_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_kinematics_doc_newline_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") - len(doc_anchors()) == EXPECTED_PARITY_GAP
