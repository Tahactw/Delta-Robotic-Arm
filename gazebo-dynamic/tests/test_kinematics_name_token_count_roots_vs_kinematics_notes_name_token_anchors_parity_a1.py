"""Static parity contract (#3281): scripts/kinematics.py name-token
count/roots vs KINEMATICS_NOTES.md kinematics name-token anchors.

Pins exact tokenize NAME tokens (keyword = keyword.iskeyword, incl.
None/True/False): total/distinct, keyword and non-keyword splits,
non-keyword singletons, top-10 non-keyword tokens, positions/roots in
source order, and documented ``kinematics name-token`` anchors in KINEMATICS_NOTES.md
(exact empty set; no ``name-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import keyword
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TOTAL = 228
EXPECTED_DISTINCT = 70
EXPECTED_KEYWORD_TOTAL = 25
EXPECTED_KEYWORD_DISTINCT = 11
EXPECTED_NONKEYWORD_TOTAL = 203
EXPECTED_NONKEYWORD_DISTINCT = 59
EXPECTED_NONKEYWORD_SINGLETONS = 13
EXPECTED_TOP10 = [('np', 27), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)]
EXPECTED_POSITIONS = [(1, 0), (1, 7), (1, 13), (1, 16), (2, 0), (2, 4), (2, 8), (2, 12), (3, 0), (4, 0), (4, 7), (4, 10), (5, 0), (5, 4), (5, 7), (11, 4), (11, 8), (11, 11), (11, 19), (11, 22), (12, 4), (12, 7), (12, 9), (12, 23), (12, 26), (12, 30), (12, 33), (12, 37), (12, 40), (12, 49), (13, 8), (13, 14), (13, 42), (14, 4), (14, 11), (15, 4), (15, 8), (15, 12), (15, 15), (16, 8), (16, 12), (16, 15), (16, 22), (16, 25), (16, 29), (16, 35), (16, 38), (16, 42), (17, 8), (17, 12), (17, 15), (17, 19), (17, 22), (17, 33), (18, 8), (18, 12), (18, 16), (18, 19), (19, 8), (19, 12), (19, 16), (22, 8), (22, 12), (22, 17), (22, 19), (22, 22), (23, 8), (23, 12), (23, 15), (23, 23), (23, 26), (23, 30), (23, 36), (23, 39), (23, 43), (24, 8), (24, 13), (24, 15), (27, 8), (27, 11), (27, 15), (27, 21), (27, 25), (27, 31), (27, 57), (28, 8), (28, 14), (28, 17), (28, 22), (28, 26), (28, 34), (29, 8), (29, 13), (29, 21), (29, 29), (29, 37), (29, 50), (30, 8), (30, 13), (30, 21), (31, 8), (31, 11), (31, 23), (31, 29), (31, 55), (32, 8), (32, 13), (32, 18), (33, 8), (33, 11), (33, 24), (33, 30), (33, 56), (34, 8), (34, 13), (34, 17), (35, 8), (35, 12), (35, 15), (35, 20), (37, 8), (37, 15), (37, 17), (37, 20), (37, 27), (37, 30), (37, 35), (38, 8), (38, 15), (38, 17), (38, 20), (38, 28), (38, 31), (38, 36), (39, 8), (39, 15), (39, 20), (39, 26), (39, 31), (40, 8), (40, 12), (40, 16), (40, 23), (40, 27), (40, 34), (40, 37), (41, 8), (41, 11), (41, 18), (41, 21), (41, 24), (42, 8), (42, 11), (42, 18), (42, 21), (42, 29), (42, 31), (43, 8), (43, 15), (43, 22), (43, 26), (43, 30), (43, 32), (43, 36), (43, 38), (43, 41), (44, 4), (44, 9), (44, 12), (44, 18), (45, 4), (45, 7), (45, 11), (45, 14), (45, 18), (45, 21), (45, 30), (45, 36), (45, 42), (45, 68), (46, 4), (46, 11), (46, 15), (47, 0), (47, 3), (48, 4), (48, 8), (48, 10), (49, 8), (49, 10), (49, 12), (49, 15), (49, 19), (49, 25), (49, 28), (49, 31), (49, 39), (49, 42), (50, 8), (50, 12), (50, 14), (50, 18), (50, 21), (50, 31), (51, 12), (51, 14), (51, 17), (51, 24), (51, 27), (51, 31), (51, 36), (51, 39), (51, 43), (51, 53), (51, 55), (51, 58), (51, 64), (51, 67), (51, 70), (52, 12), (52, 18), (52, 21), (52, 27), (52, 30), (52, 37), (52, 42), (52, 44), (52, 47)]
EXPECTED_ROOTS = ['import', 'numpy', 'as', 'np', 'Rb', 'Rp', 'L1', 'L2', 'ZB', 'PHIS', 'np', 'deg2rad', 'def', 'ik', 'p', 'p', 'np', 'asarray', 'p', 'float', 'if', 'p', 'shape', 'or', 'not', 'np', 'all', 'np', 'isfinite', 'p', 'raise', 'ValueError', 'p', 'qs', 'elbows', 'for', 'phi', 'in', 'PHIS', 'u', 'np', 'array', 'np', 'cos', 'phi', 'np', 'sin', 'phi', 'S', 'Rb', 'u', 'np', 'array', 'ZB', 'A', 'p', 'Rp', 'u', 'd', 'A', 'S', 'du', 'dz', 'd', 'u', 'd', 't', 'np', 'array', 'np', 'sin', 'phi', 'np', 'cos', 'phi', 'dt', 'd', 't', 'if', 'abs', 'dt', 'L2', 'raise', 'ValueError', 'p', 'L2e', 'np', 'sqrt', 'max', 'L2', 'dt', 'c', 'L1', 'du', 'dz', 'L2e', 'L1', 'r2', 'du', 'dz', 'if', 'r2', 'raise', 'ValueError', 'p', 'h2', 'r2', 'c', 'if', 'h2', 'raise', 'ValueError', 'p', 'h2', 'max', 'h2', 'h', 'np', 'sqrt', 'h2', 'base', 'c', 'np', 'array', 'du', 'dz', 'r2', 'perp', 'h', 'np', 'array', 'dz', 'du', 'r2', 'cands', 'base', 'perp', 'base', 'perp', 'e', 'max', 'cands', 'key', 'lambda', 'v', 'v', 'a', 'negb', 'e', 'b', 'negb', 'qs', 'append', 'np', 'arctan2', 'b', 'a', 'elbows', 'append', 'S', 'L1', 'a', 'u', 'b', 'np', 'array', 'qs', 'np', 'array', 'qs', 'if', 'not', 'np', 'all', 'np', 'isfinite', 'qs', 'raise', 'ValueError', 'p', 'return', 'qs', 'elbows', 'if', '__name__', 'for', 'p', 'in', 'q', 'e', 'ik', 'p', 'print', 'p', 'np', 'rad2deg', 'q', 'round', 'for', 'i', 'phi', 'in', 'enumerate', 'PHIS', 'u', 'np', 'array', 'np', 'cos', 'phi', 'np', 'sin', 'phi', 'A', 'np', 'array', 'p', 'Rp', 'u', 'print', 'i', 'round', 'np', 'linalg', 'norm', 'e', 'i', 'A']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 228


def name_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.NAME]


def keyword_tokens():
    return [t for t in name_tokens() if keyword.iskeyword(t.string)]


def nonkeyword_tokens():
    return [t for t in name_tokens() if not keyword.iskeyword(t.string)]


def doc_anchors():
    return re.findall(r"kinematics name-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"name-token", DOC.read_text(), flags=re.IGNORECASE))


def test_kinematics_name_total_exact():
    assert len(name_tokens()) == EXPECTED_TOTAL


def test_kinematics_name_distinct_exact():
    assert len(set(t.string for t in name_tokens())) == EXPECTED_DISTINCT


def test_kinematics_name_keyword_split_exact():
    kw = keyword_tokens()
    assert (len(kw), len(set(t.string for t in kw))) == (
        EXPECTED_KEYWORD_TOTAL, EXPECTED_KEYWORD_DISTINCT)


def test_kinematics_name_nonkeyword_split_exact():
    nk = nonkeyword_tokens()
    assert (len(nk), len(set(t.string for t in nk))) == (
        EXPECTED_NONKEYWORD_TOTAL, EXPECTED_NONKEYWORD_DISTINCT)


def test_kinematics_name_nonkeyword_singletons_exact():
    counts = Counter(t.string for t in nonkeyword_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_NONKEYWORD_SINGLETONS


def test_kinematics_name_top10_exact():
    counts = Counter(t.string for t in nonkeyword_tokens())
    top10 = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top10 == EXPECTED_TOP10


def test_kinematics_name_positions_exact():
    assert [t.start for t in name_tokens()] == EXPECTED_POSITIONS


def test_kinematics_name_roots_exact():
    assert [t.string for t in name_tokens()] == EXPECTED_ROOTS


def test_kinematics_doc_name_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES


def test_kinematics_name_parity_gap_pinned():
    assert len(name_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
