"""Static parity contract (#3221): scripts/kinematics.py keyword-token
count/roots vs KINEMATICS_NOTES.md kinematics keyword-token anchors.

Pins exact tokenize NAME tokens where keyword.iskeyword (excluding
None/True/False), total/distinct/distribution, soft-keyword NAME tokens,
positions/roots in source order, and documented ``kinematics keyword-token``
anchors in KINEMATICS_NOTES.md (exact empty set; no ``keyword-token`` occurrence at all).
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

EXPECTED_TOTAL = 25
EXPECTED_DISTINCT = 11
EXPECTED_DISTRIBUTION = {'as': 1, 'def': 1, 'for': 3, 'if': 6, 'import': 1, 'in': 3, 'lambda': 1, 'not': 2, 'or': 1, 'raise': 5, 'return': 1}
EXPECTED_SOFT = {}
EXPECTED_SOFT_TOTAL = 0
EXPECTED_POSITIONS = [(1, 0), (1, 13), (5, 0), (12, 4), (12, 23), (12, 26), (13, 8), (15, 4), (15, 12), (27, 8), (27, 25), (31, 8), (31, 23), (33, 8), (33, 24), (40, 27), (45, 4), (45, 7), (45, 36), (46, 4), (47, 0), (48, 4), (48, 10), (50, 8), (50, 18)]
EXPECTED_ROOTS = ['import', 'as', 'def', 'if', 'or', 'not', 'raise', 'for', 'in', 'if', 'raise', 'if', 'raise', 'if', 'raise', 'lambda', 'if', 'not', 'raise', 'return', 'if', 'for', 'in', 'for', 'in']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 25


def _name_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.NAME]


def keyword_tokens():
    return [t for t in _name_tokens()
            if keyword.iskeyword(t.string)
            and t.string not in ("None", "True", "False")]


def soft_tokens():
    return [t for t in _name_tokens() if keyword.issoftkeyword(t.string)]


def doc_anchors():
    return re.findall(r"kinematics keyword-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"keyword-token", DOC.read_text(), flags=re.IGNORECASE))


def test_kinematics_keyword_total_exact():
    assert len(keyword_tokens()) == EXPECTED_TOTAL


def test_kinematics_keyword_distinct_exact():
    assert len(set(t.string for t in keyword_tokens())) == EXPECTED_DISTINCT


def test_kinematics_keyword_distribution_exact():
    assert dict(sorted(Counter(t.string for t in keyword_tokens()).items())) == EXPECTED_DISTRIBUTION


def test_kinematics_keyword_soft_exact():
    assert dict(sorted(Counter(t.string for t in soft_tokens()).items())) == EXPECTED_SOFT
    assert len(soft_tokens()) == EXPECTED_SOFT_TOTAL


def test_kinematics_keyword_positions_exact():
    assert [t.start for t in keyword_tokens()] == EXPECTED_POSITIONS


def test_kinematics_keyword_roots_exact():
    assert [t.string for t in keyword_tokens()] == EXPECTED_ROOTS


def test_kinematics_doc_keyword_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_keyword_occurrences_zero():
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES


def test_kinematics_keyword_parity_gap_pinned():
    assert len(keyword_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
