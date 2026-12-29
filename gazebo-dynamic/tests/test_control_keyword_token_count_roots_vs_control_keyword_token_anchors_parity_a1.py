"""Static parity contract (#3220): scripts/control.py keyword-token
count/roots vs CONTROL.md control keyword-token anchors.

Pins exact tokenize NAME tokens where keyword.iskeyword (excluding
None/True/False), total/distinct/distribution, soft-keyword NAME tokens,
positions/roots in source order, and documented ``control keyword-token``
anchors in CONTROL.md (exact empty set; no ``keyword-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import keyword
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL = 194
EXPECTED_DISTINCT = 18
EXPECTED_DISTRIBUTION = {'and': 2, 'class': 8, 'def': 22, 'elif': 2, 'else': 12, 'except': 1, 'for': 24, 'from': 2, 'if': 39, 'import': 2, 'in': 24, 'is': 6, 'not': 7, 'or': 7, 'raise': 12, 'return': 22, 'try': 1, 'while': 1}
EXPECTED_SOFT = {'_': 1}
EXPECTED_SOFT_TOTAL = 1
EXPECTED_POSITIONS = [(38, 0), (39, 0), (39, 17), (44, 0), (53, 4), (53, 7), (54, 8), (55, 4), (61, 0), (71, 4), (72, 8), (72, 21), (72, 34), (73, 12), (74, 24), (74, 41), (78, 8), (82, 12), (88, 33), (88, 44), (88, 60), (89, 31), (89, 41), (93, 4), (97, 8), (100, 8), (104, 8), (105, 12), (109, 8), (115, 12), (118, 8), (120, 4), (121, 8), (121, 11), (121, 28), (122, 12), (123, 8), (124, 12), (127, 8), (127, 21), (133, 12), (134, 16), (136, 8), (139, 0), (148, 4), (149, 8), (150, 4), (153, 0), (160, 4), (161, 33), (161, 39), (162, 33), (162, 39), (163, 28), (163, 37), (164, 42), (164, 48), (165, 43), (165, 49), (166, 21), (166, 40), (170, 4), (172, 30), (172, 39), (173, 26), (173, 32), (174, 26), (174, 32), (175, 8), (182, 0), (198, 0), (214, 4), (214, 26), (220, 4), (226, 0), (235, 4), (240, 8), (241, 12), (246, 4), (251, 8), (252, 12), (258, 8), (261, 8), (261, 11), (261, 26), (263, 8), (266, 4), (267, 8), (268, 16), (268, 39), (274, 0), (283, 4), (285, 8), (286, 12), (289, 4), (293, 8), (295, 8), (297, 8), (303, 0), (315, 4), (317, 57), (317, 63), (318, 8), (319, 12), (320, 61), (320, 67), (322, 8), (322, 15), (323, 12), (323, 19), (325, 16), (325, 29), (326, 20), (328, 20), (330, 57), (330, 67), (338, 4), (339, 8), (341, 4), (342, 8), (343, 12), (346, 8), (353, 0), (358, 4), (362, 4), (364, 8), (364, 45), (369, 12), (373, 12), (373, 27), (375, 16), (375, 25), (375, 28), (376, 45), (376, 59), (377, 34), (378, 8), (378, 18), (381, 8), (387, 0), (405, 4), (415, 8), (415, 26), (415, 50), (416, 16), (416, 41), (417, 12), (425, 4), (427, 8), (428, 31), (428, 37), (429, 8), (430, 12), (431, 57), (432, 8), (433, 12), (435, 8), (435, 41), (435, 47), (437, 4), (438, 40), (438, 45), (438, 48), (438, 57), (439, 35), (439, 43), (439, 46), (439, 55), (442, 32), (442, 40), (442, 43), (442, 52), (444, 4), (448, 8), (449, 12), (450, 8), (450, 25), (455, 12), (459, 8), (459, 27), (463, 8), (463, 21), (464, 28), (464, 63), (466, 8), (467, 12), (468, 20), (468, 39), (471, 8), (471, 22), (475, 12), (481, 16), (483, 16), (488, 8)]
EXPECTED_ROOTS = ['import', 'from', 'import', 'def', 'if', 'not', 'raise', 'return', 'class', 'def', 'if', 'or', 'or', 'raise', 'if', 'else', 'if', 'return', 'for', 'in', 'if', 'for', 'in', 'def', 'if', 'else', 'if', 'return', 'if', 'return', 'return', 'def', 'if', 'not', 'or', 'return', 'if', 'return', 'for', 'in', 'if', 'return', 'return', 'def', 'if', 'raise', 'return', 'class', 'def', 'for', 'in', 'for', 'in', 'for', 'in', 'for', 'in', 'for', 'in', 'if', 'else', 'def', 'for', 'in', 'for', 'in', 'for', 'in', 'return', 'class', 'def', 'for', 'in', 'return', 'class', 'def', 'if', 'raise', 'def', 'if', 'raise', 'if', 'if', 'not', 'and', 'return', 'def', 'return', 'if', 'else', 'class', 'def', 'if', 'raise', 'def', 'if', 'elif', 'return', 'class', 'def', 'for', 'in', 'if', 'raise', 'for', 'in', 'for', 'in', 'for', 'in', 'for', 'in', 'if', 'else', 'if', 'else', 'def', 'return', 'def', 'if', 'raise', 'return', 'class', 'def', 'def', 'for', 'in', 'if', 'for', 'in', 'if', 'is', 'not', 'if', 'is', 'else', 'for', 'in', 'return', 'class', 'def', 'if', 'or', 'or', 'or', 'or', 'raise', 'def', 'try', 'for', 'in', 'except', 'raise', 'from', 'if', 'raise', 'return', 'for', 'in', 'def', 'if', 'is', 'not', 'else', 'if', 'is', 'not', 'else', 'if', 'is', 'not', 'else', 'def', 'if', 'raise', 'if', 'is', 'return', 'while', 'and', 'for', 'in', 'if', 'else', 'if', 'return', 'if', 'else', 'for', 'in', 'if', 'if', 'elif', 'return']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 194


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
    return re.findall(r"control keyword-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"keyword-token", DOC.read_text(), flags=re.IGNORECASE))


def test_control_keyword_total_exact():
    assert len(keyword_tokens()) == EXPECTED_TOTAL


def test_control_keyword_distinct_exact():
    assert len(set(t.string for t in keyword_tokens())) == EXPECTED_DISTINCT


def test_control_keyword_distribution_exact():
    assert dict(sorted(Counter(t.string for t in keyword_tokens()).items())) == EXPECTED_DISTRIBUTION


def test_control_keyword_soft_exact():
    assert dict(sorted(Counter(t.string for t in soft_tokens()).items())) == EXPECTED_SOFT
    assert len(soft_tokens()) == EXPECTED_SOFT_TOTAL


def test_control_keyword_positions_exact():
    assert [t.start for t in keyword_tokens()] == EXPECTED_POSITIONS


def test_control_keyword_roots_exact():
    assert [t.string for t in keyword_tokens()] == EXPECTED_ROOTS


def test_control_doc_keyword_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_keyword_occurrences_zero():
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES


def test_control_keyword_parity_gap_pinned():
    assert len(keyword_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
