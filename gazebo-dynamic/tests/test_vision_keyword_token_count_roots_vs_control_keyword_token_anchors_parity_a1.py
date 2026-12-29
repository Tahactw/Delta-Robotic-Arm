"""Static parity contract (#3222): scripts/vision.py keyword-token
count/roots vs CONTROL.md vision keyword-token anchors.

Pins exact tokenize NAME tokens where keyword.iskeyword (excluding
None/True/False), total/distinct/distribution, soft-keyword NAME tokens,
positions/roots in source order, and documented ``vision keyword-token``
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
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_TOTAL = 263
EXPECTED_DISTINCT = 20
EXPECTED_DISTRIBUTION = {'and': 5, 'as': 1, 'break': 1, 'class': 2, 'continue': 14, 'def': 23, 'elif': 3, 'else': 19, 'for': 32, 'if': 61, 'import': 4, 'in': 42, 'is': 6, 'lambda': 2, 'not': 10, 'or': 13, 'pass': 1, 'raise': 1, 'return': 22, 'while': 1}
EXPECTED_SOFT = {'_': 4}
EXPECTED_SOFT_TOTAL = 4
EXPECTED_POSITIONS = [(45, 0), (46, 0), (48, 0), (49, 0), (49, 13), (97, 0), (106, 4), (109, 0), (118, 4), (121, 0), (127, 4), (134, 0), (140, 4), (140, 51), (140, 65), (143, 0), (153, 25), (153, 34), (154, 4), (154, 19), (154, 31), (155, 8), (155, 11), (156, 12), (163, 8), (166, 8), (169, 8), (172, 4), (175, 0), (179, 4), (179, 13), (182, 32), (182, 38), (183, 4), (190, 0), (203, 4), (203, 17), (204, 8), (209, 4), (217, 4), (218, 8), (222, 4), (226, 4), (233, 0), (237, 36), (237, 54), (238, 30), (238, 45), (240, 32), (240, 49), (242, 4), (246, 0), (258, 4), (258, 22), (258, 37), (267, 8), (269, 12), (269, 23), (272, 25), (272, 33), (272, 41), (274, 12), (274, 29), (275, 16), (281, 8), (281, 14), (283, 12), (284, 16), (286, 31), (286, 42), (287, 23), (290, 12), (291, 16), (295, 12), (296, 16), (298, 12), (300, 16), (301, 12), (301, 46), (302, 16), (303, 12), (303, 17), (303, 29), (304, 34), (305, 34), (306, 16), (311, 12), (313, 12), (320, 4), (323, 0), (327, 4), (334, 0), (346, 4), (359, 4), (363, 8), (365, 4), (367, 8), (367, 15), (368, 12), (369, 16), (371, 16), (373, 12), (377, 4), (379, 8), (380, 12), (381, 22), (381, 28), (382, 35), (382, 41), (383, 8), (384, 12), (385, 36), (385, 42), (386, 36), (386, 42), (388, 8), (393, 4), (395, 20), (395, 26), (395, 34), (395, 37), (402, 8), (402, 19), (405, 12), (405, 22), (406, 16), (407, 20), (409, 16), (413, 8), (413, 25), (414, 12), (414, 18), (414, 36), (414, 42), (415, 16), (419, 8), (419, 19), (420, 12), (420, 18), (423, 32), (423, 38), (424, 30), (430, 16), (430, 19), (430, 37), (433, 12), (436, 8), (436, 18), (437, 12), (437, 18), (438, 16), (448, 8), (450, 4), (452, 8), (454, 4), (455, 8), (455, 19), (455, 26), (455, 41), (458, 0), (479, 4), (479, 11), (480, 8), (480, 32), (481, 12), (483, 8), (485, 4), (486, 36), (487, 22), (487, 41), (488, 12), (489, 8), (491, 13), (491, 19), (491, 27), (491, 50), (492, 4), (493, 25), (494, 8), (496, 4), (503, 0), (511, 16), (511, 22), (511, 30), (511, 33), (513, 4), (513, 14), (514, 8), (514, 18), (515, 12), (516, 16), (518, 12), (522, 4), (522, 21), (523, 8), (523, 14), (523, 24), (523, 30), (524, 12), (531, 4), (533, 36), (533, 47), (534, 33), (534, 44), (535, 55), (535, 65), (536, 40), (536, 50), (538, 36), (538, 43), (539, 19), (539, 25), (539, 29), (543, 0), (553, 4), (553, 29), (555, 8), (555, 14), (556, 12), (556, 19), (557, 16), (558, 20), (560, 16), (564, 8), (564, 27), (565, 12), (565, 19), (565, 29), (565, 36), (566, 16), (569, 12), (569, 19), (569, 37), (572, 4), (575, 0), (583, 4), (590, 4), (592, 8), (592, 22), (592, 25), (594, 8), (594, 24), (594, 27), (600, 12), (600, 39), (600, 42), (602, 12), (602, 18), (607, 4), (611, 55), (611, 76), (612, 52), (612, 73), (617, 34), (617, 56), (618, 51), (618, 58), (621, 31), (621, 38), (624, 8), (624, 19), (624, 22), (626, 8)]
EXPECTED_ROOTS = ['import', 'import', 'import', 'import', 'as', 'def', 'return', 'def', 'return', 'def', 'return', 'def', 'return', 'if', 'else', 'def', 'for', 'in', 'for', 'in', 'or', 'if', 'not', 'continue', 'if', 'elif', 'else', 'return', 'def', 'for', 'in', 'for', 'in', 'return', 'def', 'if', 'is', 'raise', 'if', 'if', 'if', 'if', 'return', 'def', 'if', 'else', 'if', 'else', 'if', 'else', 'return', 'def', 'for', 'in', 'or', 'while', 'for', 'in', 'if', 'is', 'else', 'if', 'or', 'break', 'for', 'in', 'if', 'continue', 'or', 'or', 'or', 'if', 'continue', 'if', 'continue', 'if', 'pass', 'elif', 'or', 'continue', 'elif', 'not', 'and', 'or', 'or', 'continue', 'if', 'if', 'return', 'def', 'return', 'class', 'def', 'def', 'return', 'def', 'for', 'in', 'if', 'if', 'else', 'else', 'def', 'if', 'return', 'for', 'in', 'for', 'in', 'if', 'return', 'for', 'in', 'for', 'in', 'if', 'def', 'for', 'in', 'if', 'not', 'for', 'in', 'for', 'in', 'if', 'continue', 'if', 'for', 'in', 'if', 'in', 'or', 'in', 'continue', 'for', 'in', 'if', 'in', 'for', 'in', 'if', 'if', 'not', 'and', 'else', 'for', 'in', 'if', 'in', 'continue', 'return', 'def', 'return', 'def', 'return', 'for', 'in', 'if', 'def', 'for', 'in', 'if', 'or', 'continue', 'if', 'if', 'lambda', 'if', 'and', 'else', 'return', 'for', 'in', 'if', 'and', 'if', 'lambda', 'return', 'return', 'def', 'for', 'in', 'if', 'not', 'for', 'in', 'for', 'in', 'if', 'continue', 'if', 'for', 'in', 'if', 'in', 'or', 'in', 'continue', 'return', 'if', 'else', 'if', 'else', 'if', 'else', 'if', 'else', 'for', 'in', 'if', 'not', 'in', 'def', 'for', 'in', 'for', 'in', 'for', 'in', 'if', 'continue', 'if', 'for', 'in', 'if', 'in', 'or', 'in', 'continue', 'if', 'in', 'and', 'return', 'class', 'def', 'def', 'if', 'is', 'not', 'if', 'is', 'not', 'if', 'is', 'not', 'for', 'in', 'def', 'if', 'else', 'if', 'else', 'if', 'else', 'if', 'else', 'if', 'else', 'if', 'is', 'not', 'return']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 263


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
    return re.findall(r"vision keyword-token", DOC.read_text(), flags=re.IGNORECASE)


def doc_occurrences():
    return len(re.findall(r"keyword-token", DOC.read_text(), flags=re.IGNORECASE))


def test_vision_keyword_total_exact():
    assert len(keyword_tokens()) == EXPECTED_TOTAL


def test_vision_keyword_distinct_exact():
    assert len(set(t.string for t in keyword_tokens())) == EXPECTED_DISTINCT


def test_vision_keyword_distribution_exact():
    assert dict(sorted(Counter(t.string for t in keyword_tokens()).items())) == EXPECTED_DISTRIBUTION


def test_vision_keyword_soft_exact():
    assert dict(sorted(Counter(t.string for t in soft_tokens()).items())) == EXPECTED_SOFT
    assert len(soft_tokens()) == EXPECTED_SOFT_TOTAL


def test_vision_keyword_positions_exact():
    assert [t.start for t in keyword_tokens()] == EXPECTED_POSITIONS


def test_vision_keyword_roots_exact():
    assert [t.string for t in keyword_tokens()] == EXPECTED_ROOTS


def test_vision_doc_keyword_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_keyword_occurrences_zero():
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES


def test_vision_keyword_parity_gap_pinned():
    assert len(keyword_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
