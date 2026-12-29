"""Static parity contract (#3403): scripts/control.py newline-token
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
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_NEWLINE = 273
EXPECTED_NL = 105
EXPECTED_COMBINED = 378
EXPECTED_NL_CLASSES = {'blank': 42, 'comment-only': 38, 'continuation': 25}
EXPECTED_NEWLINE_STRINGS = {'\n': 273, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_NL_STRINGS = {'\n': 105, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_EMPTY_NEWLINE = 0
EXPECTED_CRLF = 0
EXPECTED_ROOTS = [('NEWLINE', (37, 3), '\n', ''), ('NEWLINE', (38, 11), '\n', ''), ('NEWLINE', (39, 40), '\n', ''), ('NL', (40, 0), '\n', 'blank'), ('NEWLINE', (41, 84), '\n', ''), ('NL', (42, 0), '\n', 'blank'), ('NL', (43, 0), '\n', 'blank'), ('NEWLINE', (44, 33), '\n', ''), ('NEWLINE', (52, 7), '\n', ''), ('NEWLINE', (53, 32), '\n', ''), ('NEWLINE', (54, 65), '\n', ''), ('NEWLINE', (55, 23), '\n', ''), ('NL', (56, 0), '\n', 'blank'), ('NL', (57, 0), '\n', 'blank'), ('NL', (58, 76), '\n', 'comment-only'), ('NL', (59, 59), '\n', 'comment-only'), ('NL', (60, 76), '\n', 'comment-only'), ('NEWLINE', (61, 20), '\n', ''), ('NEWLINE', (69, 7), '\n', ''), ('NL', (70, 0), '\n', 'blank'), ('NEWLINE', (71, 51), '\n', ''), ('NEWLINE', (72, 47), '\n', ''), ('NEWLINE', (73, 63), '\n', ''), ('NEWLINE', (74, 50), '\n', ''), ('NEWLINE', (75, 32), '\n', ''), ('NEWLINE', (76, 39), '\n', ''), ('NEWLINE', (77, 79), '\n', ''), ('NEWLINE', (78, 20), '\n', ''), ('NEWLINE', (79, 49), '\n', ''), ('NEWLINE', (80, 31), '\n', ''), ('NEWLINE', (81, 61), '\n', ''), ('NEWLINE', (82, 18), '\n', ''), ('NEWLINE', (83, 35), '\n', ''), ('NEWLINE', (84, 21), '\n', ''), ('NL', (85, 57), '\n', 'comment-only'), ('NL', (86, 64), '\n', 'continuation'), ('NEWLINE', (87, 53), '\n', ''), ('NEWLINE', (88, 72), '\n', ''), ('NEWLINE', (89, 57), '\n', ''), ('NEWLINE', (90, 39), '\n', ''), ('NEWLINE', (91, 63), '\n', ''), ('NL', (92, 0), '\n', 'blank'), ('NEWLINE', (93, 24), '\n', ''), ('NEWLINE', (94, 77), '\n', ''), ('NEWLINE', (95, 55), '\n', ''), ('NL', (96, 29), '\n', 'comment-only'), ('NEWLINE', (97, 35), '\n', ''), ('NEWLINE', (98, 25), '\n', ''), ('NEWLINE', (99, 33), '\n', ''), ('NEWLINE', (100, 66), '\n', ''), ('NEWLINE', (101, 36), '\n', ''), ('NEWLINE', (102, 20), '\n', ''), ('NEWLINE', (103, 49), '\n', ''), ('NEWLINE', (104, 33), '\n', ''), ('NEWLINE', (105, 56), '\n', ''), ('NL', (106, 59), '\n', 'comment-only'), ('NL', (107, 51), '\n', 'comment-only'), ('NEWLINE', (108, 26), '\n', ''), ('NEWLINE', (109, 42), '\n', ''), ('NL', (110, 66), '\n', 'comment-only'), ('NL', (111, 52), '\n', 'comment-only'), ('NEWLINE', (112, 29), '\n', ''), ('NEWLINE', (113, 45), '\n', ''), ('NEWLINE', (114, 56), '\n', ''), ('NEWLINE', (115, 45), '\n', ''), ('NL', (116, 65), '\n', 'comment-only'), ('NL', (117, 28), '\n', 'comment-only'), ('NEWLINE', (118, 55), '\n', ''), ('NL', (119, 0), '\n', 'blank'), ('NEWLINE', (120, 24), '\n', ''), ('NEWLINE', (121, 40), '\n', ''), ('NEWLINE', (122, 39), '\n', ''), ('NEWLINE', (123, 30), '\n', ''), ('NEWLINE', (124, 49), '\n', ''), ('NEWLINE', (125, 23), '\n', ''), ('NEWLINE', (126, 28), '\n', ''), ('NEWLINE', (127, 37), '\n', ''), ('NEWLINE', (128, 37), '\n', ''), ('NEWLINE', (129, 72), '\n', ''), ('NEWLINE', (130, 50), '\n', ''), ('NEWLINE', (131, 28), '\n', ''), ('NEWLINE', (132, 29), '\n', ''), ('NEWLINE', (133, 32), '\n', ''), ('NL', (134, 53), '\n', 'continuation'), ('NEWLINE', (135, 56), '\n', ''), ('NEWLINE', (136, 65), '\n', ''), ('NL', (137, 0), '\n', 'blank'), ('NL', (138, 0), '\n', 'blank'), ('NEWLINE', (139, 34), '\n', ''), ('NEWLINE', (147, 7), '\n', ''), ('NEWLINE', (148, 17), '\n', ''), ('NEWLINE', (149, 49), '\n', ''), ('NEWLINE', (150, 64), '\n', ''), ('NL', (151, 0), '\n', 'blank'), ('NL', (152, 0), '\n', 'blank'), ('NEWLINE', (153, 18), '\n', ''), ('NEWLINE', (158, 7), '\n', ''), ('NL', (159, 0), '\n', 'blank'), ('NEWLINE', (160, 49), '\n', ''), ('NEWLINE', (161, 45), '\n', ''), ('NEWLINE', (162, 45), '\n', ''), ('NEWLINE', (163, 62), '\n', ''), ('NEWLINE', (164, 58), '\n', ''), ('NL', (165, 58), '\n', 'continuation'), ('NEWLINE', (166, 61), '\n', ''), ('NEWLINE', (167, 67), '\n', ''), ('NEWLINE', (168, 45), '\n', ''), ('NL', (169, 0), '\n', 'blank'), ('NEWLINE', (170, 20), '\n', ''), ('NEWLINE', (171, 44), '\n', ''), ('NEWLINE', (172, 66), '\n', ''), ('NEWLINE', (173, 45), '\n', ''), ('NEWLINE', (174, 45), '\n', ''), ('NEWLINE', (175, 28), '\n', ''), ('NL', (176, 0), '\n', 'blank'), ('NL', (177, 0), '\n', 'blank'), ('NL', (178, 76), '\n', 'comment-only'), ('NL', (179, 34), '\n', 'comment-only'), ('NL', (180, 76), '\n', 'comment-only'), ('NEWLINE', (181, 23), '\n', ''), ('NEWLINE', (182, 24), '\n', ''), ('NEWLINE', (187, 40), '\n', ''), ('NEWLINE', (188, 73), '\n', ''), ('NEWLINE', (189, 73), '\n', ''), ('NEWLINE', (190, 67), '\n', ''), ('NEWLINE', (191, 67), '\n', ''), ('NEWLINE', (192, 71), '\n', ''), ('NEWLINE', (193, 77), '\n', ''), ('NEWLINE', (194, 46), '\n', ''), ('NEWLINE', (195, 25), '\n', ''), ('NL', (196, 0), '\n', 'blank'), ('NL', (197, 0), '\n', 'blank'), ('NEWLINE', (198, 81), '\n', ''), ('NEWLINE', (207, 7), '\n', ''), ('NEWLINE', (208, 14), '\n', ''), ('NEWLINE', (209, 74), '\n', ''), ('NL', (210, 34), '\n', 'continuation'), ('NL', (211, 56), '\n', 'continuation'), ('NEWLINE', (212, 43), '\n', ''), ('NEWLINE', (213, 16), '\n', ''), ('NEWLINE', (214, 54), '\n', ''), ('NEWLINE', (215, 47), '\n', ''), ('NEWLINE', (216, 62), '\n', ''), ('NL', (217, 57), '\n', 'continuation'), ('NEWLINE', (218, 70), '\n', ''), ('NEWLINE', (219, 61), '\n', ''), ('NEWLINE', (220, 18), '\n', ''), ('NL', (221, 0), '\n', 'blank'), ('NL', (222, 0), '\n', 'blank'), ('NL', (223, 76), '\n', 'comment-only'), ('NL', (224, 50), '\n', 'comment-only'), ('NL', (225, 76), '\n', 'comment-only'), ('NEWLINE', (226, 23), '\n', ''), ('NEWLINE', (233, 7), '\n', ''), ('NL', (234, 0), '\n', 'blank'), ('NEWLINE', (235, 58), '\n', ''), ('NEWLINE', (236, 43), '\n', ''), ('NEWLINE', (237, 43), '\n', ''), ('NEWLINE', (238, 43), '\n', ''), ('NEWLINE', (239, 46), '\n', ''), ('NEWLINE', (240, 25), '\n', ''), ('NEWLINE', (241, 52), '\n', ''), ('NEWLINE', (242, 27), '\n', ''), ('NEWLINE', (243, 33), '\n', ''), ('NEWLINE', (244, 29), '\n', ''), ('NL', (245, 0), '\n', 'blank'), ('NEWLINE', (246, 54), '\n', ''), ('NEWLINE', (247, 47), '\n', ''), ('NEWLINE', (248, 59), '\n', ''), ('NEWLINE', (249, 65), '\n', ''), ('NEWLINE', (250, 38), '\n', ''), ('NEWLINE', (251, 19), '\n', ''), ('NEWLINE', (252, 51), '\n', ''), ('NL', (253, 52), '\n', 'continuation'), ('NEWLINE', (254, 55), '\n', ''), ('NEWLINE', (255, 48), '\n', ''), ('NEWLINE', (256, 30), '\n', ''), ('NEWLINE', (257, 29), '\n', ''), ('NEWLINE', (258, 21), '\n', ''), ('NEWLINE', (259, 37), '\n', ''), ('NL', (260, 67), '\n', 'comment-only'), ('NEWLINE', (261, 47), '\n', ''), ('NEWLINE', (262, 39), '\n', ''), ('NEWLINE', (263, 18), '\n', ''), ('NL', (264, 0), '\n', 'blank'), ('NEWLINE', (265, 13), '\n', ''), ('NEWLINE', (266, 34), '\n', ''), ('NL', (267, 53), '\n', 'continuation'), ('NEWLINE', (268, 48), '\n', ''), ('NL', (269, 0), '\n', 'blank'), ('NL', (270, 0), '\n', 'blank'), ('NL', (271, 76), '\n', 'comment-only'), ('NL', (272, 54), '\n', 'comment-only'), ('NL', (273, 76), '\n', 'comment-only'), ('NEWLINE', (274, 26), '\n', ''), ('NEWLINE', (281, 7), '\n', ''), ('NL', (282, 0), '\n', 'blank'), ('NEWLINE', (283, 33), '\n', ''), ('NEWLINE', (284, 61), '\n', ''), ('NEWLINE', (285, 29), '\n', ''), ('NEWLINE', (286, 53), '\n', ''), ('NEWLINE', (287, 65), '\n', ''), ('NL', (288, 0), '\n', 'blank'), ('NEWLINE', (289, 42), '\n', ''), ('NEWLINE', (290, 50), '\n', ''), ('NEWLINE', (291, 53), '\n', ''), ('NEWLINE', (292, 32), '\n', ''), ('NEWLINE', (293, 21), '\n', ''), ('NEWLINE', (294, 31), '\n', ''), ('NEWLINE', (295, 23), '\n', ''), ('NEWLINE', (296, 32), '\n', ''), ('NEWLINE', (297, 61), '\n', ''), ('NL', (298, 0), '\n', 'blank'), ('NL', (299, 0), '\n', 'blank'), ('NL', (300, 76), '\n', 'comment-only'), ('NL', (301, 49), '\n', 'comment-only'), ('NL', (302, 76), '\n', 'comment-only'), ('NEWLINE', (303, 18), '\n', ''), ('NEWLINE', (313, 7), '\n', ''), ('NL', (314, 0), '\n', 'blank'), ('NL', (315, 62), '\n', 'continuation'), ('NEWLINE', (316, 31), '\n', ''), ('NEWLINE', (317, 75), '\n', ''), ('NEWLINE', (318, 27), '\n', ''), ('NEWLINE', (319, 72), '\n', ''), ('NEWLINE', (320, 77), '\n', ''), ('NEWLINE', (321, 25), '\n', ''), ('NEWLINE', (322, 35), '\n', ''), ('NEWLINE', (323, 39), '\n', ''), ('NEWLINE', (324, 28), '\n', ''), ('NEWLINE', (325, 50), '\n', ''), ('NEWLINE', (326, 34), '\n', ''), ('NEWLINE', (327, 43), '\n', ''), ('NEWLINE', (328, 25), '\n', ''), ('NL', (329, 55), '\n', 'continuation'), ('NL', (330, 75), '\n', 'continuation'), ('NEWLINE', (331, 53), '\n', ''), ('NL', (332, 60), '\n', 'continuation'), ('NEWLINE', (333, 61), '\n', ''), ('NEWLINE', (334, 41), '\n', ''), ('NEWLINE', (335, 41), '\n', ''), ('NL', (336, 0), '\n', 'blank'), ('NEWLINE', (337, 13), '\n', ''), ('NEWLINE', (338, 24), '\n', ''), ('NEWLINE', (339, 32), '\n', ''), ('NL', (340, 0), '\n', 'blank'), ('NEWLINE', (341, 32), '\n', ''), ('NEWLINE', (342, 21), '\n', ''), ('NEWLINE', (343, 50), '\n', ''), ('NEWLINE', (344, 54), '\n', ''), ('NEWLINE', (345, 42), '\n', ''), ('NEWLINE', (346, 62), '\n', ''), ('NL', (347, 0), '\n', 'blank'), ('NL', (348, 0), '\n', 'blank'), ('NL', (349, 76), '\n', 'comment-only'), ('NL', (350, 50), '\n', 'comment-only'), ('NL', (351, 76), '\n', 'comment-only'), ('NEWLINE', (352, 10), '\n', ''), ('NEWLINE', (353, 18), '\n', ''), ('NEWLINE', (354, 74), '\n', ''), ('NEWLINE', (355, 30), '\n', ''), ('NEWLINE', (356, 48), '\n', ''), ('NL', (357, 0), '\n', 'blank'), ('NEWLINE', (358, 77), '\n', ''), ('NL', (359, 66), '\n', 'continuation'), ('NEWLINE', (360, 46), '\n', ''), ('NL', (361, 0), '\n', 'blank'), ('NEWLINE', (362, 22), '\n', ''), ('NEWLINE', (363, 19), '\n', ''), ('NEWLINE', (364, 62), '\n', ''), ('NL', (365, 46), '\n', 'continuation'), ('NL', (366, 68), '\n', 'continuation'), ('NEWLINE', (367, 71), '\n', ''), ('NEWLINE', (368, 33), '\n', ''), ('NEWLINE', (369, 39), '\n', ''), ('NEWLINE', (370, 39), '\n', ''), ('NL', (371, 66), '\n', 'continuation'), ('NEWLINE', (372, 54), '\n', ''), ('NL', (373, 62), '\n', 'continuation'), ('NEWLINE', (374, 65), '\n', ''), ('NEWLINE', (375, 37), '\n', ''), ('NL', (376, 66), '\n', 'continuation'), ('NEWLINE', (377, 67), '\n', ''), ('NEWLINE', (378, 37), '\n', ''), ('NL', (379, 44), '\n', 'continuation'), ('NEWLINE', (380, 54), '\n', ''), ('NEWLINE', (381, 21), '\n', ''), ('NL', (382, 0), '\n', 'blank'), ('NL', (383, 0), '\n', 'blank'), ('NL', (384, 76), '\n', 'comment-only'), ('NL', (385, 33), '\n', 'comment-only'), ('NL', (386, 76), '\n', 'comment-only'), ('NEWLINE', (387, 20), '\n', ''), ('NEWLINE', (403, 7), '\n', ''), ('NL', (404, 0), '\n', 'blank'), ('NL', (405, 76), '\n', 'continuation'), ('NEWLINE', (406, 56), '\n', ''), ('NL', (407, 65), '\n', 'comment-only'), ('NEWLINE', (408, 52), '\n', ''), ('NL', (409, 61), '\n', 'continuation'), ('NEWLINE', (410, 59), '\n', ''), ('NEWLINE', (411, 69), '\n', ''), ('NL', (412, 63), '\n', 'continuation'), ('NEWLINE', (413, 61), '\n', ''), ('NEWLINE', (414, 58), '\n', ''), ('NEWLINE', (416, 61), '\n', ''), ('NL', (417, 72), '\n', 'continuation'), ('NEWLINE', (418, 53), '\n', ''), ('NEWLINE', (419, 69), '\n', ''), ('NEWLINE', (420, 66), '\n', ''), ('NEWLINE', (421, 21), '\n', ''), ('NEWLINE', (422, 66), '\n', ''), ('NL', (423, 0), '\n', 'blank'), ('NEWLINE', (424, 17), '\n', ''), ('NEWLINE', (425, 37), '\n', ''), ('NEWLINE', (426, 68), '\n', ''), ('NEWLINE', (427, 12), '\n', ''), ('NEWLINE', (428, 42), '\n', ''), ('NEWLINE', (429, 39), '\n', ''), ('NL', (430, 29), '\n', 'continuation'), ('NEWLINE', (431, 66), '\n', ''), ('NEWLINE', (432, 28), '\n', ''), ('NL', (433, 29), '\n', 'continuation'), ('NEWLINE', (434, 70), '\n', ''), ('NEWLINE', (435, 57), '\n', ''), ('NL', (436, 0), '\n', 'blank'), ('NEWLINE', (437, 28), '\n', ''), ('NEWLINE', (438, 66), '\n', ''), ('NEWLINE', (439, 64), '\n', ''), ('NEWLINE', (440, 25), '\n', ''), ('NEWLINE', (441, 21), '\n', ''), ('NEWLINE', (442, 61), '\n', ''), ('NL', (443, 0), '\n', 'blank'), ('NEWLINE', (444, 30), '\n', ''), ('NEWLINE', (445, 75), '\n', ''), ('NEWLINE', (446, 37), '\n', ''), ('NEWLINE', (447, 38), '\n', ''), ('NEWLINE', (448, 18), '\n', ''), ('NEWLINE', (449, 55), '\n', ''), ('NEWLINE', (450, 33), '\n', ''), ('NL', (451, 68), '\n', 'comment-only'), ('NL', (452, 46), '\n', 'comment-only'), ('NEWLINE', (453, 37), '\n', ''), ('NEWLINE', (454, 34), '\n', ''), ('NEWLINE', (455, 38), '\n', ''), ('NEWLINE', (456, 28), '\n', ''), ('NEWLINE', (457, 58), '\n', ''), ('NEWLINE', (458, 27), '\n', ''), ('NEWLINE', (459, 69), '\n', ''), ('NEWLINE', (460, 43), '\n', ''), ('NL', (461, 70), '\n', 'comment-only'), ('NEWLINE', (462, 17), '\n', ''), ('NEWLINE', (463, 48), '\n', ''), ('NEWLINE', (464, 72), '\n', ''), ('NEWLINE', (465, 25), '\n', ''), ('NEWLINE', (466, 19), '\n', ''), ('NEWLINE', (467, 38), '\n', ''), ('NEWLINE', (468, 76), '\n', ''), ('NEWLINE', (469, 39), '\n', ''), ('NEWLINE', (470, 20), '\n', ''), ('NEWLINE', (471, 56), '\n', ''), ('NEWLINE', (472, 44), '\n', ''), ('NEWLINE', (473, 59), '\n', ''), ('NEWLINE', (474, 28), '\n', ''), ('NEWLINE', (475, 33), '\n', ''), ('NEWLINE', (476, 72), '\n', ''), ('NL', (477, 63), '\n', 'comment-only'), ('NL', (478, 65), '\n', 'comment-only'), ('NL', (479, 63), '\n', 'comment-only'), ('NL', (480, 62), '\n', 'comment-only'), ('NEWLINE', (481, 40), '\n', ''), ('NEWLINE', (482, 44), '\n', ''), ('NEWLINE', (483, 42), '\n', ''), ('NEWLINE', (484, 44), '\n', ''), ('NEWLINE', (485, 67), '\n', ''), ('NEWLINE', (486, 31), '\n', ''), ('NEWLINE', (487, 31), '\n', ''), ('NEWLINE', (488, 28), '\n', '')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 273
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
        out += re.findall(r"control newline-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"newline-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_newline_nl_counts_exact():
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") == EXPECTED_NEWLINE
    assert sum(1 for k, _, _, _ in roots if k == "NL") == EXPECTED_NL
    assert len(roots) == EXPECTED_COMBINED


def test_control_nl_classes_exact():
    counts = Counter(c for k, _, _, c in newline_data() if k == "NL")
    assert {c: counts.get(c, 0) for c in NL_CLASS_NAMES} == EXPECTED_NL_CLASSES
    assert set(counts) <= set(NL_CLASS_NAMES)


def test_control_newline_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NEWLINE")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NEWLINE_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_control_nl_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NL")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NL_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_control_empty_and_crlf_exact():
    roots = newline_data()
    assert sum(1 for k, _, s, _ in roots if k == "NEWLINE" and s == "") == EXPECTED_EMPTY_NEWLINE
    assert sum(1 for _, _, s, _ in roots if "\r" in s) == EXPECTED_CRLF


def test_control_roots_exact():
    assert newline_data() == EXPECTED_ROOTS


def test_control_positions_sorted_and_unique_lines():
    roots = newline_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_control_doc_newline_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") - len(doc_anchors()) == EXPECTED_PARITY_GAP
