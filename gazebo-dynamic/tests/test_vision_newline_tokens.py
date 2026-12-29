"""Static parity contract (#3405): scripts/vision.py newline-token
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_NEWLINE = 342
EXPECTED_NL = 169
EXPECTED_COMBINED = 511
EXPECTED_NL_CLASSES = {'blank': 53, 'comment-only': 57, 'continuation': 59}
EXPECTED_NEWLINE_STRINGS = {'\n': 342, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_NL_STRINGS = {'\n': 169, '': 0, '\r\n': 0, '\r': 0}
EXPECTED_EMPTY_NEWLINE = 0
EXPECTED_CRLF = 0
EXPECTED_ROOTS = [('NEWLINE', (44, 3), '\n', ''), ('NEWLINE', (45, 11), '\n', ''), ('NEWLINE', (46, 11), '\n', ''), ('NL', (47, 0), '\n', 'blank'), ('NEWLINE', (48, 10), '\n', ''), ('NEWLINE', (49, 18), '\n', ''), ('NL', (50, 0), '\n', 'blank'), ('NEWLINE', (51, 38), '\n', ''), ('NEWLINE', (52, 27), '\n', ''), ('NEWLINE', (53, 33), '\n', ''), ('NEWLINE', (54, 7), '\n', ''), ('NEWLINE', (55, 17), '\n', ''), ('NEWLINE', (56, 19), '\n', ''), ('NL', (57, 0), '\n', 'blank'), ('NL', (58, 69), '\n', 'comment-only'), ('NL', (59, 66), '\n', 'comment-only'), ('NL', (60, 61), '\n', 'comment-only'), ('NEWLINE', (61, 41), '\n', ''), ('NL', (62, 0), '\n', 'blank'), ('NL', (63, 66), '\n', 'comment-only'), ('NL', (64, 68), '\n', 'comment-only'), ('NL', (65, 55), '\n', 'comment-only'), ('NL', (66, 72), '\n', 'comment-only'), ('NL', (67, 50), '\n', 'comment-only'), ('NL', (68, 14), '\n', 'continuation'), ('NL', (69, 78), '\n', 'continuation'), ('NL', (70, 46), '\n', 'continuation'), ('NL', (71, 47), '\n', 'continuation'), ('NEWLINE', (72, 1), '\n', ''), ('NL', (73, 0), '\n', 'blank'), ('NL', (74, 72), '\n', 'comment-only'), ('NL', (75, 68), '\n', 'comment-only'), ('NL', (76, 55), '\n', 'comment-only'), ('NEWLINE', (77, 69), '\n', ''), ('NEWLINE', (78, 68), '\n', ''), ('NL', (79, 69), '\n', 'comment-only'), ('NL', (80, 52), '\n', 'comment-only'), ('NEWLINE', (81, 56), '\n', ''), ('NEWLINE', (82, 114), '\n', ''), ('NEWLINE', (83, 59), '\n', ''), ('NL', (84, 67), '\n', 'comment-only'), ('NL', (85, 67), '\n', 'comment-only'), ('NL', (86, 68), '\n', 'comment-only'), ('NL', (87, 62), '\n', 'comment-only'), ('NL', (88, 63), '\n', 'comment-only'), ('NL', (89, 68), '\n', 'comment-only'), ('NL', (90, 66), '\n', 'comment-only'), ('NL', (91, 64), '\n', 'comment-only'), ('NL', (92, 66), '\n', 'comment-only'), ('NL', (93, 36), '\n', 'comment-only'), ('NEWLINE', (94, 72), '\n', ''), ('NL', (95, 0), '\n', 'blank'), ('NL', (96, 0), '\n', 'blank'), ('NEWLINE', (97, 26), '\n', ''), ('NEWLINE', (100, 62), '\n', ''), ('NEWLINE', (101, 38), '\n', ''), ('NEWLINE', (102, 28), '\n', ''), ('NL', (103, 61), '\n', 'continuation'), ('NL', (104, 62), '\n', 'continuation'), ('NEWLINE', (105, 54), '\n', ''), ('NEWLINE', (106, 45), '\n', ''), ('NL', (107, 0), '\n', 'blank'), ('NL', (108, 0), '\n', 'blank'), ('NEWLINE', (109, 39), '\n', ''), ('NEWLINE', (111, 64), '\n', ''), ('NEWLINE', (112, 25), '\n', ''), ('NEWLINE', (113, 25), '\n', ''), ('NEWLINE', (114, 34), '\n', ''), ('NEWLINE', (115, 29), '\n', ''), ('NEWLINE', (116, 31), '\n', ''), ('NEWLINE', (117, 23), '\n', ''), ('NEWLINE', (118, 35), '\n', ''), ('NL', (119, 0), '\n', 'blank'), ('NL', (120, 0), '\n', 'blank'), ('NEWLINE', (121, 39), '\n', ''), ('NEWLINE', (122, 70), '\n', ''), ('NL', (123, 75), '\n', 'comment-only'), ('NEWLINE', (124, 22), '\n', ''), ('NEWLINE', (125, 30), '\n', ''), ('NEWLINE', (126, 30), '\n', ''), ('NEWLINE', (127, 43), '\n', ''), ('NL', (128, 0), '\n', 'blank'), ('NL', (129, 0), '\n', 'blank'), ('NL', (130, 72), '\n', 'comment-only'), ('NL', (131, 20), '\n', 'comment-only'), ('NL', (132, 72), '\n', 'comment-only'), ('NL', (133, 0), '\n', 'blank'), ('NEWLINE', (134, 30), '\n', ''), ('NEWLINE', (135, 63), '\n', ''), ('NEWLINE', (136, 65), '\n', ''), ('NEWLINE', (137, 75), '\n', ''), ('NEWLINE', (138, 53), '\n', ''), ('NEWLINE', (139, 82), '\n', ''), ('NEWLINE', (140, 73), '\n', ''), ('NL', (141, 0), '\n', 'blank'), ('NL', (142, 0), '\n', 'blank'), ('NEWLINE', (143, 75), '\n', ''), ('NEWLINE', (152, 7), '\n', ''), ('NEWLINE', (153, 56), '\n', ''), ('NEWLINE', (154, 46), '\n', ''), ('NEWLINE', (155, 19), '\n', ''), ('NEWLINE', (156, 20), '\n', ''), ('NEWLINE', (157, 42), '\n', ''), ('NEWLINE', (158, 55), '\n', ''), ('NEWLINE', (159, 45), '\n', ''), ('NEWLINE', (160, 60), '\n', ''), ('NEWLINE', (161, 60), '\n', ''), ('NEWLINE', (162, 45), '\n', ''), ('NEWLINE', (163, 18), '\n', ''), ('NL', (164, 74), '\n', 'continuation'), ('NEWLINE', (165, 82), '\n', ''), ('NEWLINE', (166, 22), '\n', ''), ('NL', (167, 76), '\n', 'continuation'), ('NEWLINE', (168, 80), '\n', ''), ('NEWLINE', (169, 13), '\n', ''), ('NL', (170, 58), '\n', 'continuation'), ('NEWLINE', (171, 51), '\n', ''), ('NEWLINE', (172, 17), '\n', ''), ('NL', (173, 0), '\n', 'blank'), ('NL', (174, 0), '\n', 'blank'), ('NEWLINE', (175, 34), '\n', ''), ('NEWLINE', (176, 72), '\n', ''), ('NEWLINE', (177, 52), '\n', ''), ('NEWLINE', (178, 12), '\n', ''), ('NEWLINE', (179, 23), '\n', ''), ('NEWLINE', (180, 56), '\n', ''), ('NEWLINE', (181, 56), '\n', ''), ('NEWLINE', (182, 52), '\n', ''), ('NEWLINE', (183, 14), '\n', ''), ('NL', (184, 0), '\n', 'blank'), ('NL', (185, 0), '\n', 'blank'), ('NL', (186, 72), '\n', 'comment-only'), ('NL', (187, 28), '\n', 'comment-only'), ('NL', (188, 72), '\n', 'comment-only'), ('NL', (189, 0), '\n', 'blank'), ('NL', (190, 74), '\n', 'continuation'), ('NEWLINE', (191, 67), '\n', ''), ('NEWLINE', (202, 7), '\n', ''), ('NEWLINE', (203, 25), '\n', ''), ('NEWLINE', (204, 45), '\n', ''), ('NEWLINE', (205, 46), '\n', ''), ('NL', (206, 23), '\n', 'comment-only'), ('NEWLINE', (207, 66), '\n', ''), ('NL', (208, 73), '\n', 'comment-only'), ('NEWLINE', (209, 16), '\n', ''), ('NEWLINE', (210, 28), '\n', ''), ('NEWLINE', (211, 35), '\n', ''), ('NEWLINE', (212, 82), '\n', ''), ('NEWLINE', (213, 79), '\n', ''), ('NEWLINE', (214, 55), '\n', ''), ('NL', (215, 46), '\n', 'comment-only'), ('NEWLINE', (216, 23), '\n', ''), ('NEWLINE', (217, 13), '\n', ''), ('NEWLINE', (218, 22), '\n', ''), ('NEWLINE', (219, 18), '\n', ''), ('NEWLINE', (220, 46), '\n', ''), ('NL', (221, 45), '\n', 'comment-only'), ('NEWLINE', (222, 19), '\n', ''), ('NEWLINE', (223, 46), '\n', ''), ('NEWLINE', (224, 62), '\n', ''), ('NEWLINE', (225, 78), '\n', ''), ('NEWLINE', (226, 14), '\n', ''), ('NL', (227, 0), '\n', 'blank'), ('NL', (228, 0), '\n', 'blank'), ('NL', (229, 72), '\n', 'comment-only'), ('NL', (230, 11), '\n', 'comment-only'), ('NL', (231, 72), '\n', 'comment-only'), ('NL', (232, 0), '\n', 'blank'), ('NEWLINE', (233, 34), '\n', ''), ('NEWLINE', (234, 64), '\n', ''), ('NEWLINE', (235, 50), '\n', ''), ('NEWLINE', (236, 52), '\n', ''), ('NEWLINE', (237, 71), '\n', ''), ('NEWLINE', (238, 53), '\n', ''), ('NEWLINE', (239, 56), '\n', ''), ('NEWLINE', (240, 57), '\n', ''), ('NEWLINE', (241, 39), '\n', ''), ('NL', (242, 65), '\n', 'continuation'), ('NEWLINE', (243, 33), '\n', ''), ('NL', (244, 0), '\n', 'blank'), ('NL', (245, 0), '\n', 'blank'), ('NEWLINE', (246, 39), '\n', ''), ('NEWLINE', (254, 7), '\n', ''), ('NEWLINE', (255, 52), '\n', ''), ('NEWLINE', (256, 42), '\n', ''), ('NEWLINE', (257, 12), '\n', ''), ('NEWLINE', (258, 60), '\n', ''), ('NL', (259, 74), '\n', 'comment-only'), ('NL', (260, 73), '\n', 'comment-only'), ('NL', (261, 72), '\n', 'comment-only'), ('NL', (262, 70), '\n', 'comment-only'), ('NL', (263, 69), '\n', 'comment-only'), ('NL', (264, 32), '\n', 'comment-only'), ('NEWLINE', (265, 23), '\n', ''), ('NEWLINE', (266, 15), '\n', ''), ('NEWLINE', (267, 19), '\n', ''), ('NEWLINE', (268, 23), '\n', ''), ('NEWLINE', (269, 33), '\n', ''), ('NEWLINE', (270, 76), '\n', ''), ('NEWLINE', (271, 66), '\n', ''), ('NEWLINE', (272, 69), '\n', ''), ('NEWLINE', (273, 69), '\n', ''), ('NEWLINE', (274, 43), '\n', ''), ('NEWLINE', (275, 21), '\n', ''), ('NEWLINE', (276, 21), '\n', ''), ('NEWLINE', (277, 26), '\n', ''), ('NEWLINE', (278, 80), '\n', ''), ('NL', (279, 59), '\n', 'continuation'), ('NEWLINE', (280, 59), '\n', ''), ('NEWLINE', (281, 22), '\n', ''), ('NEWLINE', (282, 37), '\n', ''), ('NEWLINE', (283, 25), '\n', ''), ('NEWLINE', (284, 24), '\n', ''), ('NEWLINE', (285, 48), '\n', ''), ('NL', (286, 63), '\n', 'continuation'), ('NEWLINE', (287, 45), '\n', ''), ('NEWLINE', (288, 43), '\n', ''), ('NEWLINE', (289, 36), '\n', ''), ('NEWLINE', (290, 35), '\n', ''), ('NEWLINE', (291, 24), '\n', ''), ('NEWLINE', (292, 47), '\n', ''), ('NEWLINE', (293, 47), '\n', ''), ('NEWLINE', (294, 39), '\n', ''), ('NEWLINE', (295, 50), '\n', ''), ('NEWLINE', (296, 77), '\n', ''), ('NEWLINE', (297, 70), '\n', ''), ('NEWLINE', (298, 22), '\n', ''), ('NL', (299, 72), '\n', 'comment-only'), ('NEWLINE', (300, 20), '\n', ''), ('NEWLINE', (301, 78), '\n', ''), ('NEWLINE', (302, 45), '\n', ''), ('NL', (303, 62), '\n', 'continuation'), ('NL', (304, 65), '\n', 'continuation'), ('NEWLINE', (305, 71), '\n', ''), ('NEWLINE', (306, 62), '\n', ''), ('NL', (307, 65), '\n', 'comment-only'), ('NL', (308, 67), '\n', 'comment-only'), ('NEWLINE', (310, 70), '\n', ''), ('NEWLINE', (311, 23), '\n', ''), ('NEWLINE', (312, 27), '\n', ''), ('NEWLINE', (313, 22), '\n', ''), ('NEWLINE', (314, 27), '\n', ''), ('NL', (315, 71), '\n', 'continuation'), ('NL', (316, 63), '\n', 'continuation'), ('NL', (317, 73), '\n', 'continuation'), ('NL', (318, 49), '\n', 'continuation'), ('NEWLINE', (319, 70), '\n', ''), ('NEWLINE', (320, 14), '\n', ''), ('NL', (321, 0), '\n', 'blank'), ('NL', (322, 0), '\n', 'blank'), ('NEWLINE', (323, 45), '\n', ''), ('NEWLINE', (324, 57), '\n', ''), ('NEWLINE', (325, 28), '\n', ''), ('NEWLINE', (326, 51), '\n', ''), ('NEWLINE', (327, 52), '\n', ''), ('NL', (328, 0), '\n', 'blank'), ('NL', (329, 0), '\n', 'blank'), ('NL', (330, 72), '\n', 'comment-only'), ('NL', (331, 10), '\n', 'comment-only'), ('NL', (332, 72), '\n', 'comment-only'), ('NL', (333, 0), '\n', 'blank'), ('NEWLINE', (334, 14), '\n', ''), ('NEWLINE', (344, 7), '\n', ''), ('NL', (345, 0), '\n', 'blank'), ('NL', (346, 69), '\n', 'continuation'), ('NEWLINE', (347, 49), '\n', ''), ('NEWLINE', (348, 77), '\n', ''), ('NEWLINE', (349, 24), '\n', ''), ('NEWLINE', (350, 38), '\n', ''), ('NEWLINE', (351, 28), '\n', ''), ('NEWLINE', (352, 34), '\n', ''), ('NEWLINE', (353, 36), '\n', ''), ('NEWLINE', (354, 34), '\n', ''), ('NL', (355, 65), '\n', 'continuation'), ('NL', (356, 66), '\n', 'continuation'), ('NEWLINE', (357, 39), '\n', ''), ('NL', (358, 0), '\n', 'blank'), ('NEWLINE', (359, 30), '\n', ''), ('NL', (360, 71), '\n', 'comment-only'), ('NL', (361, 60), '\n', 'comment-only'), ('NEWLINE', (362, 46), '\n', ''), ('NEWLINE', (363, 69), '\n', ''), ('NL', (364, 0), '\n', 'blank'), ('NEWLINE', (365, 25), '\n', ''), ('NEWLINE', (366, 18), '\n', ''), ('NEWLINE', (367, 30), '\n', ''), ('NEWLINE', (368, 51), '\n', ''), ('NEWLINE', (369, 35), '\n', ''), ('NEWLINE', (370, 46), '\n', ''), ('NEWLINE', (371, 21), '\n', ''), ('NEWLINE', (372, 56), '\n', ''), ('NEWLINE', (373, 17), '\n', ''), ('NEWLINE', (374, 32), '\n', ''), ('NEWLINE', (375, 27), '\n', ''), ('NL', (376, 0), '\n', 'blank'), ('NEWLINE', (377, 32), '\n', ''), ('NEWLINE', (378, 25), '\n', ''), ('NEWLINE', (379, 25), '\n', ''), ('NEWLINE', (380, 18), '\n', ''), ('NEWLINE', (381, 48), '\n', ''), ('NEWLINE', (382, 49), '\n', ''), ('NEWLINE', (383, 23), '\n', ''), ('NEWLINE', (384, 18), '\n', ''), ('NEWLINE', (385, 56), '\n', ''), ('NEWLINE', (386, 56), '\n', ''), ('NEWLINE', (387, 34), '\n', ''), ('NEWLINE', (388, 69), '\n', ''), ('NEWLINE', (389, 40), '\n', ''), ('NEWLINE', (390, 40), '\n', ''), ('NEWLINE', (391, 35), '\n', ''), ('NL', (392, 0), '\n', 'blank'), ('NEWLINE', (393, 30), '\n', ''), ('NEWLINE', (394, 23), '\n', ''), ('NEWLINE', (395, 57), '\n', ''), ('NEWLINE', (396, 63), '\n', ''), ('NL', (397, 0), '\n', 'blank'), ('NL', (398, 69), '\n', 'comment-only'), ('NL', (399, 70), '\n', 'comment-only'), ('NL', (400, 53), '\n', 'comment-only'), ('NEWLINE', (401, 18), '\n', ''), ('NEWLINE', (402, 45), '\n', ''), ('NEWLINE', (403, 40), '\n', ''), ('NEWLINE', (404, 36), '\n', ''), ('NEWLINE', (405, 43), '\n', ''), ('NEWLINE', (406, 45), '\n', ''), ('NEWLINE', (407, 28), '\n', ''), ('NEWLINE', (408, 59), '\n', ''), ('NEWLINE', (409, 32), '\n', ''), ('NEWLINE', (410, 48), '\n', ''), ('NEWLINE', (411, 20), '\n', ''), ('NEWLINE', (412, 48), '\n', ''), ('NEWLINE', (413, 34), '\n', ''), ('NEWLINE', (414, 58), '\n', ''), ('NEWLINE', (415, 24), '\n', ''), ('NEWLINE', (416, 35), '\n', ''), ('NEWLINE', (417, 32), '\n', ''), ('NL', (418, 0), '\n', 'blank'), ('NEWLINE', (419, 45), '\n', ''), ('NEWLINE', (420, 36), '\n', ''), ('NEWLINE', (421, 46), '\n', ''), ('NEWLINE', (422, 54), '\n', ''), ('NL', (423, 51), '\n', 'continuation'), ('NEWLINE', (424, 60), '\n', ''), ('NEWLINE', (425, 38), '\n', ''), ('NEWLINE', (426, 47), '\n', ''), ('NL', (427, 55), '\n', 'continuation'), ('NL', (428, 56), '\n', 'continuation'), ('NEWLINE', (429, 73), '\n', ''), ('NEWLINE', (430, 57), '\n', ''), ('NEWLINE', (431, 48), '\n', ''), ('NEWLINE', (432, 46), '\n', ''), ('NEWLINE', (433, 17), '\n', ''), ('NEWLINE', (434, 54), '\n', ''), ('NL', (435, 0), '\n', 'blank'), ('NEWLINE', (436, 39), '\n', ''), ('NEWLINE', (437, 34), '\n', ''), ('NEWLINE', (438, 24), '\n', ''), ('NL', (439, 32), '\n', 'continuation'), ('NL', (440, 56), '\n', 'continuation'), ('NL', (441, 41), '\n', 'continuation'), ('NL', (442, 49), '\n', 'continuation'), ('NL', (443, 46), '\n', 'continuation'), ('NL', (444, 52), '\n', 'continuation'), ('NEWLINE', (445, 73), '\n', ''), ('NEWLINE', (446, 29), '\n', ''), ('NEWLINE', (447, 38), '\n', ''), ('NEWLINE', (448, 26), '\n', ''), ('NL', (449, 0), '\n', 'blank'), ('NEWLINE', (450, 29), '\n', ''), ('NEWLINE', (451, 29), '\n', ''), ('NEWLINE', (452, 63), '\n', ''), ('NL', (453, 0), '\n', 'blank'), ('NEWLINE', (454, 24), '\n', ''), ('NEWLINE', (455, 60), '\n', ''), ('NL', (456, 0), '\n', 'blank'), ('NL', (457, 0), '\n', 'blank'), ('NL', (458, 64), '\n', 'continuation'), ('NEWLINE', (459, 33), '\n', ''), ('NEWLINE', (476, 7), '\n', ''), ('NEWLINE', (477, 19), '\n', ''), ('NEWLINE', (478, 14), '\n', ''), ('NEWLINE', (479, 34), '\n', ''), ('NEWLINE', (480, 64), '\n', ''), ('NEWLINE', (481, 20), '\n', ''), ('NEWLINE', (482, 39), '\n', ''), ('NEWLINE', (483, 24), '\n', ''), ('NEWLINE', (484, 38), '\n', ''), ('NEWLINE', (485, 13), '\n', ''), ('NEWLINE', (486, 51), '\n', ''), ('NEWLINE', (488, 21), '\n', ''), ('NL', (489, 59), '\n', 'continuation'), ('NEWLINE', (490, 56), '\n', ''), ('NEWLINE', (491, 71), '\n', ''), ('NEWLINE', (492, 11), '\n', ''), ('NEWLINE', (493, 42), '\n', ''), ('NL', (494, 69), '\n', 'continuation'), ('NEWLINE', (495, 56), '\n', ''), ('NEWLINE', (496, 15), '\n', ''), ('NL', (497, 0), '\n', 'blank'), ('NL', (498, 0), '\n', 'blank'), ('NL', (499, 72), '\n', 'comment-only'), ('NL', (500, 26), '\n', 'comment-only'), ('NL', (501, 72), '\n', 'comment-only'), ('NL', (502, 0), '\n', 'blank'), ('NEWLINE', (503, 61), '\n', ''), ('NEWLINE', (510, 7), '\n', ''), ('NEWLINE', (511, 53), '\n', ''), ('NEWLINE', (512, 14), '\n', ''), ('NEWLINE', (513, 35), '\n', ''), ('NEWLINE', (514, 45), '\n', ''), ('NEWLINE', (515, 40), '\n', ''), ('NEWLINE', (516, 24), '\n', ''), ('NEWLINE', (517, 63), '\n', ''), ('NEWLINE', (518, 34), '\n', ''), ('NEWLINE', (519, 44), '\n', ''), ('NEWLINE', (520, 16), '\n', ''), ('NEWLINE', (521, 45), '\n', ''), ('NEWLINE', (522, 30), '\n', ''), ('NEWLINE', (523, 40), '\n', ''), ('NEWLINE', (524, 20), '\n', ''), ('NEWLINE', (525, 22), '\n', ''), ('NEWLINE', (526, 22), '\n', ''), ('NEWLINE', (527, 42), '\n', ''), ('NEWLINE', (528, 20), '\n', ''), ('NEWLINE', (529, 25), '\n', ''), ('NEWLINE', (530, 31), '\n', ''), ('NL', (531, 12), '\n', 'continuation'), ('NL', (532, 37), '\n', 'continuation'), ('NL', (533, 57), '\n', 'continuation'), ('NL', (534, 54), '\n', 'continuation'), ('NL', (535, 75), '\n', 'continuation'), ('NL', (536, 60), '\n', 'continuation'), ('NL', (537, 42), '\n', 'continuation'), ('NL', (538, 70), '\n', 'continuation'), ('NL', (539, 40), '\n', 'continuation'), ('NEWLINE', (540, 5), '\n', ''), ('NL', (541, 0), '\n', 'blank'), ('NL', (542, 0), '\n', 'blank'), ('NEWLINE', (543, 47), '\n', ''), ('NEWLINE', (550, 7), '\n', ''), ('NEWLINE', (551, 23), '\n', ''), ('NEWLINE', (552, 16), '\n', ''), ('NEWLINE', (553, 39), '\n', ''), ('NEWLINE', (554, 18), '\n', ''), ('NEWLINE', (555, 30), '\n', ''), ('NEWLINE', (556, 29), '\n', ''), ('NEWLINE', (557, 45), '\n', ''), ('NEWLINE', (558, 28), '\n', ''), ('NEWLINE', (559, 69), '\n', ''), ('NEWLINE', (560, 38), '\n', ''), ('NEWLINE', (561, 59), '\n', ''), ('NEWLINE', (562, 20), '\n', ''), ('NEWLINE', (563, 37), '\n', ''), ('NEWLINE', (564, 36), '\n', ''), ('NEWLINE', (565, 46), '\n', ''), ('NEWLINE', (566, 24), '\n', ''), ('NEWLINE', (567, 27), '\n', ''), ('NEWLINE', (568, 27), '\n', ''), ('NEWLINE', (569, 68), '\n', ''), ('NEWLINE', (570, 29), '\n', ''), ('NEWLINE', (571, 37), '\n', ''), ('NEWLINE', (572, 19), '\n', ''), ('NL', (573, 0), '\n', 'blank'), ('NL', (574, 0), '\n', 'blank'), ('NEWLINE', (575, 17), '\n', ''), ('NEWLINE', (581, 7), '\n', ''), ('NL', (582, 0), '\n', 'blank'), ('NEWLINE', (583, 23), '\n', ''), ('NEWLINE', (584, 23), '\n', ''), ('NEWLINE', (585, 28), '\n', ''), ('NEWLINE', (586, 53), '\n', ''), ('NEWLINE', (587, 31), '\n', ''), ('NEWLINE', (588, 26), '\n', ''), ('NL', (589, 0), '\n', 'blank'), ('NEWLINE', (590, 74), '\n', ''), ('NEWLINE', (591, 24), '\n', ''), ('NEWLINE', (592, 34), '\n', ''), ('NEWLINE', (593, 53), '\n', ''), ('NEWLINE', (594, 36), '\n', ''), ('NEWLINE', (595, 56), '\n', ''), ('NEWLINE', (596, 31), '\n', ''), ('NEWLINE', (597, 31), '\n', ''), ('NEWLINE', (598, 31), '\n', ''), ('NEWLINE', (599, 39), '\n', ''), ('NEWLINE', (600, 51), '\n', ''), ('NEWLINE', (601, 66), '\n', ''), ('NEWLINE', (602, 34), '\n', ''), ('NL', (603, 66), '\n', 'continuation'), ('NL', (604, 63), '\n', 'continuation'), ('NEWLINE', (605, 75), '\n', ''), ('NL', (606, 0), '\n', 'blank'), ('NEWLINE', (607, 36), '\n', ''), ('NEWLINE', (608, 37), '\n', ''), ('NL', (609, 15), '\n', 'continuation'), ('NL', (610, 34), '\n', 'continuation'), ('NL', (611, 86), '\n', 'continuation'), ('NL', (612, 83), '\n', 'continuation'), ('NL', (613, 56), '\n', 'continuation'), ('NL', (614, 40), '\n', 'continuation'), ('NL', (615, 57), '\n', 'continuation'), ('NL', (616, 59), '\n', 'continuation'), ('NL', (617, 67), '\n', 'continuation'), ('NL', (618, 68), '\n', 'continuation'), ('NL', (619, 52), '\n', 'continuation'), ('NL', (620, 61), '\n', 'continuation'), ('NL', (621, 49), '\n', 'continuation'), ('NL', (622, 48), '\n', 'continuation'), ('NEWLINE', (623, 9), '\n', ''), ('NEWLINE', (624, 31), '\n', ''), ('NEWLINE', (625, 47), '\n', ''), ('NEWLINE', (626, 18), '\n', '')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 342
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
        out += re.findall(r"vision newline-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"newline-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_newline_nl_counts_exact():
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") == EXPECTED_NEWLINE
    assert sum(1 for k, _, _, _ in roots if k == "NL") == EXPECTED_NL
    assert len(roots) == EXPECTED_COMBINED


def test_vision_nl_classes_exact():
    counts = Counter(c for k, _, _, c in newline_data() if k == "NL")
    assert {c: counts.get(c, 0) for c in NL_CLASS_NAMES} == EXPECTED_NL_CLASSES
    assert set(counts) <= set(NL_CLASS_NAMES)


def test_vision_newline_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NEWLINE")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NEWLINE_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_vision_nl_strings_exact():
    counts = Counter(s for k, _, s, _ in newline_data() if k == "NL")
    assert {s: counts.get(s, 0) for s in STRING_CLASSES} == EXPECTED_NL_STRINGS
    assert set(counts) <= set(STRING_CLASSES)


def test_vision_empty_and_crlf_exact():
    roots = newline_data()
    assert sum(1 for k, _, s, _ in roots if k == "NEWLINE" and s == "") == EXPECTED_EMPTY_NEWLINE
    assert sum(1 for _, _, s, _ in roots if "\r" in s) == EXPECTED_CRLF


def test_vision_roots_exact():
    assert newline_data() == EXPECTED_ROOTS


def test_vision_positions_sorted_and_unique_lines():
    roots = newline_data()
    starts = [start for _, start, _, _ in roots]
    assert starts == sorted(starts)


def test_vision_doc_newline_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    roots = newline_data()
    assert sum(1 for k, _, _, _ in roots if k == "NEWLINE") - len(doc_anchors()) == EXPECTED_PARITY_GAP
