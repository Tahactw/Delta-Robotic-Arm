"""Static parity contract (#2802): scripts/vision.py constant-literal
count/type roots vs CONTROL.md vision constant-literal anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in vision.py, and the
documented ``vision constant-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``constant-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_CONSTANT_LITERAL_COUNT = 446
EXPECTED_CONSTANT_LITERAL_POSITIONS = [(1, 0), (51, 21), (51, 27), (51, 32), (52, 13), (52, 18), (52, 23), (53, 10), (53, 31), (55, 13), (56, 14), (61, 20), (69, 4), (69, 16), (69, 19), (69, 23), (69, 29), (69, 32), (69, 37), (69, 46), (69, 51), (69, 55), (69, 61), (69, 66), (69, 71), (70, 4), (70, 16), (70, 20), (70, 24), (70, 30), (70, 34), (70, 39), (71, 4), (71, 16), (71, 20), (71, 24), (71, 30), (71, 35), (71, 40), (77, 13), (78, 13), (81, 13), (82, 13), (83, 15), (94, 21), (98, 4), (102, 25), (103, 30), (103, 45), (104, 32), (104, 47), (110, 4), (112, 18), (113, 18), (114, 29), (116, 21), (116, 29), (118, 19), (118, 32), (122, 4), (124, 16), (125, 23), (126, 23), (127, 15), (127, 32), (135, 4), (136, 43), (136, 59), (138, 21), (138, 30), (138, 48), (139, 61), (139, 69), (139, 77), (140, 46), (140, 70), (143, 41), (143, 56), (143, 71), (144, 4), (158, 52), (159, 40), (160, 22), (160, 37), (161, 22), (161, 37), (163, 16), (164, 31), (164, 63), (164, 68), (165, 41), (165, 66), (165, 71), (165, 76), (166, 18), (167, 60), (167, 65), (167, 70), (168, 31), (168, 64), (168, 69), (168, 74), (171, 40), (171, 45), (176, 4), (180, 35), (180, 49), (180, 54), (181, 35), (181, 49), (181, 54), (190, 41), (190, 56), (190, 72), (191, 34), (191, 49), (191, 61), (192, 4), (203, 20), (204, 25), (205, 41), (207, 41), (207, 46), (210, 26), (211, 26), (211, 31), (212, 24), (212, 36), (212, 45), (212, 60), (212, 72), (212, 81), (213, 16), (213, 53), (213, 58), (213, 63), (213, 69), (213, 74), (214, 24), (214, 31), (214, 34), (217, 11), (218, 15), (218, 20), (219, 17), (220, 44), (224, 27), (225, 54), (225, 57), (234, 4), (237, 52), (237, 65), (238, 43), (238, 50), (240, 47), (240, 54), (242, 12), (242, 30), (242, 48), (243, 12), (246, 33), (247, 4), (256, 40), (265, 18), (266, 14), (267, 14), (268, 19), (270, 27), (270, 35), (270, 43), (270, 58), (270, 66), (272, 36), (274, 24), (274, 39), (276, 19), (277, 22), (278, 63), (278, 66), (283, 22), (286, 29), (286, 40), (290, 23), (290, 33), (292, 24), (292, 41), (293, 24), (293, 41), (295, 22), (301, 23), (301, 55), (303, 40), (304, 43), (305, 43), (309, 23), (309, 28), (309, 44), (309, 56), (310, 22), (310, 27), (310, 40), (310, 52), (312, 24), (314, 24), (315, 24), (315, 40), (315, 48), (315, 56), (315, 64), (316, 24), (316, 38), (317, 24), (317, 50), (318, 24), (319, 24), (319, 57), (323, 39), (324, 4), (327, 46), (335, 4), (346, 35), (346, 47), (346, 64), (347, 28), (347, 44), (349, 23), (355, 22), (355, 33), (355, 36), (355, 49), (355, 52), (355, 63), (356, 22), (356, 43), (356, 46), (356, 64), (357, 22), (357, 37), (362, 21), (362, 36), (363, 59), (363, 64), (368, 22), (369, 22), (369, 33), (370, 31), (370, 45), (372, 31), (372, 55), (378, 18), (379, 23), (381, 19), (382, 21), (382, 33), (383, 18), (385, 20), (385, 33), (386, 20), (386, 33), (391, 11), (391, 21), (395, 47), (396, 19), (406, 21), (406, 36), (408, 41), (408, 54), (422, 19), (422, 40), (422, 48), (423, 19), (423, 44), (424, 39), (426, 35), (426, 46), (427, 30), (427, 40), (428, 34), (428, 44), (428, 54), (429, 34), (429, 48), (429, 65), (430, 44), (430, 55), (431, 31), (431, 47), (432, 27), (432, 45), (434, 19), (434, 38), (434, 48), (434, 53), (440, 16), (440, 36), (440, 47), (441, 16), (441, 23), (441, 29), (441, 36), (442, 16), (442, 39), (442, 45), (443, 16), (443, 31), (443, 39), (444, 16), (444, 29), (444, 37), (444, 40), (444, 50), (445, 16), (445, 27), (445, 33), (445, 44), (445, 50), (445, 64), (446, 28), (447, 23), (447, 37), (451, 20), (452, 18), (452, 28), (452, 43), (452, 53), (455, 47), (455, 58), (458, 52), (458, 58), (459, 28), (460, 4), (480, 14), (480, 42), (486, 48), (487, 16), (487, 28), (487, 39), (487, 45), (487, 55), (487, 63), (488, 17), (489, 16), (489, 32), (489, 41), (489, 50), (490, 16), (490, 31), (490, 38), (490, 48), (491, 32), (491, 61), (493, 37), (494, 16), (494, 32), (494, 39), (494, 45), (494, 52), (494, 58), (494, 64), (495, 16), (495, 28), (495, 34), (495, 44), (496, 11), (503, 55), (504, 4), (511, 43), (515, 17), (515, 31), (517, 32), (517, 41), (517, 49), (517, 58), (527, 29), (532, 8), (532, 18), (532, 28), (533, 8), (533, 52), (534, 8), (534, 49), (535, 8), (535, 70), (536, 8), (536, 55), (537, 8), (538, 8), (543, 41), (544, 4), (552, 15), (557, 21), (557, 36), (559, 36), (559, 46), (559, 54), (559, 64), (561, 42), (561, 52), (570, 28), (576, 4), (584, 22), (586, 52), (590, 41), (590, 60), (590, 68), (591, 23), (592, 29), (594, 31), (596, 26), (597, 26), (598, 26), (599, 30), (600, 18), (600, 46), (601, 45), (602, 24), (603, 38), (603, 46), (603, 57), (604, 38), (604, 45), (604, 51), (604, 58), (605, 38), (605, 47), (607, 30), (610, 12), (611, 12), (611, 81), (612, 12), (612, 78), (613, 12), (613, 27), (613, 42), (614, 12), (615, 12), (617, 61), (618, 12), (618, 63), (619, 12), (619, 50), (620, 43), (621, 43), (622, 12), (624, 26), (625, 16)]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['str'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['int'], ['int'], ['float'], ['float'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['float'], ['int'], ['float'], ['int'], ['str'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['float'], ['int'], ['int'], ['int'], ['str'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['float'], ['float'], ['float'], ['str'], ['NoneType'], ['str'], ['float'], ['float'], ['float'], ['int'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['ellipsis'], ['NoneType'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['int'], ['str'], ['int'], ['str'], ['int'], ['float'], ['int'], ['float'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['int'], ['bool'], ['int'], ['bool'], ['NoneType'], ['int'], ['int'], ['int'], ['int'], ['int'], ['NoneType'], ['float'], ['int'], ['int'], ['bool'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['NoneType'], ['str'], ['float'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['float'], ['str'], ['float'], ['float'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['int'], ['str'], ['str'], ['int'], ['float'], ['str'], ['float'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['NoneType'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['float'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['int'], ['NoneType'], ['NoneType'], ['NoneType'], ['int'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['int'], ['float'], ['NoneType'], ['str'], ['NoneType'], ['str']]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['str'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['int'], ['int'], ['float'], ['float'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['float'], ['int'], ['float'], ['int'], ['str'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['float'], ['int'], ['int'], ['int'], ['str'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['float'], ['float'], ['float'], ['str'], ['NoneType'], ['str'], ['float'], ['float'], ['float'], ['int'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['ellipsis'], ['NoneType'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['int'], ['str'], ['int'], ['str'], ['int'], ['float'], ['int'], ['float'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['int'], ['bool'], ['int'], ['bool'], ['NoneType'], ['int'], ['int'], ['int'], ['int'], ['int'], ['NoneType'], ['float'], ['int'], ['int'], ['bool'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['NoneType'], ['str'], ['float'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['float'], ['str'], ['float'], ['float'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['int'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['int'], ['str'], ['str'], ['int'], ['float'], ['str'], ['float'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['NoneType'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['float'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['int'], ['NoneType'], ['NoneType'], ['NoneType'], ['int'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['int'], ['float'], ['NoneType'], ['str'], ['NoneType'], ['str']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 446


def constant_literal_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Constant)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def element_count_root(node):
    return 1


def constant_literal_positions():
    return [(node.lineno, node.col_offset) for node in constant_literal_nodes()]


def constant_literal_element_counts():
    return [1 for node in constant_literal_nodes()]


def constant_literal_element_count_roots():
    return [element_count_root(node) for node in constant_literal_nodes()]


def constant_literal_element_type_roots():
    return [[type(node.value).__name__]
            for node in constant_literal_nodes()]


def constant_literal_element_type_roots_b():
    return [[type(node.value).__name__] for node in constant_literal_nodes()]


def doc_anchors():
    return re.findall(r"vision constant-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_constant_literal_occurrences():
    return len(re.findall(r"constant-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_constant_literal_count_exact():
    assert len(constant_literal_nodes()) == EXPECTED_CONSTANT_LITERAL_COUNT


def test_vision_constant_literal_positions_exact():
    assert constant_literal_positions() == EXPECTED_CONSTANT_LITERAL_POSITIONS


def test_vision_constant_literal_element_counts_exact():
    assert (constant_literal_element_counts()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS)


def test_vision_constant_literal_element_count_roots_exact():
    assert (constant_literal_element_count_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS)


def test_vision_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_vision_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_vision_constant_literal_element_type_roots_b_exact():
    assert (constant_literal_element_type_roots_b()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_vision_doc_constant_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_constant_literal_occurrences_zero():
    assert (doc_constant_literal_occurrences()
            == EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES)


def test_vision_constant_literal_parity_gap_pinned():
    assert len(constant_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
