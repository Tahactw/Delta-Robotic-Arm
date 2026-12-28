"""Static parity contract (#2800): scripts/control.py constant-literal
count/type roots vs CONTROL.md control constant-literal anchors.

Pins the exact AST Constant node count, positions, element counts (1 per constant),
type roots (each Constant node's key count, in source order),
element type roots and element type roots in control.py, and the
documented ``control constant-literal`` anchor occurrences in CONTROL.md
(exact empty set: the doc carries no such anchor, and no
``constant-literal`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_CONSTANT_LITERAL_COUNT = 213
EXPECTED_CONSTANT_LITERAL_POSITIONS = [(1, 0), (41, 16), (45, 4), (54, 33), (62, 4), (72, 19), (72, 32), (72, 45), (73, 29), (74, 20), (74, 39), (74, 47), (78, 16), (80, 28), (81, 58), (86, 38), (86, 59), (87, 39), (88, 68), (94, 8), (102, 17), (103, 29), (103, 46), (104, 11), (105, 32), (109, 16), (109, 40), (112, 16), (113, 16), (113, 33), (114, 41), (114, 53), (115, 36), (115, 42), (118, 21), (118, 35), (118, 41), (118, 47), (118, 52), (121, 36), (122, 20), (122, 25), (122, 30), (122, 35), (124, 35), (124, 40), (124, 45), (125, 20), (129, 28), (129, 46), (129, 65), (129, 69), (130, 28), (130, 49), (133, 28), (136, 31), (136, 36), (136, 41), (140, 4), (148, 15), (149, 25), (150, 15), (150, 21), (154, 4), (166, 38), (166, 46), (166, 51), (166, 56), (181, 18), (183, 4), (188, 28), (189, 27), (190, 31), (191, 22), (192, 27), (193, 26), (194, 21), (195, 21), (199, 4), (209, 15), (209, 71), (211, 55), (212, 41), (215, 32), (216, 37), (227, 4), (235, 34), (236, 34), (237, 34), (238, 34), (239, 35), (240, 23), (241, 29), (242, 24), (243, 30), (244, 26), (247, 32), (248, 36), (249, 38), (250, 29), (251, 17), (252, 29), (261, 44), (268, 37), (268, 44), (275, 4), (284, 40), (285, 27), (286, 29), (287, 26), (290, 33), (291, 34), (293, 19), (294, 30), (295, 21), (296, 31), (297, 58), (304, 4), (316, 24), (317, 44), (317, 72), (318, 25), (319, 29), (320, 22), (320, 58), (322, 31), (323, 35), (326, 32), (327, 39), (329, 52), (330, 65), (331, 50), (332, 44), (332, 57), (333, 44), (333, 57), (342, 19), (343, 29), (354, 4), (358, 50), (358, 71), (366, 16), (366, 27), (366, 30), (366, 43), (366, 46), (366, 64), (367, 16), (367, 37), (367, 43), (367, 65), (368, 18), (368, 32), (370, 22), (370, 38), (371, 18), (371, 48), (373, 32), (374, 32), (375, 32), (376, 62), (379, 18), (380, 22), (380, 43), (388, 4), (405, 29), (405, 52), (405, 70), (406, 34), (406, 50), (408, 37), (409, 42), (411, 40), (412, 44), (414, 39), (415, 24), (415, 48), (415, 69), (416, 39), (416, 59), (417, 29), (419, 24), (421, 18), (422, 21), (425, 28), (426, 8), (431, 24), (431, 62), (432, 26), (434, 24), (437, 22), (438, 35), (438, 52), (438, 62), (439, 50), (439, 60), (441, 18), (442, 47), (442, 57), (445, 8), (447, 29), (448, 16), (449, 29), (450, 28), (459, 44), (459, 47), (459, 63), (460, 38), (460, 41), (466, 17), (468, 16), (468, 37), (468, 44)]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['str'], ['float'], ['str'], ['str'], ['str'], ['int'], ['int'], ['int'], ['str'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['str'], ['float'], ['float'], ['str'], ['int'], ['float'], ['float'], ['float'], ['bool'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['int'], ['int'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['int'], ['float'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['int'], ['int'], ['int'], ['int'], ['float'], ['str'], ['float'], ['float'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['str'], ['NoneType'], ['NoneType'], ['str'], ['int'], ['str'], ['int'], ['str'], ['float'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['NoneType'], ['float'], ['NoneType'], ['str'], ['str'], ['str'], ['NoneType'], ['int'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['float'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['int'], ['str'], ['NoneType'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['float'], ['int'], ['float']]
EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS = [['str'], ['float'], ['str'], ['str'], ['str'], ['int'], ['int'], ['int'], ['str'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['int'], ['int'], ['float'], ['float'], ['int'], ['float'], ['float'], ['float'], ['float'], ['str'], ['int'], ['str'], ['float'], ['float'], ['str'], ['int'], ['float'], ['float'], ['float'], ['bool'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['float'], ['float'], ['int'], ['int'], ['str'], ['str'], ['str'], ['float'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['int'], ['str'], ['int'], ['int'], ['float'], ['str'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['int'], ['int'], ['int'], ['int'], ['float'], ['str'], ['float'], ['float'], ['int'], ['int'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['float'], ['float'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['str'], ['NoneType'], ['NoneType'], ['str'], ['int'], ['str'], ['int'], ['str'], ['float'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['str'], ['int'], ['str'], ['int'], ['str'], ['str'], ['str'], ['str'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['str'], ['str'], ['float'], ['float'], ['float'], ['float'], ['float'], ['str'], ['str'], ['str'], ['str'], ['str'], ['int'], ['int'], ['int'], ['int'], ['int'], ['str'], ['NoneType'], ['float'], ['NoneType'], ['str'], ['str'], ['str'], ['NoneType'], ['int'], ['str'], ['NoneType'], ['str'], ['NoneType'], ['NoneType'], ['NoneType'], ['NoneType'], ['float'], ['NoneType'], ['NoneType'], ['str'], ['str'], ['int'], ['str'], ['NoneType'], ['int'], ['int'], ['float'], ['int'], ['int'], ['int'], ['float'], ['int'], ['float']]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 213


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
    return re.findall(r"control constant-literal", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_constant_literal_occurrences():
    return len(re.findall(r"constant-literal", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_constant_literal_count_exact():
    assert len(constant_literal_nodes()) == EXPECTED_CONSTANT_LITERAL_COUNT


def test_control_constant_literal_positions_exact():
    assert constant_literal_positions() == EXPECTED_CONSTANT_LITERAL_POSITIONS


def test_control_constant_literal_element_counts_exact():
    assert (constant_literal_element_counts()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNTS)


def test_control_constant_literal_element_count_roots_exact():
    assert (constant_literal_element_count_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_COUNT_ROOTS)


def test_control_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_constant_literal_element_type_roots_exact():
    assert (constant_literal_element_type_roots()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_constant_literal_element_type_roots_b_exact():
    assert (constant_literal_element_type_roots_b()
            == EXPECTED_CONSTANT_LITERAL_ELEMENT_TYPE_ROOTS)


def test_control_doc_constant_literal_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_constant_literal_occurrences_zero():
    assert (doc_constant_literal_occurrences()
            == EXPECTED_DOC_CONSTANT_LITERAL_OCCURRENCES)


def test_control_constant_literal_parity_gap_pinned():
    assert len(constant_literal_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
