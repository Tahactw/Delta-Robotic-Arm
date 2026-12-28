"""Static parity contract (#2620): scripts/control.py attribute-access
count/root names vs CONTROL.md control attribute-access anchors.

Pins the exact AST Attribute node count, positions, attribute names,
contexts and root names (leftmost Name id at the base of each attribute
chain, e.g. ``self`` for ``self.x.y``, in source order) in
control.py, and the documented ``control attribute-access`` anchor
occurrences in CONTROL.md (exact empty set: the doc carries no such anchor,
and no ``attribute-access`` occurrence at all), so the code/doc state
is pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ATTRIBUTE_COUNT = 166
EXPECTED_ATTRIBUTE_POSITIONS = [(53, 11), (74, 8), (76, 8), (77, 8), (77, 19), (77, 30), (79, 12), (80, 12), (81, 12), (81, 33), (83, 21), (84, 12), (86, 8), (88, 8), (88, 47), (89, 8), (89, 44), (90, 8), (91, 8), (91, 29), (95, 24), (95, 35), (95, 46), (101, 17), (114, 23), (121, 15), (123, 16), (124, 20), (127, 24), (134, 24), (134, 39), (135, 24), (135, 39), (136, 16), (161, 8), (162, 8), (163, 44), (163, 53), (164, 8), (164, 22), (165, 8), (165, 31), (166, 24), (167, 8), (167, 37), (168, 8), (168, 24), (168, 24), (171, 22), (171, 22), (172, 46), (172, 55), (173, 35), (174, 35), (209, 21), (209, 35), (209, 53), (210, 15), (211, 17), (211, 36), (212, 28), (217, 26), (217, 38), (218, 12), (218, 31), (218, 60), (219, 8), (236, 8), (237, 8), (238, 8), (239, 8), (240, 11), (242, 8), (243, 8), (244, 8), (253, 15), (253, 33), (254, 17), (254, 27), (255, 19), (255, 33), (257, 8), (259, 12), (262, 12), (267, 16), (267, 38), (268, 19), (284, 8), (285, 11), (287, 8), (294, 12), (296, 12), (297, 24), (297, 42), (321, 8), (327, 24), (329, 24), (332, 16), (332, 16), (334, 8), (335, 8), (339, 19), (344, 15), (344, 40), (345, 29), (346, 22), (346, 47), (359, 8), (359, 8), (364, 48), (365, 20), (369, 30), (378, 21), (408, 8), (409, 8), (411, 8), (412, 8), (414, 8), (415, 11), (415, 29), (415, 53), (416, 19), (416, 44), (419, 8), (420, 8), (421, 8), (422, 8), (438, 15), (439, 8), (440, 8), (441, 8), (442, 8), (446, 14), (450, 11), (453, 12), (454, 12), (455, 24), (456, 8), (457, 8), (457, 8), (457, 29), (457, 39), (458, 17), (459, 14), (459, 31), (459, 53), (460, 21), (460, 21), (463, 36), (464, 12), (464, 49), (465, 8), (467, 24), (468, 23), (468, 50), (468, 65), (469, 19), (471, 29), (471, 44), (475, 15), (476, 34), (476, 55), (482, 27), (484, 27), (486, 12), (487, 8)]
EXPECTED_ATTRIBUTE_NAMES = ['isfinite', 'sign', 'distance', 'vmax', 'amax', 'jmax', '_phases', 'duration', 'peak_velocity', 'peak_acceleration', '_solve', 'jmax', '_phases', '_phases', '_phases', 'duration', '_phases', 'peak_acceleration', 'peak_velocity', 'peak_acceleration', 'vmax', 'amax', 'jmax', 'sqrt', 'sqrt', '_phases', 'duration', 'distance', '_phases', 'sign', 'sign', 'sign', 'sign', 'distance', 'p0', 'p1', 'p0', 'p1', 'length', 'sqrt', '_dir', 'length', 'length', 'profile', 'length', 'duration', 'duration', 'profile', 'sample', 'profile', 'p0', '_dir', '_dir', '_dir', 'rod_mass', 'effector_mass', 'payload_mass', 'upper_arm_inertia', 'upper_arm_mass', 'upper_arm_com', 'l_upper', 'gravity', 'cos', 'upper_arm_mass', 'upper_arm_com', 'l_upper', 'append', 'kp', 'kd', 'ki', 'cap', 'cap', 'integral', 'saturated_time', 'total_time', 'kp', 'kd', 'ki', 'integral', 'cap', 'cap', 'total_time', 'saturated_time', 'integral', 'saturated_time', 'total_time', 'total_time', 'deadband', 'deadband', '_direction', '_direction', '_direction', '_direction', 'deadband', '_points', 'append', 'append', 'append', '_points', 'cube_size', 'release_z', '_points', '_points', '_points', '_points', 'release_z', 'cube_size', 'append', '_samples', '_samples', 'setdefault', 'cap', 'values', 'tau_s', 'rate_limit', 'deadband', 'quantization', 'delay_s', 'tau_s', 'rate_limit', 'deadband', 'quantization', 'delay_s', '_applied', '_buffer', '_t', '_held', '_validate_q', '_applied', '_buffer', '_t', '_held', '_validate_q', '_applied', '_applied', '_held', '_applied', '_t', 'append', '_buffer', '_t', 'delay_s', '_held', '_buffer', '_buffer', '_t', 'pop', '_buffer', '_held', 'append', 'deadband', '_held', '_applied', 'tau_s', 'exp', 'tau_s', 'rate_limit', '_applied', '_held', 'quantization', 'quantization', 'quantization', 'quantization', 'quantization', 'append', '_applied']
EXPECTED_ATTRIBUTE_CONTEXTS = ['Load', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Load', 'Load', 'Store', 'Load', 'Store', 'Load', 'Load', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Store', 'Load', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Load', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Store', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store']
EXPECTED_ATTRIBUTE_ROOT_NAMES = ['math', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'math', 'math', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'math', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'math', 'p', 'p', 'p', 'torques', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'offsets', 'offsets', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'phases', 'self', 'phases', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'held', 'self', 'self', 'self', 'self', 'math', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'applied', 'self']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 166


def attribute_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, ast.Attribute)),
        key=lambda node: (node.lineno, node.col_offset),
    )


def root_name(node):
    base = node
    while isinstance(base, ast.Attribute):
        base = base.value
    return base.id if isinstance(base, ast.Name) else type(base).__name__


def attribute_positions():
    return [(node.lineno, node.col_offset) for node in attribute_nodes()]


def attribute_names():
    return [node.attr for node in attribute_nodes()]


def attribute_contexts():
    return [type(node.ctx).__name__ for node in attribute_nodes()]


def attribute_root_names():
    return [root_name(node) for node in attribute_nodes()]


def doc_anchors():
    return re.findall(r"control attribute-access", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_attribute_access_occurrences():
    return len(re.findall(r"attribute-access", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_attribute_access_count_exact():
    assert len(attribute_nodes()) == EXPECTED_ATTRIBUTE_COUNT


def test_control_attribute_access_positions_exact():
    assert attribute_positions() == EXPECTED_ATTRIBUTE_POSITIONS


def test_control_attribute_access_names_exact():
    assert attribute_names() == EXPECTED_ATTRIBUTE_NAMES


def test_control_attribute_access_contexts_exact():
    assert attribute_contexts() == EXPECTED_ATTRIBUTE_CONTEXTS


def test_control_attribute_access_root_names_exact():
    assert attribute_root_names() == EXPECTED_ATTRIBUTE_ROOT_NAMES


def test_control_doc_attribute_access_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_attribute_access_occurrences_zero():
    assert (doc_attribute_access_occurrences()
            == EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES)


def test_control_attribute_access_parity_gap_pinned():
    assert len(attribute_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
