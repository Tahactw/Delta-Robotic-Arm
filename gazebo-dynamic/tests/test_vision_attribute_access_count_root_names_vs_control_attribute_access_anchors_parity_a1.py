"""Static parity contract (#2622): scripts/vision.py attribute-access
count/root names vs CONTROL.md vision attribute-access anchors.

Pins the exact AST Attribute node count, positions, attribute names,
contexts and root names (leftmost Name id at the base of each attribute
chain, e.g. ``self`` for ``self.x.y``, in source order) in
vision.py, and the documented ``vision attribute-access`` anchor
occurrences in CONTROL.md (exact empty set: the doc carries no such anchor,
and no ``attribute-access`` occurrence at all), so the code/doc state
is pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ATTRIBUTE_COUNT = 178
EXPECTED_ATTRIBUTE_POSITIONS = [(51, 10), (53, 15), (114, 8), (115, 12), (115, 12), (136, 10), (136, 49), (137, 11), (137, 28), (137, 28), (137, 55), (137, 55), (138, 36), (139, 12), (139, 20), (140, 25), (153, 37), (154, 22), (157, 14), (160, 30), (161, 30), (177, 10), (177, 34), (180, 39), (181, 39), (182, 8), (205, 10), (205, 27), (207, 10), (210, 15), (211, 17), (213, 40), (214, 10), (214, 10), (214, 46), (220, 14), (223, 14), (223, 14), (224, 16), (224, 52), (225, 14), (225, 14), (225, 22), (225, 33), (225, 69), (235, 26), (239, 16), (239, 32), (241, 13), (255, 10), (255, 34), (256, 23), (258, 25), (271, 20), (271, 37), (271, 53), (272, 46), (273, 20), (278, 15), (278, 38), (278, 54), (278, 70), (279, 18), (279, 41), (280, 35), (282, 19), (285, 29), (289, 22), (315, 12), (325, 9), (327, 18), (348, 8), (349, 8), (350, 8), (351, 8), (352, 8), (353, 8), (354, 8), (355, 8), (363, 19), (363, 33), (367, 18), (368, 34), (370, 20), (372, 20), (374, 16), (375, 8), (387, 16), (388, 19), (389, 18), (390, 18), (394, 8), (395, 41), (396, 8), (402, 32), (403, 21), (404, 19), (408, 23), (410, 20), (411, 8), (417, 12), (419, 32), (422, 16), (424, 45), (425, 16), (427, 16), (429, 28), (429, 42), (429, 59), (431, 20), (432, 16), (434, 31), (439, 12), (439, 12), (440, 22), (442, 22), (445, 21), (445, 38), (445, 58), (446, 12), (447, 12), (448, 15), (455, 29), (479, 14), (482, 17), (484, 12), (511, 37), (517, 19), (519, 16), (520, 4), (525, 8), (526, 8), (527, 8), (559, 23), (561, 20), (562, 8), (567, 12), (568, 12), (584, 8), (585, 8), (586, 8), (586, 18), (586, 28), (586, 38), (587, 8), (588, 8), (591, 8), (593, 12), (593, 12), (596, 12), (597, 12), (598, 12), (599, 12), (601, 16), (601, 16), (603, 16), (603, 16), (608, 21), (610, 22), (611, 25), (611, 36), (611, 46), (611, 58), (611, 68), (612, 22), (612, 33), (612, 43), (612, 55), (612, 65), (613, 18), (613, 33), (613, 48), (614, 28), (615, 38), (616, 40), (617, 37), (622, 33), (625, 33)]
EXPECTED_ATTRIBUTE_NAMES = ['array', 'tan', 'array', 'norm', 'linalg', 'asarray', 'pi', 'atan2', 'mean', 'sin', 'mean', 'cos', 'pi', 'abs', 'asarray', 'percentile', 'items', 'items', 'asarray', 'min', 'min', 'cvtColor', 'COLOR_BGR2HSV', 'shape', 'shape', 'append', 'astype', 'float64', 'clip', 'shape', 'mgrid', 'clip', 'astype', 'clip', 'uint8', 'GaussianBlur', 'default_rng', 'random', 'normal', 'shape', 'astype', 'clip', 'astype', 'float64', 'uint8', 'minAreaRect', 'contourArea', 'convexHull', 'sqrt', 'cvtColor', 'COLOR_BGR2HSV', 'shape', 'items', 'inRange', 'array', 'array', 'bitwise_or', 'countNonZero', 'morphologyEx', 'MORPH_OPEN', 'ones', 'uint8', 'findContours', 'RETR_EXTERNAL', 'CHAIN_APPROX_SIMPLE', 'contourArea', 'boundingRect', 'moments', 'append', 'perf_counter', 'perf_counter', 'tracks', 'next_id', 'max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s', 'stats', 'gate_m', 'max_speed', 'tracks', 'max_coast_s', 'stats', 'stats', 'append', 'tracks', 'hypot', 'max_speed', 'max_speed', 'max_speed', '_expire', 'get', 'stats', 'tracks', 'predict', '_gate', 'hypot', 'append', 'sort', 'add', 'tracks', 'append', 'history_s', '_fit_velocity', 'update', 'get', 'get', 'get', 'stats', 'stats', 'get', 'append', 'tracks', 'next_id', 'initial_vx', 'get', 'get', 'get', 'next_id', 'stats', 'tracks', 'tracks', 'confirmed', 'predict', 'append', 'get', 'hypot', 'append', 'sort', 'add', 'add', 'append', 'hypot', 'append', 'sort', 'add', 'add', 'frames', 'latency_ms', 'tp', 'fp', 'fn', 'merged', 'pos_errors_mm', 'miss_log', 'frames', 'append', 'latency_ms', 'tp', 'fp', 'fn', 'merged', 'append', 'pos_errors_mm', 'append', 'miss_log', 'latency_ms', 'frames', 'tp', 'tp', 'fp', 'tp', 'fp', 'tp', 'tp', 'fn', 'tp', 'fn', 'tp', 'fp', 'fn', 'merged', 'pos_errors_mm', 'pos_errors_mm', 'pos_errors_mm', 'miss_log', 'stats']
EXPECTED_ATTRIBUTE_CONTEXTS = ['Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Store', 'Store', 'Store', 'Store', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load', 'Load']
EXPECTED_ATTRIBUTE_ROOT_NAMES = ['np', 'math', 'np', 'np', 'np', 'np', 'math', 'math', 'Call', 'np', 'Call', 'np', 'math', 'np', 'np', 'np', 'HSV_RANGES', 'BoolOp', 'np', 'Subscript', 'Subscript', 'cv2', 'cv2', 'hsv', 'hsv', 'out', 'frame_bgr', 'np', 'np', 'img', 'np', 'np', 'Call', 'np', 'np', 'cv2', 'np', 'np', 'rng', 'out', 'Call', 'np', 'out', 'np', 'np', 'cv2', 'cv2', 'cv2', 'math', 'cv2', 'cv2', 'frame_bgr', 'BoolOp', 'cv2', 'np', 'np', 'cv2', 'cv2', 'cv2', 'cv2', 'np', 'np', 'cv2', 'cv2', 'cv2', 'cv2', 'cv2', 'cv2', 'out', 'time', 'time', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'alive', 'self', 'math', 'self', 'self', 'self', 'self', 'd', 'self', 'self', 'self', 'self', 'math', 'pairs', 'pairs', 'matched_dets', 'self', 'Subscript', 'self', 'self', 'tr', 'd', 'd', 'd', 'self', 'self', 'tr', 'self', 'self', 'self', 'self', 'd', 'd', 'd', 'self', 'self', 'self', 'self', 'tracker', 'tracker', 'cands', 'd', 'math', 'pairs', 'pairs', 'used_d', 'used_g', 'errors', 'math', 'pairs', 'pairs', 'used_g', 'used_t', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'self', 'tracker']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 178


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
    return re.findall(r"vision attribute-access", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_attribute_access_occurrences():
    return len(re.findall(r"attribute-access", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_attribute_access_count_exact():
    assert len(attribute_nodes()) == EXPECTED_ATTRIBUTE_COUNT


def test_vision_attribute_access_positions_exact():
    assert attribute_positions() == EXPECTED_ATTRIBUTE_POSITIONS


def test_vision_attribute_access_names_exact():
    assert attribute_names() == EXPECTED_ATTRIBUTE_NAMES


def test_vision_attribute_access_contexts_exact():
    assert attribute_contexts() == EXPECTED_ATTRIBUTE_CONTEXTS


def test_vision_attribute_access_root_names_exact():
    assert attribute_root_names() == EXPECTED_ATTRIBUTE_ROOT_NAMES


def test_vision_doc_attribute_access_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_attribute_access_occurrences_zero():
    assert (doc_attribute_access_occurrences()
            == EXPECTED_DOC_ATTRIBUTE_ACCESS_OCCURRENCES)


def test_vision_attribute_access_parity_gap_pinned():
    assert len(attribute_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
