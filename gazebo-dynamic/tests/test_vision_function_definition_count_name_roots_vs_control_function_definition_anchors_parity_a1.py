"""Static parity contract (#2592): scripts/vision.py function-definition
count/name roots vs CONTROL.md vision function-definition anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef node count, positions,
kinds, function names and name roots (first underscore-separated token
of each function name, in source order) in vision.py, and the
documented ``vision function-definition`` anchor occurrences in
CONTROL.md (exact empty set: the doc carries no such anchor, and no
``function-definition`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FUNCTION_COUNT = 23
EXPECTED_FUNCTION_POSITIONS = [(97, 0), (109, 0), (121, 0), (134, 0), (143, 0), (175, 0), (190, 0), (233, 0), (246, 0), (323, 0), (346, 4), (359, 4), (365, 4), (377, 4), (393, 4), (450, 4), (454, 4), (458, 0), (503, 0), (543, 0), (583, 4), (590, 4), (607, 4)]
EXPECTED_FUNCTION_KINDS = ['FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef', 'FunctionDef']
EXPECTED_FUNCTION_NAMES = ['expected_blob_area', 'pixel_to_world', 'world_to_pixel', '_circular_hue_stats', 'build_hsv_ranges', 'sample_hsv', 'apply_camera_realism', '_shape_metrics', 'detect', 'detect_timed', '__init__', '_gate', '_expire', '_fit_velocity', 'update', 'predict', 'confirmed', 'select_target', 'evaluate_detections', 'count_id_switches', '__init__', 'add_frame', 'summary']
EXPECTED_FUNCTION_NAME_ROOTS = ['expected', 'pixel', 'world', '', 'build', 'sample', 'apply', '', 'detect', 'detect', '', '', '', '', 'update', 'predict', 'confirmed', 'select', 'evaluate', 'count', '', 'add', 'summary']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 23


def function_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))),
        key=lambda node: (node.lineno, node.col_offset),
    )


def function_positions():
    return [(node.lineno, node.col_offset) for node in function_nodes()]


def function_kinds():
    return [type(node).__name__ for node in function_nodes()]


def function_names():
    return [node.name for node in function_nodes()]


def function_name_roots():
    return [node.name.split("_")[0] for node in function_nodes()]


def doc_anchors():
    return re.findall(r"vision function-definition", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_definition_occurrences():
    return len(re.findall(r"function-definition", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_function_definition_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_vision_function_definition_positions_exact():
    assert function_positions() == EXPECTED_FUNCTION_POSITIONS


def test_vision_function_definition_kinds_exact():
    assert function_kinds() == EXPECTED_FUNCTION_KINDS


def test_vision_function_definition_names_exact():
    assert function_names() == EXPECTED_FUNCTION_NAMES


def test_vision_function_definition_name_roots_exact():
    assert function_name_roots() == EXPECTED_FUNCTION_NAME_ROOTS


def test_vision_doc_function_definition_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_function_definition_occurrences_zero():
    assert (doc_function_definition_occurrences()
            == EXPECTED_DOC_FUNCTION_DEFINITION_OCCURRENCES)


def test_vision_function_definition_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
