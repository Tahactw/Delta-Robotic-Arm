"""Static parity contract for Issue #1441 (Agent 1).

Pins vision.py function return-annotation names against CONTROL.md
return anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

# Exact current state: every function is unannotated for its return.
EXPECTED_FUNCTION_RETURNS = [('expected_blob_area', None), ('pixel_to_world', None), ('world_to_pixel', None), ('_circular_hue_stats', None), ('build_hsv_ranges', None), ('sample_hsv', None), ('apply_camera_realism', None), ('_shape_metrics', None), ('detect', None), ('detect_timed', None), ('__init__', None), ('_gate', None), ('_expire', None), ('_fit_velocity', None), ('update', None), ('predict', None), ('confirmed', None), ('select_target', None), ('evaluate_detections', None), ('count_id_switches', None), ('__init__', None), ('add_frame', None), ('summary', None)]
EXPECTED_RETURN_ANNOTATION_NAMES = frozenset()
# CONTROL.md contains no "->" return anchor; the word return(s) occurs
# exactly 1 time(s) and never as an annotation anchor.
EXPECTED_DOC_ARROW_ANCHORS = 0
EXPECTED_DOC_RETURN_WORD_COUNT = 1


def _function_returns():
    tree = ast.parse(SOURCE.read_text(encoding="utf-8"))
    found = [
        (node.lineno, node.name, ast.unparse(node.returns) if node.returns else None)
        for node in ast.walk(tree)
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
    ]
    return [(name, ret) for _, name, ret in sorted(found)]


def test_function_return_annotations_exact():
    assert _function_returns() == EXPECTED_FUNCTION_RETURNS


def test_return_annotation_name_set_is_empty():
    names = {ret for _, ret in _function_returns() if ret is not None}
    assert names == EXPECTED_RETURN_ANNOTATION_NAMES


def test_doc_return_anchors_exact():
    text = DOC.read_text(encoding="utf-8")
    assert text.count("->") == EXPECTED_DOC_ARROW_ANCHORS
    assert len(re.findall(r"\breturns?\b", text, re.IGNORECASE)) == EXPECTED_DOC_RETURN_WORD_COUNT
