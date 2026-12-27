"""Static parity contract for Issue #1471 (Agent 1).

Pins vision.py function parameter-annotation names against CONTROL.md
parameter-type anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

# Exact current state: all 66 parameters across 23 functions
# are unannotated.
EXPECTED_FUNCTION_PARAMETERS = [('expected_blob_area', (('x', None),)), ('pixel_to_world', (('u', None), ('v', None), ('z', None))), ('world_to_pixel', (('x', None), ('y', None), ('z', None))), ('_circular_hue_stats', (('hues', None),)), ('build_hsv_ranges', (('samples', None), ('hue_margin', None), ('sat_margin', None), ('val_margin', None))), ('sample_hsv', (('frame_bgr', None), ('points', None))), ('apply_camera_realism', (('frame_bgr', None), ('seed', None), ('noise_sigma', None), ('blur_ksize', None), ('vignette', None), ('exposure', None), ('gamma', None))), ('_shape_metrics', (('contour', None), ('area', None))), ('detect', (('frame_bgr', None), ('hsv_ranges', None))), ('detect_timed', (('frame_bgr', None), ('hsv_ranges', None))), ('__init__', (('self', None), ('max_coast_s', None), ('gate_m', None), ('max_speed', None), ('initial_vx', None), ('history_s', None))), ('_gate', (('self', None), ('track', None), ('t', None))), ('_expire', (('self', None), ('t', None))), ('_fit_velocity', (('self', None), ('tr', None))), ('update', (('self', None), ('dets', None), ('t', None))), ('predict', (('self', None), ('tr', None), ('t', None))), ('confirmed', (('self', None),)), ('select_target', (('tracker', None), ('dets', None), ('color', None), ('t', None), ('window', None), ('max_age_s', None))), ('evaluate_detections', (('dets', None), ('ground_truth', None), ('max_dist_m', None))), ('count_id_switches', (('frames', None), ('max_dist_m', None))), ('__init__', (('self', None),)), ('add_frame', (('self', None), ('dets', None), ('latency_ms', None), ('ground_truth', None), ('t', None))), ('summary', (('self', None), ('tracker', None)))]
EXPECTED_PARAMETER_ANNOTATION_NAMES = frozenset()
# CONTROL.md contains no parameter-type anchor: no "parameter"/"param"/"type"
# word, no "->", and no ": <builtin-type>" annotation anchor.
EXPECTED_DOC_PARAMETER_WORD_COUNT = 0
EXPECTED_DOC_TYPE_WORD_COUNT = 0
EXPECTED_DOC_ARROW_ANCHORS = 0
EXPECTED_DOC_COLON_TYPE_ANCHORS = 0


def _function_parameters():
    tree = ast.parse(SOURCE.read_text(encoding="utf-8"))
    found = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            args = node.args
            params = (
                list(args.posonlyargs)
                + list(args.args)
                + ([args.vararg] if args.vararg else [])
                + list(args.kwonlyargs)
                + ([args.kwarg] if args.kwarg else [])
            )
            found.append(
                (
                    node.lineno,
                    node.name,
                    tuple(
                        (p.arg, ast.unparse(p.annotation) if p.annotation else None)
                        for p in params
                    ),
                )
            )
    return [(name, params) for _, name, params in sorted(found)]


def test_function_parameter_annotations_exact():
    assert _function_parameters() == EXPECTED_FUNCTION_PARAMETERS


def test_parameter_annotation_name_set_is_empty():
    names = {
        ann
        for _, params in _function_parameters()
        for _, ann in params
        if ann is not None
    }
    assert names == EXPECTED_PARAMETER_ANNOTATION_NAMES


def test_doc_parameter_type_anchors_exact():
    text = DOC.read_text(encoding="utf-8")
    assert len(re.findall(r"\bparams?\b|\bparameters?\b", text, re.IGNORECASE)) == EXPECTED_DOC_PARAMETER_WORD_COUNT
    assert len(re.findall(r"\btypes?\b", text, re.IGNORECASE)) == EXPECTED_DOC_TYPE_WORD_COUNT
    assert text.count("->") == EXPECTED_DOC_ARROW_ANCHORS
    assert len(re.findall(r":\s*(?:float|int|str|bool|list|dict|tuple)\b", text)) == EXPECTED_DOC_COLON_TYPE_ANCHORS
