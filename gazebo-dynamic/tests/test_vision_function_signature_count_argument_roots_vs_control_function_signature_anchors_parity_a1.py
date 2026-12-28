"""Static parity contract (#2862): scripts/vision.py function-signature
count/argument roots vs CONTROL.md vision function-signature anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef count, positions, names,
per-function argument roots (positional-only, positional, keyword-only,
*args, **kwargs, defaults, keyword defaults), totals and arg-count roots
in vision.py, and the documented ``vision function-signature`` anchor
occurrences in CONTROL.md (exact empty set: the doc carries no such anchor, and
no ``function-signature`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FUNCTION_COUNT = 23
EXPECTED_TOTAL_NAMED_ARGS = 66
EXPECTED_POSITIONAL_ONLY = 0
EXPECTED_KEYWORD_ONLY = 0
EXPECTED_VARARG_FUNCTIONS = 0
EXPECTED_KWARG_FUNCTIONS = 0
EXPECTED_DEFAULTS = 26
EXPECTED_KW_DEFAULTS_PRESENT = 0
EXPECTED_ARG_COUNT_ROOTS = {'1': 4, '2': 8, '3': 6, '4': 1, '5': 1, '6': 2, '7': 1}
EXPECTED_SIGNATURE_ROOTS = [('expected_blob_area', 97, 0, False, (), ('x',), (), None, None, 0, 0), ('pixel_to_world', 109, 0, False, (), ('u', 'v', 'z'), (), None, None, 1, 0), ('world_to_pixel', 121, 0, False, (), ('x', 'y', 'z'), (), None, None, 1, 0), ('_circular_hue_stats', 134, 0, False, (), ('hues',), (), None, None, 0, 0), ('build_hsv_ranges', 143, 0, False, (), ('samples', 'hue_margin', 'sat_margin', 'val_margin'), (), None, None, 3, 0), ('sample_hsv', 175, 0, False, (), ('frame_bgr', 'points'), (), None, None, 0, 0), ('apply_camera_realism', 190, 0, False, (), ('frame_bgr', 'seed', 'noise_sigma', 'blur_ksize', 'vignette', 'exposure', 'gamma'), (), None, None, 6, 0), ('_shape_metrics', 233, 0, False, (), ('contour', 'area'), (), None, None, 0, 0), ('detect', 246, 0, False, (), ('frame_bgr', 'hsv_ranges'), (), None, None, 1, 0), ('detect_timed', 323, 0, False, (), ('frame_bgr', 'hsv_ranges'), (), None, None, 1, 0), ('__init__', 346, 4, False, (), ('self', 'max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s'), (), None, None, 5, 0), ('_gate', 359, 4, False, (), ('self', 'track', 't'), (), None, None, 0, 0), ('_expire', 365, 4, False, (), ('self', 't'), (), None, None, 0, 0), ('_fit_velocity', 377, 4, False, (), ('self', 'tr'), (), None, None, 0, 0), ('update', 393, 4, False, (), ('self', 'dets', 't'), (), None, None, 0, 0), ('predict', 450, 4, False, (), ('self', 'tr', 't'), (), None, None, 0, 0), ('confirmed', 454, 4, False, (), ('self',), (), None, None, 0, 0), ('select_target', 458, 0, False, (), ('tracker', 'dets', 'color', 't', 'window', 'max_age_s'), (), None, None, 2, 0), ('evaluate_detections', 503, 0, False, (), ('dets', 'ground_truth', 'max_dist_m'), (), None, None, 1, 0), ('count_id_switches', 543, 0, False, (), ('frames', 'max_dist_m'), (), None, None, 1, 0), ('__init__', 583, 4, False, (), ('self',), (), None, None, 0, 0), ('add_frame', 590, 4, False, (), ('self', 'dets', 'latency_ms', 'ground_truth', 't'), (), None, None, 3, 0), ('summary', 607, 4, False, (), ('self', 'tracker'), (), None, None, 1, 0)]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 23


def function_nodes():
    tree = ast.parse(SCRIPT.read_text())
    return sorted(
        (node for node in ast.walk(tree)
         if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))),
        key=lambda node: (node.lineno, node.col_offset),
    )


def signature_roots():
    roots = []
    for node in function_nodes():
        a = node.args
        roots.append((
            node.name, node.lineno, node.col_offset,
            isinstance(node, ast.AsyncFunctionDef),
            tuple(arg.arg for arg in a.posonlyargs),
            tuple(arg.arg for arg in a.args),
            tuple(arg.arg for arg in a.kwonlyargs),
            a.vararg.arg if a.vararg else None,
            a.kwarg.arg if a.kwarg else None,
            len(a.defaults),
            sum(1 for d in a.kw_defaults if d is not None),
        ))
    return roots


def named_arg_count(node):
    a = node.args
    return len(a.posonlyargs) + len(a.args) + len(a.kwonlyargs)


def doc_anchors():
    return re.findall(r"vision function-signature", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_signature_occurrences():
    return len(re.findall(r"function-signature", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_function_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_vision_total_named_args_exact():
    assert sum(named_arg_count(n) for n in function_nodes()) == EXPECTED_TOTAL_NAMED_ARGS


def test_vision_positional_only_exact():
    assert sum(len(n.args.posonlyargs) for n in function_nodes()) == EXPECTED_POSITIONAL_ONLY


def test_vision_keyword_only_exact():
    assert sum(len(n.args.kwonlyargs) for n in function_nodes()) == EXPECTED_KEYWORD_ONLY


def test_vision_vararg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.vararg) == EXPECTED_VARARG_FUNCTIONS


def test_vision_kwarg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.kwarg) == EXPECTED_KWARG_FUNCTIONS


def test_vision_defaults_exact():
    assert sum(len(n.args.defaults) for n in function_nodes()) == EXPECTED_DEFAULTS


def test_vision_kw_defaults_present_exact():
    present = sum(1 for n in function_nodes()
                  for d in n.args.kw_defaults if d is not None)
    assert present == EXPECTED_KW_DEFAULTS_PRESENT


def test_vision_arg_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(named_arg_count(n) for n in function_nodes()).items())}
    assert roots == EXPECTED_ARG_COUNT_ROOTS


def test_vision_signature_roots_exact():
    assert signature_roots() == EXPECTED_SIGNATURE_ROOTS


def test_vision_doc_function_signature_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_function_signature_occurrences_zero():
    assert (doc_function_signature_occurrences()
            == EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES)


def test_vision_function_signature_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
