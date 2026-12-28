"""Static parity contract (#1345): scripts/vision.py function/method
parameter names vs CONTROL.md parameter anchors.

Pins the exact parameter list of every top-level function and class
method in vision.py, and exactly which of those parameter names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence).  The anchor check is mechanical
whole-word presence, so a generic English word in the doc counts.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_PARAMETERS = {'RunMetrics.__init__': ['self'],
 'RunMetrics.add_frame': ['self',
                          'dets',
                          'latency_ms',
                          'ground_truth',
                          't'],
 'RunMetrics.summary': ['self', 'tracker'],
 'Tracker.__init__': ['self',
                      'max_coast_s',
                      'gate_m',
                      'max_speed',
                      'initial_vx',
                      'history_s'],
 'Tracker._expire': ['self', 't'],
 'Tracker._fit_velocity': ['self', 'tr'],
 'Tracker._gate': ['self', 'track', 't'],
 'Tracker.confirmed': ['self'],
 'Tracker.predict': ['self', 'tr', 't'],
 'Tracker.update': ['self', 'dets', 't'],
 '_circular_hue_stats': ['hues'],
 '_shape_metrics': ['contour', 'area'],
 'apply_camera_realism': ['frame_bgr',
                          'seed',
                          'noise_sigma',
                          'blur_ksize',
                          'vignette',
                          'exposure',
                          'gamma'],
 'build_hsv_ranges': ['samples',
                      'hue_margin',
                      'sat_margin',
                      'val_margin'],
 'count_id_switches': ['frames', 'max_dist_m'],
 'detect': ['frame_bgr', 'hsv_ranges'],
 'detect_timed': ['frame_bgr', 'hsv_ranges'],
 'evaluate_detections': ['dets', 'ground_truth', 'max_dist_m'],
 'expected_blob_area': ['x'],
 'pixel_to_world': ['u', 'v', 'z'],
 'sample_hsv': ['frame_bgr', 'points'],
 'select_target': ['tracker',
                   'dets',
                   'color',
                   't',
                   'window',
                   'max_age_s'],
 'world_to_pixel': ['x', 'y', 'z']}

EXPECTED_DOC_ANCHORED = {'apply_camera_realism': ['seed'],
 'build_hsv_ranges': ['samples'],
 'pixel_to_world': ['v', 'z'],
 'world_to_pixel': ['z']}

EXPECTED_NOT_DOC_ANCHORED = {'RunMetrics.__init__': ['self'],
 'RunMetrics.add_frame': ['self',
                          'dets',
                          'latency_ms',
                          'ground_truth',
                          't'],
 'RunMetrics.summary': ['self', 'tracker'],
 'Tracker.__init__': ['self',
                      'max_coast_s',
                      'gate_m',
                      'max_speed',
                      'initial_vx',
                      'history_s'],
 'Tracker._expire': ['self', 't'],
 'Tracker._fit_velocity': ['self', 'tr'],
 'Tracker._gate': ['self', 'track', 't'],
 'Tracker.confirmed': ['self'],
 'Tracker.predict': ['self', 'tr', 't'],
 'Tracker.update': ['self', 'dets', 't'],
 '_circular_hue_stats': ['hues'],
 '_shape_metrics': ['contour', 'area'],
 'apply_camera_realism': ['frame_bgr',
                          'noise_sigma',
                          'blur_ksize',
                          'vignette',
                          'exposure',
                          'gamma'],
 'build_hsv_ranges': ['hue_margin', 'sat_margin', 'val_margin'],
 'count_id_switches': ['frames', 'max_dist_m'],
 'detect': ['frame_bgr', 'hsv_ranges'],
 'detect_timed': ['frame_bgr', 'hsv_ranges'],
 'evaluate_detections': ['dets', 'ground_truth', 'max_dist_m'],
 'expected_blob_area': ['x'],
 'pixel_to_world': ['u'],
 'sample_hsv': ['frame_bgr', 'points'],
 'select_target': ['tracker',
                   'dets',
                   'color',
                   't',
                   'window',
                   'max_age_s'],
 'world_to_pixel': ['x', 'y']}


def _parameter_names(node):
    args = node.args
    names = [arg.arg for arg in args.posonlyargs + args.args]
    if args.vararg is not None:
        names.append("*" + args.vararg.arg)
    names += [arg.arg for arg in args.kwonlyargs]
    if args.kwarg is not None:
        names.append("**" + args.kwarg.arg)
    return names


def script_parameters():
    tree = ast.parse(SCRIPT.read_text())
    found = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            found[node.name] = _parameter_names(node)
        elif isinstance(node, ast.ClassDef):
            for member in node.body:
                if isinstance(
                    member, (ast.FunctionDef, ast.AsyncFunctionDef)
                ):
                    found[f"{node.name}.{member.name}"] = (
                        _parameter_names(member)
                    )
    return found


def doc_anchored(parameters):
    text = DOC.read_text()
    return {
        name: [
            param
            for param in params
            if re.search(
                r"\b" + re.escape(param.lstrip("*")) + r"\b", text
            )
        ]
        for name, params in parameters.items()
    }


def test_vision_parameter_names_exact():
    assert script_parameters() == EXPECTED_PARAMETERS


def test_vision_parameters_doc_anchored_subset():
    anchored = {
        name: params
        for name, params in doc_anchored(script_parameters()).items()
        if params
    }
    assert anchored == EXPECTED_DOC_ANCHORED


def test_vision_parameters_not_doc_anchored_divergence():
    parameters = script_parameters()
    anchored = doc_anchored(parameters)
    missing = {
        name: [p for p in params if p not in anchored[name]]
        for name, params in parameters.items()
    }
    missing = {name: ps for name, ps in missing.items() if ps}
    assert missing == EXPECTED_NOT_DOC_ANCHORED
