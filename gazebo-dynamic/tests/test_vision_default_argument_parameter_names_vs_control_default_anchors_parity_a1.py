"""Static parity contract (#1778): scripts/vision.py default-argument
parameter names vs CONTROL.md vision default anchors.

Pins, in source order, every function in vision.py that carries defaults,
as (qualified function name, positional parameters carrying a default,
keyword-only parameters carrying a default), the exact ordered flat
default-argument parameter names, the exact ordered unique names, and
exactly which of those names appear as whole words in CONTROL.md (the
doc-anchored subset) versus which do not (the pinned divergence). Also
pins the exact count of the word "default(s)" in CONTROL.md. Stdlib only;
parsed as AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FUNCTIONS = [('pixel_to_world', ['z'], []), ('world_to_pixel', ['z'], []), ('build_hsv_ranges', ['hue_margin', 'sat_margin', 'val_margin'], []), ('apply_camera_realism', ['seed', 'noise_sigma', 'blur_ksize', 'vignette', 'exposure', 'gamma'], []), ('detect', ['hsv_ranges'], []), ('detect_timed', ['hsv_ranges'], []), ('Tracker.__init__', ['max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s'], []), ('select_target', ['window', 'max_age_s'], []), ('evaluate_detections', ['max_dist_m'], []), ('count_id_switches', ['max_dist_m'], []), ('RunMetrics.add_frame', ['latency_ms', 'ground_truth', 't'], []), ('RunMetrics.summary', ['tracker'], [])]
EXPECTED_PARAMETER_NAMES = ['z', 'z', 'hue_margin', 'sat_margin', 'val_margin', 'seed', 'noise_sigma', 'blur_ksize', 'vignette', 'exposure', 'gamma', 'hsv_ranges', 'hsv_ranges', 'max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s', 'window', 'max_age_s', 'max_dist_m', 'max_dist_m', 'latency_ms', 'ground_truth', 't', 'tracker']
EXPECTED_UNIQUE_PARAMETER_NAMES = ['z', 'hue_margin', 'sat_margin', 'val_margin', 'seed', 'noise_sigma', 'blur_ksize', 'vignette', 'exposure', 'gamma', 'hsv_ranges', 'max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s', 'window', 'max_age_s', 'max_dist_m', 'latency_ms', 'ground_truth', 't', 'tracker']
EXPECTED_DOC_ANCHORED = ['z', 'seed']
EXPECTED_NOT_DOC_ANCHORED = ['hue_margin', 'sat_margin', 'val_margin', 'noise_sigma', 'blur_ksize', 'vignette', 'exposure', 'gamma', 'hsv_ranges', 'max_coast_s', 'gate_m', 'max_speed', 'initial_vx', 'history_s', 'window', 'max_age_s', 'max_dist_m', 'latency_ms', 'ground_truth', 't', 'tracker']
EXPECTED_DOC_DEFAULT_WORD_COUNT = 3


def functions_with_defaults():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node, prefix):
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                qual = prefix + child.name
                args = child.args
                pos = args.posonlyargs + args.args
                pos_defaults = (
                    [a.arg for a in pos[len(pos) - len(args.defaults):]]
                    if args.defaults else []
                )
                kw_defaults = [
                    a.arg for a, d in zip(args.kwonlyargs, args.kw_defaults)
                    if d is not None
                ]
                if pos_defaults or kw_defaults:
                    found.append(
                        ((child.lineno, child.col_offset),
                         (qual, pos_defaults, kw_defaults))
                    )
                visit(child, qual + ".")
            elif isinstance(child, ast.ClassDef):
                visit(child, prefix + child.name + ".")
            else:
                visit(child, prefix)

    visit(tree, "")
    return [value for _pos, value in sorted(found)]


def parameter_names():
    names = []
    for _qual, pos, kw in functions_with_defaults():
        names += pos + kw
    return names


def unique_parameter_names():
    names = []
    for name in parameter_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_functions_with_defaults_exact():
    assert functions_with_defaults() == EXPECTED_FUNCTIONS


def test_vision_default_argument_parameter_names_exact():
    assert parameter_names() == EXPECTED_PARAMETER_NAMES


def test_vision_default_argument_unique_parameter_names_exact():
    assert unique_parameter_names() == EXPECTED_UNIQUE_PARAMETER_NAMES


def test_vision_default_argument_doc_anchored_subset():
    assert doc_anchored(unique_parameter_names()) == EXPECTED_DOC_ANCHORED


def test_vision_default_argument_not_doc_anchored_divergence():
    names = unique_parameter_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_default_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\bdefaults?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_DEFAULT_WORD_COUNT
