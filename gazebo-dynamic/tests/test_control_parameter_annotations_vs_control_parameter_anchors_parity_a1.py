"""Static parity contract for Issue #1470 (Agent 1).

Pins control.py function parameter-annotation names against CONTROL.md
parameter-type anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

# Exact current state: all 68 parameters across 22 functions
# are unannotated.
EXPECTED_FUNCTION_PARAMETERS = [('_require_finite', (('name', None), ('value', None))), ('__init__', (('self', None), ('distance', None), ('vmax', None), ('amax', None), ('jmax', None))), ('_solve', (('self', None), ('d', None))), ('sample', (('self', None), ('t', None))), ('move_duration', (('distance', None), ('vmax', None))), ('__init__', (('self', None), ('p0', None), ('p1', None), ('vmax', None), ('amax', None), ('jmax', None))), ('at', (('self', None), ('t', None))), ('gravity_inertia_feedforward', (('thetas', None), ('theta_ddots', None), ('params', None))), ('__init__', (('self', None), ('kp', None), ('kd', None), ('ki', None), ('cap', None))), ('step', (('self', None), ('error', None), ('error_dot', None), ('feedforward', None), ('dt', None))), ('saturation_fraction', (('self', None),)), ('__init__', (('self', None), ('deadband', None))), ('compensate', (('self', None), ('target', None), ('current', None))), ('__init__', (('self', None), ('centre', None), ('interior', None), ('cube_size', None), ('release_z', None), ('margin', None))), ('grid_size', (('self', None),)), ('drop_point', (('self', None), ('index', None))), ('record', (('self', None), ('phase', None), ('torque', None), ('closure_error', None), ('tracking_error', None))), ('summary', (('self', None),)), ('__init__', (('self', None), ('tau_s', None), ('rate_limit_rad_s', None), ('deadband_rad', None), ('quantization_rad', None), ('delay_s', None))), ('_validate_q', (('q', None), ('name', None))), ('reset', (('self', None), ('q', None))), ('step', (('self', None), ('q_cmd', None), ('dt', None)))]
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
