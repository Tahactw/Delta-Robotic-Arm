"""Static parity contract (#2860): scripts/control.py function-signature
count/argument roots vs CONTROL.md control function-signature anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef count, positions, names,
per-function argument roots (positional-only, positional, keyword-only,
*args, **kwargs, defaults, keyword defaults), totals and arg-count roots
in control.py, and the documented ``control function-signature`` anchor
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
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_FUNCTION_COUNT = 22
EXPECTED_TOTAL_NAMED_ARGS = 68
EXPECTED_POSITIONAL_ONLY = 0
EXPECTED_KEYWORD_ONLY = 0
EXPECTED_VARARG_FUNCTIONS = 0
EXPECTED_KWARG_FUNCTIONS = 0
EXPECTED_DEFAULTS = 13
EXPECTED_KW_DEFAULTS_PRESENT = 0
EXPECTED_ARG_COUNT_ROOTS = {'1': 3, '2': 9, '3': 3, '5': 4, '6': 3}
EXPECTED_SIGNATURE_ROOTS = [('_require_finite', 44, 0, False, (), ('name', 'value'), (), None, None, 0, 0), ('__init__', 71, 4, False, (), ('self', 'distance', 'vmax', 'amax', 'jmax'), (), None, None, 0, 0), ('_solve', 93, 4, False, (), ('self', 'd'), (), None, None, 0, 0), ('sample', 120, 4, False, (), ('self', 't'), (), None, None, 0, 0), ('move_duration', 139, 0, False, (), ('distance', 'vmax'), (), None, None, 0, 0), ('__init__', 160, 4, False, (), ('self', 'p0', 'p1', 'vmax', 'amax', 'jmax'), (), None, None, 0, 0), ('at', 170, 4, False, (), ('self', 't'), (), None, None, 0, 0), ('gravity_inertia_feedforward', 198, 0, False, (), ('thetas', 'theta_ddots', 'params'), (), None, None, 1, 0), ('__init__', 235, 4, False, (), ('self', 'kp', 'kd', 'ki', 'cap'), (), None, None, 2, 0), ('step', 246, 4, False, (), ('self', 'error', 'error_dot', 'feedforward', 'dt'), (), None, None, 0, 0), ('saturation_fraction', 266, 4, False, (), ('self',), (), None, None, 0, 0), ('__init__', 283, 4, False, (), ('self', 'deadband'), (), None, None, 0, 0), ('compensate', 289, 4, False, (), ('self', 'target', 'current'), (), None, None, 0, 0), ('__init__', 315, 4, False, (), ('self', 'centre', 'interior', 'cube_size', 'release_z', 'margin'), (), None, None, 1, 0), ('grid_size', 338, 4, False, (), ('self',), (), None, None, 0, 0), ('drop_point', 341, 4, False, (), ('self', 'index'), (), None, None, 0, 0), ('record', 358, 4, False, (), ('self', 'phase', 'torque', 'closure_error', 'tracking_error'), (), None, None, 2, 0), ('summary', 362, 4, False, (), ('self',), (), None, None, 0, 0), ('__init__', 405, 4, False, (), ('self', 'tau_s', 'rate_limit_rad_s', 'deadband_rad', 'quantization_rad', 'delay_s'), (), None, None, 5, 0), ('_validate_q', 425, 4, False, (), ('q', 'name'), (), None, None, 1, 0), ('reset', 437, 4, False, (), ('self', 'q'), (), None, None, 1, 0), ('step', 444, 4, False, (), ('self', 'q_cmd', 'dt'), (), None, None, 0, 0)]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 22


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
    return re.findall(r"control function-signature", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_signature_occurrences():
    return len(re.findall(r"function-signature", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_function_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_control_total_named_args_exact():
    assert sum(named_arg_count(n) for n in function_nodes()) == EXPECTED_TOTAL_NAMED_ARGS


def test_control_positional_only_exact():
    assert sum(len(n.args.posonlyargs) for n in function_nodes()) == EXPECTED_POSITIONAL_ONLY


def test_control_keyword_only_exact():
    assert sum(len(n.args.kwonlyargs) for n in function_nodes()) == EXPECTED_KEYWORD_ONLY


def test_control_vararg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.vararg) == EXPECTED_VARARG_FUNCTIONS


def test_control_kwarg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.kwarg) == EXPECTED_KWARG_FUNCTIONS


def test_control_defaults_exact():
    assert sum(len(n.args.defaults) for n in function_nodes()) == EXPECTED_DEFAULTS


def test_control_kw_defaults_present_exact():
    present = sum(1 for n in function_nodes()
                  for d in n.args.kw_defaults if d is not None)
    assert present == EXPECTED_KW_DEFAULTS_PRESENT


def test_control_arg_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(named_arg_count(n) for n in function_nodes()).items())}
    assert roots == EXPECTED_ARG_COUNT_ROOTS


def test_control_signature_roots_exact():
    assert signature_roots() == EXPECTED_SIGNATURE_ROOTS


def test_control_doc_function_signature_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_control_doc_function_signature_occurrences_zero():
    assert (doc_function_signature_occurrences()
            == EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES)


def test_control_function_signature_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
