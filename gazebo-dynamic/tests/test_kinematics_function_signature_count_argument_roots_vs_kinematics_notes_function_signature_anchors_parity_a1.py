"""Static parity contract (#2861): scripts/kinematics.py function-signature
count/argument roots vs KINEMATICS_NOTES.md kinematics function-signature anchors.

Pins the exact AST FunctionDef/AsyncFunctionDef count, positions, names,
per-function argument roots (positional-only, positional, keyword-only,
*args, **kwargs, defaults, keyword defaults), totals and arg-count roots
in kinematics.py, and the documented ``kinematics function-signature`` anchor
occurrences in KINEMATICS_NOTES.md (exact empty set: the doc carries no such anchor, and
no ``function-signature`` occurrence at all), so the code/doc state is
pinned exactly as it stands. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_FUNCTION_COUNT = 1
EXPECTED_TOTAL_NAMED_ARGS = 1
EXPECTED_POSITIONAL_ONLY = 0
EXPECTED_KEYWORD_ONLY = 0
EXPECTED_VARARG_FUNCTIONS = 0
EXPECTED_KWARG_FUNCTIONS = 0
EXPECTED_DEFAULTS = 0
EXPECTED_KW_DEFAULTS_PRESENT = 0
EXPECTED_ARG_COUNT_ROOTS = {'1': 1}
EXPECTED_SIGNATURE_ROOTS = [('ik', 5, 0, False, (), ('p',), (), None, None, 0, 0)]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1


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
    return re.findall(r"kinematics function-signature", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_function_signature_occurrences():
    return len(re.findall(r"function-signature", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_function_count_exact():
    assert len(function_nodes()) == EXPECTED_FUNCTION_COUNT


def test_kinematics_total_named_args_exact():
    assert sum(named_arg_count(n) for n in function_nodes()) == EXPECTED_TOTAL_NAMED_ARGS


def test_kinematics_positional_only_exact():
    assert sum(len(n.args.posonlyargs) for n in function_nodes()) == EXPECTED_POSITIONAL_ONLY


def test_kinematics_keyword_only_exact():
    assert sum(len(n.args.kwonlyargs) for n in function_nodes()) == EXPECTED_KEYWORD_ONLY


def test_kinematics_vararg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.vararg) == EXPECTED_VARARG_FUNCTIONS


def test_kinematics_kwarg_functions_exact():
    assert sum(1 for n in function_nodes() if n.args.kwarg) == EXPECTED_KWARG_FUNCTIONS


def test_kinematics_defaults_exact():
    assert sum(len(n.args.defaults) for n in function_nodes()) == EXPECTED_DEFAULTS


def test_kinematics_kw_defaults_present_exact():
    present = sum(1 for n in function_nodes()
                  for d in n.args.kw_defaults if d is not None)
    assert present == EXPECTED_KW_DEFAULTS_PRESENT


def test_kinematics_arg_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(named_arg_count(n) for n in function_nodes()).items())}
    assert roots == EXPECTED_ARG_COUNT_ROOTS


def test_kinematics_signature_roots_exact():
    assert signature_roots() == EXPECTED_SIGNATURE_ROOTS


def test_kinematics_doc_function_signature_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_kinematics_doc_function_signature_occurrences_zero():
    assert (doc_function_signature_occurrences()
            == EXPECTED_DOC_FUNCTION_SIGNATURE_OCCURRENCES)


def test_kinematics_function_signature_parity_gap_pinned():
    assert len(function_nodes()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
