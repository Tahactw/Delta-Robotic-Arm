"""Static parity contract (#1343): scripts/kinematics.py function/method
parameter names vs KINEMATICS_NOTES.md parameter anchors.

Pins the exact parameter list of every top-level function and class
method in kinematics.py, and exactly which of those parameter names appear
as whole words in KINEMATICS_NOTES.md (the doc-anchored subset) versus which do
not (the pinned divergence).  The anchor check is mechanical
whole-word presence, so a generic English word in the doc counts.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_PARAMETERS = {'ik': ['p']}

EXPECTED_DOC_ANCHORED = {'ik': ['p']}

EXPECTED_NOT_DOC_ANCHORED = {}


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


def test_kinematics_parameter_names_exact():
    assert script_parameters() == EXPECTED_PARAMETERS


def test_kinematics_parameters_doc_anchored_subset():
    anchored = {
        name: params
        for name, params in doc_anchored(script_parameters()).items()
        if params
    }
    assert anchored == EXPECTED_DOC_ANCHORED


def test_kinematics_parameters_not_doc_anchored_divergence():
    parameters = script_parameters()
    anchored = doc_anchored(parameters)
    missing = {
        name: [p for p in params if p not in anchored[name]]
        for name, params in parameters.items()
    }
    missing = {name: ps for name, ps in missing.items() if ps}
    assert missing == EXPECTED_NOT_DOC_ANCHORED
