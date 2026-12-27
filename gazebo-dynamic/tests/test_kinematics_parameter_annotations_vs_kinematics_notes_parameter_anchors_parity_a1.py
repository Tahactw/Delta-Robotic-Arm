"""Static parity contract for Issue #1469 (Agent 1).

Pins kinematics.py function parameter-annotation names against KINEMATICS_NOTES.md
parameter-type anchors. Stdlib only; parses source as AST/text and never
imports or executes the target code.
"""

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

# Exact current state: all 1 parameters across 1 functions
# are unannotated.
EXPECTED_FUNCTION_PARAMETERS = [('ik', (('p', None),))]
EXPECTED_PARAMETER_ANNOTATION_NAMES = frozenset()
# KINEMATICS_NOTES.md contains no parameter-type anchor: no "parameter"/"param"/"type"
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
