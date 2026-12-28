"""Static parity contract (#1747): scripts/kinematics.py lambda parameter
names vs KINEMATICS_NOTES.md kinematics lambda anchors.

Pins the exact lambdas in kinematics.py in source order, each as
(positional-only names, positional-or-keyword names, vararg name or
None, keyword-only names, kwarg name or None), the exact ordered flat
parameter names, the exact ordered unique parameter names, and exactly
which of those names appear as whole words in KINEMATICS_NOTES.md (the doc-anchored
subset) versus which do not (the pinned divergence). Also pins the
exact count of the word "lambda" in KINEMATICS_NOTES.md. Stdlib only; parsed as
AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_LAMBDAS = [([], ['v'], None, [], None)]
EXPECTED_PARAMETER_NAMES = ['v']
EXPECTED_UNIQUE_PARAMETER_NAMES = ['v']
EXPECTED_DOC_ANCHORED = ['v']
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_LAMBDA_WORD_COUNT = 1


def lambdas():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Lambda):
            args = node.args
            found.append(
                (
                    (node.lineno, node.col_offset),
                    (
                        [a.arg for a in args.posonlyargs],
                        [a.arg for a in args.args],
                        args.vararg.arg if args.vararg else None,
                        [a.arg for a in args.kwonlyargs],
                        args.kwarg.arg if args.kwarg else None,
                    ),
                )
            )
    return [value for _pos, value in sorted(found)]


def parameter_names():
    names = []
    for posonly, args, vararg, kwonly, kwarg in lambdas():
        names += posonly + args
        if vararg:
            names.append(vararg)
        names += kwonly
        if kwarg:
            names.append(kwarg)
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
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_lambdas_exact():
    assert lambdas() == EXPECTED_LAMBDAS


def test_kinematics_lambda_parameter_names_exact():
    assert parameter_names() == EXPECTED_PARAMETER_NAMES


def test_kinematics_lambda_unique_parameter_names_exact():
    assert unique_parameter_names() == EXPECTED_UNIQUE_PARAMETER_NAMES


def test_kinematics_lambda_doc_anchored_subset():
    assert doc_anchored(unique_parameter_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_lambda_not_doc_anchored_divergence():
    names = unique_parameter_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_lambda_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\blambdas?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_LAMBDA_WORD_COUNT
