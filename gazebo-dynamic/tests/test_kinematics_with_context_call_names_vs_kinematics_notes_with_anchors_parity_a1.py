"""Static parity contract (#1631): scripts/kinematics.py with-statement
context-expression call names vs KINEMATICS_NOTES.md with anchors.

Pins the exact ordered with-statement context-expression call names in
kinematics.py (one entry per ``with``/``async with`` item whose context
expression is a call, as its dotted callee name), the exact count of
with-statements, the exact ordered unique call names, and exactly which
of those names appear as whole words in KINEMATICS_NOTES.md (the doc-anchored subset)
versus which do not (the pinned divergence). kinematics.py currently has
no with-statements at all, so the empty parity is pinned explicitly.
Stdlib only; parsed as AST/text, the target script is never imported or
executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_WITH_STATEMENTS = 0
EXPECTED_WITH_CONTEXT_CALLS = []
EXPECTED_WITH_CALL_NAMES = []
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []


def _dotted_name(node):
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        parts = []
        cur = node
        while isinstance(cur, ast.Attribute):
            parts.append(cur.attr)
            cur = cur.value
        if isinstance(cur, ast.Name):
            parts.append(cur.id)
        return ".".join(reversed(parts))
    if isinstance(node, ast.Subscript):
        return _dotted_name(node.value) + "[...]"
    return ast.dump(node)


def _with_nodes():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node):
        if isinstance(node, (ast.With, ast.AsyncWith)):
            found.append(node)
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(tree)
    return found


def with_context_calls():
    calls = []
    for node in _with_nodes():
        for item in node.items:
            if isinstance(item.context_expr, ast.Call):
                calls.append(_dotted_name(item.context_expr.func))
            else:
                calls.append("<non-call:" + _dotted_name(item.context_expr) + ">")
    return calls


def with_call_names():
    names = []
    for name in with_context_calls():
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


def test_kinematics_with_statement_count_exact():
    assert len(_with_nodes()) == EXPECTED_WITH_STATEMENTS


def test_kinematics_with_context_calls_exact():
    assert with_context_calls() == EXPECTED_WITH_CONTEXT_CALLS


def test_kinematics_with_call_names_exact():
    assert with_call_names() == EXPECTED_WITH_CALL_NAMES


def test_kinematics_with_doc_anchored_subset():
    assert doc_anchored(with_call_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_with_not_doc_anchored_divergence():
    names = with_call_names()
    anchored = doc_anchored(names)
    missing = [n for n in names if n not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
