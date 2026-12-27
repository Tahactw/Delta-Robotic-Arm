"""Static parity contract (#1590): scripts/control.py exception-handler
type names vs CONTROL.md exception anchors.

Pins the exact ordered exception-handler type expressions in control.py
(each handler as the ordered list of its dotted type names, a bare handler
pinned as ["bare"]), the exact ordered unique handler type names, and
exactly which of those names appear as whole words in CONTROL.md (the
doc-anchored subset) versus which do not (the pinned divergence).
Stdlib only; parsed as AST/text, the target script is never imported or
executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_HANDLERS = [['TypeError', 'ValueError']]
EXPECTED_HANDLER_NAMES = ['TypeError', 'ValueError']
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['TypeError', 'ValueError']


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


def handler_expressions():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node):
        if isinstance(node, ast.ExceptHandler):
            if node.type is None:
                found.append(["bare"])
            elif isinstance(node.type, ast.Tuple):
                found.append([_dotted_name(elt) for elt in node.type.elts])
            else:
                found.append([_dotted_name(node.type)])
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(tree)
    return found


def handler_names():
    names = []
    for handler in handler_expressions():
        for name in handler:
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


def test_control_handler_expressions_exact():
    assert handler_expressions() == EXPECTED_HANDLERS


def test_control_handler_names_exact():
    assert handler_names() == EXPECTED_HANDLER_NAMES


def test_control_handler_doc_anchored_subset():
    assert doc_anchored(handler_names()) == EXPECTED_DOC_ANCHORED


def test_control_handler_not_doc_anchored_divergence():
    names = handler_names()
    anchored = doc_anchored(names)
    missing = [n for n in names if n not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
