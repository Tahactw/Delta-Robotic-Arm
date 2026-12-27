"""Static parity contract (#1557): scripts/control.py decorator names
on functions/classes vs CONTROL.md decorator anchors.

Pins the exact ordered (definition name, decorator dotted names) pairs for
every function/class definition carrying a decorator in control.py, the
exact ordered unique decorator names, and exactly which of those names
appear as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence).  Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_DECORATED = [('FeedforwardParams', ['dataclass']), ('saturation_fraction', ['property']), ('grid_size', ['property']), ('PhaseLogger', ['dataclass']), ('_validate_q', ['staticmethod'])]
EXPECTED_DECORATOR_NAMES = ['dataclass', 'property', 'staticmethod']
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['dataclass', 'property', 'staticmethod']


def _dotted_name(node):
    if isinstance(node, ast.Call):
        return _dotted_name(node.func)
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


def decorated_definitions():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.decorator_list:
                found.append(
                    (node.name, [_dotted_name(d) for d in node.decorator_list])
                )
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(tree)
    return found


def decorator_names():
    names = []
    for _owner, decorators in decorated_definitions():
        for name in decorators:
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


def test_control_decorated_definitions_exact():
    assert decorated_definitions() == EXPECTED_DECORATED


def test_control_decorator_names_exact():
    assert decorator_names() == EXPECTED_DECORATOR_NAMES


def test_control_decorator_doc_anchored_subset():
    assert doc_anchored(decorator_names()) == EXPECTED_DOC_ANCHORED


def test_control_decorator_not_doc_anchored_divergence():
    names = decorator_names()
    anchored = doc_anchored(names)
    missing = [n for n in names if n not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
