"""Static parity contract (#1806): scripts/control.py raise-statement
exception type names vs CONTROL.md control raise anchors.

Pins the exact ordered exception type root names of every raise
statement in control.py (root of the raised expression: the callable
name for ``raise SomeError(...)``, the leftmost name for attribute
raises, ``<bare>`` for a bare re-raise), the exact ordered unique
names, exactly which of those names appear as whole words in CONTROL.md
(the doc-anchored subset) versus which do not (the pinned
divergence), and the exact count of the word "raise(s)" in CONTROL.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_EXCEPTION_TYPE_NAMES = ['ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError']
EXPECTED_UNIQUE_EXCEPTION_TYPE_NAMES = ['ValueError']
EXPECTED_RAISE_COUNT = 12
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['ValueError']
EXPECTED_DOC_RAISE_WORD_COUNT = 0


def exception_type_names():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Raise):
            exc = node.exc
            if exc is None:
                root = "<bare>"
            else:
                target = exc.func if isinstance(exc, ast.Call) else exc
                while isinstance(target, ast.Attribute):
                    target = target.value
                root = (
                    target.id if isinstance(target, ast.Name)
                    else "<" + type(target).__name__ + ">"
                )
            found.append(((node.lineno, node.col_offset), root))
    return [value for _pos, value in sorted(found)]


def unique_exception_type_names():
    names = []
    for name in exception_type_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_control_raise_exception_type_names_exact():
    assert exception_type_names() == EXPECTED_EXCEPTION_TYPE_NAMES


def test_control_raise_unique_exception_type_names_exact():
    assert unique_exception_type_names() == EXPECTED_UNIQUE_EXCEPTION_TYPE_NAMES


def test_control_raise_count_exact():
    assert len(exception_type_names()) == EXPECTED_RAISE_COUNT


def test_control_raise_doc_anchored_subset():
    assert doc_anchored(unique_exception_type_names()) == EXPECTED_DOC_ANCHORED


def test_control_raise_not_doc_anchored_divergence():
    names = unique_exception_type_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_raise_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\braises?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_RAISE_WORD_COUNT
