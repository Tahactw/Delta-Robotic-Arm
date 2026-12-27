"""Static parity contract (#1377): control.py raised exception type
names vs CONTROL.md control exception anchors.

control.py raises only ValueError (12 raise sites), but CONTROL.md
anchors no exception type name at all.  This pins that divergence
exactly -- the raised set and count, and the empty doc anchor set --
so documenting the exception surface (or raising a new type) fails
here first and forces a deliberate doc/code reconciliation.  Stdlib
only; target code is parsed as AST/text, never imported.
"""
import ast
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTROL_PY = ROOT / "scripts" / "control.py"
CONTROL_MD = ROOT / "CONTROL.md"

EXPECTED_RAISED = Counter({"ValueError": 12})


def raised_exception_names(path):
    tree = ast.parse(path.read_text())
    names = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Raise):
            continue
        exc = node.exc
        if exc is None:
            names.append("<bare>")
        elif isinstance(exc, ast.Call):
            func = exc.func
            if isinstance(func, ast.Name):
                names.append(func.id)
            elif isinstance(func, ast.Attribute):
                names.append(func.attr)
            else:
                names.append(ast.unparse(func))
        elif isinstance(exc, ast.Name):
            names.append(exc.id)
        elif isinstance(exc, ast.Attribute):
            names.append(exc.attr)
        else:
            names.append(ast.unparse(exc))
    return Counter(names)


def test_control_raised_exceptions_exact():
    assert raised_exception_names(CONTROL_PY) == EXPECTED_RAISED


def test_control_md_anchors_no_raised_exception():
    # Pinned divergence: CONTROL.md names no raised exception type.
    text = CONTROL_MD.read_text()
    anchored = {
        name for name in EXPECTED_RAISED
        if re.search(rf"\b{re.escape(name)}\b", text)
    }
    assert anchored == set()


def test_control_md_anchors_no_exception_type_at_all():
    text = CONTROL_MD.read_text()
    common = [
        "ValueError", "TypeError", "RuntimeError", "KeyError",
        "IndexError", "AttributeError", "ImportError",
        "FileNotFoundError", "OSError", "ZeroDivisionError",
        "AssertionError", "NotImplementedError", "StopIteration",
        "ArithmeticError", "LookupError", "NameError", "TimeoutError",
        "OverflowError",
    ]
    anchored = {
        name for name in common
        if re.search(rf"\b{re.escape(name)}\b", text)
    }
    assert anchored == set()
    assert not re.search(r"exception", text, flags=re.IGNORECASE)
