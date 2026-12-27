"""Static parity contract (#1376): kinematics.py raised exception type
names vs KINEMATICS_NOTES.md kinematics exception anchors.

kinematics.py raises only ValueError (5 raise sites), and
KINEMATICS_NOTES.md anchors that name twice (the unreachable-point
workspace check).  This pins that parity exactly -- the raised set,
its count, and the doc anchor count -- so adding a new exception type
or dropping the doc anchor fails here first and forces a deliberate
doc/code reconciliation.  Stdlib only; target code is parsed as
AST/text, never imported.
"""
import ast
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KINEMATICS = ROOT / "scripts" / "kinematics.py"
NOTES = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_RAISED = Counter({"ValueError": 5})
EXPECTED_ANCHORS = {"ValueError": 2}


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


def test_kinematics_raised_exceptions_exact():
    assert raised_exception_names(KINEMATICS) == EXPECTED_RAISED


def test_kinematics_notes_anchor_raised_exceptions():
    text = NOTES.read_text()
    anchors = {
        name: len(re.findall(rf"\b{re.escape(name)}\b", text))
        for name in EXPECTED_RAISED
    }
    assert anchors == EXPECTED_ANCHORS


def test_kinematics_notes_anchor_no_other_exception_type():
    # No other common exception type is anchored in the notes, so the
    # documented exception surface is exactly the raised surface.
    text = NOTES.read_text()
    others = [
        "TypeError", "RuntimeError", "KeyError", "IndexError",
        "AttributeError", "ImportError", "FileNotFoundError", "OSError",
        "ZeroDivisionError", "AssertionError", "NotImplementedError",
        "StopIteration", "ArithmeticError", "LookupError", "NameError",
        "TimeoutError", "OverflowError",
    ]
    anchored = {
        name for name in others
        if re.search(rf"\b{re.escape(name)}\b", text)
    }
    assert anchored == set()
