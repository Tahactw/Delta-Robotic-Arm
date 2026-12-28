"""Static parity contract (#1376): scripts/kinematics.py raised
exception type names vs KINEMATICS_NOTES.md kinematics exception anchors.

Pins the exact raised exception type names and raise-site count in
kinematics.py, and exactly which of those names appear as whole words
in KINEMATICS_NOTES.md (the doc-anchored subset) versus which do not (the pinned
divergence).  Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_RAISED_TYPES = ["ValueError"]
EXPECTED_RAISE_SITES = 5
EXPECTED_DOC_ANCHORED = ['ValueError']
EXPECTED_NOT_DOC_ANCHORED = []


def raised_types():
    tree = ast.parse(SCRIPT.read_text())
    raises = [n for n in ast.walk(tree) if isinstance(n, ast.Raise)]
    raises.sort(key=lambda n: (n.lineno, n.col_offset))
    names = []
    for node in raises:
        exc = node.exc
        if exc is None:
            name = "<bare re-raise>"
        elif isinstance(exc, ast.Call):
            func = exc.func
            name = func.id if isinstance(func, ast.Name) else ast.unparse(func)
        elif isinstance(exc, ast.Name):
            name = exc.id
        else:
            name = ast.unparse(exc)
        if name not in names:
            names.append(name)
    return names, len(raises)


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_raised_exception_types_exact():
    names, sites = raised_types()
    assert names == EXPECTED_RAISED_TYPES
    assert sites == EXPECTED_RAISE_SITES


def test_kinematics_raised_types_doc_anchored_subset():
    names, _ = raised_types()
    assert doc_anchored(names) == EXPECTED_DOC_ANCHORED


def test_kinematics_raised_types_not_doc_anchored_divergence():
    names, _ = raised_types()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
