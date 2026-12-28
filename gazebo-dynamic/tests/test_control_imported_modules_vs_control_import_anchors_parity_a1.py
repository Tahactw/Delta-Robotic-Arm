"""Static parity contract (#1400): scripts/control.py imported
top-level module names vs CONTROL.md control import anchors.

Pins the exact ordered top-level imported module names in
control.py, and exactly which of those names appear as whole words
in CONTROL.md (the doc-anchored subset; a generic English word counts)
versus which do not (the pinned divergence).  Stdlib only; parsed as
AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_IMPORTS = ['math', 'dataclasses']
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['math', 'dataclasses']


def imported_modules():
    tree = ast.parse(SCRIPT.read_text())
    names = []
    for node in tree.body:
        if isinstance(node, ast.Import):
            mods = [alias.name.split(".")[0] for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            mods = [(node.module or "").split(".")[0]]
        else:
            continue
        for mod in mods:
            if mod and mod not in names:
                names.append(mod)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_control_imported_modules_exact():
    assert imported_modules() == EXPECTED_IMPORTS


def test_control_imports_doc_anchored_subset():
    assert doc_anchored(imported_modules()) == EXPECTED_DOC_ANCHORED


def test_control_imports_not_doc_anchored_divergence():
    anchored = doc_anchored(imported_modules())
    missing = [n for n in imported_modules() if n not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
