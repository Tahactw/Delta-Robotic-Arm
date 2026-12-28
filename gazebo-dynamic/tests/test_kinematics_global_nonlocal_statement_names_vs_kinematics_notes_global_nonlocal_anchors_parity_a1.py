"""Static parity contract (#2260): scripts/kinematics.py global/nonlocal statement names vs KINEMATICS_NOTES.md kinematics global-nonlocal anchors.

Pins the exact ordered names declared by Global/Nonlocal AST
nodes in kinematics.py, in source order, the exact ordered unique
names, the exact Global-only and Nonlocal-only name lists,
exactly which names appear as whole words in KINEMATICS_NOTES.md (the
doc-anchored subset) versus which do not (the pinned
divergence), and the exact counts of "global" and "nonlocal"
occurrences in KINEMATICS_NOTES.md. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_NAMES = []
EXPECTED_UNIQUE_NAMES = []
EXPECTED_COUNT = 0
EXPECTED_GLOBAL_NAMES = []
EXPECTED_NONLOCAL_NAMES = []
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_GLOBAL_WORD_COUNT = 0
EXPECTED_DOC_NONLOCAL_WORD_COUNT = 0


def statement_names(kind=None):
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Global, ast.Nonlocal)) and (
            kind is None or isinstance(node, kind)
        ):
            for i, name in enumerate(node.names):
                found.append(((node.lineno, node.col_offset, i), name))
    return [value for _pos, value in sorted(found)]


def unique(names):
    out = []
    for name in names:
        if name not in out:
            out.append(name)
    return out


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_global_nonlocal_statement_names_exact():
    assert statement_names() == EXPECTED_NAMES


def test_kinematics_global_nonlocal_unique_names_exact():
    assert unique(statement_names()) == EXPECTED_UNIQUE_NAMES


def test_kinematics_global_nonlocal_count_exact():
    assert len(statement_names()) == EXPECTED_COUNT


def test_kinematics_global_statement_names_exact():
    assert statement_names(ast.Global) == EXPECTED_GLOBAL_NAMES


def test_kinematics_nonlocal_statement_names_exact():
    assert statement_names(ast.Nonlocal) == EXPECTED_NONLOCAL_NAMES


def test_kinematics_global_nonlocal_doc_anchored_subset():
    assert doc_anchored(unique(statement_names())) == EXPECTED_DOC_ANCHORED


def test_kinematics_global_nonlocal_not_doc_anchored_divergence():
    names = unique(statement_names())
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_global_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"global", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_GLOBAL_WORD_COUNT


def test_kinematics_doc_nonlocal_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"nonlocal", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_NONLOCAL_WORD_COUNT
