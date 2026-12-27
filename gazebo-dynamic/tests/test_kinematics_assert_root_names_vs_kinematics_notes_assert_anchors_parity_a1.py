"""Static parity contract (#1661): scripts/kinematics.py assert-statement
test-expression root names vs KINEMATICS_NOTES.md kinematics assert anchors.

Pins the exact count of assert statements in kinematics.py, the exact ordered
root name of each assert's test expression (the leftmost name the test
expression is rooted at), the exact ordered unique root names, and exactly
which of those names appear as whole words in KINEMATICS_NOTES.md (the doc-anchored
subset) versus which do not (the pinned divergence). kinematics.py currently
has no assert statements at all and KINEMATICS_NOTES.md documents no assert anchors,
so the empty parity is pinned explicitly. Stdlib only; parsed as
AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_ASSERT_STATEMENTS = 0
EXPECTED_ASSERT_ROOT_NAMES = []
EXPECTED_UNIQUE_ROOT_NAMES = []
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_ASSERT_WORD_COUNT = 0


def _root_name(node):
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return _root_name(node.value)
    if isinstance(node, ast.Call):
        return _root_name(node.func)
    if isinstance(node, ast.Subscript):
        return _root_name(node.value)
    if isinstance(node, ast.BoolOp):
        return _root_name(node.values[0])
    if isinstance(node, ast.Compare):
        return _root_name(node.left)
    if isinstance(node, ast.BinOp):
        return _root_name(node.left)
    if isinstance(node, ast.UnaryOp):
        return _root_name(node.operand)
    if isinstance(node, ast.IfExp):
        return _root_name(node.test)
    return "<" + type(node).__name__ + ">"


def _assert_nodes():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node):
        if isinstance(node, ast.Assert):
            found.append(node)
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(tree)
    return found


def assert_root_names():
    return [_root_name(node.test) for node in _assert_nodes()]


def unique_root_names():
    names = []
    for name in assert_root_names():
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


def test_kinematics_assert_statement_count_exact():
    assert len(_assert_nodes()) == EXPECTED_ASSERT_STATEMENTS


def test_kinematics_assert_root_names_exact():
    assert assert_root_names() == EXPECTED_ASSERT_ROOT_NAMES


def test_kinematics_assert_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_kinematics_assert_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_assert_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_assert_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\basserts?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_ASSERT_WORD_COUNT
