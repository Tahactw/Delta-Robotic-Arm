"""Static parity contract (#1927): scripts/kinematics.py boolean-operator operand root names vs KINEMATICS_NOTES.md kinematics bool-op anchors.

Pins the exact ordered root names of the operand expressions of
BoolOp (and/or) nodes in kinematics.py, in BoolOp source order with
operands in written order -- a plain name pins itself, an
attribute/subscript pins its leftmost root name, and a call pins its
function root name (``<expr>`` for any other expression shape, e.g.
a comparison, unary, or nested boolean expression) -- the exact
ordered unique names, exactly which of those names appear as whole
words in KINEMATICS_NOTES.md (the doc-anchored subset) versus which do not (the
pinned divergence), and the exact count of "bool-op"/"boolean"
occurrences in KINEMATICS_NOTES.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_ROOT_NAMES = ['<expr>', '<expr>']
EXPECTED_UNIQUE_ROOT_NAMES = ['<expr>']
EXPECTED_ROOT_NAME_COUNT = 2
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['<expr>']
EXPECTED_DOC_BOOL_OP_WORD_COUNT = 0


def root_name(expr):
    while True:
        if isinstance(expr, ast.Name):
            return expr.id
        if isinstance(expr, (ast.Attribute, ast.Subscript)):
            expr = expr.value
        elif isinstance(expr, ast.Call):
            expr = expr.func
        else:
            return "<expr>"


def root_names():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BoolOp):
            for index, value in enumerate(node.values):
                found.append(
                    ((node.lineno, node.col_offset, index), root_name(value))
                )
    return [value for _pos, value in sorted(found)]


def unique_root_names():
    names = []
    for name in root_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if name != "<expr>"
        and re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_bool_op_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_kinematics_bool_op_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_kinematics_bool_op_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_kinematics_bool_op_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_bool_op_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_bool_op_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"bool-op|boolean", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BOOL_OP_WORD_COUNT
