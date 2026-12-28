"""Static parity contract (#1989): scripts/kinematics.py binary-operator operand root names vs KINEMATICS_NOTES.md kinematics binop anchors.

Pins the exact ordered root names of the operand expressions of
BinOp nodes (the left operand followed by the right operand, in
written order) in kinematics.py, in BinOp source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in KINEMATICS_NOTES.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "binop"
occurrences in KINEMATICS_NOTES.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_ROOT_NAMES = ['<expr>', 'Rb', 'np', 'u', 'p', '<expr>', 'Rp', 'u', 'A', 'S', 'd', 'u', 'd', 't', '<expr>', 'L2', '<expr>', '<expr>', 'dt', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'L1', '<expr>', '<expr>', '<expr>', '<expr>', 'du', '<expr>', 'dz', '<expr>', 'L2e', '<expr>', '<expr>', 'L1', '<expr>', 'du', '<expr>', '<expr>', 'dz', '<expr>', 'r2', '<expr>', 'c', '<expr>', '<expr>', 'c', 'np', 'r2', '<expr>', 'h', 'np', 'r2', 'base', 'perp', 'base', 'perp', 'S', '<expr>', 'L1', '<expr>', '<expr>', 'a', '<expr>', 'u', 'b', 'np', 'np', '<expr>', 'Rp', 'u', 'e', 'A']
EXPECTED_UNIQUE_ROOT_NAMES = ['<expr>', 'Rb', 'np', 'u', 'p', 'Rp', 'A', 'S', 'd', 't', 'L2', 'dt', 'L1', 'du', 'dz', 'L2e', 'r2', 'c', 'h', 'base', 'perp', 'a', 'b', 'e']
EXPECTED_ROOT_NAME_COUNT = 76
EXPECTED_DOC_ANCHORED = ['Rb', 'np', 'u', 'p', 'Rp', 'A', 'S', 'd', 't', 'L2', 'dt', 'L1', 'du', 'dz', 'L2e', 'r2', 'c', 'h', 'base', 'perp', 'a', 'b', 'e']
EXPECTED_NOT_DOC_ANCHORED = ['<expr>']
EXPECTED_DOC_BINOP_WORD_COUNT = 0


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
        if isinstance(node, ast.BinOp):
            operands = [node.left, node.right]
            for index, value in enumerate(operands):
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


def test_kinematics_binary_operator_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_kinematics_binary_operator_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_kinematics_binary_operator_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_kinematics_binary_operator_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_binary_operator_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_binop_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"binop", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BINOP_WORD_COUNT
