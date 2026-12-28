"""Static parity contract (#2019): scripts/control.py unary-operator operand root names vs CONTROL.md control unary anchors.

Pins the exact ordered root names of the operand expressions of
UnaryOp nodes (the single operand of each, in
written order) in control.py, in UnaryOp source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "unary"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['math', '<expr>', 'j', 'j', 'b', 'self', 'p', 'self', '<expr>', '<expr>', 'usable', 'dt', 'max_step']
EXPECTED_UNIQUE_ROOT_NAMES = ['math', '<expr>', 'j', 'b', 'self', 'p', 'usable', 'dt', 'max_step']
EXPECTED_ROOT_NAME_COUNT = 13
EXPECTED_DOC_ANCHORED = ['j']
EXPECTED_NOT_DOC_ANCHORED = ['math', '<expr>', 'b', 'self', 'p', 'usable', 'dt', 'max_step']
EXPECTED_DOC_UNARY_WORD_COUNT = 0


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
        if isinstance(node, ast.UnaryOp):
            operands = [node.operand]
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


def test_control_unary_operator_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_control_unary_operator_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_control_unary_operator_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_control_unary_operator_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_control_unary_operator_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_unary_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"unary", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_UNARY_WORD_COUNT
