"""Static parity contract (#1988): scripts/control.py binary-operator operand root names vs CONTROL.md control binop anchors.

Pins the exact ordered root names of the operand expressions of
BinOp nodes (the left operand followed by the right operand, in
written order) in control.py, in BinOp source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "binop"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['j', 'tj', 'self', '<expr>', 'tj', 'ta', '<expr>', 'amax', 'amax', 'j', 'amax', 'j', '<expr>', 'vmax', 'amax', 'tj', 'vmax', 'j', '<expr>', 'vmax', '<expr>', '<expr>', '<expr>', '<expr>', 'ta', 'tj', '<expr>', 'accel_dist', '<expr>', 'vmax', 'd', '<expr>', '<expr>', 'accel_dist', 'amax', 'j', '<expr>', '<expr>', '<expr>', 'amax', 'tj_full', '<expr>', '<expr>', 'tj_full', '<expr>', '<expr>', '<expr>', '<expr>', 'tj_full', '<expr>', 'd', 'amax', '<expr>', '<expr>', '<expr>', 'math', '<expr>', 'b', '<expr>', 'b', '<expr>', 'c', '<expr>', '<expr>', 'd', '<expr>', '<expr>', 'j', '<expr>', '<expr>', '<expr>', '<expr>', 'v', '<expr>', '<expr>', 'step', '<expr>', '<expr>', '<expr>', 'a', 'step', '<expr>', '<expr>', 'jerk', '<expr>', '<expr>', 'step', '<expr>', '<expr>', 'a', '<expr>', 'step', '<expr>', '<expr>', '<expr>', 'jerk', 'step', '<expr>', 'jerk', 'step', 'self', 's', 'self', 'v', 'self', 'a', 'self', 'jerk', '<expr>', '<expr>', 'abs', 'float', 'b', 'a', 'x', 'x', 'x', 'self', 'p', '<expr>', 'd', 's', 'd', 'v', 'd', 'a', '<expr>', '<expr>', '<expr>', 'p', '<expr>', '<expr>', 'p', 'p', '<expr>', 'p', '<expr>', '<expr>', 'p', '<expr>', 'p', '<expr>', 'tip_mass', '<expr>', 'p', '<expr>', '<expr>', '<expr>', '<expr>', 'math', '<expr>', 'p', '<expr>', 'p', 'tip_mass', 'p', 'gravity_torque', '<expr>', 'inertia', 'theta_ddot', '<expr>', '<expr>', '<expr>', 'self', '<expr>', '<expr>', 'error', 'feedforward', 'self', 'error_dot', 'self', 'self', 'error', 'raw', 'error', 'dt', 'self', 'self', 'target', 'current', 'target', '<expr>', '<expr>', 'self', '<expr>', 'self', '<expr>', 'interior', '<expr>', 'cube_size', '<expr>', 'margin', 'int', '<expr>', 'u', '<expr>', 'cube_size', 'margin', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'usable', '<expr>', '<expr>', 'count', '<expr>', 'centre', 'offsets', 'centre', 'offsets', 'index', 'len', 'index', 'len', 'self', '<expr>', 'layer', 'self', 'entry', 'entry', 'self', 'self', 'self', '<expr>', 'new', 'old', '<expr>', 'math', '<expr>', 'self', 'self', 'dt', 'cur', '<expr>', 'alpha', '<expr>', 'goal', 'cur', 'nxt', 'cur', 'cur', 'step', 'round', 'self', 'val', 'self', 'cur', 'max_step', 'cur', 'max_step', 'cur', 'max_step', 'cur', 'max_step']
EXPECTED_UNIQUE_ROOT_NAMES = ['j', 'tj', 'self', '<expr>', 'ta', 'amax', 'vmax', 'accel_dist', 'd', 'tj_full', 'math', 'b', 'c', 'v', 'step', 'a', 'jerk', 's', 'abs', 'float', 'x', 'p', 'tip_mass', 'gravity_torque', 'inertia', 'theta_ddot', 'error', 'feedforward', 'error_dot', 'raw', 'dt', 'target', 'current', 'interior', 'cube_size', 'margin', 'int', 'u', 'usable', 'count', 'centre', 'offsets', 'index', 'len', 'layer', 'entry', 'new', 'old', 'cur', 'alpha', 'goal', 'nxt', 'round', 'val', 'max_step']
EXPECTED_ROOT_NAME_COUNT = 256
EXPECTED_DOC_ANCHORED = ['j', 'amax', 'vmax', 'v', 'step', 'a', 'jerk', 's', 'inertia', 'error', 'feedforward', 'raw', 'current', 'interior', 'layer', 'new', 'old']
EXPECTED_NOT_DOC_ANCHORED = ['tj', 'self', '<expr>', 'ta', 'accel_dist', 'd', 'tj_full', 'math', 'b', 'c', 'abs', 'float', 'x', 'p', 'tip_mass', 'gravity_torque', 'theta_ddot', 'error_dot', 'dt', 'target', 'cube_size', 'margin', 'int', 'u', 'usable', 'count', 'centre', 'offsets', 'index', 'len', 'entry', 'cur', 'alpha', 'goal', 'nxt', 'round', 'val', 'max_step']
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


def test_control_binary_operator_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_control_binary_operator_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_control_binary_operator_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_control_binary_operator_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_control_binary_operator_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_binop_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"binop", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_BINOP_WORD_COUNT
