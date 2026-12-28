"""Static parity contract (#1958): scripts/control.py comparison-operator operand root names vs CONTROL.md control comparison anchors.

Pins the exact ordered root names of the operand expressions of
Compare nodes (the left operand followed by each comparator, in
written order) in control.py, in Compare source order -- a plain name
pins itself, an attribute/subscript pins its leftmost root name, and
a call pins its function root name (``<expr>`` for any other
expression shape, e.g. a literal, binary, or unary expression) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "comparison"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['vmax', '<expr>', 'amax', '<expr>', 'jmax', '<expr>', 'distance', '<expr>', 'd', '<expr>', 'dt', '<expr>', 'vmax', '<expr>', '<expr>', 'd', 'd', '<expr>', 't', '<expr>', 't', 'self', 'remaining', '<expr>', 'vmax', '<expr>', 'self', '<expr>', 'self', '<expr>', 'dt', '<expr>', 'tau', 'raw', '<expr>', '<expr>', 'self', '<expr>', 'self', '<expr>', 'delta', '<expr>', 'delta', '<expr>', 'min', '<expr>', 'count', '<expr>', 'i', '<expr>', 'index', '<expr>', 'abs', 'self', 'value', '<expr>', 'entry', '<expr>', 'self', '<expr>', 'self', '<expr>', 'self', '<expr>', 'self', '<expr>', 'self', '<expr>', 'len', '<expr>', 'q', '<expr>', 'pose', '<expr>', 'pose', '<expr>', 'dt', '<expr>', 'self', '<expr>', 'self', '<expr>', 'abs', 'self', 'dt', '<expr>', 'self', '<expr>', 'val', '<expr>', 'val', '<expr>']
EXPECTED_UNIQUE_ROOT_NAMES = ['vmax', '<expr>', 'amax', 'jmax', 'distance', 'd', 'dt', 't', 'self', 'remaining', 'tau', 'raw', 'delta', 'min', 'count', 'i', 'index', 'abs', 'value', 'entry', 'len', 'q', 'pose', 'val']
EXPECTED_ROOT_NAME_COUNT = 92
EXPECTED_DOC_ANCHORED = ['vmax', 'amax', 'jmax', 'raw', 'delta', 'q']
EXPECTED_NOT_DOC_ANCHORED = ['<expr>', 'distance', 'd', 'dt', 't', 'self', 'remaining', 'tau', 'min', 'count', 'i', 'index', 'abs', 'value', 'entry', 'len', 'pose', 'val']
EXPECTED_DOC_COMPARISON_WORD_COUNT = 0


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
        if isinstance(node, ast.Compare):
            operands = [node.left] + node.comparators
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


def test_control_comparison_operand_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_control_comparison_operand_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_control_comparison_operand_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_control_comparison_operand_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_control_comparison_operand_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_comparison_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"comparison", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMPARISON_WORD_COUNT
