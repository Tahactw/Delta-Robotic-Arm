"""Static parity contract (#2051): scripts/vision.py conditional-expression branch root names vs CONTROL.md vision conditional anchors.

Pins the exact ordered root names of the test/body/orelse branch
expressions of IfExp nodes (in that written order per node) in
vision.py, in IfExp source order -- a plain name pins itself, an
attribute/subscript pins its leftmost root name, and a call pins its
function root name (``<expr>`` for any other expression shape, e.g.
a comparison, literal, binary, tuple, or unary expression) -- the
exact ordered unique names, exactly which of those names appear as
whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "conditional"
occurrences in CONTROL.md. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['len', 'float', '<expr>', '<expr>', '<expr>', 'float', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'm', 'cv2', '<expr>', 'tr', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'errors', '<expr>', '<expr>', 'errors', 'max', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'self', '<expr>', '<expr>', 'lat', '<expr>', '<expr>', 'lat', 'lat', '<expr>']
EXPECTED_UNIQUE_ROOT_NAMES = ['len', 'float', '<expr>', 'm', 'cv2', 'tr', 'errors', 'max', 'self', 'lat']
EXPECTED_ROOT_NAME_COUNT = 45
EXPECTED_DOC_ANCHORED = ['m', 'max']
EXPECTED_NOT_DOC_ANCHORED = ['len', 'float', '<expr>', 'cv2', 'tr', 'errors', 'self', 'lat']
EXPECTED_DOC_CONDITIONAL_WORD_COUNT = 1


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
        if isinstance(node, ast.IfExp):
            branches = [node.test, node.body, node.orelse]
            for index, value in enumerate(branches):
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


def test_vision_conditional_expression_branch_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_vision_conditional_expression_branch_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_vision_conditional_expression_branch_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_vision_conditional_expression_branch_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_vision_conditional_expression_branch_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_conditional_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"conditional", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_CONDITIONAL_WORD_COUNT
