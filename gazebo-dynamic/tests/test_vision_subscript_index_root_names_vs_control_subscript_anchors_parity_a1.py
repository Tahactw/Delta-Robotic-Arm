"""Static parity contract (#1898): scripts/vision.py subscript index root names vs CONTROL.md vision subscript anchors.

Pins the exact ordered root names of the slice/index expressions
of Subscript nodes in vision.py -- a plain name pins itself, an
attribute/subscript pins its leftmost root name, and a call pins its
function root name (``<expr>`` for any other expression shape) --
the exact ordered unique names, exactly which of those names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence), and the exact count of "subscript(s)"
in CONTROL.md. Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_ROOT_NAMES = ['<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'color', 'color', 'color', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'ti', 'matched_tracks', 'ti', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'gi', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'gid', 'gid', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'min', '<expr>']
EXPECTED_UNIQUE_ROOT_NAMES = ['<expr>', 'color', 'ti', 'matched_tracks', 'gi', 'gid', 'min']
EXPECTED_ROOT_NAME_COUNT = 128
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['<expr>', 'color', 'ti', 'matched_tracks', 'gi', 'gid', 'min']
EXPECTED_DOC_SUBSCRIPT_WORD_COUNT = 0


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
        if isinstance(node, ast.Subscript):
            found.append(
                ((node.lineno, node.col_offset), root_name(node.slice))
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
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_subscript_index_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_vision_subscript_index_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_vision_subscript_index_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_vision_subscript_index_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_vision_subscript_index_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_subscript_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"subscripts?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_SUBSCRIPT_WORD_COUNT
