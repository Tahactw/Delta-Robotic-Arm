"""Static parity contract (#2199): scripts/control.py await-expression value root names vs CONTROL.md control await anchors.

Pins the exact ordered value root names of Await nodes in
control.py, in source order -- a plain name pins itself, an
attribute/subscript pins its leftmost root name, a call pins its
function root name, and any other expression shape pins
``<expr>`` -- the exact ordered unique value root names, exactly
which of those names appear as whole words in CONTROL.md (the
doc-anchored subset) versus which do not (the pinned
divergence), and the exact count of "await" occurrences in CONTROL.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_VALUE_ROOT_NAMES = []
EXPECTED_UNIQUE_VALUE_ROOT_NAMES = []
EXPECTED_COUNT = 0
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_AWAIT_WORD_COUNT = 0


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


def value_root_names():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Await):
            found.append(((node.lineno, node.col_offset), root_name(node.value)))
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
        if name != "<expr>"
        and re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_control_await_value_root_names_exact():
    assert value_root_names() == EXPECTED_VALUE_ROOT_NAMES


def test_control_await_unique_value_root_names_exact():
    assert unique(value_root_names()) == EXPECTED_UNIQUE_VALUE_ROOT_NAMES


def test_control_await_count_exact():
    assert len(value_root_names()) == EXPECTED_COUNT


def test_control_await_doc_anchored_subset():
    assert doc_anchored(unique(value_root_names())) == EXPECTED_DOC_ANCHORED


def test_control_await_not_doc_anchored_divergence():
    names = unique(value_root_names())
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_await_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"await", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_AWAIT_WORD_COUNT
