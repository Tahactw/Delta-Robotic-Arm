"""Static parity contract (#2231): scripts/vision.py return value root names vs CONTROL.md vision return anchors.

Pins the exact ordered value root names of Return nodes in
vision.py, in source order -- a plain name pins itself, an
attribute/subscript pins its leftmost root name, a call pins its
function root name, and a bare return pins
``<none>``, and any other expression shape pins ``<expr>`` -- the exact ordered unique value root names, exactly
which of those names appear as whole words in CONTROL.md (the
doc-anchored subset) versus which do not (the pinned
divergence), and the exact count of "return" occurrences in CONTROL.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_VALUE_ROOT_NAMES = ['<expr>', '<expr>', '<expr>', '<expr>', 'ranges', 'out', 'out', '<expr>', 'out', '<expr>', 'min', '<none>', '<none>', 'self', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', '<expr>', 'switches', 'out']
EXPECTED_UNIQUE_VALUE_ROOT_NAMES = ['<expr>', 'ranges', 'out', 'min', '<none>', 'self', 'switches']
EXPECTED_COUNT = 22
EXPECTED_DOC_ANCHORED = ['switches']
EXPECTED_NOT_DOC_ANCHORED = ['<expr>', 'ranges', 'out', 'min', '<none>', 'self']
EXPECTED_DOC_RETURN_WORD_COUNT = 1


def root_name(expr):
    if expr is None:
        return "<none>"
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
        if isinstance(node, ast.Return):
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
        if name not in ("<expr>", "<none>")
        and re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_return_value_root_names_exact():
    assert value_root_names() == EXPECTED_VALUE_ROOT_NAMES


def test_vision_return_unique_value_root_names_exact():
    assert unique(value_root_names()) == EXPECTED_UNIQUE_VALUE_ROOT_NAMES


def test_vision_return_count_exact():
    assert len(value_root_names()) == EXPECTED_COUNT


def test_vision_return_doc_anchored_subset():
    assert doc_anchored(unique(value_root_names())) == EXPECTED_DOC_ANCHORED


def test_vision_return_not_doc_anchored_divergence():
    names = unique(value_root_names())
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_return_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"return", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_RETURN_WORD_COUNT
