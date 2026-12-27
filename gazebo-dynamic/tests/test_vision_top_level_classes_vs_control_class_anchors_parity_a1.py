"""Static parity contract (#1531): scripts/vision.py top-level
class definition names and their base-class names vs CONTROL.md class anchors.

Pins the exact ordered (class name, base-class names) pairs defined at
top level in vision.py, and exactly which class names appear as whole
words in CONTROL.md (the doc-anchored subset) versus which do not (the pinned
divergence).  Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_CLASSES = [('Tracker', []), ('RunMetrics', [])]
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = ['Tracker', 'RunMetrics']


def _base_name(node):
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        parts = []
        cur = node
        while isinstance(cur, ast.Attribute):
            parts.append(cur.attr)
            cur = cur.value
        if isinstance(cur, ast.Name):
            parts.append(cur.id)
        return ".".join(reversed(parts))
    if isinstance(node, ast.Subscript):
        return _base_name(node.value) + "[...]"
    return ast.dump(node)


def top_level_classes():
    tree = ast.parse(SCRIPT.read_text())
    return [
        (node.name, [_base_name(base) for base in node.bases])
        for node in tree.body
        if isinstance(node, ast.ClassDef)
    ]


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_top_level_classes_exact():
    assert top_level_classes() == EXPECTED_CLASSES


def test_vision_classes_doc_anchored_subset():
    names = [name for name, _bases in top_level_classes()]
    assert doc_anchored(names) == EXPECTED_DOC_ANCHORED


def test_vision_classes_not_doc_anchored_divergence():
    names = [name for name, _bases in top_level_classes()]
    anchored = doc_anchored(names)
    missing = [n for n in names if n not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
