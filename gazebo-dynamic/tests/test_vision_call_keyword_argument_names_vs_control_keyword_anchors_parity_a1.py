"""Static parity contract (#1838): scripts/vision.py call
keyword-argument names vs CONTROL.md vision keyword anchors.

Pins the exact ordered keyword-argument names of every call
expression in vision.py (``<**kwargs>`` for a ``**`` unpacking
argument, which has no keyword name), the exact ordered unique
names, exactly which of those names appear as whole words in CONTROL.md
(the doc-anchored subset) versus which do not (the pinned
divergence), and the exact count of the word "keyword(s)" in
CONTROL.md. Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_KEYWORD_NAMES = ['dtype', 'dtype', 'dtype', 'hsv_ranges', 'x', 'y', 'last_t', 'hits', 'missed', 'u', 'v', 'bbox', 'key', 'key']
EXPECTED_UNIQUE_KEYWORD_NAMES = ['dtype', 'hsv_ranges', 'x', 'y', 'last_t', 'hits', 'missed', 'u', 'v', 'bbox', 'key']
EXPECTED_KEYWORD_COUNT = 14
EXPECTED_DOC_ANCHORED = ['v']
EXPECTED_NOT_DOC_ANCHORED = ['dtype', 'hsv_ranges', 'x', 'y', 'last_t', 'hits', 'missed', 'u', 'bbox', 'key']
EXPECTED_DOC_KEYWORD_WORD_COUNT = 0


def keyword_names():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            for kw in node.keywords:
                name = kw.arg if kw.arg is not None else "<**kwargs>"
                found.append(((kw.value.lineno, kw.value.col_offset), name))
    return [value for _pos, value in sorted(found)]


def unique_keyword_names():
    names = []
    for name in keyword_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_vision_call_keyword_names_exact():
    assert keyword_names() == EXPECTED_KEYWORD_NAMES


def test_vision_call_unique_keyword_names_exact():
    assert unique_keyword_names() == EXPECTED_UNIQUE_KEYWORD_NAMES


def test_vision_call_keyword_count_exact():
    assert len(keyword_names()) == EXPECTED_KEYWORD_COUNT


def test_vision_call_keyword_doc_anchored_subset():
    assert doc_anchored(unique_keyword_names()) == EXPECTED_DOC_ANCHORED


def test_vision_call_keyword_not_doc_anchored_divergence():
    names = unique_keyword_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_vision_doc_keyword_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\bkeywords?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_KEYWORD_WORD_COUNT
