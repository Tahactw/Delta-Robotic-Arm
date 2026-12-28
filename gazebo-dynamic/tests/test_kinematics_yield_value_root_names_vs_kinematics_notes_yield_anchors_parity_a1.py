"""Static parity contract (#2170): scripts/kinematics.py yield-expression value root names vs KINEMATICS_NOTES.md kinematics yield anchors.

Pins the exact ordered (kind, value root name) pairs of
Yield/YieldFrom nodes in kinematics.py, in source order -- kind is
``yield`` or ``yield_from``, and the value pins its root name: a
plain name pins itself, an attribute/subscript pins its leftmost
root name, a call pins its function root name, a bare yield pins
``<none>``, and any other expression shape pins ``<expr>`` -- the
exact ordered unique value root names, exactly which of those
names appear as whole words in KINEMATICS_NOTES.md (the doc-anchored subset)
versus which do not (the pinned divergence), and the exact count
of "yield" occurrences in KINEMATICS_NOTES.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_KIND_VALUE_PAIRS = []
EXPECTED_UNIQUE_VALUE_ROOT_NAMES = []
EXPECTED_PAIR_COUNT = 0
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_YIELD_WORD_COUNT = 0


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


def kind_value_pairs():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Yield, ast.YieldFrom)):
            kind = "yield_from" if isinstance(node, ast.YieldFrom) else "yield"
            found.append(((node.lineno, node.col_offset), (kind, root_name(node.value))))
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


def test_kinematics_yield_kind_value_pairs_exact():
    assert kind_value_pairs() == EXPECTED_KIND_VALUE_PAIRS


def test_kinematics_yield_unique_value_root_names_exact():
    pairs = kind_value_pairs()
    assert unique([v for _k, v in pairs]) == EXPECTED_UNIQUE_VALUE_ROOT_NAMES


def test_kinematics_yield_pair_count_exact():
    assert len(kind_value_pairs()) == EXPECTED_PAIR_COUNT


def test_kinematics_yield_doc_anchored_subset():
    names = unique([v for _k, v in kind_value_pairs()])
    assert doc_anchored(names) == EXPECTED_DOC_ANCHORED


def test_kinematics_yield_not_doc_anchored_divergence():
    names = unique([v for _k, v in kind_value_pairs()])
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_yield_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"yield", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_YIELD_WORD_COUNT
