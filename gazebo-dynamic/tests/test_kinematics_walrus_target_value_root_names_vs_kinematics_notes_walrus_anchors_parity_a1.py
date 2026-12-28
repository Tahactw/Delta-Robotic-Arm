"""Static parity contract (#2140): scripts/kinematics.py walrus-expression target/value root names vs KINEMATICS_NOTES.md kinematics walrus anchors.

Pins the exact ordered (target name, value root name) pairs of
NamedExpr (walrus) nodes in kinematics.py, in NamedExpr source order --
the target pins its assigned name, and the value pins its root
name: a plain name pins itself, an attribute/subscript pins its
leftmost root name, and a call pins its function root name
(``<expr>`` for any other expression shape, e.g. a literal, unary,
binary, or conditional expression) -- the exact ordered unique
target names, the exact ordered unique value root names, exactly
which of those names appear as whole words in KINEMATICS_NOTES.md (the
doc-anchored subset) versus which do not (the pinned divergence),
and the exact count of "walrus" occurrences in KINEMATICS_NOTES.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_TARGET_VALUE_PAIRS = []
EXPECTED_UNIQUE_TARGET_NAMES = []
EXPECTED_UNIQUE_VALUE_ROOT_NAMES = []
EXPECTED_PAIR_COUNT = 0
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_WALRUS_WORD_COUNT = 0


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


def target_value_pairs():
    tree = ast.parse(SCRIPT.read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.NamedExpr):
            target = node.target.id if isinstance(node.target, ast.Name) else "<expr>"
            found.append(((node.lineno, node.col_offset), (target, root_name(node.value))))
    return [value for _pos, value in sorted(found)]


def unique(names):
    out = []
    for name in names:
        if name not in out:
            out.append(name)
    return out


def all_names():
    pairs = target_value_pairs()
    return unique([t for t, _v in pairs] + [v for _t, v in pairs])


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if name != "<expr>"
        and re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_walrus_target_value_pairs_exact():
    assert target_value_pairs() == EXPECTED_TARGET_VALUE_PAIRS


def test_kinematics_walrus_unique_target_names_exact():
    pairs = target_value_pairs()
    assert unique([t for t, _v in pairs]) == EXPECTED_UNIQUE_TARGET_NAMES


def test_kinematics_walrus_unique_value_root_names_exact():
    pairs = target_value_pairs()
    assert unique([v for _t, v in pairs]) == EXPECTED_UNIQUE_VALUE_ROOT_NAMES


def test_kinematics_walrus_pair_count_exact():
    assert len(target_value_pairs()) == EXPECTED_PAIR_COUNT


def test_kinematics_walrus_doc_anchored_subset():
    assert doc_anchored(all_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_walrus_not_doc_anchored_divergence():
    names = all_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_walrus_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"walrus", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_WALRUS_WORD_COUNT
