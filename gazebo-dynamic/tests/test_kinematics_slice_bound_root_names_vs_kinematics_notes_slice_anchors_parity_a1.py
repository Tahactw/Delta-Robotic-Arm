"""Static parity contract (#2080): scripts/kinematics.py slice bound root names vs KINEMATICS_NOTES.md kinematics slice anchors.

Pins the exact ordered root names of the present lower/upper/step
bound expressions of Slice nodes (in that written order per node,
omitted bounds contribute nothing) in kinematics.py, in Slice source
order -- a plain name pins itself, an attribute/subscript pins its
leftmost root name, and a call pins its function root name
(``<expr>`` for any other expression shape, e.g. a literal, unary,
binary, or conditional expression) -- the exact ordered unique
names, exactly which of those names appear as whole words in
KINEMATICS_NOTES.md (the doc-anchored subset) versus which do not (the pinned
divergence), and the exact count of "slice" occurrences in KINEMATICS_NOTES.md.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_ROOT_NAMES = []
EXPECTED_UNIQUE_ROOT_NAMES = []
EXPECTED_ROOT_NAME_COUNT = 0
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_SLICE_WORD_COUNT = 0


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
        if isinstance(node, ast.Slice):
            bounds = [node.lower, node.upper, node.step]
            for index, value in enumerate(bounds):
                if value is not None:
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


def test_kinematics_slice_bound_root_names_exact():
    assert root_names() == EXPECTED_ROOT_NAMES


def test_kinematics_slice_bound_unique_root_names_exact():
    assert unique_root_names() == EXPECTED_UNIQUE_ROOT_NAMES


def test_kinematics_slice_bound_root_name_count_exact():
    assert len(root_names()) == EXPECTED_ROOT_NAME_COUNT


def test_kinematics_slice_bound_doc_anchored_subset():
    assert doc_anchored(unique_root_names()) == EXPECTED_DOC_ANCHORED


def test_kinematics_slice_bound_not_doc_anchored_divergence():
    names = unique_root_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_slice_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"slice", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_SLICE_WORD_COUNT
