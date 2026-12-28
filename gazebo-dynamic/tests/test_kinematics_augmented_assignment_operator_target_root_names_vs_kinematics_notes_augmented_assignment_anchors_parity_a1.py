"""Static parity contract (#2290): scripts/kinematics.py augmented-assignment operator/target root names vs KINEMATICS_NOTES.md kinematics augmented-assignment anchors.

Pins the exact ordered (operator type name, target root name)
pairs from AugAssign AST nodes in kinematics.py, in source order,
the exact ordered unique pairs, operator type names, target
root names, exactly which target roots appear as whole words
in KINEMATICS_NOTES.md (the doc-anchored subset) versus which do not (the
pinned divergence), and the exact count of "augment"
occurrences in KINEMATICS_NOTES.md. Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_PAIRS = []
EXPECTED_UNIQUE_PAIRS = []
EXPECTED_COUNT = 0
EXPECTED_OPERATORS = []
EXPECTED_UNIQUE_OPERATORS = []
EXPECTED_TARGET_ROOTS = []
EXPECTED_UNIQUE_TARGET_ROOTS = []
EXPECTED_DOC_ANCHORED = []
EXPECTED_NOT_DOC_ANCHORED = []
EXPECTED_DOC_AUGMENT_WORD_COUNT = 0


def target_root(node):
    while isinstance(node, (ast.Attribute, ast.Subscript)):
        node = node.value
    return node.id if isinstance(node, ast.Name) else type(node).__name__


def augassign_pairs():
    tree = ast.parse(SCRIPT.read_text())
    nodes = sorted(
        [n for n in ast.walk(tree) if isinstance(n, ast.AugAssign)],
        key=lambda n: (n.lineno, n.col_offset),
    )
    return [(type(n.op).__name__, target_root(n.target)) for n in nodes]


def unique(values):
    out = []
    for value in values:
        if value not in out:
            out.append(value)
    return out


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_kinematics_augmented_assignment_pairs_exact():
    assert augassign_pairs() == EXPECTED_PAIRS


def test_kinematics_augmented_assignment_unique_pairs_exact():
    assert unique(augassign_pairs()) == EXPECTED_UNIQUE_PAIRS


def test_kinematics_augmented_assignment_count_exact():
    assert len(augassign_pairs()) == EXPECTED_COUNT


def test_kinematics_augmented_assignment_operators_exact():
    assert [op for op, _root in augassign_pairs()] == EXPECTED_OPERATORS


def test_kinematics_augmented_assignment_unique_operators_exact():
    ops = [op for op, _root in augassign_pairs()]
    assert unique(ops) == EXPECTED_UNIQUE_OPERATORS


def test_kinematics_augmented_assignment_target_roots_exact():
    assert [r for _op, r in augassign_pairs()] == EXPECTED_TARGET_ROOTS


def test_kinematics_augmented_assignment_unique_target_roots_exact():
    roots = [r for _op, r in augassign_pairs()]
    assert unique(roots) == EXPECTED_UNIQUE_TARGET_ROOTS


def test_kinematics_augmented_assignment_doc_anchored_subset():
    roots = unique([r for _op, r in augassign_pairs()])
    assert doc_anchored(roots) == EXPECTED_DOC_ANCHORED


def test_kinematics_augmented_assignment_not_doc_anchored_divergence():
    roots = unique([r for _op, r in augassign_pairs()])
    anchored = doc_anchored(roots)
    missing = [name for name in roots if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_kinematics_doc_augment_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"augment", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_AUGMENT_WORD_COUNT
