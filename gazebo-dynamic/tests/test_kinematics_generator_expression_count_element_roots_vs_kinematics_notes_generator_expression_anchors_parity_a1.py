"""Static parity contract (#2921): scripts/kinematics.py generator-expression
count/element roots vs KINEMATICS_NOTES.md kinematics generator-expression anchors.

Pins the exact AST GeneratorExp count, element roots, comprehension-count
roots, if-count roots, async-count roots and per-generator-expression roots
(position, element type, comprehension/if/async counts, sha256 of the AST
dump) in kinematics.py, and the documented ``kinematics generator-expression``
anchor occurrences in KINEMATICS_NOTES.md (exact set as it stands), so the code/doc state
is pinned exactly. Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"
DOC = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_GENERATOR_EXPRESSION_COUNT = 0
EXPECTED_ELEMENT_ROOTS = {}
EXPECTED_COMPREHENSION_COUNT_ROOTS = {}
EXPECTED_IF_COUNT_ROOTS = {}
EXPECTED_ASYNC_COUNT_ROOTS = {}
EXPECTED_GENERATOR_EXPRESSION_ROOTS = []
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 0


def generator_expression_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    for node in ast.walk(tree):
        if isinstance(node, ast.GeneratorExp):
            roots.append((node.lineno, node.col_offset,
                          type(node.elt).__name__, len(node.generators),
                          sum(len(g.ifs) for g in node.generators),
                          sum(g.is_async for g in node.generators),
                          hashlib.sha256(
                              ast.dump(node).encode()).hexdigest()))
    return sorted(roots)


def doc_anchors():
    return re.findall(r"kinematics generator-expression", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_generator_expression_occurrences():
    return len(re.findall(r"generator-expression", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_kinematics_generator_expression_count_exact():
    assert len(generator_expression_roots()) == \
        EXPECTED_GENERATOR_EXPRESSION_COUNT


def test_kinematics_generator_expression_element_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[2] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ELEMENT_ROOTS


def test_kinematics_generator_expression_comprehension_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[3] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_COMPREHENSION_COUNT_ROOTS


def test_kinematics_generator_expression_if_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_IF_COUNT_ROOTS


def test_kinematics_generator_expression_async_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ASYNC_COUNT_ROOTS


def test_kinematics_generator_expression_roots_exact():
    assert generator_expression_roots() == \
        EXPECTED_GENERATOR_EXPRESSION_ROOTS


def test_kinematics_doc_generator_expression_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_generator_expression_occurrences() == \
        EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES


def test_kinematics_generator_expression_parity_gap_pinned():
    assert len(generator_expression_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
