"""Static parity contract (#2920): scripts/control.py generator-expression
count/element roots vs CONTROL.md control generator-expression anchors.

Pins the exact AST GeneratorExp count, element roots, comprehension-count
roots, if-count roots, async-count roots and per-generator-expression roots
(position, element type, comprehension/if/async counts, sha256 of the AST
dump) in control.py, and the documented ``control generator-expression``
anchor occurrences in CONTROL.md (exact set as it stands), so the code/doc state
is pinned exactly. Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_GENERATOR_EXPRESSION_COUNT = 9
EXPECTED_ELEMENT_ROOTS = {'BinOp': 6, 'Call': 2, 'Name': 1}
EXPECTED_COMPREHENSION_COUNT_ROOTS = {'1': 9}
EXPECTED_IF_COUNT_ROOTS = {'0': 9}
EXPECTED_ASYNC_COUNT_ROOTS = {'0': 9}
EXPECTED_GENERATOR_EXPRESSION_ROOTS = [(89, 27, 'Name', 1, 0, 0, '434927ddbc365f4a023a894bd2786c3a24c564528caeebde4484b7f696a866da'), (161, 23, 'Call', 1, 0, 0, 'f8d1f8f45552dd6313dd13a87cfbdc8137428c3ed74de1c23fd02b5ebf1fe7d7'), (162, 23, 'Call', 1, 0, 0, 'e82f8768e77ab20f7b2082a2e3827d1e49a0f469a6fc25b8a249fd84a1e4202a'), (163, 21, 'BinOp', 1, 0, 0, '1d5b638058ec7fa90b320ab46624a13abcbc99d7aa0e20382f9096115e4687ae'), (164, 35, 'BinOp', 1, 0, 0, '3391777f1bd6d1a79d7edeced639fa7906a2dde94f320950445dd57e99deb13a'), (165, 26, 'BinOp', 1, 0, 0, 'a289c4b84ce9f966434aed5cee4deea2075660a1d002d56be447f516ae05bafb'), (172, 19, 'BinOp', 1, 0, 0, '68dd3a74287a80700e67895223238f98f3ba8a1332479eef0d8d2645458c1684'), (173, 19, 'BinOp', 1, 0, 0, 'f0cd3cb2a1d28c4aed2e3c056aff47117cc7af49692313d30e9e78aea854df70'), (174, 19, 'BinOp', 1, 0, 0, '6e3c948450e151a4da15f88a8d3577b5521647ecf059660c406ce0d682bcd459')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 9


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
    return re.findall(r"control generator-expression", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_generator_expression_occurrences():
    return len(re.findall(r"generator-expression", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_control_generator_expression_count_exact():
    assert len(generator_expression_roots()) == \
        EXPECTED_GENERATOR_EXPRESSION_COUNT


def test_control_generator_expression_element_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[2] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ELEMENT_ROOTS


def test_control_generator_expression_comprehension_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[3] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_COMPREHENSION_COUNT_ROOTS


def test_control_generator_expression_if_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_IF_COUNT_ROOTS


def test_control_generator_expression_async_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ASYNC_COUNT_ROOTS


def test_control_generator_expression_roots_exact():
    assert generator_expression_roots() == \
        EXPECTED_GENERATOR_EXPRESSION_ROOTS


def test_control_doc_generator_expression_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_generator_expression_occurrences() == \
        EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES


def test_control_generator_expression_parity_gap_pinned():
    assert len(generator_expression_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
