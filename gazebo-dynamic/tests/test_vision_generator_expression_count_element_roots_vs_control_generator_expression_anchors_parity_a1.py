"""Static parity contract (#2922): scripts/vision.py generator-expression
count/element roots vs CONTROL.md vision generator-expression anchors.

Pins the exact AST GeneratorExp count, element roots, comprehension-count
roots, if-count roots, async-count roots and per-generator-expression roots
(position, element type, comprehension/if/async counts, sha256 of the AST
dump) in vision.py, and the documented ``vision generator-expression``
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
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_GENERATOR_EXPRESSION_COUNT = 5
EXPECTED_ELEMENT_ROOTS = {'BinOp': 3, 'Call': 1, 'Subscript': 1}
EXPECTED_COMPREHENSION_COUNT_ROOTS = {'1': 5}
EXPECTED_IF_COUNT_ROOTS = {'0': 5}
EXPECTED_ASYNC_COUNT_ROOTS = {'0': 5}
EXPECTED_GENERATOR_EXPRESSION_ROOTS = [(182, 24, 'Call', 1, 0, 0, '7964c9adf9c52f5c1a3d4743082818dffcc21c4dd238394d9726f92413e355b9'), (381, 16, 'Subscript', 1, 0, 0, '7ed9433f59cdb2310ea76c08d405ce276168ccf79bd4037b9e78026126a86fa4'), (382, 17, 'BinOp', 1, 0, 0, 'f137e00575554a7a435438e3a7e26bf6bf53a689f93b843a7df6667be44baabd'), (385, 16, 'BinOp', 1, 0, 0, 'e905c519edca249346e0057081c1cd1e0487d0e0cb95c37c765de29ca4c9aec9'), (386, 16, 'BinOp', 1, 0, 0, '0427706a4b5a0142262b18006893993c3cdc17ac5d2db65c8d905d483e6fcd2f')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 5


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
    return re.findall(r"vision generator-expression", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_generator_expression_occurrences():
    return len(re.findall(r"generator-expression", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_generator_expression_count_exact():
    assert len(generator_expression_roots()) == \
        EXPECTED_GENERATOR_EXPRESSION_COUNT


def test_vision_generator_expression_element_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[2] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ELEMENT_ROOTS


def test_vision_generator_expression_comprehension_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[3] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_COMPREHENSION_COUNT_ROOTS


def test_vision_generator_expression_if_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_IF_COUNT_ROOTS


def test_vision_generator_expression_async_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[5] for r in generator_expression_roots()).items())}
    assert roots == EXPECTED_ASYNC_COUNT_ROOTS


def test_vision_generator_expression_roots_exact():
    assert generator_expression_roots() == \
        EXPECTED_GENERATOR_EXPRESSION_ROOTS


def test_vision_doc_generator_expression_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_generator_expression_occurrences() == \
        EXPECTED_DOC_GENERATOR_EXPRESSION_OCCURRENCES


def test_vision_generator_expression_parity_gap_pinned():
    assert len(generator_expression_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
