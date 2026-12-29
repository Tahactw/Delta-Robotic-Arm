"""Static parity contract (#3493): scripts/control.py ast-depth
count/roots vs documented ast-depth anchors.

Pins exact Python 3.12 ast.parse stats (Module root depth 0, every
ast.AST node counted once, DFS pre-order): total nodes, max depth, the
exact depth histogram, deepest-node type counts, first/last
(depth, type) roots, a SHA-256 digest of the full ordered
(depth, type) root stream, and documented ``ast-depth`` anchors in
Markdown under gazebo-dynamic/ (exact empty set; no ``ast-depth``
occurrence at all).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 3014
EXPECTED_MAX_DEPTH = 15
EXPECTED_HISTOGRAM = {0: 1, 1: 15, 2: 61, 3: 219, 4: 405, 5: 594, 6: 653, 7: 470, 8: 299, 9: 166, 10: 77, 11: 26, 12: 8, 13: 10, 14: 9, 15: 1}
EXPECTED_DEEPEST_TYPES = {'Load': 1}
EXPECTED_FIRST_ROOT = (0, 'Module')
EXPECTED_LAST_ROOT = (6, 'Load')
EXPECTED_ROOTS_SHA256 = "99eba572176ee6a0b3191f96ba8092a84969389bdfb36fbed5da7da9800c5724"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3014


def depth_roots():
    tree = ast.parse(SCRIPT.read_text())
    order = []

    def walk(node, depth):
        order.append((depth, type(node).__name__))
        for child in ast.iter_child_nodes(node):
            walk(child, depth + 1)

    walk(tree, 0)
    return order


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control ast-depth", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-depth", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_ast_depth_total_and_max_exact():
    roots = depth_roots()
    assert len(roots) == EXPECTED_TOTAL
    assert max(d for d, _ in roots) == EXPECTED_MAX_DEPTH


def test_control_ast_depth_histogram_exact():
    roots = depth_roots()
    assert dict(Counter(d for d, _ in roots)) == EXPECTED_HISTOGRAM


def test_control_ast_depth_histogram_sums_to_total():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL
    assert sorted(EXPECTED_HISTOGRAM) == list(range(EXPECTED_MAX_DEPTH + 1))


def test_control_ast_depth_deepest_types_exact():
    roots = depth_roots()
    deepest = Counter(t for d, t in roots if d == EXPECTED_MAX_DEPTH)
    assert dict(deepest) == EXPECTED_DEEPEST_TYPES
    assert sum(deepest.values()) == EXPECTED_HISTOGRAM[EXPECTED_MAX_DEPTH]


def test_control_ast_depth_first_and_last_roots_exact():
    roots = depth_roots()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_control_ast_depth_roots_digest_exact():
    roots = depth_roots()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_control_ast_depth_root_is_module_at_zero():
    roots = depth_roots()
    assert [t for d, t in roots if d == 0] == ["Module"]
    assert all(d >= 0 for d, _ in roots)


def test_control_doc_ast_depth_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(depth_roots()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
