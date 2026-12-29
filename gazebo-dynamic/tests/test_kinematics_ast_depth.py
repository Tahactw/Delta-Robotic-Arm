"""Static parity contract (#3494): scripts/kinematics.py ast-depth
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 719
EXPECTED_MAX_DEPTH = 12
EXPECTED_HISTOGRAM = {0: 1, 1: 6, 2: 19, 3: 63, 4: 94, 5: 144, 6: 145, 7: 101, 8: 70, 9: 48, 10: 18, 11: 9, 12: 1}
EXPECTED_DEEPEST_TYPES = {'Load': 1}
EXPECTED_FIRST_ROOT = (0, 'Module')
EXPECTED_LAST_ROOT = (7, 'Constant')
EXPECTED_ROOTS_SHA256 = "04b307e5bc059c53e11ccf6d7443e8dab3ad453c7f115d607d6706b81cf5c867"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 719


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
        out += re.findall(r"kinematics ast-depth", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-depth", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_depth_total_and_max_exact():
    roots = depth_roots()
    assert len(roots) == EXPECTED_TOTAL
    assert max(d for d, _ in roots) == EXPECTED_MAX_DEPTH


def test_kinematics_ast_depth_histogram_exact():
    roots = depth_roots()
    assert dict(Counter(d for d, _ in roots)) == EXPECTED_HISTOGRAM


def test_kinematics_ast_depth_histogram_sums_to_total():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL
    assert sorted(EXPECTED_HISTOGRAM) == list(range(EXPECTED_MAX_DEPTH + 1))


def test_kinematics_ast_depth_deepest_types_exact():
    roots = depth_roots()
    deepest = Counter(t for d, t in roots if d == EXPECTED_MAX_DEPTH)
    assert dict(deepest) == EXPECTED_DEEPEST_TYPES
    assert sum(deepest.values()) == EXPECTED_HISTOGRAM[EXPECTED_MAX_DEPTH]


def test_kinematics_ast_depth_first_and_last_roots_exact():
    roots = depth_roots()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_kinematics_ast_depth_roots_digest_exact():
    roots = depth_roots()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_kinematics_ast_depth_root_is_module_at_zero():
    roots = depth_roots()
    assert [t for d, t in roots if d == 0] == ["Module"]
    assert all(d >= 0 for d, _ in roots)


def test_kinematics_doc_ast_depth_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(depth_roots()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
