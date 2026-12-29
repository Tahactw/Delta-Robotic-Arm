"""Static parity contract (#3524): scripts/kinematics.py ast-leaf
count/roots vs documented ast-leaf anchors.

Pins exact Python 3.12 ast.parse stats (leaf = ast.AST node with no
ast.AST children via ast.iter_child_nodes): total nodes, leaf nodes,
internal nodes, distinct leaf types, exact leaf type counts,
first/last (is_leaf, type) roots in DFS pre-order, a SHA-256 digest of
the full ordered (is_leaf, type) root stream, and documented
``ast-leaf`` anchors in Markdown under gazebo-dynamic/ (exact empty
set; no ``ast-leaf`` occurrence at all).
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
EXPECTED_LEAF = 334
EXPECTED_INTERNAL = 385
EXPECTED_DISTINCT_LEAF_TYPES = 18
EXPECTED_LEAF_TYPE_COUNTS = {'alias': 1, 'Store': 44, 'Constant': 55, 'Load': 181, 'arg': 2, 'Or': 1, 'NotEq': 1, 'Not': 2, 'Mult': 9, 'Add': 8, 'Sub': 7, 'MatMult': 2, 'USub': 5, 'Gt': 1, 'Pow': 9, 'Div': 3, 'Lt': 2, 'Eq': 1}
EXPECTED_FIRST_ROOT = (False, 'Module')
EXPECTED_LAST_ROOT = (True, 'Constant')
EXPECTED_ROOTS_SHA256 = "3940a022094f69f0f3f72c93eb4545421a44c24041cd878760081405fde65138"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 334


def leaf_roots():
    tree = ast.parse(SCRIPT.read_text())
    order = []

    def walk(node):
        children = list(ast.iter_child_nodes(node))
        order.append((not children, type(node).__name__))
        for child in children:
            walk(child)

    walk(tree)
    return order


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics ast-leaf", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-leaf", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_leaf_totals_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert len(roots) == EXPECTED_TOTAL
    assert len(leaves) == EXPECTED_LEAF
    assert len(roots) - len(leaves) == EXPECTED_INTERNAL


def test_kinematics_ast_leaf_counts_sum_exact():
    assert EXPECTED_LEAF + EXPECTED_INTERNAL == EXPECTED_TOTAL
    assert sum(EXPECTED_LEAF_TYPE_COUNTS.values()) == EXPECTED_LEAF


def test_kinematics_ast_leaf_type_counts_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert dict(Counter(leaves)) == EXPECTED_LEAF_TYPE_COUNTS


def test_kinematics_ast_leaf_distinct_types_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert len(set(leaves)) == EXPECTED_DISTINCT_LEAF_TYPES
    assert len(EXPECTED_LEAF_TYPE_COUNTS) == EXPECTED_DISTINCT_LEAF_TYPES


def test_kinematics_ast_leaf_first_and_last_roots_exact():
    roots = leaf_roots()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_kinematics_ast_leaf_roots_digest_exact():
    roots = leaf_roots()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_kinematics_ast_leaf_root_is_internal_module():
    roots = leaf_roots()
    assert roots[0] == (False, "Module")
    assert sum(1 for _, t in roots if t == "Module") == 1


def test_kinematics_doc_ast_leaf_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    leaves = [t for is_leaf, t in leaf_roots() if is_leaf]
    assert len(leaves) - len(doc_anchors()) == EXPECTED_PARITY_GAP
