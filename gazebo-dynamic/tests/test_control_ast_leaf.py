"""Static parity contract (#3523): scripts/control.py ast-leaf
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
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 3014
EXPECTED_LEAF = 1425
EXPECTED_INTERNAL = 1589
EXPECTED_DISTINCT_LEAF_TYPES = 26
EXPECTED_LEAF_TYPE_COUNTS = {'Constant': 213, 'alias': 3, 'Store': 200, 'arg': 68, 'Not': 3, 'Load': 735, 'Or': 3, 'LtE': 11, 'GtE': 6, 'USub': 10, 'Eq': 5, 'Return': 1, 'Gt': 6, 'Mult': 51, 'Add': 39, 'Div': 22, 'Sub': 17, 'Pow': 8, 'NotEq': 2, 'And': 2, 'Lt': 10, 'FloorDiv': 2, 'Mod': 1, 'Dict': 1, 'IsNot': 4, 'Is': 2}
EXPECTED_FIRST_ROOT = (False, 'Module')
EXPECTED_LAST_ROOT = (True, 'Load')
EXPECTED_ROOTS_SHA256 = "f2517a59f4bfe3810d0edad51ac0e1afbd75b88a19994660fdc89f1c8674628b"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1425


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
        out += re.findall(r"control ast-leaf", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-leaf", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_ast_leaf_totals_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert len(roots) == EXPECTED_TOTAL
    assert len(leaves) == EXPECTED_LEAF
    assert len(roots) - len(leaves) == EXPECTED_INTERNAL


def test_control_ast_leaf_counts_sum_exact():
    assert EXPECTED_LEAF + EXPECTED_INTERNAL == EXPECTED_TOTAL
    assert sum(EXPECTED_LEAF_TYPE_COUNTS.values()) == EXPECTED_LEAF


def test_control_ast_leaf_type_counts_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert dict(Counter(leaves)) == EXPECTED_LEAF_TYPE_COUNTS


def test_control_ast_leaf_distinct_types_exact():
    roots = leaf_roots()
    leaves = [t for is_leaf, t in roots if is_leaf]
    assert len(set(leaves)) == EXPECTED_DISTINCT_LEAF_TYPES
    assert len(EXPECTED_LEAF_TYPE_COUNTS) == EXPECTED_DISTINCT_LEAF_TYPES


def test_control_ast_leaf_first_and_last_roots_exact():
    roots = leaf_roots()
    assert roots[0] == EXPECTED_FIRST_ROOT
    assert roots[-1] == EXPECTED_LAST_ROOT


def test_control_ast_leaf_roots_digest_exact():
    roots = leaf_roots()
    assert hashlib.sha256(repr(roots).encode()).hexdigest() == EXPECTED_ROOTS_SHA256


def test_control_ast_leaf_root_is_internal_module():
    roots = leaf_roots()
    assert roots[0] == (False, "Module")
    assert sum(1 for _, t in roots if t == "Module") == 1


def test_control_doc_ast_leaf_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    leaves = [t for is_leaf, t in leaf_roots() if is_leaf]
    assert len(leaves) - len(doc_anchors()) == EXPECTED_PARITY_GAP
