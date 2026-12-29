"""Static parity contract (#3554): scripts/kinematics.py ast-edge
count/roots vs documented ast-edge anchors.

Pins exact Python 3.12 ast.parse stats (edge = parent->child via
ast.iter_child_nodes): total nodes, edge count, distinct edge pairs,
distinct parent types, distinct child types, exact top-10 edge pairs,
first/last edges in DFS pre-order, a SHA-256 digest of the full ordered
edge stream, and documented ``ast-edge`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``ast-edge`` occurrence at all).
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
EXPECTED_EDGES = 718
EXPECTED_DISTINCT_PAIRS = 102
EXPECTED_DISTINCT_PARENTS = 24
EXPECTED_DISTINCT_CHILDREN = 41
EXPECTED_TOP10 = [('Name', 'Load', 127), ('Name', 'Store', 39), ('BinOp', 'Name', 38), ('Call', 'Name', 37), ('Attribute', 'Load', 31), ('Call', 'Attribute', 29), ('Attribute', 'Name', 29), ('Assign', 'Name', 26), ('For', 'Assign', 22), ('BinOp', 'BinOp', 22)]
EXPECTED_FIRST_EDGE = ('Module', 'Import')
EXPECTED_LAST_EDGE = ('Call', 'Constant')
EXPECTED_EDGES_SHA256 = "7518cb5e1b1dc5b76ddd6a0300e715726fe992a6650f322bdc1f8b2375153ee9"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 718


def edge_stream():
    tree = ast.parse(SCRIPT.read_text())
    nodes = []
    edges = []

    def walk(node):
        nodes.append(type(node).__name__)
        for child in ast.iter_child_nodes(node):
            edges.append((type(node).__name__, type(child).__name__))
            walk(child)

    walk(tree)
    return nodes, edges


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics ast-edge", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-edge", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_edge_totals_exact():
    nodes, edges = edge_stream()
    assert len(nodes) == EXPECTED_TOTAL
    assert len(edges) == EXPECTED_EDGES
    assert len(edges) == len(nodes) - 1


def test_kinematics_ast_edge_distinct_counts_exact():
    _, edges = edge_stream()
    assert len(set(edges)) == EXPECTED_DISTINCT_PAIRS
    assert len({p for p, _ in edges}) == EXPECTED_DISTINCT_PARENTS
    assert len({c for _, c in edges}) == EXPECTED_DISTINCT_CHILDREN


def test_kinematics_ast_edge_top10_exact():
    _, edges = edge_stream()
    top10 = {(p, c): n for (p, c), n in Counter(edges).most_common(10)}
    assert top10 == {(p, c): n for p, c, n in EXPECTED_TOP10}


def test_kinematics_ast_edge_top10_counts_sum_below_total():
    assert sum(n for _, _, n in EXPECTED_TOP10) < EXPECTED_EDGES
    counts = [n for _, _, n in EXPECTED_TOP10]
    assert counts == sorted(counts, reverse=True)


def test_kinematics_ast_edge_first_and_last_exact():
    _, edges = edge_stream()
    assert edges[0] == EXPECTED_FIRST_EDGE
    assert edges[-1] == EXPECTED_LAST_EDGE


def test_kinematics_ast_edge_stream_digest_exact():
    _, edges = edge_stream()
    assert hashlib.sha256(repr(edges).encode()).hexdigest() == EXPECTED_EDGES_SHA256


def test_kinematics_ast_edge_root_is_module_parent():
    nodes, edges = edge_stream()
    assert nodes[0] == "Module"
    assert sum(1 for t in nodes if t == "Module") == 1
    assert all(child != "Module" for _, child in edges)


def test_kinematics_doc_ast_edge_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    _, edges = edge_stream()
    assert len(edges) - len(doc_anchors()) == EXPECTED_PARITY_GAP
