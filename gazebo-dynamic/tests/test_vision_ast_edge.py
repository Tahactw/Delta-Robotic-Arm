"""Static parity contract (#3555): scripts/vision.py ast-edge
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 4470
EXPECTED_EDGES = 4469
EXPECTED_DISTINCT_PAIRS = 216
EXPECTED_DISTINCT_PARENTS = 32
EXPECTED_DISTINCT_CHILDREN = 59
EXPECTED_TOP10 = [('Name', 'Load', 779), ('Name', 'Store', 207), ('Call', 'Name', 200), ('Attribute', 'Name', 163), ('Attribute', 'Load', 155), ('Subscript', 'Name', 124), ('Assign', 'Name', 115), ('Subscript', 'Load', 112), ('Tuple', 'Name', 111), ('Subscript', 'Constant', 110)]
EXPECTED_FIRST_EDGE = ('Module', 'Expr')
EXPECTED_LAST_EDGE = ('Name', 'Load')
EXPECTED_EDGES_SHA256 = "59b6d3ccea1a7698eb398f5a840693e6573d2845adc831c93be949dc62b9b350"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 4469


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
        out += re.findall(r"vision ast-edge", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-edge", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_ast_edge_totals_exact():
    nodes, edges = edge_stream()
    assert len(nodes) == EXPECTED_TOTAL
    assert len(edges) == EXPECTED_EDGES
    assert len(edges) == len(nodes) - 1


def test_vision_ast_edge_distinct_counts_exact():
    _, edges = edge_stream()
    assert len(set(edges)) == EXPECTED_DISTINCT_PAIRS
    assert len({p for p, _ in edges}) == EXPECTED_DISTINCT_PARENTS
    assert len({c for _, c in edges}) == EXPECTED_DISTINCT_CHILDREN


def test_vision_ast_edge_top10_exact():
    _, edges = edge_stream()
    top10 = {(p, c): n for (p, c), n in Counter(edges).most_common(10)}
    assert top10 == {(p, c): n for p, c, n in EXPECTED_TOP10}


def test_vision_ast_edge_top10_counts_sum_below_total():
    assert sum(n for _, _, n in EXPECTED_TOP10) < EXPECTED_EDGES
    counts = [n for _, _, n in EXPECTED_TOP10]
    assert counts == sorted(counts, reverse=True)


def test_vision_ast_edge_first_and_last_exact():
    _, edges = edge_stream()
    assert edges[0] == EXPECTED_FIRST_EDGE
    assert edges[-1] == EXPECTED_LAST_EDGE


def test_vision_ast_edge_stream_digest_exact():
    _, edges = edge_stream()
    assert hashlib.sha256(repr(edges).encode()).hexdigest() == EXPECTED_EDGES_SHA256


def test_vision_ast_edge_root_is_module_parent():
    nodes, edges = edge_stream()
    assert nodes[0] == "Module"
    assert sum(1 for t in nodes if t == "Module") == 1
    assert all(child != "Module" for _, child in edges)


def test_vision_doc_ast_edge_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    _, edges = edge_stream()
    assert len(edges) - len(doc_anchors()) == EXPECTED_PARITY_GAP
