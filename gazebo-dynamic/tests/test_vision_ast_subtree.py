"""Static parity contract (#3615): scripts/vision.py ast-subtree
size/roots vs documented ast-subtree anchors.

Pins exact Python 3.12 ast.parse stats (subtree size of a node =
1 + sum of child subtree sizes via ast.iter_child_nodes): total nodes,
distinct subtree sizes, sum of subtree sizes, largest proper (non-root)
subtree, median subtree size, size buckets, largest-proper node types,
first/last (type, size) pairs in DFS post-order, a SHA-256 digest of the
full ordered subtree stream, and documented ``ast-subtree`` anchors in
Markdown under gazebo-dynamic/ (exact empty set; no ``ast-subtree``
occurrence at all). Stdlib only; target script is parsed as text, never
imported/executed.
"""
import ast
import hashlib
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 4470
EXPECTED_DISTINCT_SIZES = 98
EXPECTED_SUM_SIZES = 31417
EXPECTED_LARGEST_PROPER = 1054
EXPECTED_MEDIAN = 2.0
EXPECTED_BUCKETS = (2214, 1028, 23, 499, 65, 33)
EXPECTED_LARGEST_TYPES = {'ClassDef': 1}
EXPECTED_FIRST = ('Constant', 1)
EXPECTED_LAST = ('Module', 4470)
EXPECTED_STREAM_SHA256 = "afa413cd41919f3e235e5b5bc2f2362c70e23b1b41e73ff8bba7b3833fc32fba"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 4470


def subtree_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        size = 1 + sum(walk(child) for child in ast.iter_child_nodes(node))
        stream.append((type(node).__name__, size))
        return size

    walk(tree)
    return stream


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision ast-subtree", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-subtree", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_ast_subtree_totals_exact():
    stream = subtree_stream()
    sizes = [s for _, s in stream]
    assert len(stream) == EXPECTED_TOTAL
    assert len(set(sizes)) == EXPECTED_DISTINCT_SIZES
    assert sum(sizes) == EXPECTED_SUM_SIZES


def test_vision_ast_subtree_root_and_largest_proper_exact():
    stream = subtree_stream()
    assert stream[-1] == ("Module", EXPECTED_TOTAL)
    proper = stream[:-1]
    assert max(s for _, s in proper) == EXPECTED_LARGEST_PROPER
    assert EXPECTED_LARGEST_PROPER < EXPECTED_TOTAL


def test_vision_ast_subtree_median_exact():
    sizes = [s for _, s in subtree_stream()]
    assert float(statistics.median(sizes)) == EXPECTED_MEDIAN


def test_vision_ast_subtree_buckets_exact():
    sizes = [s for _, s in subtree_stream()]
    buckets = (sizes.count(1), sizes.count(2), sizes.count(3),
               sum(1 for s in sizes if s >= 10),
               sum(1 for s in sizes if s >= 50),
               sum(1 for s in sizes if s >= 100))
    assert buckets == EXPECTED_BUCKETS


def test_vision_ast_subtree_buckets_consistent():
    b = EXPECTED_BUCKETS
    assert b[3] >= b[4] >= b[5] >= 1
    assert b[0] + b[1] + b[2] <= EXPECTED_TOTAL
    assert EXPECTED_LARGEST_PROPER >= 100


def test_vision_ast_subtree_largest_types_exact():
    proper = subtree_stream()[:-1]
    largest = max(s for _, s in proper)
    assert dict(Counter(t for t, s in proper if s == largest)) == EXPECTED_LARGEST_TYPES


def test_vision_ast_subtree_first_last_and_digest_exact():
    stream = subtree_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_vision_doc_ast_subtree_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(subtree_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
