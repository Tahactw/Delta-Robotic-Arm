"""Static parity contract (#3763): scripts/control.py ast-degree
node-degree/roots vs documented ast-degree anchors.

Pins exact Python 3.12 ast.parse stats (degree = number of child AST nodes via
ast.iter_child_nodes plus 1 for the parent edge, root Module has no
parent edge, counting every visited node occurrence):
total nodes, root (Module) degree, distinct degrees, sum of degrees,
max degree, median degree, degree buckets, max-degree node types,
first/last (type, degree) tuples in pre-order, a SHA-256 digest of
the full ordered degree stream, and documented ``ast-degree`` anchors
in Markdown under gazebo-dynamic/ (exact empty set; no ``ast-degree``
occurrence at all).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 3014
EXPECTED_ROOT_DEGREE = 15
EXPECTED_DISTINCT_DEGREES = 15
EXPECTED_SUM_DEGREES = 6026
EXPECTED_MAX_DEGREE = 21
EXPECTED_MEDIAN_DEGREE = 2.0
EXPECTED_BUCKETS = (0, 1425, 770, 773, 36, 10)
EXPECTED_MAX_TYPES = {'FunctionDef': 1}
EXPECTED_FIRST = ('Module', 15)
EXPECTED_LAST = ('Load', 1)
EXPECTED_STREAM_SHA256 = "03118141321a7c5e08c11655a5fffd380408212e5a4031da471dbc5922c5176d"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3014


def degree_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node, is_root=False):
        children = list(ast.iter_child_nodes(node))
        degree = len(children) + (0 if is_root else 1)
        stream.append((type(node).__name__, degree))
        for child in children:
            walk(child)
        return degree

    walk(tree, True)
    return stream


def degrees():
    return [d for _, d in degree_stream()]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control ast-degree", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-degree", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_ast_degree_total_and_root_exact():
    stream = degree_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert stream[0] == ("Module", EXPECTED_ROOT_DEGREE)


def test_control_ast_degree_distinct_and_sum_exact():
    assert len(set(degrees())) == EXPECTED_DISTINCT_DEGREES
    assert sum(degrees()) == EXPECTED_SUM_DEGREES


def test_control_ast_degree_max_and_median_exact():
    assert max(degrees()) == EXPECTED_MAX_DEGREE
    assert float(statistics.median(degrees())) == EXPECTED_MEDIAN_DEGREE


def test_control_ast_degree_buckets_exact():
    h = degrees()
    buckets = (h.count(0), h.count(1), h.count(2),
               sum(3 <= x <= 5 for x in h), sum(6 <= x <= 9 for x in h),
               sum(x >= 10 for x in h))
    assert buckets == EXPECTED_BUCKETS


def test_control_ast_degree_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_TOTAL
    assert all(x >= 0 for x in degrees())


def test_control_ast_degree_max_types_exact():
    stream = degree_stream()
    assert dict(Counter(t for t, h in stream
                        if h == EXPECTED_MAX_DEGREE)) == EXPECTED_MAX_TYPES


def test_control_ast_degree_first_last_and_digest_exact():
    stream = degree_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_control_doc_ast_degree_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(degree_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
