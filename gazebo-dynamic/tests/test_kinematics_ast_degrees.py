"""Static parity contract (#3764): scripts/kinematics.py ast-degree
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 719
EXPECTED_ROOT_DEGREE = 6
EXPECTED_DISTINCT_DEGREES = 8
EXPECTED_SUM_DEGREES = 1436
EXPECTED_MAX_DEGREE = 27
EXPECTED_MEDIAN_DEGREE = 2.0
EXPECTED_BUCKETS = (0, 334, 188, 189, 6, 2)
EXPECTED_MAX_TYPES = {'For': 1}
EXPECTED_FIRST = ('Module', 6)
EXPECTED_LAST = ('Constant', 1)
EXPECTED_STREAM_SHA256 = "7483ba4c176fcec06f1fd0c32cabcb679d339fcbae0e7a927f1a3208f6186131"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 719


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
        out += re.findall(r"kinematics ast-degree", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-degree", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_degree_total_and_root_exact():
    stream = degree_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert stream[0] == ("Module", EXPECTED_ROOT_DEGREE)


def test_kinematics_ast_degree_distinct_and_sum_exact():
    assert len(set(degrees())) == EXPECTED_DISTINCT_DEGREES
    assert sum(degrees()) == EXPECTED_SUM_DEGREES


def test_kinematics_ast_degree_max_and_median_exact():
    assert max(degrees()) == EXPECTED_MAX_DEGREE
    assert float(statistics.median(degrees())) == EXPECTED_MEDIAN_DEGREE


def test_kinematics_ast_degree_buckets_exact():
    h = degrees()
    buckets = (h.count(0), h.count(1), h.count(2),
               sum(3 <= x <= 5 for x in h), sum(6 <= x <= 9 for x in h),
               sum(x >= 10 for x in h))
    assert buckets == EXPECTED_BUCKETS


def test_kinematics_ast_degree_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_TOTAL
    assert all(x >= 0 for x in degrees())


def test_kinematics_ast_degree_max_types_exact():
    stream = degree_stream()
    assert dict(Counter(t for t, h in stream
                        if h == EXPECTED_MAX_DEGREE)) == EXPECTED_MAX_TYPES


def test_kinematics_ast_degree_first_last_and_digest_exact():
    stream = degree_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_kinematics_doc_ast_degree_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(degree_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
