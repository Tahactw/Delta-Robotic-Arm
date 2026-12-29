"""Static parity contract (#3734): scripts/kinematics.py ast-height
subtree-height/roots vs documented ast-height anchors.

Pins exact Python 3.12 ast.parse stats (height = 0 for a node with no
child AST nodes, else 1 + max child height, children via
ast.iter_child_nodes, counting every visited node occurrence):
total nodes, root (Module) height, distinct heights, sum of heights,
max height, median height, height buckets, max-height node types,
first/last (type, height) tuples in post-order, a SHA-256 digest of
the full ordered height stream, and documented ``ast-height`` anchors
in Markdown under gazebo-dynamic/ (exact empty set; no ``ast-height``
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
EXPECTED_ROOT_HEIGHT = 12
EXPECTED_DISTINCT_HEIGHTS = 13
EXPECTED_SUM_HEIGHTS = 917
EXPECTED_MAX_HEIGHT = 12
EXPECTED_MEDIAN_HEIGHT = 1.0
EXPECTED_BUCKETS = (334, 258, 96, 27, 4)
EXPECTED_MAX_TYPES = {'Module': 1}
EXPECTED_FIRST = ('alias', 0)
EXPECTED_LAST = ('Module', 12)
EXPECTED_STREAM_SHA256 = "d02434906d4eb536f2b790ea92b7fb8ff7c609048995091247fbb2fd897de7ac"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 719


def height_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        children = list(ast.iter_child_nodes(node))
        child_heights = [walk(child) for child in children]
        height = 0 if not children else 1 + max(child_heights)
        stream.append((type(node).__name__, height))
        return height

    walk(tree)
    return stream


def heights():
    return [h for _, h in height_stream()]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics ast-height", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-height", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_height_total_and_root_exact():
    stream = height_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert stream[-1] == ("Module", EXPECTED_ROOT_HEIGHT)
    assert EXPECTED_ROOT_HEIGHT == EXPECTED_MAX_HEIGHT


def test_kinematics_ast_height_distinct_and_sum_exact():
    assert len(set(heights())) == EXPECTED_DISTINCT_HEIGHTS
    assert sum(heights()) == EXPECTED_SUM_HEIGHTS


def test_kinematics_ast_height_max_and_median_exact():
    assert max(heights()) == EXPECTED_MAX_HEIGHT
    assert float(statistics.median(heights())) == EXPECTED_MEDIAN_HEIGHT


def test_kinematics_ast_height_buckets_exact():
    h = heights()
    buckets = (h.count(0), sum(1 <= x <= 2 for x in h),
               sum(3 <= x <= 5 for x in h), sum(6 <= x <= 9 for x in h),
               sum(x >= 10 for x in h))
    assert buckets == EXPECTED_BUCKETS


def test_kinematics_ast_height_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_TOTAL
    assert all(x >= 0 for x in heights())


def test_kinematics_ast_height_max_types_exact():
    stream = height_stream()
    assert dict(Counter(t for t, h in stream
                        if h == EXPECTED_MAX_HEIGHT)) == EXPECTED_MAX_TYPES


def test_kinematics_ast_height_first_last_and_digest_exact():
    stream = height_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_kinematics_doc_ast_height_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(height_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
