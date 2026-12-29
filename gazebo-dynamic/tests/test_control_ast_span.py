"""Static parity contract (#3643): scripts/control.py ast-span
line-span/roots vs documented ast-span anchors.

Pins exact Python 3.12 ast.parse stats (span of a positioned node =
end_lineno - lineno + 1; unpositioned nodes have no lineno/end_lineno):
total, positioned and unpositioned nodes, distinct spans, sum of spans,
max span, median span, span buckets, max-span node types, first/last
(type, span) pairs in DFS pre-order, a SHA-256 digest of the full ordered
span stream, and documented ``ast-span`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``ast-span`` occurrence at all).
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
EXPECTED_POSITIONED = 1838
EXPECTED_UNPOSITIONED = 1176
EXPECTED_DISTINCT_SPANS = 28
EXPECTED_SUM_SPANS = 2889
EXPECTED_MAX_SPAN = 102
EXPECTED_MEDIAN = 1.0
EXPECTED_BUCKETS = (1696, 86, 42, 13, 1)
EXPECTED_MAX_TYPES = {'ClassDef': 1}
EXPECTED_FIRST = ('Module', None)
EXPECTED_LAST = ('Load', None)
EXPECTED_STREAM_SHA256 = "b54c12c49382ef62727e170664c05f2fa47d8deede497d78f044dd7c4be67810"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3014


def span_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        span = (node.end_lineno - node.lineno + 1
                if getattr(node, "lineno", None) is not None
                and getattr(node, "end_lineno", None) is not None else None)
        stream.append((type(node).__name__, span))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return stream


def spans():
    return [s for _, s in span_stream() if s is not None]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control ast-span", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-span", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_ast_span_totals_exact():
    stream = span_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert len(spans()) == EXPECTED_POSITIONED
    assert len(stream) - len(spans()) == EXPECTED_UNPOSITIONED
    assert EXPECTED_POSITIONED + EXPECTED_UNPOSITIONED == EXPECTED_TOTAL


def test_control_ast_span_distinct_and_sum_exact():
    assert len(set(spans())) == EXPECTED_DISTINCT_SPANS
    assert sum(spans()) == EXPECTED_SUM_SPANS


def test_control_ast_span_max_and_median_exact():
    assert max(spans()) == EXPECTED_MAX_SPAN
    assert float(statistics.median(spans())) == EXPECTED_MEDIAN


def test_control_ast_span_buckets_exact():
    s = spans()
    buckets = (s.count(1), sum(2 <= x <= 5 for x in s),
               sum(6 <= x <= 20 for x in s), sum(21 <= x <= 100 for x in s),
               sum(x > 100 for x in s))
    assert buckets == EXPECTED_BUCKETS


def test_control_ast_span_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_POSITIONED
    assert EXPECTED_BUCKETS[0] > EXPECTED_POSITIONED // 2
    assert all(x >= 1 for x in spans())


def test_control_ast_span_max_types_exact():
    stream = span_stream()
    assert dict(Counter(t for t, s in stream
                        if s == EXPECTED_MAX_SPAN)) == EXPECTED_MAX_TYPES


def test_control_ast_span_first_last_and_digest_exact():
    stream = span_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_control_doc_ast_span_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(span_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
