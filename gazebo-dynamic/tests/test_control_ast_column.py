"""Static parity contract (#3673): scripts/control.py ast-column
col-offset/roots vs documented ast-column anchors.

Pins exact Python 3.12 ast.parse stats (col_offset/end_col_offset of
positioned nodes; unpositioned nodes have no col_offset): total,
positioned and unpositioned nodes, distinct col_offsets, sum of
col_offsets, max col_offset, median col_offset, distinct
end_col_offsets, max end_col_offset, col buckets, max-col node types,
first/last (type, col_offset, end_col_offset) triples in DFS pre-order,
a SHA-256 digest of the full ordered column stream, and documented
``ast-column`` anchors in Markdown under gazebo-dynamic/ (exact empty
set; no ``ast-column`` occurrence at all).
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
EXPECTED_DISTINCT_COLS = 69
EXPECTED_SUM_COLS = 43254
EXPECTED_MAX_COL = 74
EXPECTED_MEDIAN_COL = 20.0
EXPECTED_DISTINCT_END_COLS = 74
EXPECTED_MAX_END_COL = 79
EXPECTED_BUCKETS = (17, 78, 285, 344, 642, 472)
EXPECTED_MAX_TYPES = {'Name': 1}
EXPECTED_FIRST = ('Module', None, None)
EXPECTED_LAST = ('Load', None, None)
EXPECTED_STREAM_SHA256 = "f224d4a4f05bfefd10d6a49655625b1f5c07febfc95b46991f1e94bdc465f5b3"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 3014


def column_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        stream.append((type(node).__name__,
                       getattr(node, "col_offset", None),
                       getattr(node, "end_col_offset", None)))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return stream


def cols():
    return [c for _, c, _ in column_stream() if c is not None]


def end_cols():
    return [e for _, _, e in column_stream() if e is not None]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control ast-column", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-column", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_ast_column_totals_exact():
    stream = column_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert len(cols()) == EXPECTED_POSITIONED
    assert len(stream) - len(cols()) == EXPECTED_UNPOSITIONED
    assert EXPECTED_POSITIONED + EXPECTED_UNPOSITIONED == EXPECTED_TOTAL


def test_control_ast_column_distinct_and_sum_exact():
    assert len(set(cols())) == EXPECTED_DISTINCT_COLS
    assert sum(cols()) == EXPECTED_SUM_COLS


def test_control_ast_column_max_and_median_exact():
    assert max(cols()) == EXPECTED_MAX_COL
    assert float(statistics.median(cols())) == EXPECTED_MEDIAN_COL


def test_control_ast_column_end_cols_exact():
    assert len(set(end_cols())) == EXPECTED_DISTINCT_END_COLS
    assert max(end_cols()) == EXPECTED_MAX_END_COL
    assert len(end_cols()) == EXPECTED_POSITIONED


def test_control_ast_column_buckets_exact():
    c = cols()
    buckets = (c.count(0), sum(1 <= x <= 4 for x in c),
               sum(5 <= x <= 8 for x in c), sum(9 <= x <= 16 for x in c),
               sum(17 <= x <= 32 for x in c), sum(x > 32 for x in c))
    assert buckets == EXPECTED_BUCKETS


def test_control_ast_column_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_POSITIONED
    assert all(x >= 0 for x in cols())
    assert all(e >= c for _, c, e in column_stream()
               if c is not None and e is not None)


def test_control_ast_column_max_types_exact():
    stream = column_stream()
    assert dict(Counter(t for t, c, _ in stream
                        if c == EXPECTED_MAX_COL)) == EXPECTED_MAX_TYPES


def test_control_ast_column_first_last_and_digest_exact():
    stream = column_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_control_doc_ast_column_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(column_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
