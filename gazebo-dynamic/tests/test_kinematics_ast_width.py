"""Static parity contract (#3704): scripts/kinematics.py ast-width
col-span/roots vs documented ast-width anchors.

Pins exact Python 3.12 ast.parse stats (width = end_col_offset -
col_offset for single-line positioned nodes where end_lineno == lineno):
total, positioned and unpositioned nodes, single-line and multiline
positioned nodes, distinct widths, sum of widths, max width, median
width, width buckets, max-width node types, first/last (type, lineno,
end_lineno, col_offset, end_col_offset, width) tuples in DFS pre-order,
a SHA-256 digest of the full ordered width stream, and documented
``ast-width`` anchors in Markdown under gazebo-dynamic/ (exact empty
set; no ``ast-width`` occurrence at all).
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
EXPECTED_POSITIONED = 440
EXPECTED_UNPOSITIONED = 279
EXPECTED_SINGLE_LINE = 432
EXPECTED_MULTILINE = 8
EXPECTED_DISTINCT_WIDTHS = 51
EXPECTED_SUM_WIDTHS = 4386
EXPECTED_MAX_WIDTH = 73
EXPECTED_MEDIAN_WIDTH = 5.0
EXPECTED_BUCKETS = (0, 214, 62, 65, 60, 31)
EXPECTED_MAX_TYPES = {'Raise': 1}
EXPECTED_FIRST = ('Module', None, None, None, None, None)
EXPECTED_LAST = ('Constant', 52, 52, 50, 51, 1)
EXPECTED_STREAM_SHA256 = "9661f42b349f3248f2bd0a55153532e547d698eac00206707fdd2b1d177a6ff8"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 719


def width_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        lineno = getattr(node, "lineno", None)
        end_lineno = getattr(node, "end_lineno", None)
        col = getattr(node, "col_offset", None)
        end_col = getattr(node, "end_col_offset", None)
        width = (end_col - col) if (lineno is not None
                                    and end_lineno == lineno
                                    and col is not None
                                    and end_col is not None) else None
        stream.append((type(node).__name__, lineno, end_lineno,
                       col, end_col, width))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return stream


def widths():
    return [w for *_, w in width_stream() if w is not None]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics ast-width", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-width", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_width_totals_exact():
    stream = width_stream()
    positioned = [s for s in stream if s[1] is not None]
    assert len(stream) == EXPECTED_TOTAL
    assert len(positioned) == EXPECTED_POSITIONED
    assert len(stream) - len(positioned) == EXPECTED_UNPOSITIONED
    assert EXPECTED_POSITIONED + EXPECTED_UNPOSITIONED == EXPECTED_TOTAL


def test_kinematics_ast_width_single_multiline_exact():
    stream = width_stream()
    positioned = [s for s in stream if s[1] is not None]
    assert sum(s[2] == s[1] for s in positioned) == EXPECTED_SINGLE_LINE
    assert sum(s[2] != s[1] for s in positioned) == EXPECTED_MULTILINE
    assert EXPECTED_SINGLE_LINE + EXPECTED_MULTILINE == EXPECTED_POSITIONED
    assert len(widths()) == EXPECTED_SINGLE_LINE


def test_kinematics_ast_width_distinct_and_sum_exact():
    assert len(set(widths())) == EXPECTED_DISTINCT_WIDTHS
    assert sum(widths()) == EXPECTED_SUM_WIDTHS


def test_kinematics_ast_width_max_and_median_exact():
    assert max(widths()) == EXPECTED_MAX_WIDTH
    assert float(statistics.median(widths())) == EXPECTED_MEDIAN_WIDTH


def test_kinematics_ast_width_buckets_exact():
    w = widths()
    buckets = (w.count(0), sum(1 <= x <= 4 for x in w),
               sum(5 <= x <= 8 for x in w), sum(9 <= x <= 16 for x in w),
               sum(17 <= x <= 32 for x in w), sum(x > 32 for x in w))
    assert buckets == EXPECTED_BUCKETS


def test_kinematics_ast_width_buckets_consistent():
    assert sum(EXPECTED_BUCKETS) == EXPECTED_SINGLE_LINE
    assert all(x >= 0 for x in widths())


def test_kinematics_ast_width_max_types_exact():
    stream = width_stream()
    assert dict(Counter(s[0] for s in stream
                        if s[5] == EXPECTED_MAX_WIDTH)) == EXPECTED_MAX_TYPES


def test_kinematics_ast_width_first_last_and_digest_exact():
    stream = width_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_kinematics_doc_ast_width_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(width_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
