"""Static parity contract (#4574): scripts/closure_report.py
identifier-lorenz curve/shares vs documented identifier-lorenz anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i; frequencies sorted ascending x_1 <= ... <= x_n; Lorenz
points L(k/n) = (sum of smallest k frequencies) / N; decile shares
share_d = (sum of smallest floor(d*n/10) frequencies) / N for d=1..9,
plus bottom-half, bottom-quartile, top-decile and top-quartile shares,
with the ticket edge cases): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
and median frequency, decile Lorenz shares, bottom/top shares, Lorenz
points at k in {0, floor(n/4), floor(n/2), floor(3*n/4), n}, top-10
identifiers ranked by frequency descending with identifier ascending
tie-break including frequency, full frequency-of-frequencies
distribution, first/last identifiers, a SHA-256 digest of the ordered
identifier stream, and documented ``identifier-lorenz`` anchors in repo
Markdown docs (exact empty set; no occurrence). Mean, shares and Lorenz
point coordinates are rounded to 12 decimals. Stdlib only; target
script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'DictReader', 'OSError', '__doc__', '__file__', '__name__', 'abspath', 'action', 'append', 'argparse', 'ceil', 'description', 'dirname', 'encoding', 'exc', 'exit', 'floor', 'format', 'get', 'group', 'hashlib', 'help', 'hexdigest', 'items', 'iter', 'join', 'md5', 'nargs', 'newline', 'parse_args', 're', 'read', 'search', 'strip', 'update']
EXPECTED_MEAN = 3.382352941176
EXPECTED_MEDIAN = 2.0
EXPECTED_DECILE_SHARES = [0.028985507246, 0.057971014493, 0.086956521739, 0.130434782609, 0.194202898551, 0.260869565217, 0.347826086957, 0.460869565217, 0.626086956522]
EXPECTED_BOTTOM_HALF_SHARE = 0.194202898551
EXPECTED_BOTTOM_QUARTILE_SHARE = 0.072463768116
EXPECTED_TOP_DECILE_SHARE = 0.373913043478
EXPECTED_TOP_QUARTILE_SHARE = 0.6
EXPECTED_LORENZ_POINTS = [(0.0, 0.0), (0.245098039216, 0.072463768116), (0.5, 0.194202898551), (0.745098039216, 0.4), (1.0, 1.0)]
EXPECTED_TOP10 = [(1, 'path', 26), (2, 'values', 18), (3, 'stats', 15), (4, 'str', 12), (5, 'float', 11), (6, 'print', 10), (7, 'ordered', 8), (8, 'os', 8), (9, 'digest', 7), (10, 'fail_mm', 7)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 35, 2: 23, 3: 15, 4: 7, 5: 6, 6: 3, 7: 5, 8: 2, 10: 1, 11: 1, 12: 1, 15: 1, 18: 1, 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "6f0aba7c9bdaed5893f805c4c0391a23101233eadb82e43a4edea870c0c37dc1"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

    def walk(node):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


def frequencies(ids):
    return Counter(ids)


def at_frequency(ids, frequency):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == frequency)


def ranked(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (-kv[1], kv[0]))


def sorted_frequencies(ids):
    return sorted(frequencies(ids).values())


def share_smallest(ids, k):
    if not ids:
        return 0.0
    return sum(sorted_frequencies(ids)[:k]) / len(ids)


def decile_shares(ids):
    n = len(frequencies(ids))
    if not ids or n == 0:
        return [0.0] * 9
    return [round(share_smallest(ids, (d * n) // 10), 12)
            for d in range(1, 10)]


def bottom_top_shares(ids):
    n = len(frequencies(ids))
    if not ids or n == 0:
        return 0.0, 0.0, 0.0, 0.0
    bottom_half = share_smallest(ids, n // 2)
    bottom_quartile = share_smallest(ids, n // 4)
    top_decile = 1 - share_smallest(ids, (9 * n) // 10)
    top_quartile = 1 - share_smallest(ids, (3 * n) // 4)
    return tuple(round(x, 12) for x in
                 (bottom_half, bottom_quartile,
                  top_decile, top_quartile))


def lorenz_points(ids):
    n = len(frequencies(ids))
    if not ids or n == 0:
        return [(0.0, 0.0)]
    ks = [0, n // 4, n // 2, (3 * n) // 4, n]
    return [(round(k / n, 12), round(share_smallest(ids, k), 12))
            for k in ks]


def top10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-lorenz", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-lorenz", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_lorenz_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_lorenz_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_lorenz_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_lorenz_mean_exact():
    ids = identifier_stream()
    assert round(len(ids) / len(set(ids)), 12) == EXPECTED_MEAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_lorenz_median_exact():
    freq = frequencies(identifier_stream())
    assert statistics.median(freq.values()) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_lorenz_decile_shares_exact():
    shares = decile_shares(identifier_stream())
    assert shares == EXPECTED_DECILE_SHARES
    assert len(shares) == 9
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_closure_report_identifier_lorenz_bottom_top_shares_exact():
    bottom_half, bottom_quartile, top_decile, top_quartile = \
        bottom_top_shares(identifier_stream())
    assert bottom_half == EXPECTED_BOTTOM_HALF_SHARE
    assert bottom_quartile == EXPECTED_BOTTOM_QUARTILE_SHARE
    assert top_decile == EXPECTED_TOP_DECILE_SHARE
    assert top_quartile == EXPECTED_TOP_QUARTILE_SHARE
    assert bottom_quartile <= bottom_half <= 1.0
    assert top_decile <= top_quartile <= 1.0


def test_closure_report_identifier_lorenz_points_exact():
    points = lorenz_points(identifier_stream())
    assert points == EXPECTED_LORENZ_POINTS
    assert points[0] == (0.0, 0.0)
    assert points[-1] == (1.0, 1.0)
    assert [y for _, y in points] == sorted(y for _, y in points)


def test_closure_report_identifier_lorenz_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_lorenz_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_lorenz_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert sorted_frequencies(ids) == [1, 1, 2, 3]
    r = lambda x: round(x, 12)
    assert decile_shares(ids) == [0.0, 0.0, r(1 / 7), r(1 / 7),
                                  r(2 / 7), r(2 / 7), r(2 / 7),
                                  r(4 / 7), r(4 / 7)]
    assert bottom_top_shares(ids) == (r(2 / 7), r(1 / 7),
                                      r(3 / 7), r(3 / 7))
    assert lorenz_points(ids) == [(0.0, 0.0), (0.25, r(1 / 7)),
                                  (0.5, r(2 / 7)), (0.75, r(4 / 7)),
                                  (1.0, 1.0)]
    assert decile_shares([]) == [0.0] * 9
    assert bottom_top_shares([]) == (0.0, 0.0, 0.0, 0.0)
    assert lorenz_points([]) == [(0.0, 0.0)]


def test_closure_report_identifier_lorenz_first_last_digest_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
