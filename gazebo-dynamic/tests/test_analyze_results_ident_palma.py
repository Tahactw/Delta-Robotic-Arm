"""Static parity contract (#4663): scripts/analyze_results.py
identifier-palma ratio vs documented identifier-palma anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, share p_i = f_i/N; Palma ratio:
k_top = max(1, floor(0.10*n)), k_bottom = max(1, floor(0.40*n)),
S_top = (sum of largest k_top frequencies)/N,
S_bottom = (sum of smallest k_bottom frequencies)/N, Palma P =
S_top/S_bottom; Hoover index H = 0.5 * sum_i |p_i - 1/n| =
(1/(2*N)) * sum_i |f_i - mu|, redistributable count H*N; edge cases:
if N==0 or n==0, mu = 0.0 and k_top = k_bottom = 0 and
S_top/S_bottom/P/H/H*N = 0.0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
and median frequency, k_top, k_bottom, S_top, S_bottom, Palma P,
Hoover H, H*N, top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n), top-10 identifiers ranked by
frequency descending with identifier ascending tie-break including
frequency, bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-palma`` anchors in repo Markdown docs (exact empty set;
no occurrence). Mean, S_top, S_bottom, P, H, H*N and top shares are
rounded to 12 decimals. Stdlib only; target script is parsed as text,
never imported/executed.
"""
import ast
import hashlib
import math
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['Iterable', 'JSONDecodeError', 'SystemExit', 'ValueError', '__file__', 'absolute', 'all', 'asdict', 'colno', 'dataclass', 'description', 'dumps', 'encoding', 'expanduser', 'extend', 'file', 'glob_module', 'hashlib', 'hexdigest', 'indent', 'isfinite', 'lineno', 'ljust', 'loads', 'lower', 'math', 'max', 'msg', 'nargs', 'parse_args', 'property', 'range', 'read_bytes', 'read_text', 'rstrip', 'search', 'setattr', 'setdefault', 'sha256', 'stderr', 'strict_warnings', 'sys', 'values']
EXPECTED_MEAN = 6.302702702703
EXPECTED_MEDIAN = 3
EXPECTED_K_TOP = 18
EXPECTED_K_BOTTOM = 74
EXPECTED_S_TOP = 0.455403087479
EXPECTED_S_BOTTOM = 0.090051457976
EXPECTED_PALMA = 5.057142857143
EXPECTED_HOOVER = 0.451101015252
EXPECTED_HOOVER_N = 525.983783783784
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104), (2, 'error', 44), (3, 'name', 36), (4, 'r', 32), (5, 'cubes', 30), (6, 'path', 30), (7, 'value', 30), (8, 'data', 26), (9, 'color', 23), (10, 'get', 23)]
EXPECTED_BOTTOM10 = [(1, 'Iterable', 1), (2, 'JSONDecodeError', 1), (3, 'SystemExit', 1), (4, 'ValueError', 1), (5, '__file__', 1), (6, 'absolute', 1), (7, 'all', 1), (8, 'asdict', 1), (9, 'colno', 1), (10, 'dataclass', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 43, 2: 37, 3: 25, 4: 17, 5: 11, 6: 9, 7: 5, 8: 3, 9: 2, 10: 2, 11: 3, 12: 3, 13: 2, 14: 2, 15: 2, 16: 1, 17: 2, 18: 2, 19: 1, 21: 2, 22: 1, 23: 2, 26: 1, 30: 3, 32: 1, 36: 1, 44: 1, 104: 1}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259"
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


def ranked_bottom(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (kv[1], kv[0]))


def mean_freq(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return len(ids) / len(freq)


def k_top(ids):
    n = len(frequencies(ids))
    if not ids or not n:
        return 0
    return max(1, math.floor(0.10 * n))


def k_bottom(ids):
    n = len(frequencies(ids))
    if not ids or not n:
        return 0
    return max(1, math.floor(0.40 * n))


def s_top(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    desc = sorted(freq.values(), reverse=True)
    return sum(desc[:k_top(ids)]) / len(ids)


def s_bottom(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    asc = sorted(freq.values())
    return sum(asc[:k_bottom(ids)]) / len(ids)


def palma(ids):
    if not ids or not frequencies(ids):
        return 0.0
    return s_top(ids) / s_bottom(ids)


def hoover(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    mu = mean_freq(ids)
    return (1 / (2 * len(ids))) * sum(abs(f - mu)
                                      for f in freq.values())


def hoover_n(ids):
    if not ids or not frequencies(ids):
        return 0.0
    return hoover(ids) * len(ids)


def top_shares(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [sum(desc[:min(k, len(freq))]) / len(ids)
            for k in (1, 5, 10)]


def top10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def bottom10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f) in enumerate(ranked_bottom(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-palma", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-palma", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_palma_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_palma_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_palma_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_palma_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert statistics.median(frequencies(ids).values()) \
        == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_palma_k_exact():
    ids = identifier_stream()
    assert k_top(ids) == EXPECTED_K_TOP
    assert k_bottom(ids) == EXPECTED_K_BOTTOM
    assert EXPECTED_K_TOP == max(1, math.floor(0.10 * EXPECTED_DISTINCT))
    assert EXPECTED_K_BOTTOM == max(1, math.floor(0.40 * EXPECTED_DISTINCT))


def test_analyze_results_identifier_palma_shares_exact():
    ids = identifier_stream()
    assert round(s_top(ids), 12) == EXPECTED_S_TOP
    assert round(s_bottom(ids), 12) == EXPECTED_S_BOTTOM
    assert 0.0 <= EXPECTED_S_TOP <= 1.0
    assert 0.0 <= EXPECTED_S_BOTTOM <= 1.0


def test_analyze_results_identifier_palma_ratio_exact():
    ids = identifier_stream()
    assert round(palma(ids), 12) == EXPECTED_PALMA
    assert round(s_top(ids) / s_bottom(ids), 12) == EXPECTED_PALMA
    assert EXPECTED_PALMA >= 0.0


def test_analyze_results_identifier_palma_hoover_exact():
    ids = identifier_stream()
    assert round(hoover(ids), 12) == EXPECTED_HOOVER
    assert round(hoover_n(ids), 12) == EXPECTED_HOOVER_N
    assert round(hoover(ids) * len(ids), 12) == EXPECTED_HOOVER_N
    assert 0.0 <= EXPECTED_HOOVER < 1.0


def test_analyze_results_identifier_palma_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_palma_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_palma_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_palma_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_palma_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert ranked_bottom(ids) == [("C", 1), ("b", 1), ("a", 2),
                                  ("c", 3)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == r(7 / 4)
    assert k_top(ids) == 1
    assert k_bottom(ids) == 1
    assert r(s_top(ids)) == r(3 / 7)
    assert r(s_bottom(ids)) == r(1 / 7)
    assert r(palma(ids)) == r(3.0)
    assert r(hoover(ids)) == r(3 / 14)
    assert r(hoover_n(ids)) == r(1.5)
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    assert mean_freq([]) == 0.0
    assert k_top([]) == 0
    assert k_bottom([]) == 0
    assert s_top([]) == 0.0
    assert s_bottom([]) == 0.0
    assert palma([]) == 0.0
    assert hoover([]) == 0.0
    assert hoover_n([]) == 0.0
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert k_top(equal) == 1
    assert k_bottom(equal) == 1
    assert r(s_top(equal)) == r(1 / 3)
    assert r(s_bottom(equal)) == r(1 / 3)
    assert r(palma(equal)) == 1.0
    assert r(hoover(equal)) == 0.0
    assert r(hoover_n(equal)) == 0.0


def test_analyze_results_identifier_palma_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
