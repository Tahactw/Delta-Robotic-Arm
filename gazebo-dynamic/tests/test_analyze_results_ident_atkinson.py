"""Static parity contract (#4603): scripts/analyze_results.py
identifier-atkinson inequality index vs documented
identifier-atkinson anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n; Atkinson index for inequality aversion
epsilon in {0.5, 1, 2}: equally-distributed-equivalent frequency
EDE(eps) = ((1/n) * sum_i f_i^(1-eps))^(1/(1-eps)) for eps != 1;
EDE(1) = exp((1/n) * sum_i ln(f_i)) (geometric mean);
Atkinson A(eps) = 1 - EDE(eps)/mu; welfare ratio
W(eps) = EDE(eps)/mu = 1 - A(eps); edge cases: if N==0 or n==0,
mu = 0.0 and all EDE/A/W values = 0.0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
and median frequency, geometric mean frequency, EDE(0.5)/EDE(1)/EDE(2),
Atkinson A(0.5)/A(1)/A(2), welfare ratios W(0.5)/W(1)/W(2),
top-1/top-5/top-10 frequency shares (sum of largest k frequencies / N,
k capped at n), top-10 identifiers ranked by frequency descending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-atkinson`` anchors in repo Markdown docs (exact empty
set; no occurrence). Mean, geometric mean, EDE, Atkinson, welfare and
top shares are rounded to 12 decimals. Stdlib only; target script is
parsed as text, never imported/executed.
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
EXPECTED_GEOMETRIC_MEAN = 3.420364560481
EXPECTED_EDE = [4.550656275345, 3.420364560481, 2.282570477741]
EXPECTED_ATKINSON = [0.27798335254, 0.457317801296, 0.637842591439]
EXPECTED_WELFARE = [0.72201664746, 0.542682198704, 0.362157408561]
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104), (2, 'error', 44), (3, 'name', 36), (4, 'r', 32), (5, 'cubes', 30), (6, 'path', 30), (7, 'value', 30), (8, 'data', 26), (9, 'color', 23), (10, 'get', 23)]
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


def geometric_mean(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return math.exp(sum(math.log(f) for f in freq.values())
                    / len(freq))


def ede_values(ids):
    freq = frequencies(ids)
    n = len(freq)
    if not ids or n == 0:
        return [0.0, 0.0, 0.0]
    vals = list(freq.values())
    out = []
    for eps in (0.5, 1, 2):
        if eps == 1:
            out.append(geometric_mean(ids))
        else:
            out.append(((1 / n) * sum(f ** (1 - eps) for f in vals))
                       ** (1 / (1 - eps)))
    return out


def atkinson_values(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return [0.0, 0.0, 0.0]
    mu = len(ids) / len(freq)
    return [1 - e / mu for e in ede_values(ids)]


def welfare_values(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return [0.0, 0.0, 0.0]
    mu = len(ids) / len(freq)
    return [e / mu for e in ede_values(ids)]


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


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-atkinson", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-atkinson", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_atkinson_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_atkinson_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_atkinson_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_atkinson_mean_median_exact():
    ids = identifier_stream()
    assert round(len(ids) / len(set(ids)), 12) == EXPECTED_MEAN
    assert statistics.median(frequencies(ids).values()) \
        == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_atkinson_geometric_mean_exact():
    ids = identifier_stream()
    assert round(geometric_mean(ids), 12) == EXPECTED_GEOMETRIC_MEAN
    assert round(ede_values(ids)[1], 12) == EXPECTED_GEOMETRIC_MEAN
    assert EXPECTED_GEOMETRIC_MEAN <= EXPECTED_MEAN


def test_analyze_results_identifier_atkinson_ede_exact():
    ede = [round(x, 12) for x in ede_values(identifier_stream())]
    assert ede == EXPECTED_EDE
    assert len(ede) == 3
    assert ede[2] <= ede[1] <= ede[0] <= EXPECTED_MEAN


def test_analyze_results_identifier_atkinson_index_exact():
    values = [round(x, 12)
              for x in atkinson_values(identifier_stream())]
    assert values == EXPECTED_ATKINSON
    assert len(values) == 3
    assert values[0] <= values[1] <= values[2]
    assert all(0.0 <= v < 1.0 for v in values)


def test_analyze_results_identifier_atkinson_welfare_exact():
    values = [round(x, 12)
              for x in welfare_values(identifier_stream())]
    assert values == EXPECTED_WELFARE
    assert len(values) == 3
    assert values[2] <= values[1] <= values[0] <= 1.0
    for a, w in zip(EXPECTED_ATKINSON, EXPECTED_WELFARE):
        assert round(a + w, 12) == 1.0


def test_analyze_results_identifier_atkinson_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_atkinson_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_atkinson_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_atkinson_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    r = lambda x: round(x, 12)
    mu = 7 / 4
    geomean = math.exp((math.log(2) + math.log(3)) / 4)
    ede05 = ((1 / 4) * (2 ** 0.5 + 1 + 1 + 3 ** 0.5)) ** 2
    ede2 = ((1 / 4) * (1 / 2 + 1 + 1 + 1 / 3)) ** -1
    assert [r(x) for x in ede_values(ids)] == [r(ede05), r(geomean),
                                               r(ede2)]
    assert [r(x) for x in atkinson_values(ids)] == [
        r(1 - ede05 / mu), r(1 - geomean / mu), r(1 - ede2 / mu)]
    assert [r(x) for x in welfare_values(ids)] == [
        r(ede05 / mu), r(geomean / mu), r(ede2 / mu)]
    assert r(geometric_mean(ids)) == r(geomean)
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    assert ede_values([]) == [0.0, 0.0, 0.0]
    assert atkinson_values([]) == [0.0, 0.0, 0.0]
    assert welfare_values([]) == [0.0, 0.0, 0.0]
    assert top_shares([]) == [0.0, 0.0, 0.0]
    assert geometric_mean([]) == 0.0
    equal = ["a", "b", "c"]
    assert [r(x) for x in atkinson_values(equal)] == [0.0, 0.0, 0.0]
    assert [r(x) for x in welfare_values(equal)] == [1.0, 1.0, 1.0]


def test_analyze_results_identifier_atkinson_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
