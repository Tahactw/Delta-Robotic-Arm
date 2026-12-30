"""Static parity contract (#4633): scripts/analyze_results.py
identifier-theil entropy index vs documented identifier-theil anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, share p_i = f_i/N; Theil T index (GE(1)):
T = sum_i p_i * ln(f_i/mu); Theil L index (GE(0), mean log deviation):
L = (1/n) * sum_i ln(mu/f_i); generalized entropy GE(2) =
(1/(2*n)) * sum_i ((f_i/mu)^2 - 1) = 0.5 * CV^2 where CV =
population std / mu; also exp(-L) (geometric-mean/mean ratio) and
exp(T); edge cases: if N==0 or n==0, mu = 0.0 and all
T/L/GE(2)/CV/exp values = 0.0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
and median frequency, population standard deviation, coefficient of
variation, Theil T, Theil L, GE(2), exp(-L), exp(T),
top-1/top-5/top-10 frequency shares (sum of largest k frequencies / N,
k capped at n), top-10 identifiers ranked by frequency descending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-theil`` anchors in repo Markdown docs (exact empty set;
no occurrence). Mean, population std, CV, T, L, GE(2), exp values and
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
EXPECTED_POP_STD = 10.247491096677
EXPECTED_CV = 1.625888381548
EXPECTED_THEIL_T = 0.670428499642
EXPECTED_THEIL_L = 0.611231399807
EXPECTED_GE2 = 1.321756514627
EXPECTED_EXP_NEG_L = 0.542682198704
EXPECTED_EXP_T = 1.955074890064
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


def mean_freq(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return len(ids) / len(freq)


def pop_std(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return statistics.pstdev(list(freq.values()))


def cv(ids):
    if not ids or not frequencies(ids):
        return 0.0
    return pop_std(ids) / mean_freq(ids)


def theil_t(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    mu = mean_freq(ids)
    return sum((f / len(ids)) * math.log(f / mu)
               for f in freq.values())


def theil_l(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    mu = mean_freq(ids)
    return (1 / len(freq)) * sum(math.log(mu / f)
                                  for f in freq.values())


def ge2(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    mu = mean_freq(ids)
    return (1 / (2 * len(freq))) * sum((f / mu) ** 2 - 1
                                       for f in freq.values())


def exp_neg_l(ids):
    if not ids or not frequencies(ids):
        return 0.0
    return math.exp(-theil_l(ids))


def exp_t(ids):
    if not ids or not frequencies(ids):
        return 0.0
    return math.exp(theil_t(ids))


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
        out += re.findall(r"analyze_results identifier-theil", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-theil", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_theil_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_theil_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_theil_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_theil_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert statistics.median(frequencies(ids).values()) \
        == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_theil_pop_std_cv_exact():
    ids = identifier_stream()
    assert round(pop_std(ids), 12) == EXPECTED_POP_STD
    assert round(cv(ids), 12) == EXPECTED_CV
    assert round(pop_std(ids) / mean_freq(ids), 12) == EXPECTED_CV
    assert EXPECTED_POP_STD >= 0.0
    assert EXPECTED_CV >= 0.0


def test_analyze_results_identifier_theil_t_exact():
    ids = identifier_stream()
    assert round(theil_t(ids), 12) == EXPECTED_THEIL_T
    assert EXPECTED_THEIL_T >= 0.0


def test_analyze_results_identifier_theil_l_exact():
    ids = identifier_stream()
    assert round(theil_l(ids), 12) == EXPECTED_THEIL_L
    assert EXPECTED_THEIL_L >= 0.0


def test_analyze_results_identifier_theil_ge2_exact():
    ids = identifier_stream()
    assert round(ge2(ids), 12) == EXPECTED_GE2
    assert round(0.5 * cv(ids) ** 2, 12) == EXPECTED_GE2
    assert EXPECTED_GE2 >= 0.0


def test_analyze_results_identifier_theil_exp_values_exact():
    ids = identifier_stream()
    assert round(exp_neg_l(ids), 12) == EXPECTED_EXP_NEG_L
    assert round(exp_t(ids), 12) == EXPECTED_EXP_T
    assert 0.0 < EXPECTED_EXP_NEG_L <= 1.0
    assert EXPECTED_EXP_T >= 1.0


def test_analyze_results_identifier_theil_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_theil_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_theil_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_theil_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    r = lambda x: round(x, 12)
    mu = 7 / 4
    vals = [2, 1, 1, 3]
    std = statistics.pstdev(vals)
    t_val = sum((f / 7) * math.log(f / mu) for f in vals)
    l_val = (1 / 4) * sum(math.log(mu / f) for f in vals)
    ge2_val = (1 / 8) * sum((f / mu) ** 2 - 1 for f in vals)
    assert r(mean_freq(ids)) == r(mu)
    assert r(pop_std(ids)) == r(std)
    assert r(cv(ids)) == r(std / mu)
    assert r(theil_t(ids)) == r(t_val)
    assert r(theil_l(ids)) == r(l_val)
    assert r(ge2(ids)) == r(ge2_val)
    assert r(ge2(ids)) == r(0.5 * (std / mu) ** 2)
    assert r(exp_neg_l(ids)) == r(math.exp(-l_val))
    assert r(exp_t(ids)) == r(math.exp(t_val))
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    assert mean_freq([]) == 0.0
    assert pop_std([]) == 0.0
    assert cv([]) == 0.0
    assert theil_t([]) == 0.0
    assert theil_l([]) == 0.0
    assert ge2([]) == 0.0
    assert exp_neg_l([]) == 0.0
    assert exp_t([]) == 0.0
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert r(theil_t(equal)) == 0.0
    assert r(theil_l(equal)) == 0.0
    assert r(ge2(equal)) == 0.0
    assert r(cv(equal)) == 0.0
    assert r(exp_neg_l(equal)) == 1.0
    assert r(exp_t(equal)) == 1.0


def test_analyze_results_identifier_theil_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
