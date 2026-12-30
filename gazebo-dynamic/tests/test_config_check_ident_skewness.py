"""Static parity contract (#4725): scripts/config_check.py
identifier-skewness profile vs documented identifier-skewness anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, frequencies sorted ascending; median is
type-7 Q(0.5): h=(n-1)*0.5, lo=floor(h), hi=ceil(h),
median=f_(lo+1)+(h-lo)*(f_(hi+1)-f_(lo+1)) 1-based; central moments
population over distinct identifiers m2=(1/n)*sum((f_i-mu)^2),
m3=(1/n)*sum((f_i-mu)^3), population std s=sqrt(m2); Fisher-Pearson
g1=m3/(m2**1.5) (0.0 if m2==0); adjusted G1=sqrt(n*(n-1))/(n-2)*g1
(0.0 if n<=2 or m2==0); Pearson second skewness 3*(mu-median)/s
(0.0 if s==0); also mu-median and (mu-median)/s (0.0 if s==0);
edge n==0: mu/median/m2/m3/s/g1/G1/Pearson/differences = 0.0):
total/distinct identifiers, maximum/minimum frequency with sorted
identifier lists at each, mean/median/m2/m3/population std/g1/G1/
Pearson second skewness/mu-median/(mu-median)/s, counts of distinct
identifiers with frequency below/equal to (exact rational f_i*n==N)/
above mu with sorted lists below and above mu, top-1/top-5/top-10
frequency shares (sum of largest k frequencies / N, k capped at n),
top-10 identifiers ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10 identifiers ranked
by frequency ascending with identifier ascending tie-break including
frequency, full frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier stream, and
documented ``identifier-skewness`` anchors in repo Markdown docs
(exact empty set; no occurrence). Floats and top shares are rounded
to 12 decimals. Stdlib only; target script is parsed as text, never
imported/executed.
"""
import ast
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_M2 = 18.200872359963
EXPECTED_M3 = 220.631862704177
EXPECTED_STD = 4.26624804248
EXPECTED_G1 = 2.841383966846
EXPECTED_G1_ADJ = 2.874148389963
EXPECTED_PEARSON2 = 0.777775175082
EXPECTED_MU_MEDIAN = 1.106060606061
EXPECTED_MU_MEDIAN_OVER_S = 0.259258391694
EXPECTED_BELOW_COUNT = 90
EXPECTED_EQUAL_COUNT = 0
EXPECTED_ABOVE_COUNT = 42
EXPECTED_BELOW = ['ArgumentParser', 'ET', 'Exception', 'I', 'Match', 'OSError', 'Report', 'TOL', 'ValueError', '__doc__', '__file__', '__name__', 'a', 'abs', 'action', 'all', 'append', 'argparse', 'argv', 'b', 'belt', 'belt_mm', 'book_seeds', 'bool', 'check', 'dataclass', 'default_factory', 'defaults', 'description', 'detail', 'dumps', 'e', 'encoding', 'ensure_ascii', 'exit', 'failed', 'failures', 'field', 'findtext', 'flags', 'floats', 'fromstring', 'help', 'high', 'indent', 'isfinite', 'iter', 'json', 'len', 'low', 'main', 'match', 'math', 'name', 'object', 'parent', 'parse_args', 'parse_readme', 'parse_run_sh', 'parse_runbook', 'parse_world', 'path', 'pattern', 'plugin', 'property', 're', 'readme', 'resolve', 'run_checks', 'run_sh', 'runbook', 's', 'search', 'seed', 'seed_values', 'set', 'sorted', 'splitlines', 'status', 'strict', 'strip', 'sum', 'sys', 'track_bounds', 'tuple', 'value', 'values', 'warnings', 'what', 'world']
EXPECTED_ABOVE = ['ParseError', 'Path', 'add', 'add_argument', 'args', 'belt_default', 'book', 'bounds', 'c', 'caps', 'checks', 'close', 'default', 'dict', 'doc', 'doc_seeds', 'efforts', 'elem', 'exc', 'float', 'get', 'group', 'int', 'list', 'overrides', 'parser', 'print', 'read_text', 'report', 'root', 'sdf', 'sdf_seeds', 'search_one', 'seed_default', 'seeds_match', 'self', 'str', 'suction', 'tag', 'text', 'torque', 'type']
EXPECTED_TOP_SHARES = [0.049815498155, 0.19557195572, 0.291512915129]
EXPECTED_TOP10 = [(1, 'report', 27), (2, 'float', 22), (3, 'str', 21), (4, 'text', 19), (5, 'add', 17), (6, 'int', 14), (7, 'group', 11), (8, 'ParseError', 9), (9, 'Path', 9), (10, 'args', 9)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1), (2, 'Exception', 1), (3, 'I', 1), (4, 'Match', 1), (5, 'OSError', 1), (6, 'ValueError', 1), (7, '__doc__', 1), (8, '__file__', 1), (9, '__name__', 1), (10, 'abs', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 31, 2: 32, 3: 19, 4: 8, 5: 13, 6: 7, 7: 6, 8: 3, 9: 6, 11: 1, 14: 1, 17: 1, 19: 1, 21: 1, 22: 1, 27: 1}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "f3e6e5693bd375385646821d627c09c274ce9a964c8f6ce5cf84ef8cfd89a5ff"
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


def median_freq(ids):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    vals = sorted(freq.values())
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def moment(ids, power):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    mu = mean_freq(ids)
    return sum((f - mu) ** power for f in freq.values()) / len(freq)


def m2(ids):
    return moment(ids, 2)


def m3(ids):
    return moment(ids, 3)


def pop_std(ids):
    if not frequencies(ids):
        return 0.0
    return math.sqrt(m2(ids))


def g1(ids):
    if not frequencies(ids) or m2(ids) == 0:
        return 0.0
    return m3(ids) / (m2(ids) ** 1.5)


def g1_adj(ids):
    n = len(frequencies(ids))
    if n <= 2 or m2(ids) == 0:
        return 0.0
    return math.sqrt(n * (n - 1)) / (n - 2) * g1(ids)


def pearson2(ids):
    s = pop_std(ids)
    if not frequencies(ids) or s == 0:
        return 0.0
    return 3 * (mean_freq(ids) - median_freq(ids)) / s


def mu_median(ids):
    if not frequencies(ids):
        return 0.0
    return mean_freq(ids) - median_freq(ids)


def mu_median_over_s(ids):
    s = pop_std(ids)
    if not frequencies(ids) or s == 0:
        return 0.0
    return mu_median(ids) / s


def below_list(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    return sorted(x for x, f in freq.items() if f * n < total)


def equal_count(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    return sum(1 for f in freq.values() if f * n == total)


def above_list(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    return sorted(x for x, f in freq.items() if f * n > total)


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
        out += re.findall(r"config_check identifier-skewness", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-skewness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_skewness_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_skewness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_skewness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_skewness_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert round(median_freq(ids), 12) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_skewness_moments_exact():
    ids = identifier_stream()
    assert round(m2(ids), 12) == EXPECTED_M2
    assert round(m3(ids), 12) == EXPECTED_M3
    assert round(pop_std(ids), 12) == EXPECTED_STD
    assert EXPECTED_M2 >= 0.0
    assert EXPECTED_STD == round(math.sqrt(EXPECTED_M2), 12)


def test_config_check_identifier_skewness_coefficients_exact():
    ids = identifier_stream()
    assert round(g1(ids), 12) == EXPECTED_G1
    assert round(g1_adj(ids), 12) == EXPECTED_G1_ADJ
    assert round(pearson2(ids), 12) == EXPECTED_PEARSON2
    n = EXPECTED_DISTINCT
    if n > 2 and EXPECTED_M2 != 0:
        factor = math.sqrt(n * (n - 1)) / (n - 2)
        assert EXPECTED_G1_ADJ == round(factor * g1(ids), 12)


def test_config_check_identifier_skewness_differences_exact():
    ids = identifier_stream()
    assert round(mu_median(ids), 12) == EXPECTED_MU_MEDIAN
    assert round(mu_median_over_s(ids), 12) \
        == EXPECTED_MU_MEDIAN_OVER_S
    assert EXPECTED_MU_MEDIAN == round(
        EXPECTED_MEAN - EXPECTED_MEDIAN, 12)
    if EXPECTED_STD != 0:
        assert EXPECTED_PEARSON2 == round(
            3 * mu_median(ids) / pop_std(ids), 12)


def test_config_check_identifier_skewness_below_equal_above_exact():
    ids = identifier_stream()
    assert len(below_list(ids)) == EXPECTED_BELOW_COUNT
    assert equal_count(ids) == EXPECTED_EQUAL_COUNT
    assert len(above_list(ids)) == EXPECTED_ABOVE_COUNT
    assert below_list(ids) == EXPECTED_BELOW
    assert above_list(ids) == EXPECTED_ABOVE
    assert EXPECTED_BELOW == sorted(EXPECTED_BELOW)
    assert EXPECTED_ABOVE == sorted(EXPECTED_ABOVE)
    assert (EXPECTED_BELOW_COUNT + EXPECTED_EQUAL_COUNT
            + EXPECTED_ABOVE_COUNT) == EXPECTED_DISTINCT
    assert not set(EXPECTED_BELOW) & set(EXPECTED_ABOVE)


def test_config_check_identifier_skewness_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_skewness_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_skewness_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_skewness_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_skewness_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert ranked_bottom(ids) == [("C", 1), ("b", 1), ("a", 2),
                                  ("c", 3)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == 1.75
    assert r(median_freq(ids)) == 1.5
    assert r(m2(ids)) == 0.6875
    assert r(m3(ids)) == 0.28125
    assert r(pop_std(ids)) == r(math.sqrt(0.6875))
    assert r(g1(ids)) == r(0.28125 / (0.6875 ** 1.5))
    assert r(g1_adj(ids)) == r(math.sqrt(12) / 2 * g1(ids))
    assert r(pearson2(ids)) == r(0.75 / math.sqrt(0.6875))
    assert r(mu_median(ids)) == 0.25
    assert r(mu_median_over_s(ids)) == r(0.25 / math.sqrt(0.6875))
    assert below_list(ids) == ["C", "b"]
    assert equal_count(ids) == 0
    assert above_list(ids) == ["a", "c"]
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    spike = ["a", "b", "c", "d"] + ["e"] * 10
    assert r(mean_freq(spike)) == 2.8
    assert r(median_freq(spike)) == 1.0
    assert r(m2(spike)) == 12.96
    assert r(m3(spike)) == 69.984
    assert r(pop_std(spike)) == 3.6
    assert r(g1(spike)) == 1.5
    assert r(g1_adj(spike)) == r(math.sqrt(20) / 3 * 1.5)
    assert r(pearson2(spike)) == 1.5
    assert r(mu_median(spike)) == 1.8
    assert r(mu_median_over_s(spike)) == 0.5
    assert below_list(spike) == ["a", "b", "c", "d"]
    assert equal_count(spike) == 0
    assert above_list(spike) == ["e"]
    assert mean_freq([]) == 0.0
    assert median_freq([]) == 0.0
    assert m2([]) == 0.0
    assert m3([]) == 0.0
    assert pop_std([]) == 0.0
    assert g1([]) == 0.0
    assert g1_adj([]) == 0.0
    assert pearson2([]) == 0.0
    assert mu_median([]) == 0.0
    assert mu_median_over_s([]) == 0.0
    assert below_list([]) == []
    assert equal_count([]) == 0
    assert above_list([]) == []
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert r(mean_freq(equal)) == 1.0
    assert r(median_freq(equal)) == 1.0
    assert r(m2(equal)) == 0.0
    assert r(m3(equal)) == 0.0
    assert r(pop_std(equal)) == 0.0
    assert g1(equal) == 0.0
    assert g1_adj(equal) == 0.0
    assert pearson2(equal) == 0.0
    assert mu_median(equal) == 0.0
    assert mu_median_over_s(equal) == 0.0
    assert below_list(equal) == []
    assert equal_count(equal) == 3
    assert above_list(equal) == []
    pair = ["a", "a", "b"]
    assert g1_adj(pair) == 0.0
    single = ["a", "a"]
    assert r(mean_freq(single)) == 2.0
    assert r(median_freq(single)) == 2.0
    assert g1(single) == 0.0
    assert g1_adj(single) == 0.0
    assert equal_count(single) == 1


def test_config_check_identifier_skewness_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
