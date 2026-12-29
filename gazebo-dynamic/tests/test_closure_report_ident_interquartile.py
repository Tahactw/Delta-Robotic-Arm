"""Static parity contract (#4694): scripts/closure_report.py
identifier-interquartile profile vs documented
identifier-interquartile anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n; sort frequencies ascending
f_(1) <= ... <= f_(n); type-7 quantile for q in [0,1]:
h = (n-1)*q, lo = floor(h), hi = ceil(h),
Q(q) = f_(lo+1) + (h-lo)*(f_(hi+1)-f_(lo+1)) 1-based;
Q1 = Q(0.25), median = Q(0.5), Q3 = Q(0.75), IQR = Q3-Q1,
midhinge = (Q1+Q3)/2, trimean = (Q1+2*median+Q3)/4, quartile
coefficient of dispersion = (Q3-Q1)/(Q3+Q1) (0.0 if Q3+Q1==0),
Tukey fences Q1-1.5*IQR and Q3+1.5*IQR, extreme fences Q1-3*IQR and
Q3+3*IQR, counts of distinct identifiers with frequency strictly
below/above the Tukey fences and strictly below/above the extreme
fences, sorted identifier lists for Tukey outliers below and above;
edge case n==0: all quantiles/IQR/midhinge/trimean/coefficient/fences
= 0.0, outlier counts = 0, lists empty): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
frequency, Q1/median/Q3/IQR/midhinge/trimean/quartile coefficient of
dispersion/Tukey fences/extreme fences, Tukey and extreme outlier
counts below/above, sorted Tukey outlier lists below/above,
top-1/top-5/top-10 frequency shares (sum of largest k frequencies /
N, k capped at n), top-10 identifiers ranked by frequency descending
with identifier ascending tie-break including frequency, bottom-10
identifiers ranked by frequency ascending with identifier ascending
tie-break including frequency, full frequency-of-frequencies
distribution, first/last identifiers, a SHA-256 digest of the ordered
identifier stream, and documented ``identifier-interquartile`` anchors
in repo Markdown docs (exact empty set; no occurrence). Mean,
Q1/median/Q3/IQR/midhinge/trimean/coefficient/fences and top shares
are rounded to 12 decimals. Stdlib only; target script is parsed as
text, never imported/executed.
"""
import ast
import hashlib
import math
import re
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
EXPECTED_Q1 = 1.0
EXPECTED_MEDIAN = 2.0
EXPECTED_Q3 = 4.0
EXPECTED_IQR = 3.0
EXPECTED_MIDHINGE = 2.5
EXPECTED_TRIMEAN = 2.25
EXPECTED_QCD = 0.6
EXPECTED_TUKEY_LOW = -3.5
EXPECTED_TUKEY_HIGH = 8.5
EXPECTED_EXTREME_LOW = -8.0
EXPECTED_EXTREME_HIGH = 13.0
EXPECTED_TUKEY_BELOW_COUNT = 0
EXPECTED_TUKEY_ABOVE_COUNT = 6
EXPECTED_EXTREME_BELOW_COUNT = 0
EXPECTED_EXTREME_ABOVE_COUNT = 3
EXPECTED_TUKEY_BELOW = []
EXPECTED_TUKEY_ABOVE = ['float', 'path', 'print', 'stats', 'str', 'values']
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26), (2, 'values', 18), (3, 'stats', 15), (4, 'str', 12), (5, 'float', 11), (6, 'print', 10), (7, 'ordered', 8), (8, 'os', 8), (9, 'digest', 7), (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1), (2, 'DictReader', 1), (3, 'OSError', 1), (4, '__doc__', 1), (5, '__file__', 1), (6, '__name__', 1), (7, 'abspath', 1), (8, 'action', 1), (9, 'append', 1), (10, 'argparse', 1)]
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


def ranked_bottom(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (kv[1], kv[0]))


def mean_freq(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return len(ids) / len(freq)


def quantile(ids, q):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    vals = sorted(freq.values())
    n = len(vals)
    h = (n - 1) * q
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def q1(ids):
    return quantile(ids, 0.25)


def median_q(ids):
    return quantile(ids, 0.5)


def q3(ids):
    return quantile(ids, 0.75)


def iqr(ids):
    if not frequencies(ids):
        return 0.0
    return q3(ids) - q1(ids)


def midhinge(ids):
    if not frequencies(ids):
        return 0.0
    return (q1(ids) + q3(ids)) / 2


def trimean(ids):
    if not frequencies(ids):
        return 0.0
    return (q1(ids) + 2 * median_q(ids) + q3(ids)) / 4


def quartile_coefficient(ids):
    if not frequencies(ids):
        return 0.0
    denom = q3(ids) + q1(ids)
    if denom == 0:
        return 0.0
    return (q3(ids) - q1(ids)) / denom


def tukey_low(ids):
    if not frequencies(ids):
        return 0.0
    return q1(ids) - 1.5 * iqr(ids)


def tukey_high(ids):
    if not frequencies(ids):
        return 0.0
    return q3(ids) + 1.5 * iqr(ids)


def extreme_low(ids):
    if not frequencies(ids):
        return 0.0
    return q1(ids) - 3 * iqr(ids)


def extreme_high(ids):
    if not frequencies(ids):
        return 0.0
    return q3(ids) + 3 * iqr(ids)


def below_list(ids, fence):
    return sorted(x for x, f in frequencies(ids).items()
                  if f < fence)


def above_list(ids, fence):
    return sorted(x for x, f in frequencies(ids).items()
                  if f > fence)


def tukey_below(ids):
    if not frequencies(ids):
        return []
    return below_list(ids, tukey_low(ids))


def tukey_above(ids):
    if not frequencies(ids):
        return []
    return above_list(ids, tukey_high(ids))


def extreme_below_count(ids):
    if not frequencies(ids):
        return 0
    return len(below_list(ids, extreme_low(ids)))


def extreme_above_count(ids):
    if not frequencies(ids):
        return 0
    return len(above_list(ids, extreme_high(ids)))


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
        out += re.findall(r"closure_report identifier-interquartile", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-interquartile", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_interquartile_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_interquartile_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_interquartile_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_interquartile_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert round(median_q(ids), 12) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_Q1 <= EXPECTED_MEDIAN <= EXPECTED_Q3


def test_closure_report_identifier_interquartile_quartiles_exact():
    ids = identifier_stream()
    assert round(q1(ids), 12) == EXPECTED_Q1
    assert round(q3(ids), 12) == EXPECTED_Q3
    assert round(quantile(ids, 0.25), 12) == EXPECTED_Q1
    assert round(quantile(ids, 0.75), 12) == EXPECTED_Q3
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_Q1
    assert EXPECTED_Q3 <= EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_interquartile_iqr_derived_exact():
    ids = identifier_stream()
    assert round(iqr(ids), 12) == EXPECTED_IQR
    assert round(midhinge(ids), 12) == EXPECTED_MIDHINGE
    assert round(trimean(ids), 12) == EXPECTED_TRIMEAN
    assert round(quartile_coefficient(ids), 12) == EXPECTED_QCD
    assert EXPECTED_IQR == round(EXPECTED_Q3 - EXPECTED_Q1, 12)
    assert EXPECTED_MIDHINGE == round(
        (EXPECTED_Q1 + EXPECTED_Q3) / 2, 12)


def test_closure_report_identifier_interquartile_fences_exact():
    ids = identifier_stream()
    assert round(tukey_low(ids), 12) == EXPECTED_TUKEY_LOW
    assert round(tukey_high(ids), 12) == EXPECTED_TUKEY_HIGH
    assert round(extreme_low(ids), 12) == EXPECTED_EXTREME_LOW
    assert round(extreme_high(ids), 12) == EXPECTED_EXTREME_HIGH
    assert EXPECTED_EXTREME_LOW <= EXPECTED_TUKEY_LOW
    assert EXPECTED_TUKEY_HIGH <= EXPECTED_EXTREME_HIGH


def test_closure_report_identifier_interquartile_outliers_exact():
    ids = identifier_stream()
    assert len(tukey_below(ids)) == EXPECTED_TUKEY_BELOW_COUNT
    assert len(tukey_above(ids)) == EXPECTED_TUKEY_ABOVE_COUNT
    assert extreme_below_count(ids) == EXPECTED_EXTREME_BELOW_COUNT
    assert extreme_above_count(ids) == EXPECTED_EXTREME_ABOVE_COUNT
    assert tukey_below(ids) == EXPECTED_TUKEY_BELOW
    assert tukey_above(ids) == EXPECTED_TUKEY_ABOVE
    assert EXPECTED_TUKEY_BELOW == sorted(EXPECTED_TUKEY_BELOW)
    assert EXPECTED_TUKEY_ABOVE == sorted(EXPECTED_TUKEY_ABOVE)
    assert EXPECTED_EXTREME_BELOW_COUNT <= EXPECTED_TUKEY_BELOW_COUNT
    assert EXPECTED_EXTREME_ABOVE_COUNT <= EXPECTED_TUKEY_ABOVE_COUNT


def test_closure_report_identifier_interquartile_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_closure_report_identifier_interquartile_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_interquartile_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_closure_report_identifier_interquartile_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_interquartile_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert ranked_bottom(ids) == [("C", 1), ("b", 1), ("a", 2),
                                  ("c", 3)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == r(7 / 4)
    assert r(q1(ids)) == 1.0
    assert r(median_q(ids)) == 1.5
    assert r(q3(ids)) == 2.25
    assert r(iqr(ids)) == 1.25
    assert r(midhinge(ids)) == 1.625
    assert r(trimean(ids)) == 1.5625
    assert r(quartile_coefficient(ids)) == r(1.25 / 3.25)
    assert r(tukey_low(ids)) == -0.875
    assert r(tukey_high(ids)) == 4.125
    assert r(extreme_low(ids)) == -2.75
    assert r(extreme_high(ids)) == 6.0
    assert tukey_below(ids) == []
    assert tukey_above(ids) == []
    assert extreme_below_count(ids) == 0
    assert extreme_above_count(ids) == 0
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    spike = ["a", "b", "c", "d"] + ["e"] * 10
    assert r(q1(spike)) == 1.0
    assert r(median_q(spike)) == 1.0
    assert r(q3(spike)) == 1.0
    assert r(iqr(spike)) == 0.0
    assert r(quartile_coefficient(spike)) == 0.0
    assert r(tukey_low(spike)) == 1.0
    assert r(tukey_high(spike)) == 1.0
    assert r(extreme_low(spike)) == 1.0
    assert r(extreme_high(spike)) == 1.0
    assert tukey_below(spike) == []
    assert tukey_above(spike) == ["e"]
    assert extreme_below_count(spike) == 0
    assert extreme_above_count(spike) == 1
    assert mean_freq([]) == 0.0
    assert quantile([], 0.25) == 0.0
    assert q1([]) == 0.0
    assert median_q([]) == 0.0
    assert q3([]) == 0.0
    assert iqr([]) == 0.0
    assert midhinge([]) == 0.0
    assert trimean([]) == 0.0
    assert quartile_coefficient([]) == 0.0
    assert tukey_low([]) == 0.0
    assert tukey_high([]) == 0.0
    assert extreme_low([]) == 0.0
    assert extreme_high([]) == 0.0
    assert tukey_below([]) == []
    assert tukey_above([]) == []
    assert extreme_below_count([]) == 0
    assert extreme_above_count([]) == 0
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert r(q1(equal)) == 1.0
    assert r(median_q(equal)) == 1.0
    assert r(q3(equal)) == 1.0
    assert r(iqr(equal)) == 0.0
    assert r(midhinge(equal)) == 1.0
    assert r(trimean(equal)) == 1.0
    assert r(quartile_coefficient(equal)) == 0.0


def test_closure_report_identifier_interquartile_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
