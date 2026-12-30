"""Static parity contract (#4784): scripts/closure_report.py
identifier-mad profile vs documented identifier-mad anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, frequencies sorted ascending; median med
is type-7 Q(0.5): h=(n-1)*0.5, lo=floor(h), hi=ceil(h),
med=f_(lo+1)+(h-lo)*(f_(hi+1)-f_(lo+1)) 1-based; absolute deviations
d_i=|f_i-med|; MAD is the type-7 median of d_i; scaled MAD =
1.4826*MAD; mean absolute deviation about the median = (1/n)*sum(d_i),
about the mean = (1/n)*sum(|f_i-mu|); MAD/med and scaled-MAD/med
ratios (0.0 if med==0); population std s=sqrt((1/n)*sum((f_i-mu)^2))
and scaled-MAD/s ratio (0.0 if s==0); edge n==0:
mu/med/MAD/scaled MAD/both mean-absolute-deviations/s/ratios = 0.0):
total/distinct identifiers, maximum/minimum frequency with sorted
identifier lists at each, mean/median/MAD/scaled MAD/mean-abs-dev
about median/mean/population std/MAD-med ratio/scaled-MAD-med ratio/
scaled-MAD-std ratio, counts of distinct identifiers with frequency
below/equal to/above med with sorted lists below and above med,
counts with d_i <= MAD, d_i <= scaled MAD and d_i > 3*scaled MAD
(if scaled MAD==0 then d_i>0 counts as beyond) with sorted list
beyond, top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n), top-10 identifiers ranked by
frequency descending with identifier ascending tie-break including
frequency, bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-mad`` anchors in repo Markdown docs (exact empty set;
no occurrence). Floats and top shares are rounded to 12 decimals.
Stdlib only; target script is parsed as text, never imported/executed.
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
EXPECTED_MEDIAN = 2.0
EXPECTED_MAD = 1.0
EXPECTED_SCALED_MAD = 1.4826
EXPECTED_MEAN_ABS_DEV_MEDIAN = 2.06862745098
EXPECTED_MEAN_ABS_DEV_MEAN = 2.370818915802
EXPECTED_STD = 3.741772982411
EXPECTED_MAD_MED_RATIO = 0.5
EXPECTED_SCALED_MAD_MED_RATIO = 0.7413
EXPECTED_SCALED_MAD_STD_RATIO = 0.39622927606
EXPECTED_BELOW_COUNT = 35
EXPECTED_EQUAL_COUNT = 23
EXPECTED_ABOVE_COUNT = 44
EXPECTED_BELOW = ['ArgumentParser', 'DictReader', 'OSError', '__doc__', '__file__', '__name__', 'abspath', 'action', 'append', 'argparse', 'ceil', 'description', 'dirname', 'encoding', 'exc', 'exit', 'floor', 'format', 'get', 'group', 'hashlib', 'help', 'hexdigest', 'items', 'iter', 'join', 'md5', 'nargs', 'newline', 'parse_args', 're', 'read', 'search', 'strip', 'update']
EXPECTED_ABOVE = ['COLUMN', 'ValueError', 'abs', 'add_argument', 'args', 'basename', 'count', 'dict', 'digest', 'digests', 'fail_mm', 'fieldnames', 'float', 'handle', 'header', 'high', 'int', 'len', 'line', 'list', 'low', 'match', 'ordered', 'os', 'parser', 'path', 'paths', 'print', 'rank', 'raw', 'reader', 'seed_label', 'seen', 'self_test', 'sorted', 'stats', 'str', 'summarize', 'sys', 't', 'thresholds', 'values', 'warn_mm', 'worst']
EXPECTED_WITHIN_MAD_COUNT = 73
EXPECTED_WITHIN_SCALED_COUNT = 73
EXPECTED_BEYOND_COUNT = 13
EXPECTED_BEYOND = ['digest', 'fail_mm', 'float', 'list', 'ordered', 'os', 'path', 'print', 'stats', 'str', 't', 'thresholds', 'values']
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


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def median_freq(ids):
    return median_of(list(frequencies(ids).values()))


def deviations(ids):
    med = median_freq(ids)
    return {x: abs(f - med) for x, f in frequencies(ids).items()}


def mad(ids):
    return median_of(list(deviations(ids).values()))


def scaled_mad(ids):
    if not frequencies(ids):
        return 0.0
    return 1.4826 * mad(ids)


def mean_abs_dev_median(ids):
    devs = deviations(ids)
    if not devs:
        return 0.0
    return sum(devs.values()) / len(devs)


def mean_abs_dev_mean(ids):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    mu = mean_freq(ids)
    return sum(abs(f - mu) for f in freq.values()) / len(freq)


def pop_std(ids):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    mu = mean_freq(ids)
    return math.sqrt(sum((f - mu) ** 2 for f in freq.values())
                     / len(freq))


def mad_med_ratio(ids):
    med = median_freq(ids)
    if not frequencies(ids) or med == 0:
        return 0.0
    return mad(ids) / med


def scaled_mad_med_ratio(ids):
    med = median_freq(ids)
    if not frequencies(ids) or med == 0:
        return 0.0
    return scaled_mad(ids) / med


def scaled_mad_std_ratio(ids):
    s = pop_std(ids)
    if not frequencies(ids) or s == 0:
        return 0.0
    return scaled_mad(ids) / s


def below_list(ids):
    med = median_freq(ids)
    return sorted(x for x, f in frequencies(ids).items() if f < med)


def equal_count(ids):
    med = median_freq(ids)
    return sum(1 for f in frequencies(ids).values() if f == med)


def above_list(ids):
    med = median_freq(ids)
    return sorted(x for x, f in frequencies(ids).items() if f > med)


def within_mad_count(ids):
    m = mad(ids)
    return sum(1 for d in deviations(ids).values() if d <= m)


def within_scaled_count(ids):
    sm = scaled_mad(ids)
    return sum(1 for d in deviations(ids).values() if d <= sm)


def beyond_list(ids):
    sm = scaled_mad(ids)
    if sm == 0:
        return sorted(x for x, d in deviations(ids).items() if d > 0)
    return sorted(x for x, d in deviations(ids).items()
                  if d > 3 * sm)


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
        out += re.findall(r"closure_report identifier-mad", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mad", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_mad_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_mad_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_mad_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_mad_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert round(median_freq(ids), 12) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_mad_mad_scaled_exact():
    ids = identifier_stream()
    assert round(mad(ids), 12) == EXPECTED_MAD
    assert round(scaled_mad(ids), 12) == EXPECTED_SCALED_MAD
    assert EXPECTED_MAD >= 0.0
    assert EXPECTED_SCALED_MAD == round(1.4826 * mad(ids), 12)


def test_closure_report_identifier_mad_mean_abs_dev_exact():
    ids = identifier_stream()
    assert round(mean_abs_dev_median(ids), 12) \
        == EXPECTED_MEAN_ABS_DEV_MEDIAN
    assert round(mean_abs_dev_mean(ids), 12) \
        == EXPECTED_MEAN_ABS_DEV_MEAN
    assert EXPECTED_MEAN_ABS_DEV_MEDIAN >= 0.0
    assert EXPECTED_MEAN_ABS_DEV_MEAN >= 0.0


def test_closure_report_identifier_mad_ratios_std_exact():
    ids = identifier_stream()
    assert round(pop_std(ids), 12) == EXPECTED_STD
    assert round(mad_med_ratio(ids), 12) == EXPECTED_MAD_MED_RATIO
    assert round(scaled_mad_med_ratio(ids), 12) \
        == EXPECTED_SCALED_MAD_MED_RATIO
    assert round(scaled_mad_std_ratio(ids), 12) \
        == EXPECTED_SCALED_MAD_STD_RATIO
    assert EXPECTED_STD >= 0.0


def test_closure_report_identifier_mad_below_equal_above_exact():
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


def test_closure_report_identifier_mad_within_beyond_exact():
    ids = identifier_stream()
    assert within_mad_count(ids) == EXPECTED_WITHIN_MAD_COUNT
    assert within_scaled_count(ids) == EXPECTED_WITHIN_SCALED_COUNT
    assert len(beyond_list(ids)) == EXPECTED_BEYOND_COUNT
    assert beyond_list(ids) == EXPECTED_BEYOND
    assert EXPECTED_BEYOND == sorted(EXPECTED_BEYOND)
    assert EXPECTED_WITHIN_MAD_COUNT <= EXPECTED_DISTINCT
    assert EXPECTED_WITHIN_SCALED_COUNT <= EXPECTED_DISTINCT
    assert EXPECTED_BEYOND_COUNT <= EXPECTED_DISTINCT


def test_closure_report_identifier_mad_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_closure_report_identifier_mad_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_mad_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_closure_report_identifier_mad_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_mad_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert ranked_bottom(ids) == [("C", 1), ("b", 1), ("a", 2),
                                  ("c", 3)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == 1.75
    assert r(median_freq(ids)) == 1.5
    assert r(mad(ids)) == 0.5
    assert r(scaled_mad(ids)) == 0.7413
    assert r(mean_abs_dev_median(ids)) == 0.75
    assert r(mean_abs_dev_mean(ids)) == 0.75
    assert r(pop_std(ids)) == r(math.sqrt(0.6875))
    assert r(mad_med_ratio(ids)) == r(0.5 / 1.5)
    assert r(scaled_mad_med_ratio(ids)) == r(0.7413 / 1.5)
    assert r(scaled_mad_std_ratio(ids)) == r(
        scaled_mad(ids) / pop_std(ids))
    assert below_list(ids) == ["C", "b"]
    assert equal_count(ids) == 0
    assert above_list(ids) == ["a", "c"]
    assert within_mad_count(ids) == 3
    assert within_scaled_count(ids) == 3
    assert beyond_list(ids) == []
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    spike = ["a", "b", "c", "d"] + ["e"] * 10
    assert r(mean_freq(spike)) == 2.8
    assert r(median_freq(spike)) == 1.0
    assert r(mad(spike)) == 0.0
    assert r(scaled_mad(spike)) == 0.0
    assert r(mean_abs_dev_median(spike)) == 1.8
    assert r(mean_abs_dev_mean(spike)) == 2.88
    assert r(pop_std(spike)) == 3.6
    assert mad_med_ratio(spike) == 0.0
    assert scaled_mad_med_ratio(spike) == 0.0
    assert scaled_mad_std_ratio(spike) == 0.0
    assert below_list(spike) == []
    assert equal_count(spike) == 4
    assert above_list(spike) == ["e"]
    assert within_mad_count(spike) == 4
    assert within_scaled_count(spike) == 4
    assert beyond_list(spike) == ["e"]
    assert mean_freq([]) == 0.0
    assert median_freq([]) == 0.0
    assert mad([]) == 0.0
    assert scaled_mad([]) == 0.0
    assert mean_abs_dev_median([]) == 0.0
    assert mean_abs_dev_mean([]) == 0.0
    assert pop_std([]) == 0.0
    assert mad_med_ratio([]) == 0.0
    assert scaled_mad_med_ratio([]) == 0.0
    assert scaled_mad_std_ratio([]) == 0.0
    assert below_list([]) == []
    assert equal_count([]) == 0
    assert above_list([]) == []
    assert within_mad_count([]) == 0
    assert within_scaled_count([]) == 0
    assert beyond_list([]) == []
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert r(mean_freq(equal)) == 1.0
    assert r(median_freq(equal)) == 1.0
    assert r(mad(equal)) == 0.0
    assert r(scaled_mad(equal)) == 0.0
    assert r(mean_abs_dev_median(equal)) == 0.0
    assert r(mean_abs_dev_mean(equal)) == 0.0
    assert r(pop_std(equal)) == 0.0
    assert mad_med_ratio(equal) == 0.0
    assert scaled_mad_med_ratio(equal) == 0.0
    assert scaled_mad_std_ratio(equal) == 0.0
    assert below_list(equal) == []
    assert equal_count(equal) == 3
    assert above_list(equal) == []
    assert within_mad_count(equal) == 3
    assert within_scaled_count(equal) == 3
    assert beyond_list(equal) == []
    single = ["a", "a"]
    assert r(mean_freq(single)) == 2.0
    assert r(median_freq(single)) == 2.0
    assert r(mad(single)) == 0.0
    assert equal_count(single) == 1
    assert beyond_list(single) == []


def test_closure_report_identifier_mad_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
