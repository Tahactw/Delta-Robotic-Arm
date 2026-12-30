"""Static parity contract (#4753): scripts/analyze_results.py
identifier-kurtosis profile vs documented identifier-kurtosis anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, frequencies sorted ascending; median is
type-7 Q(0.5): h=(n-1)*0.5, lo=floor(h), hi=ceil(h),
median=f_(lo+1)+(h-lo)*(f_(hi+1)-f_(lo+1)) 1-based; central moments
population over distinct identifiers m2=(1/n)*sum((f_i-mu)^2),
m4=(1/n)*sum((f_i-mu)^4), population std s=sqrt(m2); Pearson kurtosis
beta2=m4/(m2**2) (0.0 if m2==0); excess kurtosis g2=beta2-3 (0.0 if
m2==0); adjusted Fisher excess kurtosis
G2=((n-1)/((n-2)*(n-3)))*((n+1)*g2+6) (0.0 if n<=3 or m2==0); also
sqrt(beta2) (0.0 if m2==0) and m4/(s**4) recomputed independently
(must equal beta2; 0.0 if s==0); edge n==0:
mu/median/m2/m4/s/beta2/g2/G2/sqrt(beta2) = 0.0):
total/distinct identifiers, maximum/minimum frequency with sorted
identifier lists at each, mean/median/m2/m4/population std/beta2/g2/
G2/sqrt(beta2)/m4/(s**4), counts of distinct identifiers with
frequency below/equal to (exact rational f_i*n==N)/above mu with
sorted lists below and above mu, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n), top-10 identifiers
ranked by frequency descending with identifier ascending tie-break
including frequency, bottom-10 identifiers ranked by frequency
ascending with identifier ascending tie-break including frequency,
full frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-kurtosis`` anchors in repo Markdown docs (exact empty
set; no occurrence). Floats and top shares are rounded to 12 decimals.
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
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['Iterable', 'JSONDecodeError', 'SystemExit', 'ValueError', '__file__', 'absolute', 'all', 'asdict', 'colno', 'dataclass', 'description', 'dumps', 'encoding', 'expanduser', 'extend', 'file', 'glob_module', 'hashlib', 'hexdigest', 'indent', 'isfinite', 'lineno', 'ljust', 'loads', 'lower', 'math', 'max', 'msg', 'nargs', 'parse_args', 'property', 'range', 'read_bytes', 'read_text', 'rstrip', 'search', 'setattr', 'setdefault', 'sha256', 'stderr', 'strict_warnings', 'sys', 'values']
EXPECTED_MEAN = 6.302702702703
EXPECTED_MEDIAN = 3.0
EXPECTED_M2 = 105.011073776479
EXPECTED_M4 = 518476.5284560734
EXPECTED_STD = 10.247491096677
EXPECTED_BETA2 = 47.017431653456
EXPECTED_G2 = 44.017431653456
EXPECTED_G2_ADJ = 45.263813754515
EXPECTED_SQRT_BETA2 = 6.856925816534
EXPECTED_M4_OVER_S4 = 47.017431653456
EXPECTED_BELOW_COUNT = 142
EXPECTED_EQUAL_COUNT = 0
EXPECTED_ABOVE_COUNT = 43
EXPECTED_BELOW = ['ArgumentParser', 'EVENT_FIELDS', 'FINAL_FIELDS', 'FINAL_KEY_RE', 'IGNORECASE', 'Iterable', 'JSONDecodeError', 'OSError', 'REQUIRED_FIELDS', 'SEED_RE', 'Sequence', 'SystemExit', 'ValueError', '__file__', 'absolute', 'action', 'add_argument', 'aggregate', 'all', 'analyze_file', 'any', 'argparse', 'args', 'argv', 'asdict', 'belt', 'bool', 'build_parser', 'by_seed', 'c', 'candidates', 'cell', 'cells', 'colno', 'compile', 'correct', 'cwd', 'dataclass', 'default_factory', 'deficient', 'description', 'digest', 'directory', 'discover_inputs', 'dumps', 'encoding', 'enumerate', 'errors', 'event_colors', 'exc', 'expanduser', 'expected_color', 'extend', 'field', 'file', 'filename_seed', 'final', 'final_entries', 'final_in_correct_box', 'found', 'glob', 'glob_module', 'hashlib', 'headers', 'help', 'hexdigest', 'i', 'in_box', 'indent', 'index', 'inputs', 'is_dir', 'is_file', 'is_number', 'isfinite', 'item', 'items', 'join', 'json', 'key', 'key_color', 'line', 'lineno', 'ljust', 'loads', 'lower', 'main', 'mark_duplicates', 'math', 'max', 'message', 'msg', 'names', 'nargs', 'object', 'p', 'parent', 'parse_args', 'parse_filename_seed', 'parser', 'paths', 'payload', 'pos', 'print', 'property', 'range', 're', 'read_bytes', 'read_text', 'render_text', 'resolve', 'resolved', 'row', 'rows', 'rstrip', 'script_dir', 'search', 'seen', 'seen_cubes', 'seen_final', 'self', 'set', 'setattr', 'setdefault', 'sha256', 'sim_time', 'status', 'stderr', 'strict_warnings', 'sum', 'sys', 'total_counted', 'type', 'unique', 'v', 'valid', 'values', 'verified_percent', 'w', 'warn', 'warnings', 'widths']
EXPECTED_ABOVE = ['EXPECTED_COLORS', 'FileReport', 'Optional', 'Path', '__name__', 'add', 'append', 'color', 'counts', 'cube', 'cube_index', 'cubes', 'data', 'dict', 'duplicate_of', 'entry', 'error', 'event', 'events', 'float', 'fmt', 'get', 'group', 'int', 'is_int', 'isinstance', 'label', 'len', 'lines', 'list', 'match', 'matches', 'name', 'path', 'r', 'report', 'reports', 'seed', 'sorted', 'str', 'summary', 'value', 'verified']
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


def m4(ids):
    return moment(ids, 4)


def pop_std(ids):
    if not frequencies(ids):
        return 0.0
    return math.sqrt(m2(ids))


def beta2(ids):
    if not frequencies(ids) or m2(ids) == 0:
        return 0.0
    return m4(ids) / (m2(ids) ** 2)


def g2(ids):
    if not frequencies(ids) or m2(ids) == 0:
        return 0.0
    return beta2(ids) - 3


def g2_adj(ids):
    n = len(frequencies(ids))
    if n <= 3 or m2(ids) == 0:
        return 0.0
    return ((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2(ids) + 6)


def sqrt_beta2(ids):
    if not frequencies(ids) or m2(ids) == 0:
        return 0.0
    return math.sqrt(beta2(ids))


def m4_over_s4(ids):
    s = pop_std(ids)
    if not frequencies(ids) or s == 0:
        return 0.0
    return m4(ids) / (s ** 4)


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
        out += re.findall(r"analyze_results identifier-kurtosis", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-kurtosis", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_kurtosis_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_kurtosis_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_kurtosis_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_kurtosis_mean_median_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert round(median_freq(ids), 12) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_kurtosis_moments_exact():
    ids = identifier_stream()
    assert round(m2(ids), 12) == EXPECTED_M2
    assert round(m4(ids), 12) == EXPECTED_M4
    assert round(pop_std(ids), 12) == EXPECTED_STD
    assert EXPECTED_M2 >= 0.0
    assert EXPECTED_M4 >= 0.0
    assert EXPECTED_STD == round(math.sqrt(EXPECTED_M2), 12)


def test_analyze_results_identifier_kurtosis_coefficients_exact():
    ids = identifier_stream()
    assert round(beta2(ids), 12) == EXPECTED_BETA2
    assert round(g2(ids), 12) == EXPECTED_G2
    assert round(g2_adj(ids), 12) == EXPECTED_G2_ADJ
    n = EXPECTED_DISTINCT
    if n > 3 and EXPECTED_M2 != 0:
        factor = (n - 1) / ((n - 2) * (n - 3))
        assert EXPECTED_G2_ADJ == round(
            factor * ((n + 1) * g2(ids) + 6), 12)


def test_analyze_results_identifier_kurtosis_derived_exact():
    ids = identifier_stream()
    assert round(sqrt_beta2(ids), 12) == EXPECTED_SQRT_BETA2
    assert round(m4_over_s4(ids), 12) == EXPECTED_M4_OVER_S4
    assert EXPECTED_M4_OVER_S4 == EXPECTED_BETA2
    if EXPECTED_M2 != 0:
        assert EXPECTED_G2 == round(EXPECTED_BETA2 - 3, 12)
        assert EXPECTED_SQRT_BETA2 == round(
            math.sqrt(EXPECTED_BETA2), 12)


def test_analyze_results_identifier_kurtosis_below_equal_above_exact():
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


def test_analyze_results_identifier_kurtosis_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_kurtosis_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_kurtosis_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_kurtosis_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_kurtosis_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    assert ranked_bottom(ids) == [("C", 1), ("b", 1), ("a", 2),
                                  ("c", 3)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == 1.75
    assert r(median_freq(ids)) == 1.5
    assert r(m2(ids)) == 0.6875
    assert r(m4(ids)) == 0.76953125
    assert r(pop_std(ids)) == r(math.sqrt(0.6875))
    assert r(beta2(ids)) == r(0.76953125 / (0.6875 ** 2))
    assert r(g2(ids)) == r(beta2(ids) - 3)
    assert r(g2_adj(ids)) == r(3 * ((5 * g2(ids) + 6) / 2))
    assert r(sqrt_beta2(ids)) == r(math.sqrt(beta2(ids)))
    assert r(m4_over_s4(ids)) == r(beta2(ids))
    assert below_list(ids) == ["C", "b"]
    assert equal_count(ids) == 0
    assert above_list(ids) == ["a", "c"]
    assert [r(x) for x in top_shares(ids)] == [r(3 / 7), r(1.0),
                                               r(1.0)]
    spike = ["a", "b", "c", "d"] + ["e"] * 10
    assert r(mean_freq(spike)) == 2.8
    assert r(median_freq(spike)) == 1.0
    assert r(m2(spike)) == 12.96
    assert r(m4(spike)) == 545.8752
    assert r(pop_std(spike)) == 3.6
    assert r(beta2(spike)) == 3.25
    assert r(g2(spike)) == 0.25
    assert r(g2_adj(spike)) == 5.0
    assert r(sqrt_beta2(spike)) == r(math.sqrt(3.25))
    assert r(m4_over_s4(spike)) == 3.25
    assert below_list(spike) == ["a", "b", "c", "d"]
    assert equal_count(spike) == 0
    assert above_list(spike) == ["e"]
    assert mean_freq([]) == 0.0
    assert median_freq([]) == 0.0
    assert m2([]) == 0.0
    assert m4([]) == 0.0
    assert pop_std([]) == 0.0
    assert beta2([]) == 0.0
    assert g2([]) == 0.0
    assert g2_adj([]) == 0.0
    assert sqrt_beta2([]) == 0.0
    assert m4_over_s4([]) == 0.0
    assert below_list([]) == []
    assert equal_count([]) == 0
    assert above_list([]) == []
    assert top_shares([]) == [0.0, 0.0, 0.0]
    equal = ["a", "b", "c"]
    assert r(mean_freq(equal)) == 1.0
    assert r(median_freq(equal)) == 1.0
    assert r(m2(equal)) == 0.0
    assert r(m4(equal)) == 0.0
    assert r(pop_std(equal)) == 0.0
    assert beta2(equal) == 0.0
    assert g2(equal) == 0.0
    assert g2_adj(equal) == 0.0
    assert sqrt_beta2(equal) == 0.0
    assert m4_over_s4(equal) == 0.0
    assert below_list(equal) == []
    assert equal_count(equal) == 3
    assert above_list(equal) == []
    trio = ["a", "a", "b", "b", "c"]
    assert r(beta2(trio)) == 1.5
    assert r(g2(trio)) == -1.5
    assert g2_adj(trio) == 0.0
    single = ["a", "a"]
    assert r(mean_freq(single)) == 2.0
    assert r(median_freq(single)) == 2.0
    assert beta2(single) == 0.0
    assert g2(single) == 0.0
    assert g2_adj(single) == 0.0
    assert equal_count(single) == 1


def test_analyze_results_identifier_kurtosis_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
