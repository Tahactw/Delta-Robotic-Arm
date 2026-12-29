"""Static parity contract (#4515): scripts/config_check.py identifier-zipf
rank-frequency/zipf vs documented identifier-zipf anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, distinct identifiers ranked
by frequency descending with identifier ascending tie-break, rank
r = 1..n; Zipf log-log OLS with x_r = ln(r), y_r = ln(frequency of
rank-r identifier), slope b = sum((x-mean_x)(y-mean_y)) /
sum((x-mean_x)^2), intercept a = mean_y - b*mean_x, Zipf exponent
s = -b, Pearson r_xy and R^2 as specified in the ticket, with its
edge cases): total/distinct identifiers, maximum/minimum frequency
with sorted identifier lists at each, mean and median frequency,
slope, intercept, exponent, Pearson r_xy, R^2, top-10 ranked
identifiers with rank, frequency and predicted frequency
exp(a + b*ln(rank)), predicted frequency at rank n, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-zipf`` anchors in repo Markdown docs (exact empty set;
no occurrence). Mean, slope, intercept, exponent, Pearson, R^2 and
predicted frequencies are rounded to 12 decimals. Stdlib only;
target script is parsed as text, never imported/executed.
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_SLOPE = -0.821066396035
EXPECTED_INTERCEPT = 4.261617174663
EXPECTED_EXPONENT = 0.821066396035
EXPECTED_PEARSON = -0.945311256041
EXPECTED_R2 = 0.893613370797
EXPECTED_TOP10 = [(1, 'report', 27, 70.924588208402), (2, 'float', 22, 40.144976618064), (3, 'str', 21, 28.777203891414), (4, 'text', 19, 22.722996190395), (5, 'add', 17, 18.918906921687), (6, 'int', 14, 16.288570812135), (7, 'group', 11, 14.352092373427), (8, 'ParseError', 9, 12.861747580054), (9, 'Path', 9, 11.676168797408), (10, 'args', 9, 10.708544035233)]
EXPECTED_PREDICTED_AT_N = 1.287255712301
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


def zipf_profile(ids):
    freq = frequencies(ids)
    order = ranked(ids)
    n = len(order)
    total = len(ids)
    if n <= 1:
        b = 0.0
        a = math.log(max(freq.values())) if total > 0 else 0.0
        return a, b, -b, 0.0, 1.0
    xs = [math.log(r) for r in range(1, n + 1)]
    ys = [math.log(f) for _, f in order]
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    sxx = sum((x - mean_x) ** 2 for x in xs)
    syy = sum((y - mean_y) ** 2 for y in ys)
    sxy = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    if sxx == 0:
        b = 0.0
        a = math.log(max(freq.values())) if total > 0 else 0.0
    else:
        b = sxy / sxx
        a = mean_y - b * mean_x
    r_xy = 0.0 if sxx == 0 or syy == 0 else sxy / math.sqrt(sxx * syy)
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    if syy == 0:
        r2 = 1.0 if ss_res == 0 else 0.0
    else:
        r2 = 1 - ss_res / syy
    return a, b, -b, r_xy, r2


def rounded_profile(ids):
    a, b, s, r_xy, r2 = zipf_profile(ids)
    return (round(a, 12), round(b, 12), round(s, 12),
            round(r_xy, 12), round(r2, 12))


def top10(ids):
    a, b, _, _, _ = zipf_profile(ids)
    return [(r + 1, ident, f, round(math.exp(a + b * math.log(r + 1)), 12))
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-zipf", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-zipf", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_zipf_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_zipf_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_zipf_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_zipf_mean_exact():
    ids = identifier_stream()
    assert round(len(ids) / len(set(ids)), 12) == EXPECTED_MEAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_zipf_median_exact():
    freq = frequencies(identifier_stream())
    assert statistics.median(freq.values()) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_zipf_regression_exact():
    a, b, s, r_xy, r2 = rounded_profile(identifier_stream())
    assert b == EXPECTED_SLOPE
    assert a == EXPECTED_INTERCEPT
    assert s == EXPECTED_EXPONENT
    assert round(-EXPECTED_SLOPE, 12) == EXPECTED_EXPONENT


def test_config_check_identifier_zipf_pearson_r2_exact():
    _, _, _, r_xy, r2 = rounded_profile(identifier_stream())
    assert r_xy == EXPECTED_PEARSON
    assert r2 == EXPECTED_R2
    assert -1.0 <= EXPECTED_PEARSON <= 1.0
    assert EXPECTED_R2 <= 1.0


def test_config_check_identifier_zipf_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_zipf_predicted_at_n_exact():
    ids = identifier_stream()
    a, b, _, _, _ = zipf_profile(ids)
    predicted = round(math.exp(a + b * math.log(len(set(ids)))), 12)
    assert predicted == EXPECTED_PREDICTED_AT_N
    assert EXPECTED_PREDICTED_AT_N > 0


def test_config_check_identifier_zipf_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_zipf_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    a, b, s, r_xy, r2 = zipf_profile(ids)
    xs = [math.log(r) for r in range(1, 5)]
    ys = [math.log(f) for f in (3, 2, 1, 1)]
    mean_x = sum(xs) / 4
    mean_y = sum(ys) / 4
    expected_b = (sum((x - mean_x) * (y - mean_y)
                      for x, y in zip(xs, ys))
                  / sum((x - mean_x) ** 2 for x in xs))
    assert b == expected_b
    assert a == mean_y - expected_b * mean_x
    assert s == -b
    assert -1.0 <= r_xy <= 1.0
    assert r2 <= 1.0
    assert zipf_profile(["x", "x"]) == (math.log(2), 0.0, -0.0, 0.0, 1.0)
    assert zipf_profile(["a", "b", "c"])[3] == 0.0
    assert zipf_profile(["a", "b", "c"])[4] == 1.0


def test_config_check_identifier_zipf_first_last_digest_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
