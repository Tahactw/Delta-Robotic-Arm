"""Static parity contract (#4485): scripts/config_check.py identifier-gini
distribution/gini vs documented identifier-gini anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; with
n distinct identifiers, N total identifiers and distinct-identifier
frequencies x_1 <= ... <= x_n sorted ascending, the Gini coefficient
G = (2 * sum(i * x_i for i in 1..n)) / (n * N) - (n + 1) / n, and
G = 0.0 when n <= 1 or N == 0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each, mean
and median frequency, Gini coefficient, share of total identifiers
held by the top 1, top 5 and top 10 distinct identifiers (frequency
descending, identifier ascending tie-break), top-10 identifiers,
full frequency-of-frequencies distribution, first/last identifiers,
a SHA-256 digest of the ordered identifier stream, and documented
``identifier-gini`` anchors in repo Markdown docs (exact empty set;
no occurrence). Mean, Gini and shares are rounded to 12 decimals.
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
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
EXPECTED_GINI = 0.458515039696
EXPECTED_TOP1_SHARE = 0.049815498155
EXPECTED_TOP5_SHARE = 0.19557195572
EXPECTED_TOP10_SHARE = 0.291512915129
EXPECTED_TOP10 = [('report', 27), ('float', 22), ('str', 21), ('text', 19), ('add', 17), ('int', 14), ('group', 11), ('ParseError', 9), ('Path', 9), ('args', 9)]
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


def gini_coefficient(ids):
    xs = sorted(frequencies(ids).values())
    n = len(xs)
    total = sum(xs)
    if n <= 1 or total == 0:
        return 0.0
    weighted = sum((i + 1) * x for i, x in enumerate(xs))
    return round((2 * weighted) / (n * total) - (n + 1) / n, 12)


def top_share(ids, k):
    return round(sum(f for _, f in ranked(ids)[:k]) / len(ids), 12)


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-gini", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-gini", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_gini_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_gini_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_gini_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_gini_mean_exact():
    ids = identifier_stream()
    assert round(len(ids) / len(set(ids)), 12) == EXPECTED_MEAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_gini_median_exact():
    freq = frequencies(identifier_stream())
    assert statistics.median(freq.values()) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_gini_value_exact():
    assert gini_coefficient(identifier_stream()) == EXPECTED_GINI
    assert 0.0 <= EXPECTED_GINI < 1.0


def test_config_check_identifier_gini_top_shares_exact():
    ids = identifier_stream()
    assert top_share(ids, 1) == EXPECTED_TOP1_SHARE
    assert top_share(ids, 5) == EXPECTED_TOP5_SHARE
    assert top_share(ids, 10) == EXPECTED_TOP10_SHARE
    assert EXPECTED_TOP1_SHARE <= EXPECTED_TOP5_SHARE
    assert EXPECTED_TOP5_SHARE <= EXPECTED_TOP10_SHARE <= 1.0


def test_config_check_identifier_gini_top10_exact():
    assert ranked(identifier_stream())[:10] == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert EXPECTED_TOP10[0][1] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_gini_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_gini_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    xs = [1, 1, 2, 3]
    expected = round((2 * sum((i + 1) * x
                              for i, x in enumerate(xs)))
                     / (4 * 7) - 5 / 4, 12)
    assert gini_coefficient(ids) == expected
    assert top_share(ids, 1) == round(3 / 7, 12)
    assert gini_coefficient(["x"]) == 0.0
    assert gini_coefficient(["a", "b", "c"]) == 0.0


def test_config_check_identifier_gini_consistency():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert statistics.median(freq.values()) == EXPECTED_MEDIAN
    assert round(sum(f for _, f in EXPECTED_TOP10)
                 / EXPECTED_TOTAL, 12) == EXPECTED_TOP10_SHARE
    assert EXPECTED_TOP10 == sorted(
        EXPECTED_TOP10, key=lambda kv: (-kv[1], kv[0]))


def test_config_check_identifier_gini_first_last_digest_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
