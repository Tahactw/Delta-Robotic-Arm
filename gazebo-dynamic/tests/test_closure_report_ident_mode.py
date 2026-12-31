"""Static parity contract (#4964): scripts/closure_report.py
identifier-mode profile vs documented
identifier-mode anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; let c(v) = number of distinct identifiers with
f_i == v over observed frequencies v; modal values maximize
c(v), primary mode m is the smallest modal value (0 if
n==0), antimodal values minimize c(v), primary antimode a
is the smallest antimodal value (0 if n==0); also modal /
antimode counts c(m)/c(a), shares c(m)/n and c(a)/n (0.0 if
n==0), numbers of modal/antimodal values, sorted lists with
f_i == m and f_i == a, counts and sorted lists with f_i < m,
f_i == m, f_i > m, and m-mu, m-median, a-mu, m/a, m/mu,
a/mu, c(m)/c(a), (m-a)/mu, m/(mu+median), each ratio 0.0 if
its denominator is 0, exact comparisons before rounding,
empty lists if n==0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at
each, mu/median/population std, mode/antimode profile and
derived values above, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 identifiers ranked by frequency descending
with identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-mode`` anchors in repo
Markdown docs (exact set; no anchors invented).
Floats and top shares are rounded to 12 decimals. Stdlib
only; target script is parsed as text, never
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
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_MEAN = 3.382352941176
EXPECTED_MEDIAN = 2.0
EXPECTED_STD = 3.741772982411
EXPECTED_MODAL_VALUES = [1]
EXPECTED_ANTIMODAL_VALUES = [10, 11, 12, 15, 18, 26]
EXPECTED_MODE = 1
EXPECTED_ANTIMODE = 10
EXPECTED_MODE_COUNT = 35
EXPECTED_ANTIMODE_COUNT = 1
EXPECTED_MODE_LIST = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_ANTIMODE_LIST = ['print']
EXPECTED_BANDS = {'below_mode': [],
 'at_mode': ['ArgumentParser',
             'DictReader',
             'OSError',
             '__doc__',
             '__file__',
             '__name__',
             'abspath',
             'action',
             'append',
             'argparse',
             'ceil',
             'description',
             'dirname',
             'encoding',
             'exc',
             'exit',
             'floor',
             'format',
             'get',
             'group',
             'hashlib',
             'help',
             'hexdigest',
             'items',
             'iter',
             'join',
             'md5',
             'nargs',
             'newline',
             'parse_args',
             're',
             'read',
             'search',
             'strip',
             'update'],
 'above_mode': ['COLUMN',
                'ValueError',
                'abs',
                'add_argument',
                'args',
                'argv',
                'basename',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'dict',
                'digest',
                'digests',
                'fail_mm',
                'fieldnames',
                'file',
                'file_digest',
                'float',
                'glob',
                'handle',
                'header',
                'here',
                'high',
                'int',
                'len',
                'line',
                'list',
                'low',
                'main',
                'match',
                'math',
                'max',
                'open',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'pattern',
                'pct',
                'percentile',
                'print',
                'rank',
                'raw',
                'read_closure',
                'reader',
                'report',
                'row',
                'seed_label',
                'seen',
                'self_test',
                'sorted',
                'stats',
                'stderr',
                'str',
                'sum',
                'summarize',
                'sys',
                't',
                'thresholds',
                'type',
                'v',
                'values',
                'warn_mm',
                'worst']}
EXPECTED_BAND_COUNTS = {'below_mode': 0, 'at_mode': 35, 'above_mode': 67}
EXPECTED_DERIVED = [0.343137254902,
 0.009803921569,
 -2.382352941176,
 -1.0,
 6.617647058824,
 0.1,
 0.295652173913,
 2.95652173913,
 35.0,
 -2.660869565217,
 0.185792349727]
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26),
 (2, 'values', 18),
 (3, 'stats', 15),
 (4, 'str', 12),
 (5, 'float', 11),
 (6, 'print', 10),
 (7, 'ordered', 8),
 (8, 'os', 8),
 (9, 'digest', 7),
 (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'DictReader', 1),
 (3, 'OSError', 1),
 (4, '__doc__', 1),
 (5, '__file__', 1),
 (6, '__name__', 1),
 (7, 'abspath', 1),
 (8, 'action', 1),
 (9, 'append', 1),
 (10, 'argparse', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 35,
 2: 23,
 3: 15,
 4: 7,
 5: 6,
 6: 3,
 7: 5,
 8: 2,
 10: 1,
 11: 1,
 12: 1,
 15: 1,
 18: 1,
 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "6f0aba7c9bdaed5893f805c4c0391a23101233eadb82e43a4edea870c0c37dc1")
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
        elif isinstance(node, (ast.FunctionDef,
                               ast.AsyncFunctionDef,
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


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["below_mode", "at_mode", "above_mode"]
    if n == 0:
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "modal_values": [], "antimodal_values": [],
            "mode": 0, "antimode": 0,
            "mode_count": 0, "antimode_count": 0,
            "mode_list": [], "antimode_list": [],
            "bands": {k: [] for k in band_keys},
            "derived": [0.0] * 11,
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    fof = Counter(vals)
    cmax = max(fof.values())
    cmin = min(fof.values())
    modal = sorted(v for v, c in fof.items() if c == cmax)
    antimodal = sorted(v for v, c in fof.items() if c == cmin)
    m = modal[0]
    a = antimodal[0]
    cm = fof[m]
    ca = fof[a]
    derived = [
        cm / n, ca / n, m - mu, m - med, a - mu,
        m / a if a != 0 else 0.0,
        m / mu if mu != 0 else 0.0,
        a / mu if mu != 0 else 0.0,
        cm / ca if ca != 0 else 0.0,
        (m - a) / mu if mu != 0 else 0.0,
        m / (mu + med) if (mu + med) != 0 else 0.0,
    ]
    bands = {
        "below_mode": sorted(
            x for x, f in freq.items() if f < m),
        "at_mode": sorted(
            x for x, f in freq.items() if f == m),
        "above_mode": sorted(
            x for x, f in freq.items() if f > m),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "modal_values": modal, "antimodal_values": antimodal,
        "mode": m, "antimode": a,
        "mode_count": cm, "antimode_count": ca,
        "mode_list": bands["at_mode"],
        "antimode_list": sorted(
            x for x, f in freq.items() if f == a),
        "bands": bands, "derived": derived,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "modal_values": p["modal_values"],
        "antimodal_values": p["antimodal_values"],
        "mode": p["mode"], "antimode": p["antimode"],
        "mode_count": p["mode_count"],
        "antimode_count": p["antimode_count"],
        "mode_list": p["mode_list"],
        "antimode_list": p["antimode_list"],
        "bands": p["bands"],
        "derived": [round(v, 12) for v in p["derived"]],
    }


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
            for r, (ident, f)
            in enumerate(ranked_bottom(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-mode",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mode", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_mode_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_mode_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_mode_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_mode_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD


def test_closure_report_identifier_mode_core_exact():
    p = rounded_profile(identifier_stream())
    assert p["modal_values"] == EXPECTED_MODAL_VALUES
    assert p["antimodal_values"] == EXPECTED_ANTIMODAL_VALUES
    assert p["mode"] == EXPECTED_MODE
    assert p["antimode"] == EXPECTED_ANTIMODE
    assert p["mode_count"] == EXPECTED_MODE_COUNT
    assert p["antimode_count"] == EXPECTED_ANTIMODE_COUNT
    assert len(EXPECTED_MODAL_VALUES) >= 1
    assert len(EXPECTED_ANTIMODAL_VALUES) >= 1
    assert EXPECTED_MODE == min(EXPECTED_MODAL_VALUES)
    assert EXPECTED_ANTIMODE == min(EXPECTED_ANTIMODAL_VALUES)


def test_closure_report_identifier_mode_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["derived"] == EXPECTED_DERIVED
    assert len(EXPECTED_DERIVED) == 11
    # derived[0]/[1] are modal/antimode shares c(m)/n, c(a)/n.
    assert EXPECTED_DERIVED[0] == round(
        EXPECTED_MODE_COUNT / EXPECTED_DISTINCT, 12)
    assert EXPECTED_DERIVED[1] == round(
        EXPECTED_ANTIMODE_COUNT / EXPECTED_DISTINCT, 12)


def test_closure_report_identifier_mode_lists_exact():
    p = rounded_profile(identifier_stream())
    assert p["mode_list"] == EXPECTED_MODE_LIST
    assert p["antimode_list"] == EXPECTED_ANTIMODE_LIST
    assert len(EXPECTED_MODE_LIST) == EXPECTED_MODE_COUNT
    assert len(EXPECTED_ANTIMODE_LIST) \
        == EXPECTED_ANTIMODE_COUNT
    assert EXPECTED_MODE_LIST == sorted(EXPECTED_MODE_LIST)
    assert EXPECTED_ANTIMODE_LIST \
        == sorted(EXPECTED_ANTIMODE_LIST)


def test_closure_report_identifier_mode_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS
    assert EXPECTED_BANDS["at_mode"] == EXPECTED_MODE_LIST


def test_closure_report_identifier_mode_band_partition():
    keys = ["below_mode", "at_mode", "above_mode"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_closure_report_identifier_mode_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MODE
    assert EXPECTED_MODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_ANTIMODE
    assert EXPECTED_ANTIMODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MODE_COUNT >= EXPECTED_ANTIMODE_COUNT
    assert 0.0 < EXPECTED_DERIVED[0] <= 1.0
    assert 0.0 < EXPECTED_DERIVED[1] <= 1.0
    assert EXPECTED_DERIVED[0] >= EXPECTED_DERIVED[1]


def test_closure_report_identifier_mode_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_closure_report_identifier_mode_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_mode_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_closure_report_identifier_mode_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL
    fof = EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert fof[EXPECTED_MODE] == EXPECTED_MODE_COUNT
    assert fof[EXPECTED_ANTIMODE] == EXPECTED_ANTIMODE_COUNT
    assert EXPECTED_MODE_COUNT == max(fof.values())
    assert EXPECTED_ANTIMODE_COUNT == min(fof.values())


def test_closure_report_identifier_mode_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["modal_values"] == [1]
    assert p["antimodal_values"] == [2, 3]
    assert p["mode"] == 1 and p["antimode"] == 2
    assert p["mode_count"] == 2 and p["antimode_count"] == 1
    assert p["mode_list"] == ["C", "b"]
    assert p["antimode_list"] == ["a"]
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["C", "b"],
                          "above_mode": ["a", "c"]}
    assert p["derived"] == [0.5, 0.25, -0.75, -0.5, 0.25,
                            0.5, r(4 / 7), r(8 / 7), 2.0,
                            r(-4 / 7), r(4 / 13)]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # every c(v) is 1, so all values are modal and antimodal.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0 and p["median"] == 3.0
    assert p["std"] == r(math.sqrt(10.0))
    assert p["modal_values"] == [1, 2, 3, 4, 10]
    assert p["antimodal_values"] == [1, 2, 3, 4, 10]
    assert p["mode"] == 1 and p["antimode"] == 1
    assert p["mode_count"] == 1 and p["antimode_count"] == 1
    assert p["mode_list"] == ["a"]
    assert p["antimode_list"] == ["a"]
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["a"],
                          "above_mode": ["b", "c", "d", "e"]}
    assert p["derived"] == [0.2, 0.2, -3.0, -2.0, -3.0,
                            1.0, 0.25, 0.25, 1.0, 0.0,
                            r(1 / 7)]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0
    assert p["modal_values"] == []
    assert p["antimodal_values"] == []
    assert p["mode"] == 0 and p["antimode"] == 0
    assert p["mode_count"] == 0 and p["antimode_count"] == 0
    assert p["mode_list"] == [] and p["antimode_list"] == []
    assert all(v == [] for v in p["bands"].values())
    assert p["derived"] == [0.0] * 11
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert p["modal_values"] == [2]
    assert p["antimodal_values"] == [2]
    assert p["mode"] == 2 and p["antimode"] == 2
    assert p["mode_count"] == 1 and p["antimode_count"] == 1
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["a"],
                          "above_mode": []}
    assert p["derived"] == [1.0, 1.0, 0.0, 0.0, 0.0,
                            1.0, 1.0, 1.0, 1.0, 0.0, 0.5]


def test_closure_report_identifier_mode_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
