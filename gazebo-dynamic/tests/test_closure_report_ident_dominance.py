"""Static parity contract (#4994): scripts/closure_report.py
identifier-dominance profile vs documented
identifier-dominance anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, p_i = f_i/N (0.0 if
N==0), mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual; dominance indices are Berger-Parker
d = fmax/N, Simpson lambda = sum(p_i^2), Gini-Simpson
1-lambda, inverse Simpson 1/lambda, Brillouin
HB = (ln(N!) - sum(ln(f_i!)))/N using math.lgamma, Margalef
(n-1)/ln(N), Menhinick n/sqrt(N), McIntosh
U = sqrt(sum(f_i^2)) and McIntosh diversity
(N-U)/(N-sqrt(N)); each index is 0.0 if its denominator is 0
or undefined, with Margalef and McIntosh diversity 0.0 when
N<=1; also d/mu, lambda*n, HB/ln(n) (0.0 when n<=1),
(1-lambda)/d, U/N and U/sqrt(N), each ratio 0.0 if its
denominator is 0; counts and sorted identifier lists with
f_i > mu, f_i == mu and f_i < mu use exact comparisons
before rounding, empty lists if n==0): total/distinct
identifiers, maximum/minimum frequency with sorted
identifier lists at each, the 18 pinned index/derived values
in the order [d, lambda, 1-lambda, 1/lambda, HB, Margalef,
Menhinick, U, McIntosh diversity, mu, median, population
std, d/mu, lambda*n, HB/ln(n), (1-lambda)/d, U/N,
U/sqrt(N)], mean-band counts and sorted lists, top-1/top-5/
top-10 frequency shares (sum of largest k frequencies / N,
k capped at n; 0.0 if N==0), top-10 identifiers ranked by
frequency descending with identifier ascending tie-break
including frequency, bottom-10 identifiers ranked by
frequency ascending with identifier ascending tie-break
including frequency, full frequency-of-frequencies
distribution, first/last identifiers, a SHA-256 digest of
the ordered identifier stream, and documented
``identifier-dominance`` anchors in repo Markdown docs
(exact set; no anchors invented). Floats and top shares are
rounded to 12 decimals. Stdlib only; target script is parsed
as text, never imported/executed.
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
EXPECTED_INDICES = [0.075362318841,
 0.021802142407,
 0.978197857593,
 45.867052023121,
 3.824204499097,
 17.284030511624,
 5.491495400993,
 50.9411425078,
 0.900844343586,
 3.382352941176,
 2.0,
 3.741772982411,
 0.022281033396,
 2.22381852552,
 0.826859887287,
 12.979933110368,
 0.14765548553,
 2.742578919637]
EXPECTED_BANDS = {'above_mean': ['COLUMN',
                'ValueError',
                'add_argument',
                'args',
                'basename',
                'digest',
                'fail_mm',
                'float',
                'handle',
                'int',
                'len',
                'list',
                'low',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'print',
                'rank',
                'reader',
                'seed_label',
                'seen',
                'stats',
                'str',
                't',
                'thresholds',
                'values',
                'worst'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'DictReader',
                'OSError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'abspath',
                'action',
                'append',
                'argparse',
                'argv',
                'ceil',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'description',
                'dict',
                'digests',
                'dirname',
                'encoding',
                'exc',
                'exit',
                'fieldnames',
                'file',
                'file_digest',
                'floor',
                'format',
                'get',
                'glob',
                'group',
                'hashlib',
                'header',
                'help',
                'here',
                'hexdigest',
                'high',
                'items',
                'iter',
                'join',
                'line',
                'main',
                'match',
                'math',
                'max',
                'md5',
                'nargs',
                'newline',
                'open',
                'parse_args',
                'pattern',
                'pct',
                'percentile',
                'raw',
                're',
                'read',
                'read_closure',
                'report',
                'row',
                'search',
                'self_test',
                'sorted',
                'stderr',
                'strip',
                'sum',
                'summarize',
                'sys',
                'type',
                'update',
                'v',
                'warn_mm']}
EXPECTED_BAND_COUNTS = {'above_mean': 29, 'at_mean': 0, 'below_mean': 73}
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
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "indices": [0.0] * 18,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    d = max(vals) / total
    lam = sum((f / total) ** 2 for f in vals)
    gini = 1.0 - lam
    inv = 1.0 / lam if lam != 0 else 0.0
    hb = (math.lgamma(total + 1)
          - sum(math.lgamma(f + 1) for f in vals)) / total
    margalef = ((n - 1) / math.log(total)
                if total > 1 else 0.0)
    menhinick = n / math.sqrt(total)
    u = math.sqrt(sum(f * f for f in vals))
    mcintosh = ((total - u) / (total - math.sqrt(total))
                if total > 1 else 0.0)
    indices = [
        d, lam, gini, inv, hb, margalef, menhinick, u,
        mcintosh, mu, med, std,
        d / mu if mu != 0 else 0.0,
        lam * n,
        hb / math.log(n) if n > 1 else 0.0,
        gini / d if d != 0 else 0.0,
        u / total,
        u / math.sqrt(total),
    ]
    # Exact mean comparisons: f_i vs mu == total/n, compared
    # as f_i*n vs total with integers, before any rounding.
    bands = {
        "above_mean": sorted(
            x for x, f in freq.items() if f * n > total),
        "at_mean": sorted(
            x for x, f in freq.items() if f * n == total),
        "below_mean": sorted(
            x for x, f in freq.items() if f * n < total),
    }
    return {"indices": indices, "bands": bands}


def rounded_profile(ids):
    p = profile(ids)
    return {
        "indices": [round(v, 12) for v in p["indices"]],
        "bands": p["bands"],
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
        out += re.findall(r"closure_report identifier-dominance",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-dominance", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_dominance_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_dominance_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_dominance_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_dominance_indices_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 18


def test_closure_report_identifier_dominance_core_identities():
    (d, lam, gini, inv, hb, margalef, menhinick, u,
     mcintosh, mu, med, std) = EXPECTED_INDICES[:12]
    assert d == round(
        EXPECTED_MAX_FREQUENCY / EXPECTED_TOTAL, 12)
    assert gini == round(1.0 - lam, 12) or abs(
        gini - (1.0 - lam)) < 2e-12
    assert inv == round(1.0 / lam, 12) or abs(
        inv - 1.0 / lam) < 1e-9
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert menhinick == round(
        EXPECTED_DISTINCT / math.sqrt(EXPECTED_TOTAL), 12)
    assert margalef == round(
        (EXPECTED_DISTINCT - 1)
        / math.log(EXPECTED_TOTAL), 12)
    assert mcintosh == round(
        (EXPECTED_TOTAL - u)
        / (EXPECTED_TOTAL - math.sqrt(EXPECTED_TOTAL)), 12) \
        or abs(mcintosh - (EXPECTED_TOTAL - u)
               / (EXPECTED_TOTAL
                  - math.sqrt(EXPECTED_TOTAL))) < 1e-9
    assert 0.0 < d <= 1.0
    assert 0.0 < lam <= 1.0
    assert hb >= 0.0 and std >= 0.0 and med > 0.0


def test_closure_report_identifier_dominance_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"][12:] == EXPECTED_INDICES[12:]
    d, lam, gini = EXPECTED_INDICES[0], EXPECTED_INDICES[1], \
        EXPECTED_INDICES[2]
    hb, u, mu = EXPECTED_INDICES[4], EXPECTED_INDICES[7], \
        EXPECTED_INDICES[9]
    assert EXPECTED_INDICES[12] == round(d / mu, 12) or abs(
        EXPECTED_INDICES[12] - d / mu) < 1e-9
    assert EXPECTED_INDICES[13] == round(
        lam * EXPECTED_DISTINCT, 12) or abs(
        EXPECTED_INDICES[13]
        - lam * EXPECTED_DISTINCT) < 1e-9
    assert EXPECTED_INDICES[15] == round(gini / d, 12) or abs(
        EXPECTED_INDICES[15] - gini / d) < 1e-9
    assert EXPECTED_INDICES[16] == round(
        u / EXPECTED_TOTAL, 12) or abs(
        EXPECTED_INDICES[16] - u / EXPECTED_TOTAL) < 1e-9
    assert EXPECTED_INDICES[17] == round(
        u / math.sqrt(EXPECTED_TOTAL), 12) or abs(
        EXPECTED_INDICES[17]
        - u / math.sqrt(EXPECTED_TOTAL)) < 1e-9


def test_closure_report_identifier_dominance_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_closure_report_identifier_dominance_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_closure_report_identifier_dominance_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_closure_report_identifier_dominance_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[10]
    assert EXPECTED_INDICES[10] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[9]
    assert EXPECTED_INDICES[9] <= EXPECTED_MAX_FREQUENCY
    assert 0.0 < EXPECTED_INDICES[0] <= 1.0
    assert 0.0 <= EXPECTED_INDICES[2] < 1.0
    assert EXPECTED_INDICES[3] >= 1.0
    assert EXPECTED_INDICES[8] >= 0.0


def test_closure_report_identifier_dominance_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)
    assert shares[0] == EXPECTED_INDICES[0]


def test_closure_report_identifier_dominance_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_dominance_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_closure_report_identifier_dominance_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_dominance_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["indices"] == [
        0.428571428571, 0.30612244898, 0.69387755102,
        3.266666666667, 0.862893530182, 1.541695027109,
        1.511857892037, 3.872983346207, 0.718152975906,
        1.75, 1.5, 0.829156197589, 0.244897959184,
        1.224489795918, 0.622446108405, 1.619047619048,
        0.553283335172, 1.463850109423]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["indices"] == [
        0.5, 0.325, 0.675, 3.076923076923, 1.078412170377,
        1.335232802781, 1.11803398875, 11.401754250991,
        0.553730102485, 4.0, 3.0, 3.162277660168, 0.125,
        1.625, 0.67005515531, 1.35, 0.57008771255,
        2.549509756796]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge.
    p = rounded_profile([])
    assert p["indices"] == [0.0] * 18
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier, N=2.
    p = rounded_profile(["a", "a"])
    assert p["indices"] == [
        1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.707106781187, 2.0,
        0.0, 2.0, 2.0, 0.0, 0.5, 1.0, 0.0, 0.0, 1.0,
        1.414213562373]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    # Single identifier, N=1: Margalef/McIntosh are 0.0.
    p = rounded_profile(["a"])
    assert p["indices"] == [
        1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0,
        1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]


def test_closure_report_identifier_dominance_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
