"""Static parity contract (#4935): scripts/config_check.py
identifier-midrange profile vs documented
identifier-midrange anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; fmin = minimum f_i, fmax = maximum f_i (both 0 if
n==0), midrange M = (fmin+fmax)/2, range R = fmax-fmin,
half-range H = R/2; also M-mu, M-median, R/mu, M/mu, H/mu,
R/(fmax+fmin), M/(mu+median) (each ratio 0.0 if its
denominator is 0), mu-H, mu+H, M-H, M+H; counts and sorted
lists with f_i < M, f_i == M, f_i > M, and with
|f_i-M| <= H/2 vs |f_i-M| > H/2, exact comparisons before
rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, mu/median/population std,
fmin/fmax/M/R/H and derived values above, band counts and
sorted lists, top-1/top-5/top-10 frequency shares (sum of
largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-midrange`` anchors in
repo Markdown docs (exact empty set; no occurrence).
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 4.26624804248
EXPECTED_MIDRANGE = 14.0
EXPECTED_RANGE = 26
EXPECTED_HALF_RANGE = 13.0
EXPECTED_DERIVED = [9.893939393939, 11.0, 6.332103321033, 3.409594095941, 3.166051660517, 0.928571428571, 1.970149253731, -8.893939393939, 17.106060606061, 1.0, 27.0]
EXPECTED_BANDS = {'below_midrange': ['ArgumentParser',
                    'ET',
                    'Exception',
                    'I',
                    'Match',
                    'OSError',
                    'ParseError',
                    'Path',
                    'Report',
                    'TOL',
                    'ValueError',
                    '__doc__',
                    '__file__',
                    '__name__',
                    'a',
                    'abs',
                    'action',
                    'add_argument',
                    'all',
                    'append',
                    'argparse',
                    'args',
                    'argv',
                    'b',
                    'belt',
                    'belt_default',
                    'belt_mm',
                    'book',
                    'book_seeds',
                    'bool',
                    'bounds',
                    'c',
                    'caps',
                    'check',
                    'checks',
                    'close',
                    'dataclass',
                    'default',
                    'default_factory',
                    'defaults',
                    'description',
                    'detail',
                    'dict',
                    'doc',
                    'doc_seeds',
                    'dumps',
                    'e',
                    'efforts',
                    'elem',
                    'encoding',
                    'ensure_ascii',
                    'exc',
                    'exit',
                    'failed',
                    'failures',
                    'field',
                    'findtext',
                    'flags',
                    'floats',
                    'fromstring',
                    'get',
                    'group',
                    'help',
                    'high',
                    'indent',
                    'isfinite',
                    'iter',
                    'json',
                    'len',
                    'list',
                    'low',
                    'main',
                    'match',
                    'math',
                    'name',
                    'object',
                    'overrides',
                    'parent',
                    'parse_args',
                    'parse_readme',
                    'parse_run_sh',
                    'parse_runbook',
                    'parse_world',
                    'parser',
                    'path',
                    'pattern',
                    'plugin',
                    'print',
                    'property',
                    're',
                    'read_text',
                    'readme',
                    'resolve',
                    'root',
                    'run_checks',
                    'run_sh',
                    'runbook',
                    's',
                    'sdf',
                    'sdf_seeds',
                    'search',
                    'search_one',
                    'seed',
                    'seed_default',
                    'seed_values',
                    'seeds_match',
                    'self',
                    'set',
                    'sorted',
                    'splitlines',
                    'status',
                    'strict',
                    'strip',
                    'suction',
                    'sum',
                    'sys',
                    'tag',
                    'torque',
                    'track_bounds',
                    'tuple',
                    'type',
                    'value',
                    'values',
                    'warnings',
                    'what',
                    'world'],
 'at_midrange': ['int'],
 'above_midrange': ['add', 'float', 'report', 'str', 'text'],
 'within_half_half_range': ['ParseError',
                            'Path',
                            'add',
                            'args',
                            'belt_default',
                            'group',
                            'int',
                            'list',
                            'parser',
                            'root',
                            'search_one',
                            'seed_default',
                            'text'],
 'beyond_half_half_range': ['ArgumentParser',
                            'ET',
                            'Exception',
                            'I',
                            'Match',
                            'OSError',
                            'Report',
                            'TOL',
                            'ValueError',
                            '__doc__',
                            '__file__',
                            '__name__',
                            'a',
                            'abs',
                            'action',
                            'add_argument',
                            'all',
                            'append',
                            'argparse',
                            'argv',
                            'b',
                            'belt',
                            'belt_mm',
                            'book',
                            'book_seeds',
                            'bool',
                            'bounds',
                            'c',
                            'caps',
                            'check',
                            'checks',
                            'close',
                            'dataclass',
                            'default',
                            'default_factory',
                            'defaults',
                            'description',
                            'detail',
                            'dict',
                            'doc',
                            'doc_seeds',
                            'dumps',
                            'e',
                            'efforts',
                            'elem',
                            'encoding',
                            'ensure_ascii',
                            'exc',
                            'exit',
                            'failed',
                            'failures',
                            'field',
                            'findtext',
                            'flags',
                            'float',
                            'floats',
                            'fromstring',
                            'get',
                            'help',
                            'high',
                            'indent',
                            'isfinite',
                            'iter',
                            'json',
                            'len',
                            'low',
                            'main',
                            'match',
                            'math',
                            'name',
                            'object',
                            'overrides',
                            'parent',
                            'parse_args',
                            'parse_readme',
                            'parse_run_sh',
                            'parse_runbook',
                            'parse_world',
                            'path',
                            'pattern',
                            'plugin',
                            'print',
                            'property',
                            're',
                            'read_text',
                            'readme',
                            'report',
                            'resolve',
                            'run_checks',
                            'run_sh',
                            'runbook',
                            's',
                            'sdf',
                            'sdf_seeds',
                            'search',
                            'seed',
                            'seed_values',
                            'seeds_match',
                            'self',
                            'set',
                            'sorted',
                            'splitlines',
                            'status',
                            'str',
                            'strict',
                            'strip',
                            'suction',
                            'sum',
                            'sys',
                            'tag',
                            'torque',
                            'track_bounds',
                            'tuple',
                            'type',
                            'value',
                            'values',
                            'warnings',
                            'what',
                            'world']}
EXPECTED_BAND_COUNTS = {'below_midrange': 126, 'at_midrange': 1, 'above_midrange': 5, 'within_half_half_range': 13, 'beyond_half_half_range': 119}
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
    band_keys = ["below_midrange", "at_midrange",
                 "above_midrange", "within_half_half_range",
                 "beyond_half_half_range"]
    if n == 0:
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "fmin": 0, "fmax": 0, "midrange": 0.0,
            "range": 0.0, "half_range": 0.0,
            "derived": [0.0] * 11,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    fmin = min(vals)
    fmax = max(vals)
    mid = (fmin + fmax) / 2
    rng = fmax - fmin
    half = rng / 2
    derived = [
        mid - mu, mid - med,
        rng / mu if mu != 0 else 0.0,
        mid / mu if mu != 0 else 0.0,
        half / mu if mu != 0 else 0.0,
        rng / (fmax + fmin) if (fmax + fmin) != 0 else 0.0,
        mid / (mu + med) if (mu + med) != 0 else 0.0,
        mu - half, mu + half, mid - half, mid + half,
    ]
    bands = {
        "below_midrange": sorted(
            x for x, f in freq.items() if f < mid),
        "at_midrange": sorted(
            x for x, f in freq.items() if f == mid),
        "above_midrange": sorted(
            x for x, f in freq.items() if f > mid),
        "within_half_half_range": sorted(
            x for x, f in freq.items()
            if abs(f - mid) <= half / 2),
        "beyond_half_half_range": sorted(
            x for x, f in freq.items()
            if abs(f - mid) > half / 2),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "fmin": fmin, "fmax": fmax, "midrange": mid,
        "range": rng, "half_range": half,
        "derived": derived, "bands": bands,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "fmin": p["fmin"], "fmax": p["fmax"],
        "midrange": round(p["midrange"], 12),
        "range": round(p["range"], 12),
        "half_range": round(p["half_range"], 12),
        "derived": [round(v, 12) for v in p["derived"]],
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
        out += re.findall(r"config_check identifier-midrange",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-midrange", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_midrange_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_midrange_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_midrange_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_midrange_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD
    assert p["fmin"] == EXPECTED_MIN_FREQUENCY
    assert p["fmax"] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_midrange_core_exact():
    p = rounded_profile(identifier_stream())
    assert p["midrange"] == EXPECTED_MIDRANGE
    assert p["range"] == EXPECTED_RANGE
    assert p["half_range"] == EXPECTED_HALF_RANGE
    assert EXPECTED_MIDRANGE == round(
        (EXPECTED_MIN_FREQUENCY
         + EXPECTED_MAX_FREQUENCY) / 2, 12)


def test_config_check_identifier_midrange_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["derived"] == EXPECTED_DERIVED
    assert len(EXPECTED_DERIVED) == 11


def test_config_check_identifier_midrange_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["below_midrange"] \
        == EXPECTED_BANDS["below_midrange"]
    assert p["bands"]["at_midrange"] \
        == EXPECTED_BANDS["at_midrange"]
    assert p["bands"]["above_midrange"] \
        == EXPECTED_BANDS["above_midrange"]


def test_config_check_identifier_midrange_half_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["within_half_half_range"] \
        == EXPECTED_BANDS["within_half_half_range"]
    assert p["bands"]["beyond_half_half_range"] \
        == EXPECTED_BANDS["beyond_half_half_range"]
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_midrange_band_partition():
    keys = ["below_midrange", "at_midrange",
            "above_midrange"]
    assert list(EXPECTED_BANDS)[:3] == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))
    half = (EXPECTED_BANDS["within_half_half_range"]
            + EXPECTED_BANDS["beyond_half_half_range"])
    assert len(half) == EXPECTED_DISTINCT
    assert len(set(half)) == EXPECTED_DISTINCT


def test_config_check_identifier_midrange_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MIDRANGE
    assert EXPECTED_MIDRANGE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_RANGE >= 0.0
    assert EXPECTED_HALF_RANGE == round(
        EXPECTED_RANGE / 2, 12)
    assert EXPECTED_DERIVED[9] == round(
        EXPECTED_MIN_FREQUENCY, 12)
    assert EXPECTED_DERIVED[10] == round(
        EXPECTED_MAX_FREQUENCY, 12)


def test_config_check_identifier_midrange_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_midrange_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_midrange_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_midrange_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_midrange_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["fmin"] == 1 and p["fmax"] == 3
    assert p["midrange"] == 2.0
    assert p["range"] == 2.0 and p["half_range"] == 1.0
    assert p["derived"] == [0.25, 0.5, r(8 / 7), r(8 / 7),
                            r(4 / 7), 0.5, r(8 / 13),
                            0.75, 2.75, 1.0, 3.0]
    assert p["bands"]["below_midrange"] == ["C", "b"]
    assert p["bands"]["at_midrange"] == ["a"]
    assert p["bands"]["above_midrange"] == ["c"]
    assert p["bands"]["within_half_half_range"] == ["a"]
    assert p["bands"]["beyond_half_half_range"] \
        == ["C", "b", "c"]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3).
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0 and p["median"] == 3.0
    assert p["midrange"] == 5.5
    assert p["range"] == 9.0 and p["half_range"] == 4.5
    assert p["derived"] == [1.5, 2.5, 2.25, 1.375, 1.125,
                            r(9 / 11), r(11 / 14),
                            -0.5, 8.5, 1.0, 10.0]
    assert p["bands"]["below_midrange"] \
        == ["a", "b", "c", "d"]
    assert p["bands"]["at_midrange"] == []
    assert p["bands"]["above_midrange"] == ["e"]
    assert p["bands"]["within_half_half_range"] == ["d"]
    assert p["bands"]["beyond_half_half_range"] \
        == ["a", "b", "c", "e"]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0
    assert p["fmin"] == 0 and p["fmax"] == 0
    assert p["midrange"] == 0.0
    assert p["range"] == 0.0 and p["half_range"] == 0.0
    assert p["derived"] == [0.0] * 11
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert p["midrange"] == 2.0
    assert p["range"] == 0.0 and p["half_range"] == 0.0
    assert p["bands"]["at_midrange"] == ["a"]
    assert p["bands"]["within_half_half_range"] == ["a"]
    assert p["bands"]["beyond_half_half_range"] == []


def test_config_check_identifier_midrange_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
