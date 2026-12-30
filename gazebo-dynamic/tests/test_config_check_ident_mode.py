"""Static parity contract (#4965): scripts/config_check.py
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'Exception',
 'I',
 'Match',
 'OSError',
 'ValueError',
 '__doc__',
 '__file__',
 '__name__',
 'abs',
 'argparse',
 'bool',
 'dataclass',
 'default_factory',
 'description',
 'encoding',
 'ensure_ascii',
 'exit',
 'field',
 'fromstring',
 'indent',
 'isfinite',
 'len',
 'math',
 'parse_args',
 'resolve',
 'search',
 'splitlines',
 'strict',
 'strip',
 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 4.26624804248
EXPECTED_MODAL_VALUES = [2]
EXPECTED_ANTIMODAL_VALUES = [11, 14, 17, 19, 21, 22, 27]
EXPECTED_MODE = 2
EXPECTED_ANTIMODE = 11
EXPECTED_MODE_COUNT = 32
EXPECTED_ANTIMODE_COUNT = 1
EXPECTED_MODE_LIST = ['ET',
 'a',
 'action',
 'append',
 'argv',
 'b',
 'belt',
 'belt_mm',
 'detail',
 'dumps',
 'e',
 'findtext',
 'flags',
 'iter',
 'main',
 'name',
 'parent',
 'parse_readme',
 'parse_run_sh',
 'parse_runbook',
 'parse_world',
 'pattern',
 'property',
 'run_checks',
 's',
 'seed',
 'seed_values',
 'set',
 'status',
 'sum',
 'tuple',
 'what']
EXPECTED_ANTIMODE_LIST = ['group']
EXPECTED_BANDS = {'below_mode': ['ArgumentParser',
                'Exception',
                'I',
                'Match',
                'OSError',
                'ValueError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'argparse',
                'bool',
                'dataclass',
                'default_factory',
                'description',
                'encoding',
                'ensure_ascii',
                'exit',
                'field',
                'fromstring',
                'indent',
                'isfinite',
                'len',
                'math',
                'parse_args',
                'resolve',
                'search',
                'splitlines',
                'strict',
                'strip',
                'sys'],
 'at_mode': ['ET',
             'a',
             'action',
             'append',
             'argv',
             'b',
             'belt',
             'belt_mm',
             'detail',
             'dumps',
             'e',
             'findtext',
             'flags',
             'iter',
             'main',
             'name',
             'parent',
             'parse_readme',
             'parse_run_sh',
             'parse_runbook',
             'parse_world',
             'pattern',
             'property',
             'run_checks',
             's',
             'seed',
             'seed_values',
             'set',
             'status',
             'sum',
             'tuple',
             'what'],
 'above_mode': ['ParseError',
                'Path',
                'Report',
                'TOL',
                'add',
                'add_argument',
                'all',
                'args',
                'belt_default',
                'book',
                'book_seeds',
                'bounds',
                'c',
                'caps',
                'check',
                'checks',
                'close',
                'default',
                'defaults',
                'dict',
                'doc',
                'doc_seeds',
                'efforts',
                'elem',
                'exc',
                'failed',
                'failures',
                'float',
                'floats',
                'get',
                'group',
                'help',
                'high',
                'int',
                'json',
                'list',
                'low',
                'match',
                'object',
                'overrides',
                'parser',
                'path',
                'plugin',
                'print',
                're',
                'read_text',
                'readme',
                'report',
                'root',
                'run_sh',
                'runbook',
                'sdf',
                'sdf_seeds',
                'search_one',
                'seed_default',
                'seeds_match',
                'self',
                'sorted',
                'str',
                'suction',
                'tag',
                'text',
                'torque',
                'track_bounds',
                'type',
                'value',
                'values',
                'warnings',
                'world']}
EXPECTED_BAND_COUNTS = {'below_mode': 31, 'at_mode': 32, 'above_mode': 69}
EXPECTED_DERIVED = [0.242424242424,
 0.007575757576,
 -2.106060606061,
 -1.0,
 6.893939393939,
 0.181818181818,
 0.487084870849,
 2.678966789668,
 32.0,
 -2.191881918819,
 0.28144989339]
EXPECTED_TOP_SHARES = [0.049815498155, 0.19557195572, 0.291512915129]
EXPECTED_TOP10 = [(1, 'report', 27),
 (2, 'float', 22),
 (3, 'str', 21),
 (4, 'text', 19),
 (5, 'add', 17),
 (6, 'int', 14),
 (7, 'group', 11),
 (8, 'ParseError', 9),
 (9, 'Path', 9),
 (10, 'args', 9)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'Exception', 1),
 (3, 'I', 1),
 (4, 'Match', 1),
 (5, 'OSError', 1),
 (6, 'ValueError', 1),
 (7, '__doc__', 1),
 (8, '__file__', 1),
 (9, '__name__', 1),
 (10, 'abs', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 31,
 2: 32,
 3: 19,
 4: 8,
 5: 13,
 6: 7,
 7: 6,
 8: 3,
 9: 6,
 11: 1,
 14: 1,
 17: 1,
 19: 1,
 21: 1,
 22: 1,
 27: 1}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "f3e6e5693bd375385646821d627c09c274ce9a964c8f6ce5cf84ef8cfd89a5ff")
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
        out += re.findall(r"config_check identifier-mode",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mode", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_mode_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_mode_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_mode_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_mode_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD


def test_config_check_identifier_mode_core_exact():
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


def test_config_check_identifier_mode_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["derived"] == EXPECTED_DERIVED
    assert len(EXPECTED_DERIVED) == 11
    # derived[0]/[1] are modal/antimode shares c(m)/n, c(a)/n.
    assert EXPECTED_DERIVED[0] == round(
        EXPECTED_MODE_COUNT / EXPECTED_DISTINCT, 12)
    assert EXPECTED_DERIVED[1] == round(
        EXPECTED_ANTIMODE_COUNT / EXPECTED_DISTINCT, 12)


def test_config_check_identifier_mode_lists_exact():
    p = rounded_profile(identifier_stream())
    assert p["mode_list"] == EXPECTED_MODE_LIST
    assert p["antimode_list"] == EXPECTED_ANTIMODE_LIST
    assert len(EXPECTED_MODE_LIST) == EXPECTED_MODE_COUNT
    assert len(EXPECTED_ANTIMODE_LIST) \
        == EXPECTED_ANTIMODE_COUNT
    assert EXPECTED_MODE_LIST == sorted(EXPECTED_MODE_LIST)
    assert EXPECTED_ANTIMODE_LIST \
        == sorted(EXPECTED_ANTIMODE_LIST)


def test_config_check_identifier_mode_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS
    assert EXPECTED_BANDS["at_mode"] == EXPECTED_MODE_LIST


def test_config_check_identifier_mode_band_partition():
    keys = ["below_mode", "at_mode", "above_mode"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_mode_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MODE
    assert EXPECTED_MODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_ANTIMODE
    assert EXPECTED_ANTIMODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MODE_COUNT >= EXPECTED_ANTIMODE_COUNT
    assert 0.0 < EXPECTED_DERIVED[0] <= 1.0
    assert 0.0 < EXPECTED_DERIVED[1] <= 1.0
    assert EXPECTED_DERIVED[0] >= EXPECTED_DERIVED[1]


def test_config_check_identifier_mode_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_mode_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_mode_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_mode_distribution():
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


def test_config_check_identifier_mode_probes():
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


def test_config_check_identifier_mode_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
