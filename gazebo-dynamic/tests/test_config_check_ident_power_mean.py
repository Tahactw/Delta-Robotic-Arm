"""Static parity contract (#4875): scripts/config_check.py
identifier-power-mean profile vs documented
identifier-power-mean anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; power mean M(p) = ((1/n)*sum(f_i**p))**(1/p) for p in
[-3, -2, -1, -0.5, 0.5, 1, 2, 3] and M(0) = geometric mean
exp((1/n)*sum(ln f_i)), all 0.0 if n==0; ratios M(p)/mu for
each p in [-3,-2,-1,-0.5,0,0.5,1,2,3] (0.0 if mu==0);
successive increments M(next p)-M(p) in that p order and
M(3)-M(-3); bands f_i < M(-1), M(-1) <= f_i < M(0),
M(0) <= f_i < mu, mu <= f_i < M(2), f_i >= M(2) with exact
comparisons before rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, mu/median/population std,
each M(p), ratios, increments, M(3)-M(-3), band counts and
sorted lists, top-1/top-5/top-10 frequency shares (sum of
largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-power-mean`` anchors in
repo Markdown docs (exact empty set; no occurrence). Floats,
ratios, increments and top shares are rounded to 12
decimals. Stdlib only; target script is parsed as text,
never imported/executed.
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
P_ORDER = [-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3]

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 4.26624804248
EXPECTED_POWER_MEANS = {'-3': 1.542044351945,
 '-2': 1.760400357401,
 '-1': 2.149742148397,
 '-0.5': 2.454077004142,
 '0': 2.865300075453,
 '0.5': 3.409851292439,
 '1': 4.106060606061,
 '2': 5.921199714636,
 '3': 8.010717957493}
EXPECTED_RATIOS = {'-3': 0.375553237005,
 '-2': 0.428732190363,
 '-1': 0.523553438355,
 '-0.5': 0.597671890308,
 '0': 0.697822158597,
 '0.5': 0.830443488196,
 '1': 1.0,
 '2': 1.442063399136,
 '3': 1.950949760865}
EXPECTED_INCREMENTS = [0.218356005456, 0.389341790996, 0.304334855745, 0.411223071311, 0.544551216986, 0.696209313621, 1.815139108575, 2.089518242857]
EXPECTED_RANGE = 6.468673605548
EXPECTED_BANDS = {'below_m_minus1': ['ArgumentParser',
                    'ET',
                    'Exception',
                    'I',
                    'Match',
                    'OSError',
                    'ValueError',
                    '__doc__',
                    '__file__',
                    '__name__',
                    'a',
                    'abs',
                    'action',
                    'append',
                    'argparse',
                    'argv',
                    'b',
                    'belt',
                    'belt_mm',
                    'bool',
                    'dataclass',
                    'default_factory',
                    'description',
                    'detail',
                    'dumps',
                    'e',
                    'encoding',
                    'ensure_ascii',
                    'exit',
                    'field',
                    'findtext',
                    'flags',
                    'fromstring',
                    'indent',
                    'isfinite',
                    'iter',
                    'len',
                    'main',
                    'math',
                    'name',
                    'parent',
                    'parse_args',
                    'parse_readme',
                    'parse_run_sh',
                    'parse_runbook',
                    'parse_world',
                    'pattern',
                    'property',
                    'resolve',
                    'run_checks',
                    's',
                    'search',
                    'seed',
                    'seed_values',
                    'set',
                    'splitlines',
                    'status',
                    'strict',
                    'strip',
                    'sum',
                    'sys',
                    'tuple',
                    'what'],
 'm_minus1_to_m0': [],
 'm0_to_mu': ['Report',
              'TOL',
              'all',
              'book_seeds',
              'check',
              'defaults',
              'failed',
              'failures',
              'floats',
              'help',
              'high',
              'json',
              'low',
              'match',
              'object',
              'path',
              'plugin',
              're',
              'readme',
              'run_sh',
              'runbook',
              'sorted',
              'track_bounds',
              'value',
              'values',
              'warnings',
              'world'],
 'mu_to_m2': ['caps',
              'close',
              'default',
              'dict',
              'doc_seeds',
              'efforts',
              'elem',
              'get',
              'print',
              'sdf',
              'sdf_seeds',
              'tag',
              'type'],
 'at_least_m2': ['ParseError',
                 'Path',
                 'add',
                 'add_argument',
                 'args',
                 'belt_default',
                 'book',
                 'bounds',
                 'c',
                 'checks',
                 'doc',
                 'exc',
                 'float',
                 'group',
                 'int',
                 'list',
                 'overrides',
                 'parser',
                 'read_text',
                 'report',
                 'root',
                 'search_one',
                 'seed_default',
                 'seeds_match',
                 'self',
                 'str',
                 'suction',
                 'text',
                 'torque']}
EXPECTED_BAND_COUNTS = {'below_m_minus1': 63, 'm_minus1_to_m0': 0, 'm0_to_mu': 27, 'mu_to_m2': 13, 'at_least_m2': 29}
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


def power_mean(vals, p):
    if not vals:
        return 0.0
    n = len(vals)
    if p == 0:
        return math.exp(sum(math.log(f) for f in vals) / n)
    return ((sum(f ** p for f in vals) / n) ** (1 / p))


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["below_m_minus1", "m_minus1_to_m0",
                 "m0_to_mu", "mu_to_m2", "at_least_m2"]
    if n == 0:
        means = {str(p): 0.0 for p in P_ORDER}
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "power_means": means,
            "ratios": {str(p): 0.0 for p in P_ORDER},
            "increments": [0.0] * (len(P_ORDER) - 1),
            "range": 0.0,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    means = {str(p): power_mean(vals, p) for p in P_ORDER}
    ratios = {
        str(p): (means[str(p)] / mu if mu != 0 else 0.0)
        for p in P_ORDER
    }
    increments = [
        means[str(P_ORDER[i + 1])] - means[str(P_ORDER[i])]
        for i in range(len(P_ORDER) - 1)
    ]
    m_minus1 = means["-1"]
    m0 = means["0"]
    m2 = means["2"]
    bands = {
        "below_m_minus1": sorted(
            x for x, f in freq.items() if f < m_minus1),
        "m_minus1_to_m0": sorted(
            x for x, f in freq.items() if m_minus1 <= f < m0),
        "m0_to_mu": sorted(
            x for x, f in freq.items() if m0 <= f < mu),
        "mu_to_m2": sorted(
            x for x, f in freq.items() if mu <= f < m2),
        "at_least_m2": sorted(
            x for x, f in freq.items() if f >= m2),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "power_means": means, "ratios": ratios,
        "increments": increments,
        "range": means["3"] - means["-3"],
        "bands": bands,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "power_means": {k: round(v, 12)
                        for k, v in p["power_means"].items()},
        "ratios": {k: round(v, 12)
                   for k, v in p["ratios"].items()},
        "increments": [round(v, 12) for v in p["increments"]],
        "range": round(p["range"], 12),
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
        out += re.findall(r"config_check identifier-power-mean",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-power-mean", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_power_mean_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_power_mean_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_power_mean_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_power_mean_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD
    assert EXPECTED_POWER_MEANS["1"] == EXPECTED_MEAN


def test_config_check_identifier_power_means_exact():
    p = rounded_profile(identifier_stream())
    assert p["power_means"] == EXPECTED_POWER_MEANS
    assert list(EXPECTED_POWER_MEANS) == [str(x) for x in P_ORDER]


def test_config_check_identifier_power_mean_ratios_exact():
    p = rounded_profile(identifier_stream())
    assert p["ratios"] == EXPECTED_RATIOS
    assert list(EXPECTED_RATIOS) == [str(x) for x in P_ORDER]


def test_config_check_identifier_power_mean_increments_exact():
    p = rounded_profile(identifier_stream())
    assert p["increments"] == EXPECTED_INCREMENTS
    assert len(EXPECTED_INCREMENTS) == len(P_ORDER) - 1
    assert p["range"] == EXPECTED_RANGE


def test_config_check_identifier_power_mean_bands_low_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["below_m_minus1"] \
        == EXPECTED_BANDS["below_m_minus1"]
    assert p["bands"]["m_minus1_to_m0"] \
        == EXPECTED_BANDS["m_minus1_to_m0"]
    assert p["bands"]["m0_to_mu"] == EXPECTED_BANDS["m0_to_mu"]


def test_config_check_identifier_power_mean_bands_high_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["mu_to_m2"] == EXPECTED_BANDS["mu_to_m2"]
    assert p["bands"]["at_least_m2"] \
        == EXPECTED_BANDS["at_least_m2"]
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_power_mean_band_partition():
    keys = ["below_m_minus1", "m_minus1_to_m0", "m0_to_mu",
            "mu_to_m2", "at_least_m2"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in keys:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_power_mean_ordering_exact():
    vals = [EXPECTED_POWER_MEANS[str(p)] for p in P_ORDER]
    assert vals == sorted(vals)
    assert EXPECTED_MIN_FREQUENCY <= vals[0]
    assert vals[-1] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_STD >= 0.0
    assert all(x >= 0.0 for x in EXPECTED_INCREMENTS)


def test_config_check_identifier_power_mean_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_power_mean_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_power_mean_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_power_mean_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_power_mean_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    vals = [2, 1, 1, 3]
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    for order in P_ORDER:
        if order == 0:
            expect = math.exp(
                sum(math.log(f) for f in vals) / 4)
        else:
            expect = ((sum(f ** order for f in vals) / 4)
                      ** (1 / order))
        assert p["power_means"][str(order)] == r(expect)
        assert p["ratios"][str(order)] == r(expect / 1.75)
    assert p["power_means"]["-1"] == r(4 / (1 / 2 + 1 + 1 + 1 / 3))
    assert p["power_means"]["0"] == r(6 ** 0.25)
    assert p["power_means"]["2"] == r(math.sqrt(15 / 4))
    assert p["bands"]["below_m_minus1"] == ["C", "b"]
    assert p["bands"]["m_minus1_to_m0"] == []
    assert p["bands"]["m0_to_mu"] == []
    assert p["bands"]["mu_to_m2"] == []
    assert p["bands"]["at_least_m2"] == ["a", "c"]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3).
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0
    assert p["median"] == 3.0
    assert p["power_means"]["-1"] == r(
        5 / (1 + 1 / 2 + 1 / 3 + 1 / 4 + 1 / 10))
    assert p["power_means"]["0"] == r(240 ** 0.2)
    assert p["power_means"]["1"] == 4.0
    assert p["power_means"]["2"] == r(math.sqrt(26.0))
    assert p["bands"]["below_m_minus1"] == ["a", "b"]
    assert p["bands"]["m_minus1_to_m0"] == []
    assert p["bands"]["m0_to_mu"] == ["c"]
    assert p["bands"]["mu_to_m2"] == ["d"]
    assert p["bands"]["at_least_m2"] == ["e"]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0 and p["range"] == 0.0
    assert all(v == 0.0 for v in p["power_means"].values())
    assert all(v == 0.0 for v in p["ratios"].values())
    assert p["increments"] == [0.0] * (len(P_ORDER) - 1)
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert all(v == 2.0 for v in p["power_means"].values())
    assert all(v == 1.0 for v in p["ratios"].values())
    assert p["increments"] == [0.0] * (len(P_ORDER) - 1)
    assert p["range"] == 0.0
    assert p["bands"]["at_least_m2"] == ["a"]


def test_config_check_identifier_power_mean_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
