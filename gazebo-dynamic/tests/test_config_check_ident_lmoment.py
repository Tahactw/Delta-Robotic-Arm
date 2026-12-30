"""Static parity contract (#4905): scripts/config_check.py
identifier-lmoment profile vs documented
identifier-lmoment anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; sort frequencies ascending x_(1) <= ... <= x_(n);
unbiased probability-weighted moments
b_r = (1/n) * sum_i [C(i-1,r)/C(n-1,r)] * x_(i) for r in
[0,1,2,3], i 1-indexed, b_r = 0.0 if n <= r (b_0 = mu);
L1 = b0, L2 = 2*b1 - b0, L3 = 6*b2 - 6*b1 + b0,
L4 = 20*b3 - 30*b2 + 12*b1 - b0; tau = L2/L1, tau3 = L3/L2,
tau4 = L4/L2 (each 0.0 if its denominator is 0); also
L2/mu, L3/mu, L4/mu (0.0 if mu==0), mu-L2, mu+L2; bands
f_i < mu-L2, mu-L2 <= f_i < mu, mu <= f_i < mu+L2,
f_i >= mu+L2 with exact comparisons before rounding, empty
lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, mu/median/population std,
b0-b3, L1-L4, tau/tau3/tau4, L-ratios to mu, mu-L2/mu+L2,
band counts and sorted lists, top-1/top-5/top-10 frequency
shares (sum of largest k frequencies / N, k capped at n;
0.0 if N==0), top-10 identifiers ranked by frequency
descending with identifier ascending tie-break including
frequency, bottom-10 identifiers ranked by frequency
ascending with identifier ascending tie-break including
frequency, full frequency-of-frequencies distribution,
first/last identifiers, a SHA-256 digest of the ordered
identifier stream, and documented ``identifier-lmoment``
anchors in repo Markdown docs (exact empty set; no
occurrence). Floats and top shares are rounded to 12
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

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 4.26624804248
EXPECTED_PWM = [4.106060606061, 3.001561415684, 2.458454776775, 2.116596608315]
EXPECTED_LMOMENTS = [4.106060606061, 1.897062225306, 0.847420772612, 0.490965245181]
EXPECTED_TAU = [0.462015154503, 0.446701621753, 0.258802920975]
EXPECTED_L_RATIOS_MU = [0.462015154503, 0.206382918791, 0.11957087152]
EXPECTED_MU_MINUS_L2 = 2.208998380754
EXPECTED_MU_PLUS_L2 = 6.003122831367
EXPECTED_BANDS = {'below_mu_minus_l2': ['ArgumentParser',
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
 'mu_minus_l2_to_mu': ['Report',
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
 'mu_to_mu_plus_l2': ['bounds',
                      'c',
                      'caps',
                      'checks',
                      'close',
                      'default',
                      'dict',
                      'doc_seeds',
                      'efforts',
                      'elem',
                      'get',
                      'print',
                      'read_text',
                      'sdf',
                      'sdf_seeds',
                      'seeds_match',
                      'self',
                      'tag',
                      'torque',
                      'type'],
 'at_least_mu_plus_l2': ['ParseError',
                         'Path',
                         'add',
                         'add_argument',
                         'args',
                         'belt_default',
                         'book',
                         'doc',
                         'exc',
                         'float',
                         'group',
                         'int',
                         'list',
                         'overrides',
                         'parser',
                         'report',
                         'root',
                         'search_one',
                         'seed_default',
                         'str',
                         'suction',
                         'text']}
EXPECTED_BAND_COUNTS = {'below_mu_minus_l2': 63, 'mu_minus_l2_to_mu': 27, 'mu_to_mu_plus_l2': 20, 'at_least_mu_plus_l2': 22}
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


def pwm(vals, r):
    n = len(vals)
    if n == 0 or n <= r:
        return 0.0
    xs = sorted(vals)
    return sum(
        (math.comb(i, r) / math.comb(n - 1, r)) * xs[i]
        for i in range(n)) / n


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["below_mu_minus_l2", "mu_minus_l2_to_mu",
                 "mu_to_mu_plus_l2", "at_least_mu_plus_l2"]
    if n == 0:
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "pwm": [0.0, 0.0, 0.0, 0.0],
            "lmoments": [0.0, 0.0, 0.0, 0.0],
            "tau": [0.0, 0.0, 0.0],
            "l_ratios_mu": [0.0, 0.0, 0.0],
            "mu_minus_l2": 0.0, "mu_plus_l2": 0.0,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    b = [pwm(vals, r) for r in range(4)]
    lm = [b[0], 2 * b[1] - b[0], 6 * b[2] - 6 * b[1] + b[0],
          20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]]
    tau = [lm[1] / lm[0] if lm[0] != 0 else 0.0,
           lm[2] / lm[1] if lm[1] != 0 else 0.0,
           lm[3] / lm[1] if lm[1] != 0 else 0.0]
    ratios = [x / mu if mu != 0 else 0.0 for x in lm[1:]]
    lo = mu - lm[1]
    hi = mu + lm[1]
    bands = {
        "below_mu_minus_l2": sorted(
            x for x, f in freq.items() if f < lo),
        "mu_minus_l2_to_mu": sorted(
            x for x, f in freq.items() if lo <= f < mu),
        "mu_to_mu_plus_l2": sorted(
            x for x, f in freq.items() if mu <= f < hi),
        "at_least_mu_plus_l2": sorted(
            x for x, f in freq.items() if f >= hi),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "pwm": b, "lmoments": lm, "tau": tau,
        "l_ratios_mu": ratios,
        "mu_minus_l2": lo, "mu_plus_l2": hi,
        "bands": bands,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "pwm": [round(v, 12) for v in p["pwm"]],
        "lmoments": [round(v, 12) for v in p["lmoments"]],
        "tau": [round(v, 12) for v in p["tau"]],
        "l_ratios_mu": [round(v, 12)
                        for v in p["l_ratios_mu"]],
        "mu_minus_l2": round(p["mu_minus_l2"], 12),
        "mu_plus_l2": round(p["mu_plus_l2"], 12),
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
        out += re.findall(r"config_check identifier-lmoment",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-lmoment", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_lmoment_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_lmoment_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_lmoment_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_lmoment_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD
    assert EXPECTED_PWM[0] == EXPECTED_MEAN
    assert EXPECTED_LMOMENTS[0] == EXPECTED_MEAN


def test_config_check_identifier_lmoment_pwm_exact():
    p = rounded_profile(identifier_stream())
    assert p["pwm"] == EXPECTED_PWM
    assert len(EXPECTED_PWM) == 4


def test_config_check_identifier_lmoment_lmoments_exact():
    p = rounded_profile(identifier_stream())
    assert p["lmoments"] == EXPECTED_LMOMENTS
    assert len(EXPECTED_LMOMENTS) == 4


def test_config_check_identifier_lmoment_tau_exact():
    p = rounded_profile(identifier_stream())
    assert p["tau"] == EXPECTED_TAU
    assert p["l_ratios_mu"] == EXPECTED_L_RATIOS_MU
    assert p["mu_minus_l2"] == EXPECTED_MU_MINUS_L2
    assert p["mu_plus_l2"] == EXPECTED_MU_PLUS_L2


def test_config_check_identifier_lmoment_bands_low_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["below_mu_minus_l2"] \
        == EXPECTED_BANDS["below_mu_minus_l2"]
    assert p["bands"]["mu_minus_l2_to_mu"] \
        == EXPECTED_BANDS["mu_minus_l2_to_mu"]


def test_config_check_identifier_lmoment_bands_high_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["mu_to_mu_plus_l2"] \
        == EXPECTED_BANDS["mu_to_mu_plus_l2"]
    assert p["bands"]["at_least_mu_plus_l2"] \
        == EXPECTED_BANDS["at_least_mu_plus_l2"]
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_lmoment_band_partition():
    keys = ["below_mu_minus_l2", "mu_minus_l2_to_mu",
            "mu_to_mu_plus_l2", "at_least_mu_plus_l2"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in keys:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_lmoment_ordering_exact():
    assert EXPECTED_LMOMENTS[1] >= 0.0
    assert EXPECTED_MU_MINUS_L2 <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MU_PLUS_L2
    assert EXPECTED_STD >= 0.0
    assert -1.0 <= EXPECTED_TAU[1] <= 1.0
    assert -1.0 <= EXPECTED_TAU[2] <= 1.0


def test_config_check_identifier_lmoment_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_lmoment_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_lmoment_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_lmoment_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_lmoment_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["pwm"] == [1.75, r(7 / 6), r(11 / 12), 0.75]
    assert p["lmoments"] == [1.75, r(7 / 12), 0.25, -0.25]
    assert p["tau"] == [r(1 / 3), r(3 / 7), r(-3 / 7)]
    assert p["l_ratios_mu"] == [r(1 / 3), r(1 / 7), r(-1 / 7)]
    assert p["mu_minus_l2"] == r(7 / 6)
    assert p["mu_plus_l2"] == r(7 / 3)
    assert p["bands"]["below_mu_minus_l2"] == ["C", "b"]
    assert p["bands"]["mu_minus_l2_to_mu"] == []
    assert p["bands"]["mu_to_mu_plus_l2"] == ["a"]
    assert p["bands"]["at_least_mu_plus_l2"] == ["c"]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3).
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0
    assert p["median"] == 3.0
    assert p["pwm"] == [4.0, 3.0, 2.5, 2.2]
    assert p["lmoments"] == [4.0, 2.0, 1.0, 1.0]
    assert p["tau"] == [0.5, 0.5, 0.5]
    assert p["l_ratios_mu"] == [0.5, 0.25, 0.25]
    assert p["mu_minus_l2"] == 2.0
    assert p["mu_plus_l2"] == 6.0
    assert p["bands"]["below_mu_minus_l2"] == ["a"]
    assert p["bands"]["mu_minus_l2_to_mu"] == ["b", "c"]
    assert p["bands"]["mu_to_mu_plus_l2"] == ["d"]
    assert p["bands"]["at_least_mu_plus_l2"] == ["e"]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0
    assert p["pwm"] == [0.0] * 4
    assert p["lmoments"] == [0.0] * 4
    assert p["tau"] == [0.0] * 3
    assert p["l_ratios_mu"] == [0.0] * 3
    assert p["mu_minus_l2"] == 0.0
    assert p["mu_plus_l2"] == 0.0
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier: b_r = 0.0 for r >= n.
    p = rounded_profile(["a", "a"])
    assert p["pwm"] == [2.0, 0.0, 0.0, 0.0]
    assert p["lmoments"] == [2.0, -2.0, 2.0, -2.0]
    assert p["tau"] == [-1.0, -1.0, 1.0]
    assert p["mu_minus_l2"] == 4.0
    assert p["mu_plus_l2"] == 0.0


def test_config_check_identifier_lmoment_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
