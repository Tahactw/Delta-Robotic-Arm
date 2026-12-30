"""Static parity contract (#5025): scripts/config_check.py
identifier-richness profile vs documented
identifier-richness anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count (S_obs), N = total
identifiers, f_i = frequency of distinct identifier i,
F_k = number of distinct identifiers with f_i == k,
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual; richness estimators are
Chao1 = n + F_1^2/(2*F_2), using the bias-corrected form
when F_2==0, Chao1-BC = n + F_1*(F_1-1)/(2*(F_2+1)),
first-order jackknife = n + F_1*(N-1)/N, second-order
jackknife = n + F_1*(2*N-3)/N - F_2*(N-2)^2/(N*(N-1)),
Good-Turing coverage C = 1 - F_1/N, and ACE with rare
identifiers f_i<=10, S_rare, S_abund = n - S_rare,
N_rare = sum f_i over rare, C_ace = 1 - F_1/N_rare,
gamma2 = max(S_rare/C_ace * sum(k*(k-1)*F_k, k=1..10)
 / (N_rare*(N_rare-1)) - 1, 0) and
ACE = S_abund + S_rare/C_ace + F_1/C_ace*gamma2; each
estimator is 0.0 if its denominator is 0 or undefined
(N<=1 for jackknife2, N_rare<=1 or C_ace==0 for the
gamma2 term, C_ace==0 for ACE); also Chao1/n, Chao1-BC/n,
jackknife1/n, jackknife2/n, ACE/n, F_1/n, F_2/n and
(Chao1-n)/n, each ratio 0.0 if its denominator is 0;
counts and sorted identifier lists with f_i > mu,
f_i == mu and f_i < mu use exact comparisons before
rounding, empty lists if n==0): total/distinct
identifiers, maximum/minimum frequency with sorted
identifier lists at each, the 25 pinned values in the
order [Chao1, Chao1-BC, jackknife1, jackknife2, C, ACE,
S_rare, S_abund, N_rare, C_ace, gamma2, F_1, F_2, F_3,
mu, median, population std, Chao1/n, Chao1-BC/n,
jackknife1/n, jackknife2/n, ACE/n, F_1/n, F_2/n,
(Chao1-n)/n], mean-band counts and sorted lists,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-richness`` anchors in
repo Markdown docs (exact set; no anchors invented).
Floats and top shares are rounded to 12 decimals; integer
counts stay exact. Stdlib only; target script is parsed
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
EXPECTED_INDICES = [147.015625,
 146.090909090909,
 162.942804428044,
 162.005425923021,
 0.942804428044,
 151.601829268293,
 125,
 7,
 411,
 0.924574209246,
 0.280487804878,
 31,
 32,
 19,
 4.106060606061,
 3.0,
 4.26624804248,
 1.113754734848,
 1.106749311295,
 1.234415185061,
 1.22731383275,
 1.148498706578,
 0.234848484848,
 0.242424242424,
 0.113754734848]
EXPECTED_BANDS = {'above_mean': ['ParseError',
                'Path',
                'add',
                'add_argument',
                'args',
                'belt_default',
                'book',
                'bounds',
                'c',
                'caps',
                'checks',
                'close',
                'default',
                'dict',
                'doc',
                'doc_seeds',
                'efforts',
                'elem',
                'exc',
                'float',
                'get',
                'group',
                'int',
                'list',
                'overrides',
                'parser',
                'print',
                'read_text',
                'report',
                'root',
                'sdf',
                'sdf_seeds',
                'search_one',
                'seed_default',
                'seeds_match',
                'self',
                'str',
                'suction',
                'tag',
                'text',
                'torque',
                'type'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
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
                'all',
                'append',
                'argparse',
                'argv',
                'b',
                'belt',
                'belt_mm',
                'book_seeds',
                'bool',
                'check',
                'dataclass',
                'default_factory',
                'defaults',
                'description',
                'detail',
                'dumps',
                'e',
                'encoding',
                'ensure_ascii',
                'exit',
                'failed',
                'failures',
                'field',
                'findtext',
                'flags',
                'floats',
                'fromstring',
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
                'parent',
                'parse_args',
                'parse_readme',
                'parse_run_sh',
                'parse_runbook',
                'parse_world',
                'path',
                'pattern',
                'plugin',
                'property',
                're',
                'readme',
                'resolve',
                'run_checks',
                'run_sh',
                'runbook',
                's',
                'search',
                'seed',
                'seed_values',
                'set',
                'sorted',
                'splitlines',
                'status',
                'strict',
                'strip',
                'sum',
                'sys',
                'track_bounds',
                'tuple',
                'value',
                'values',
                'warnings',
                'what',
                'world']}
EXPECTED_BAND_COUNTS = {'above_mean': 42, 'at_mean': 0, 'below_mean': 90}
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
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "indices": [0.0] * 6 + [0, 0, 0] + [0.0, 0.0]
            + [0, 0, 0] + [0.0] * 12,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    fof = Counter(vals)
    f1, f2, f3 = fof.get(1, 0), fof.get(2, 0), fof.get(3, 0)
    chao_bc = n + f1 * (f1 - 1) / (2 * (f2 + 1))
    chao = n + f1 ** 2 / (2 * f2) if f2 else chao_bc
    jack1 = n + f1 * (total - 1) / total if total else 0.0
    jack2 = (n + f1 * (2 * total - 3) / total
             - f2 * (total - 2) ** 2 / (total * (total - 1))
             if total > 1 else 0.0)
    cov = 1 - f1 / total if total else 0.0
    rare = [f for f in vals if f <= 10]
    s_rare = len(rare)
    s_abund = n - s_rare
    n_rare = sum(rare)
    c_ace = 1 - f1 / n_rare if n_rare else 0.0
    if n_rare > 1 and c_ace:
        gamma2 = max(
            s_rare / c_ace
            * sum(k * (k - 1) * fof.get(k, 0)
                  for k in range(1, 11))
            / (n_rare * (n_rare - 1)) - 1, 0)
    else:
        gamma2 = 0.0
    ace = (s_abund + s_rare / c_ace + f1 / c_ace * gamma2
           if c_ace else 0.0)
    indices = [
        chao, chao_bc, jack1, jack2, cov, ace,
        s_rare, s_abund, n_rare, c_ace, gamma2,
        f1, f2, f3, mu, med, std,
        chao / n, chao_bc / n, jack1 / n, jack2 / n,
        ace / n, f1 / n, f2 / n, (chao - n) / n,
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
        "indices": [round(v, 12) if isinstance(v, float)
                        else v for v in p["indices"]],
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
        out += re.findall(r"config_check identifier-richness",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-richness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_richness_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_richness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_richness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_richness_indices_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 25


def test_config_check_identifier_richness_core_identities():
    (chao, chao_bc, jack1, jack2, cov, ace, s_rare,
     s_abund, n_rare, c_ace, gamma2, f1, f2, f3, mu, med,
     std) = EXPECTED_INDICES[:17]
    assert s_rare + s_abund == EXPECTED_DISTINCT
    assert c_ace == round(1 - f1 / n_rare, 12) or abs(
        c_ace - (1 - f1 / n_rare)) < 1e-9
    assert cov == round(1 - f1 / EXPECTED_TOTAL, 12) or abs(
        cov - (1 - f1 / EXPECTED_TOTAL)) < 1e-9
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert chao >= EXPECTED_DISTINCT
    assert chao_bc >= EXPECTED_DISTINCT
    assert jack1 >= EXPECTED_DISTINCT
    assert 0.0 <= cov <= 1.0
    assert 0.0 <= c_ace <= 1.0
    assert gamma2 >= 0.0 and std >= 0.0 and med > 0.0
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(1, 0) == f1
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0) == f2
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(3, 0) == f3


def test_config_check_identifier_richness_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"][17:] == EXPECTED_INDICES[17:]
    chao, chao_bc = EXPECTED_INDICES[0], EXPECTED_INDICES[1]
    jack1, jack2 = EXPECTED_INDICES[2], EXPECTED_INDICES[3]
    ace = EXPECTED_INDICES[5]
    f1, f2 = EXPECTED_INDICES[11], EXPECTED_INDICES[12]
    for ratio, value in zip(
            EXPECTED_INDICES[17:],
            [chao, chao_bc, jack1, jack2, ace, f1, f2,
             chao - EXPECTED_DISTINCT]):
        expected = value / EXPECTED_DISTINCT
        assert ratio == round(expected, 12) or abs(
            ratio - expected) < 1e-6


def test_config_check_identifier_richness_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_richness_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_richness_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_config_check_identifier_richness_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[15]
    assert EXPECTED_INDICES[15] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[14]
    assert EXPECTED_INDICES[14] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_INDICES[0] >= EXPECTED_DISTINCT
    assert EXPECTED_INDICES[1] >= EXPECTED_DISTINCT
    assert 0.0 <= EXPECTED_INDICES[4] <= 1.0
    assert EXPECTED_INDICES[5] >= 0.0


def test_config_check_identifier_richness_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_richness_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_richness_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_richness_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_richness_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["indices"] == [
        6.0, 4.5, 5.714285714286, 6.547619047619,
        0.714285714286, 5.786666666667, 4, 0, 7,
        0.714285714286, 0.066666666667, 2, 1, 1, 1.75, 1.5,
        0.829156197589, 1.5, 1.125, 1.428571428571,
        1.636904761905, 1.446666666667, 0.5, 0.25, 0.5]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["indices"] == [
        5.5, 5.0, 5.95, 5.997368421053, 0.95, 5.814258638285,
        5, 0, 20, 0.95, 0.523545706371, 1, 1, 1, 4.0, 3.0,
        3.162277660168, 1.1, 1.0, 1.19, 1.199473684211,
        1.162851727657, 0.2, 0.2, 0.1]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge.
    p = rounded_profile([])
    assert p["indices"] == ([0.0] * 6 + [0, 0, 0]
                            + [0.0, 0.0] + [0, 0, 0]
                            + [0.0] * 12)
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier, N=2.
    p = rounded_profile(["a", "a"])
    assert p["indices"] == [
        1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1, 0, 2, 1.0, 0.0,
        0, 1, 0, 2.0, 2.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        0.0, 1.0, 0.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    # Single identifier, N=1: jackknife2/ACE are 0.0.
    p = rounded_profile(["a"])
    assert p["indices"] == [
        1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1, 0, 1, 0.0, 0.0,
        1, 0, 0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0,
        1.0, 0.0, 0.0]


def test_config_check_identifier_richness_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
