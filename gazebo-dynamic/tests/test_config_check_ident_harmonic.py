"""Static parity contract (#4845): scripts/config_check.py
identifier-harmonic profile vs documented identifier-harmonic
anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly as
written; let n = distinct count, N = total identifiers, f_i =
frequency of distinct identifier i, mean mu = N/n (0.0 if n==0);
harmonic mean H = n / sum(1/f_i) (0.0 if n==0); geometric mean
G = exp((1/n)*sum(ln f_i)) (0.0 if n==0); quadratic mean / RMS
Q = sqrt((1/n)*sum(f_i^2)); contraharmonic mean
C = sum(f_i^2)/sum(f_i) (0.0 if N==0); median is type-7 Q(0.5);
population std as usual; ratios H/mu, G/mu, median/mu, Q/mu,
C/mu, H/G, G/median (0.0 if denominator 0); bands f_i < H,
H <= f_i < G, G <= f_i < mu, mu <= f_i < Q, f_i >= Q with exact
comparisons before rounding, empty lists if n==0): total/distinct
identifiers, maximum/minimum frequency with sorted identifier
lists at each, H/G/mu/median/Q/C/population std, ratios, band
counts and sorted lists, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 identifiers ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10 identifiers
ranked by frequency ascending with identifier ascending tie-break
including frequency, full frequency-of-frequencies distribution,
first/last identifiers, a SHA-256 digest of the ordered
identifier stream, and documented ``identifier-harmonic`` anchors
in repo Markdown docs (exact empty set; no occurrence). Floats,
ratios and top shares are rounded to 12 decimals. Stdlib only;
target script is parsed as text, never imported/executed.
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
EXPECTED_HARMONIC = 2.149742148397
EXPECTED_GEOMETRIC = 2.865300075453
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_QUADRATIC = 5.921199714636
EXPECTED_CONTRAHARMONIC = 8.538745387454
EXPECTED_STD = 4.26624804248
EXPECTED_RATIOS = {'h_over_mu': 0.523553438355,
 'g_over_mu': 0.697822158597,
 'median_over_mu': 0.730627306273,
 'q_over_mu': 1.442063399136,
 'c_over_mu': 2.079546847129,
 'h_over_g': 0.750267717791,
 'g_over_median': 0.955100025151}
EXPECTED_BANDS = {'below_h': ['ArgumentParser',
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
 'h_to_g': [],
 'g_to_mu': ['Report',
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
 'mu_to_q': ['caps',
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
 'at_least_q': ['ParseError',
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


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def harmonic_profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    if n == 0:
        return {
            "harmonic": 0.0, "geometric": 0.0, "mean": 0.0,
            "median": 0.0, "quadratic": 0.0,
            "contraharmonic": 0.0, "std": 0.0,
            "ratios": {
                "h_over_mu": 0.0, "g_over_mu": 0.0,
                "median_over_mu": 0.0, "q_over_mu": 0.0,
                "c_over_mu": 0.0, "h_over_g": 0.0,
                "g_over_median": 0.0,
            },
            "bands": {
                "below_h": [], "h_to_g": [], "g_to_mu": [],
                "mu_to_q": [], "at_least_q": [],
            },
        }
    vals = list(freq.values())
    mu = total / n
    harm = n / sum(1 / f for f in vals)
    geo = math.exp(sum(math.log(f) for f in vals) / n)
    quad = math.sqrt(sum(f * f for f in vals) / n)
    contra = (sum(f * f for f in vals) / sum(vals)
              if total else 0.0)
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n

    def ratio(num, den):
        return num / den if den != 0 else 0.0

    bands = {
        "below_h": sorted(x for x, f in freq.items() if f < harm),
        "h_to_g": sorted(x for x, f in freq.items()
                         if harm <= f < geo),
        "g_to_mu": sorted(x for x, f in freq.items()
                          if geo <= f < mu),
        "mu_to_q": sorted(x for x, f in freq.items()
                          if mu <= f < quad),
        "at_least_q": sorted(x for x, f in freq.items()
                             if f >= quad),
    }
    return {
        "harmonic": harm, "geometric": geo, "mean": mu,
        "median": med, "quadratic": quad,
        "contraharmonic": contra, "std": math.sqrt(var),
        "ratios": {
            "h_over_mu": ratio(harm, mu),
            "g_over_mu": ratio(geo, mu),
            "median_over_mu": ratio(med, mu),
            "q_over_mu": ratio(quad, mu),
            "c_over_mu": ratio(contra, mu),
            "h_over_g": ratio(harm, geo),
            "g_over_median": ratio(geo, med),
        },
        "bands": bands,
    }


def rounded_profile(ids):
    p = harmonic_profile(ids)
    out = {}
    for key, val in p.items():
        if isinstance(val, float):
            out[key] = round(val, 12)
        elif key == "ratios":
            out[key] = {k: round(v, 12) for k, v in val.items()}
        else:
            out[key] = val
    return out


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
        out += re.findall(r"config_check identifier-harmonic", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-harmonic", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_harmonic_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_harmonic_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_harmonic_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_harmonic_means_exact():
    p = rounded_profile(identifier_stream())
    assert p["harmonic"] == EXPECTED_HARMONIC
    assert p["geometric"] == EXPECTED_GEOMETRIC
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["quadratic"] == EXPECTED_QUADRATIC
    assert p["contraharmonic"] == EXPECTED_CONTRAHARMONIC
    assert p["std"] == EXPECTED_STD


def test_config_check_identifier_harmonic_ratios_exact():
    p = rounded_profile(identifier_stream())
    assert p["ratios"] == EXPECTED_RATIOS
    assert set(EXPECTED_RATIOS) == {
        "h_over_mu", "g_over_mu", "median_over_mu", "q_over_mu",
        "c_over_mu", "h_over_g", "g_over_median",
    }


def test_config_check_identifier_harmonic_bands_low_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["below_h"] == EXPECTED_BANDS["below_h"]
    assert p["bands"]["h_to_g"] == EXPECTED_BANDS["h_to_g"]
    assert p["bands"]["g_to_mu"] == EXPECTED_BANDS["g_to_mu"]


def test_config_check_identifier_harmonic_bands_high_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["mu_to_q"] == EXPECTED_BANDS["mu_to_q"]
    assert p["bands"]["at_least_q"] == EXPECTED_BANDS["at_least_q"]
    assert p["bands"] == EXPECTED_BANDS


def test_config_check_identifier_harmonic_band_partition_exact():
    bands = EXPECTED_BANDS
    keys = ["below_h", "h_to_g", "g_to_mu", "mu_to_q",
            "at_least_q"]
    assert list(bands) == keys
    flat = [x for k in keys for x in bands[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in keys:
        assert bands[k] == sorted(bands[k])
    freq = frequencies(identifier_stream())
    assert set(flat) == set(freq)


def test_config_check_identifier_harmonic_ordering_exact():
    assert EXPECTED_HARMONIC <= EXPECTED_GEOMETRIC
    assert EXPECTED_GEOMETRIC <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_QUADRATIC
    assert EXPECTED_QUADRATIC <= EXPECTED_CONTRAHARMONIC
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_HARMONIC
    assert EXPECTED_CONTRAHARMONIC <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_STD >= 0.0


def test_config_check_identifier_harmonic_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_harmonic_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_harmonic_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_harmonic_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_harmonic_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["harmonic"] == r(4 / (1 / 2 + 1 + 1 + 1 / 3))
    assert p["geometric"] == r(6 ** 0.25)
    assert p["quadratic"] == r(math.sqrt(15 / 4))
    assert p["contraharmonic"] == r(15 / 7)
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["ratios"]["h_over_mu"] == r(p["harmonic"] / 1.75) \
        or abs(p["ratios"]["h_over_mu"]
               - (4 / (1 / 2 + 1 + 1 + 1 / 3)) / 1.75) < 1e-12
    assert p["bands"]["below_h"] == ["C", "b"]
    assert p["bands"]["h_to_g"] == []
    assert p["bands"]["g_to_mu"] == []
    assert p["bands"]["mu_to_q"] == []
    assert p["bands"]["at_least_q"] == ["a", "c"]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3).
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0
    assert p["median"] == 3.0
    assert p["harmonic"] == r(5 / (1 + 1 / 2 + 1 / 3 + 1 / 4 + 1 / 10))
    assert p["geometric"] == r(240 ** 0.2)
    assert p["quadratic"] == r(math.sqrt(26.0))
    assert p["contraharmonic"] == 6.5
    assert p["bands"]["below_h"] == ["a", "b"]
    assert p["bands"]["h_to_g"] == []
    assert p["bands"]["g_to_mu"] == ["c"]
    assert p["bands"]["mu_to_q"] == ["d"]
    assert p["bands"]["at_least_q"] == ["e"]
    # Empty edge.
    p = rounded_profile([])
    assert p["harmonic"] == 0.0 and p["geometric"] == 0.0
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["quadratic"] == 0.0 and p["contraharmonic"] == 0.0
    assert p["std"] == 0.0
    assert all(v == 0.0 for v in p["ratios"].values())
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert p["harmonic"] == 2.0 and p["geometric"] == 2.0
    assert p["mean"] == 2.0 and p["median"] == 2.0
    assert p["quadratic"] == 2.0 and p["contraharmonic"] == 2.0
    assert p["std"] == 0.0
    assert p["bands"]["at_least_q"] == ["a"]
    assert all(v == 1.0 for v in p["ratios"].values())


def test_config_check_identifier_harmonic_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
