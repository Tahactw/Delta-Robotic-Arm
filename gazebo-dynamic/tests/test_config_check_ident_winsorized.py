"""Static parity contract (#4815): scripts/config_check.py
identifier-winsorized profile vs documented identifier-winsorized
anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n, frequencies sorted ascending
f_(1)..f_(n); median is type-7 Q(0.5); for each alpha in
{0.05, 0.10, 0.25}: k=floor(alpha*n); if n==0 or k==0, winsorized
mean = mu (0.0 if n==0), winsorized population variance = population
variance of f_i, trimmed mean = mu, low/high clip thresholds = 0.0,
clipped counts = 0; otherwise low threshold L=f_(k+1), high threshold
U=f_(n-k), winsorized values w_i=min(max(f_i,L),U), winsorized
mean=(1/n)*sum(w_i), winsorized population variance
=(1/n)*sum((w_i-winsorized_mean)^2), winsorized std=sqrt(variance),
trimmed mean = mean of f_(k+1)..f_(n-k); ratios winsorized-mean/mu
and trimmed-mean/mu, 0.0 if mu==0; counts of distinct identifiers
with f_i<L, f_i==L, f_i>U, f_i==U exact, with sorted identifier
lists with f_i<L and f_i>U): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at each,
mean/median/population std, per-alpha k/L/U/winsorized
mean/variance/std/trimmed mean/ratios/clipped counts and lists,
top-1/top-5/top-10 frequency shares (sum of largest k frequencies
/ N, k capped at n), top-10 identifiers ranked by frequency
descending with identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-winsorized`` anchors in repo Markdown docs (exact
empty set; no occurrence). Floats and top shares are rounded to
12 decimals. Stdlib only; target script is parsed as text, never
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
EXPECTED_WINSORIZED = [{'alpha': 0.05,
  'k': 6,
  'low': 1.0,
  'high': 11.0,
  'winsorized_mean': 3.69696969697,
  'winsorized_variance': 7.9536271809,
  'winsorized_std': 2.820217576872,
  'trimmed_mean': 3.466666666667,
  'winsorized_mean_ratio': 0.90036900369,
  'trimmed_mean_ratio': 0.844280442804,
  'below_low_count': 0,
  'equal_low_count': 31,
  'above_high_count': 6,
  'equal_high_count': 1,
  'below_low': [],
  'above_high': ['add', 'float', 'int', 'report', 'str', 'text']},
 {'alpha': 0.1,
  'k': 13,
  'low': 1.0,
  'high': 8.0,
  'winsorized_mean': 3.492424242424,
  'winsorized_variance': 5.628730486685,
  'winsorized_std': 2.372494570423,
  'trimmed_mean': 3.245283018868,
  'winsorized_mean_ratio': 0.850553505535,
  'trimmed_mean_ratio': 0.790364130056,
  'below_low_count': 0,
  'equal_low_count': 31,
  'above_high_count': 13,
  'equal_high_count': 3,
  'below_low': [],
  'above_high': ['ParseError',
                 'Path',
                 'add',
                 'args',
                 'float',
                 'group',
                 'int',
                 'parser',
                 'report',
                 'root',
                 'search_one',
                 'str',
                 'text']},
 {'alpha': 0.25,
  'k': 33,
  'low': 2.0,
  'high': 5.0,
  'winsorized_mean': 3.219696969697,
  'winsorized_variance': 1.762339302112,
  'winsorized_std': 1.32753128103,
  'trimmed_mean': 2.939393939394,
  'winsorized_mean_ratio': 0.784132841328,
  'trimmed_mean_ratio': 0.715867158672,
  'below_low_count': 31,
  'equal_low_count': 32,
  'above_high_count': 29,
  'equal_high_count': 13,
  'below_low': ['ArgumentParser',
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
  'above_high': ['ParseError',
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
                 'torque']}]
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


def mean_freq(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return 0.0
    return len(ids) / len(freq)


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def median_freq(ids):
    return median_of(list(frequencies(ids).values()))


def pop_variance(vals, mu):
    if not vals:
        return 0.0
    return sum((f - mu) ** 2 for f in vals) / len(vals)


def pop_std(ids):
    freq = frequencies(ids)
    if not freq:
        return 0.0
    return math.sqrt(pop_variance(list(freq.values()),
                                  mean_freq(ids)))


def winsorized_profile(ids, alpha):
    freq = frequencies(ids)
    n = len(freq)
    mu = mean_freq(ids)
    vals = sorted(freq.values())
    k = math.floor(alpha * n)
    if n == 0 or k == 0:
        var = pop_variance(vals, mu)
        return {
            "alpha": alpha, "k": k, "low": 0.0, "high": 0.0,
            "winsorized_mean": mu, "winsorized_variance": var,
            "winsorized_std": math.sqrt(var),
            "trimmed_mean": mu,
            "winsorized_mean_ratio": (mu / mu if mu != 0 else 0.0),
            "trimmed_mean_ratio": (mu / mu if mu != 0 else 0.0),
            "below_low_count": 0, "equal_low_count": 0,
            "above_high_count": 0, "equal_high_count": 0,
            "below_low": [], "above_high": [],
        }
    low = vals[k]
    high = vals[n - k - 1]
    wins = [min(max(f, low), high) for f in vals]
    wins_mean = sum(wins) / n
    wins_var = pop_variance(wins, wins_mean)
    trimmed = vals[k:n - k]
    trimmed_mean = sum(trimmed) / len(trimmed)
    below = sorted(x for x, f in freq.items() if f < low)
    above = sorted(x for x, f in freq.items() if f > high)
    return {
        "alpha": alpha, "k": k, "low": float(low),
        "high": float(high),
        "winsorized_mean": wins_mean,
        "winsorized_variance": wins_var,
        "winsorized_std": math.sqrt(wins_var),
        "trimmed_mean": trimmed_mean,
        "winsorized_mean_ratio": (wins_mean / mu
                                  if mu != 0 else 0.0),
        "trimmed_mean_ratio": (trimmed_mean / mu
                               if mu != 0 else 0.0),
        "below_low_count": len(below),
        "equal_low_count": sum(1 for f in vals if f == low),
        "above_high_count": len(above),
        "equal_high_count": sum(1 for f in vals if f == high),
        "below_low": below, "above_high": above,
    }


def rounded_profile(ids, alpha):
    p = winsorized_profile(ids, alpha)
    out = {}
    for key, val in p.items():
        out[key] = round(val, 12) if isinstance(val, float) else val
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
        out += re.findall(r"config_check identifier-winsorized", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-winsorized", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_winsorized_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_winsorized_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_winsorized_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_winsorized_mean_median_std_exact():
    ids = identifier_stream()
    assert round(mean_freq(ids), 12) == EXPECTED_MEAN
    assert round(median_freq(ids), 12) == EXPECTED_MEDIAN
    assert round(pop_std(ids), 12) == EXPECTED_STD
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_STD >= 0.0


def test_config_check_identifier_winsorized_alpha_005_exact():
    assert rounded_profile(identifier_stream(), 0.05) \
        == EXPECTED_WINSORIZED[0]


def test_config_check_identifier_winsorized_alpha_010_exact():
    assert rounded_profile(identifier_stream(), 0.10) \
        == EXPECTED_WINSORIZED[1]


def test_config_check_identifier_winsorized_alpha_025_exact():
    assert rounded_profile(identifier_stream(), 0.25) \
        == EXPECTED_WINSORIZED[2]


def test_config_check_identifier_winsorized_clipped_exact():
    ids = identifier_stream()
    for alpha, exp in zip((0.05, 0.10, 0.25), EXPECTED_WINSORIZED):
        p = rounded_profile(ids, alpha)
        assert p["k"] == exp["k"]
        assert p["low"] <= p["high"] or p["k"] == 0
        assert exp["below_low"] == sorted(exp["below_low"])
        assert exp["above_high"] == sorted(exp["above_high"])
        assert len(exp["below_low"]) == exp["below_low_count"]
        assert len(exp["above_high"]) == exp["above_high_count"]
        assert not set(exp["below_low"]) & set(exp["above_high"])
        assert exp["winsorized_variance"] >= 0.0
        assert exp["winsorized_std"] >= 0.0
    alphas = [e["alpha"] for e in EXPECTED_WINSORIZED]
    assert alphas == [0.05, 0.1, 0.25]


def test_config_check_identifier_winsorized_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_winsorized_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_winsorized_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_winsorized_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_winsorized_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    r = lambda x: round(x, 12)
    assert r(mean_freq(ids)) == 1.75
    assert r(median_freq(ids)) == 1.5
    assert r(pop_std(ids)) == r(math.sqrt(0.6875))
    # n=4: alpha 0.05/0.10 give k=0, so edge rule applies.
    for alpha in (0.05, 0.10):
        p = rounded_profile(ids, alpha)
        assert p["k"] == 0
        assert p["low"] == 0.0 and p["high"] == 0.0
        assert p["winsorized_mean"] == 1.75
        assert p["winsorized_variance"] == 0.6875
        assert p["trimmed_mean"] == 1.75
        assert p["winsorized_mean_ratio"] == 1.0
        assert p["trimmed_mean_ratio"] == 1.0
        assert p["below_low"] == [] and p["above_high"] == []
    # alpha 0.25: k=1, L=1, U=2, winsorized frequencies 1,1,2,2.
    p = rounded_profile(ids, 0.25)
    assert p["k"] == 1 and p["low"] == 1.0 and p["high"] == 2.0
    assert p["winsorized_mean"] == 1.5
    assert p["winsorized_variance"] == 0.25
    assert p["winsorized_std"] == 0.5
    assert p["trimmed_mean"] == 1.5
    assert p["winsorized_mean_ratio"] == r(1.5 / 1.75)
    assert p["below_low"] == [] and p["above_high"] == ["c"]
    assert p["equal_low_count"] == 2
    assert p["equal_high_count"] == 1
    # 20 distinct: frequencies 1x10, 2x5, 10x5 (N=70, mu=3.5).
    big = []
    for i in range(10):
        big += [f"a{i}"]
    for i in range(5):
        big += [f"b{i}"] * 2
    for i in range(5):
        big += [f"c{i}"] * 10
    assert r(mean_freq(big)) == 3.5
    assert r(median_freq(big)) == 1.5
    p = rounded_profile(big, 0.05)
    assert p["k"] == 1 and p["low"] == 1.0 and p["high"] == 10.0
    assert p["winsorized_mean"] == 3.5
    assert p["trimmed_mean"] == r(59 / 18)
    assert p["below_low_count"] == 0
    assert p["equal_low_count"] == 10
    assert p["above_high_count"] == 0
    assert p["equal_high_count"] == 5
    p = rounded_profile(big, 0.25)
    assert p["k"] == 5 and p["low"] == 1.0 and p["high"] == 2.0
    assert p["winsorized_mean"] == 1.5
    assert p["winsorized_variance"] == 0.25
    assert p["winsorized_std"] == 0.5
    assert p["trimmed_mean"] == 1.5
    assert p["winsorized_mean_ratio"] == r(1.5 / 3.5)
    assert p["trimmed_mean_ratio"] == r(1.5 / 3.5)
    assert p["below_low"] == []
    assert p["above_high"] == [f"c{i}" for i in range(5)]
    assert p["equal_low_count"] == 10
    assert p["equal_high_count"] == 5
    # Empty edge.
    assert mean_freq([]) == 0.0
    assert median_freq([]) == 0.0
    assert pop_std([]) == 0.0
    for alpha in (0.05, 0.10, 0.25):
        p = rounded_profile([], alpha)
        assert p["k"] == 0
        assert p["winsorized_mean"] == 0.0
        assert p["winsorized_variance"] == 0.0
        assert p["winsorized_mean_ratio"] == 0.0
        assert p["trimmed_mean_ratio"] == 0.0
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single identifier.
    single = ["a", "a"]
    assert r(mean_freq(single)) == 2.0
    assert rounded_profile(single, 0.25)["k"] == 0
    assert rounded_profile(single, 0.25)["winsorized_mean"] == 2.0


def test_config_check_identifier_winsorized_first_last_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
