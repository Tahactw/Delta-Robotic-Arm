"""Static parity contract (#5145): scripts/config_check.py
identifier-tsallis profile vs documented
identifier-tsallis anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, p_i = f_i/N
(0.0 if N==0), mean mu = N/n (0.0 if n==0), median is
type-7 Q(0.5), population std as usual; Tsallis entropy
for orders q in {0, 0.5, 1, 1.5, 2, 3, 4} is
S_q = (1 - sum_i p_i^q)/(q-1) for q != 1,
S_1 = -sum_i p_i*ln(p_i) (Shannon limit, 0.0 if n==0),
S_0 = n-1 (0.0 if n==0); maximum S_q,max at uniform
p_i=1/n is (1 - n^(1-q))/(q-1) for q != 1, ln(n) for
q == 1 (0.0 if n<=1); normalized S_q/S_q,max (0.0 if
S_q,max==0); effective number D_q =
(sum_i p_i^q)^(1/(1-q)) for q != 1, exp(S_1) for q == 1,
n for q == 0 (0.0 if n==0); per q in the order above the
pinned row is (q, S_q, S_q,max, S_q/S_q,max, D_q, D_q/n
(0.0 if n==0), difference S_q - S_prev to the previous
order (0.0 for q=0)); counts and sorted identifier lists
with f_i > mu, f_i == mu and f_i < mu use exact
comparisons before rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, tsallis rows, summary
[mu, median, population std], mean-band counts and sorted
lists, top-1/top-5/top-10 frequency shares (sum of largest
k frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10
identifiers ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-tsallis`` anchors
in repo Markdown docs (exact set; no anchors invented).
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
EXPECTED_TSALLIS = [(0, 131.0, 131.0, 1.0, 132.0, 1.0, 0.0),
 (0.5,
  18.939774635063,
  20.978250586152,
  0.902829078015,
  109.618540441807,
  0.830443488196,
  -112.060225364937),
 (1,
  4.50586716263,
  4.882801922586,
  0.922803593934,
  90.54682884061,
  0.68596082455,
  -14.433907472433),
 (1.5,
  1.769387779763,
  1.825922344044,
  0.969037804666,
  75.213423557177,
  0.569798663312,
  -2.736479382867),
 (2,
  0.984245857219,
  0.992424242424,
  0.991759184373,
  63.4753673293,
  0.480873994919,
  -0.785141922544),
 (3,
  0.49978691131,
  0.499971303949,
  0.999631193556,
  48.440074482244,
  0.366970261229,
  -0.484458945909),
 (4,
  0.333328256063,
  0.333333188404,
  0.999985202971,
  40.341262288502,
  0.305615623398,
  -0.166458655247)]
EXPECTED_SUMMARY = [4.106060606061, 3.0, 4.26624804248]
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


ORDERS = [0, 0.5, 1, 1.5, 2, 3, 4]


def tsallis_rows(freq, n, total):
    if n == 0 or total == 0:
        return [(q, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                for q in ORDERS]
    probs = [f / total for f in freq.values()]
    rows = []
    previous = None
    for q in ORDERS:
        power_sum = sum(p ** q for p in probs)
        if q == 0:
            entropy = float(n - 1)
        elif q == 1:
            entropy = -sum(p * math.log(p) for p in probs)
        else:
            entropy = (1.0 - power_sum) / (q - 1)
        if n <= 1:
            maximum = 0.0
        elif q == 1:
            maximum = math.log(n)
        else:
            maximum = (1.0 - n ** (1 - q)) / (q - 1)
        normalized = entropy / maximum if maximum else 0.0
        if q == 0:
            effective = float(n)
        elif q == 1:
            effective = math.exp(entropy)
        else:
            effective = power_sum ** (1.0 / (1.0 - q))
        difference = (0.0 if previous is None
                      else entropy - previous)
        rows.append((q, entropy, maximum, normalized,
                     effective,
                     effective / n if n else 0.0,
                     difference))
        previous = entropy
    return rows


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "tsallis": tsallis_rows(freq, n, total),
            "summary": [0.0, 0.0, 0.0],
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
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
    return {"tsallis": tsallis_rows(freq, n, total),
            "summary": [mu, med, std], "bands": bands}


def rounded_value(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def rounded_profile(ids):
    p = profile(ids)
    return {
        "tsallis": [
            tuple(rounded_value(v) for v in row)
            for row in p["tsallis"]],
        "summary": [rounded_value(v) for v in p["summary"]],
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
        out += re.findall(r"config_check identifier-tsallis",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-tsallis", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_tsallis_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_tsallis_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_tsallis_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_tsallis_rows_exact():
    p = rounded_profile(identifier_stream())
    assert p["tsallis"] == EXPECTED_TSALLIS
    assert [row[0] for row in EXPECTED_TSALLIS] == ORDERS


def test_config_check_identifier_tsallis_core_identities():
    rows = EXPECTED_TSALLIS
    assert [row[0] for row in rows] == ORDERS
    assert rows[0][1] == float(EXPECTED_DISTINCT - 1)
    assert rows[0][2] == float(EXPECTED_DISTINCT - 1)
    assert rows[0][3] == 1.0
    assert rows[0][4] == float(EXPECTED_DISTINCT)
    assert rows[0][5] == 1.0
    assert rows[0][6] == 0.0
    entropies = [row[1] for row in rows]
    assert entropies == sorted(entropies, reverse=True)
    effective = [row[4] for row in rows]
    assert effective == sorted(effective, reverse=True)
    for row in rows:
        q, entropy, maximum, normalized, eff, frac_n, diff = row
        assert entropy >= 0.0
        assert maximum >= entropy - 1e-9
        assert 0.0 <= normalized <= 1.0
        if maximum:
            assert abs(normalized
                       - entropy / maximum) < 1e-9
        assert 1.0 <= eff <= EXPECTED_DISTINCT
        assert abs(frac_n - eff / EXPECTED_DISTINCT) < 1e-9
        assert 0.0 < frac_n <= 1.0
    for previous, row in zip(rows, rows[1:]):
        assert abs(row[6] - (row[1] - previous[1])) < 1e-9
        assert row[6] <= 0.0
    # q == 1 is the Shannon limit: D_1 = exp(S_1).
    assert abs(rows[2][4] - math.exp(rows[2][1])) < 1e-9
    assert abs(rows[2][2]
               - math.log(EXPECTED_DISTINCT)) < 1e-9


def test_config_check_identifier_tsallis_summary_exact():
    p = rounded_profile(identifier_stream())
    assert p["summary"] == EXPECTED_SUMMARY
    mu, med, std = EXPECTED_SUMMARY
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert EXPECTED_MIN_FREQUENCY <= med \
        <= EXPECTED_MAX_FREQUENCY
    assert std >= 0.0


def test_config_check_identifier_tsallis_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_tsallis_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_tsallis_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_config_check_identifier_tsallis_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[1]
    assert EXPECTED_SUMMARY[1] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[0]
    assert EXPECTED_SUMMARY[0] <= EXPECTED_MAX_FREQUENCY
    for row in EXPECTED_TSALLIS:
        assert row[1] >= 0.0
        assert row[2] >= row[1] - 1e-9
        assert 0.0 <= row[3] <= 1.0
        assert 1.0 <= row[4] <= EXPECTED_DISTINCT
        assert 0.0 < row[5] <= 1.0
        assert row[6] <= 0.0


def test_config_check_identifier_tsallis_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_tsallis_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_tsallis_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_tsallis_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_tsallis_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["tsallis"] == [
        (0, 3.0, 3.0, 1.0, 4.0, 1.0, 0.0),
        (0.5, 1.890210201103, 2.0, 0.945105100551,
         3.783433852191, 0.945858463048, -1.109789798897),
        (1, 1.277034259466, 1.38629436112, 0.921185496589,
         3.585988827057, 0.896497206764, -0.613175941636),
        (1.5, 0.917447164059, 1.0, 0.917447164059,
         3.413200394794, 0.853300098699, -0.359587095407),
        (2, 0.69387755102, 0.75, 0.925170068027,
         3.266666666667, 0.816666666667, -0.223569613039),
        (3, 0.446064139942, 0.46875, 0.951603498542,
         3.044711853406, 0.761177963351, -0.247813411079),
        (4, 0.319589060114, 0.328125, 0.973985707014,
         2.894580653931, 0.723645163483, -0.126475079828)]
    assert p["summary"] == [1.75, 1.5, 0.829156197589]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["tsallis"] == [
        (0, 4.0, 4.0, 1.0, 5.0, 1.0, 0.0),
        (0.5, 2.162906550148, 2.472135955, 0.874914078157,
         4.332447736317, 0.866489547263, -1.837093449852),
        (1, 1.333074293477, 1.609437912434, 0.8282856289,
         3.792685310766, 0.758537062153, -0.829832256671),
        (1.5, 0.912212047249, 1.105572809, 0.825103547973,
         3.380426533846, 0.676085306769, -0.420862246228),
        (2, 0.675, 0.8, 0.84375, 3.076923076923,
         0.615384615385, -0.237212047249),
        (3, 0.43125, 0.48, 0.8984375, 2.696799449853,
         0.539359889971, -0.24375),
        (4, 0.3117625, 0.330666666667, 0.942830141129,
         2.490790920806, 0.498158184161, -0.1194875)]
    assert p["summary"] == [4.0, 3.0, 3.162277660168]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge: every pinned value is 0.0.
    p = rounded_profile([])
    assert p["tsallis"] == [
        (q, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) for q in ORDERS]
    assert p["summary"] == [0.0, 0.0, 0.0]
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier: S_q and S_q,max are 0.0,
    # normalized 0.0, every D_q is 1.0, differences 0.0.
    for single in (["a", "a"], ["a"]):
        p = rounded_profile(single)
        assert p["tsallis"] == [
            (q, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0) for q in ORDERS]
    p = rounded_profile(["a", "a"])
    assert p["summary"] == [2.0, 2.0, 0.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    p = rounded_profile(["a"])
    assert p["summary"] == [1.0, 1.0, 0.0]
    # Uniform frequencies: S_q equals S_q,max, normalized
    # 1.0, every D_q equals n.
    p = rounded_profile(["a", "b"])
    assert p["tsallis"] == [
        (0, 1.0, 1.0, 1.0, 2.0, 1.0, 0.0),
        (0.5, 0.828427124746, 0.828427124746, 1.0, 2.0, 1.0,
         -0.171572875254),
        (1, 0.69314718056, 0.69314718056, 1.0, 2.0, 1.0,
         -0.135279944186),
        (1.5, 0.585786437627, 0.585786437627, 1.0, 2.0, 1.0,
         -0.107360742933),
        (2, 0.5, 0.5, 1.0, 2.0, 1.0, -0.085786437627),
        (3, 0.375, 0.375, 1.0, 2.0, 1.0, -0.125),
        (4, 0.291666666667, 0.291666666667, 1.0, 2.0, 1.0,
         -0.083333333333)]


def test_config_check_identifier_tsallis_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
