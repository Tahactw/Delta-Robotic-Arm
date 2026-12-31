"""Static parity contract (#5085): scripts/config_check.py
identifier-rarefaction profile vs documented
identifier-rarefaction anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; rarefaction sample sizes are the sorted unique m in
{1, 2, 3, 5, 10, 25, 50, floor(N/4), floor(N/2),
floor(3N/4), N} with 1<=m<=N (empty if N==0); for each m,
with C(a,b)=0 if a<b or a<0 and
q_i = C(N-f_i,m)/C(N,m), expected distinct
E[S_m] = sum_i(1-q_i) and Heck variance
Var(S_m) = sum_i q_i(1-q_i)
+ 2*sum_{i<j}(q_ij - q_i*q_j) where
q_ij = C(N-f_i-f_j,m)/C(N,m), sd = sqrt(max(Var,0));
binomial ratios are computed exactly as
fractions.Fraction(math.comb(...), math.comb(...)) and
converted to float, never overflowing;
E[S_m] and Var(S_m) are accumulated exactly as Fractions
(grouping identifiers by equal frequency, which leaves
the sums unchanged) and converted to float only at the
end, so e.g. Var(S_1) is exactly 0.0; per m in ascending
order the pinned row is (m, E[S_m], Var(S_m), sd,
E[S_m]/n (0.0 if n==0), E[S_m]/m, increment
E[S_m]-E[S_prev] (0.0 for the first m)); counts and sorted
identifier lists with f_i > mu, f_i == mu and f_i < mu use
exact comparisons before rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, rarefaction rows, summary
[mu, median, population std], mean-band counts and sorted
lists, top-1/top-5/top-10 frequency shares (sum of largest
k frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10
identifiers ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-rarefaction`` anchors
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
from fractions import Fraction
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
EXPECTED_RAREFACTION = [(1, 1.0, 0.0, 0.0, 0.007575757576, 1.0, 0.0),
 (2,
  1.986065165642,
  0.013740654749,
  0.117220538938,
  0.015045948225,
  0.993032582821,
  0.986065165642),
 (3,
  2.958543204656,
  0.040433544921,
  0.201080941218,
  0.022413206096,
  0.986181068219,
  0.972478039013),
 (5,
  4.864073174274,
  0.12965887426,
  0.360081760521,
  0.036849039199,
  0.972814634855,
  1.905529969618),
 (10,
  9.412402733605,
  0.52946303927,
  0.72764210933,
  0.071306081315,
  0.94124027336,
  4.548329559331),
 (25,
  21.496179058676,
  2.644054072879,
  1.626054757036,
  0.162849841354,
  0.859847162347,
  12.083776325071),
 (50,
  37.814511407218,
  6.85167701881,
  2.617570824029,
  0.286473571267,
  0.756290228144,
  16.318332348543),
 (135,
  74.180450182211,
  14.59960918284,
  3.820943493804,
  0.561973107441,
  0.549484816165,
  36.365938774992),
 (271,
  105.085730301933,
  13.332338856468,
  3.651347539809,
  0.796104017439,
  0.387770222516,
  30.905280119722),
 (406,
  121.877615336034,
  7.139407929632,
  2.671967052498,
  0.923315267697,
  0.300191170778,
  16.791885034101),
 (542, 132.0, 0.0, 0.0, 1.0, 0.243542435424, 10.122384663966)]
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


def absence_probability(total, frequency, m):
    # q = C(N-f, m) / C(N, m) exactly as a Fraction (C(a,b)
    # is 0 if a<b or a<0); no overflow.
    if total - frequency < m or total - frequency < 0:
        return Fraction(0)
    return Fraction(math.comb(total - frequency, m),
                    math.comb(total, m))


def sample_sizes(total):
    if total == 0:
        return []
    candidates = [1, 2, 3, 5, 10, 25, 50, total // 4,
                  total // 2, 3 * total // 4, total]
    return sorted({m for m in candidates if 1 <= m <= total})


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "rarefaction": [],
            "summary": [0.0, 0.0, 0.0],
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    rows = []
    previous = None
    # Group by equal frequency: identifiers sharing f_i
    # share q_i, and pairs sharing (f_i, f_j) share q_ij,
    # so grouping leaves E[S_m]/Var(S_m) unchanged while
    # keeping exact Fraction arithmetic fast.
    grouped = sorted(Counter(vals).items())
    for m in sample_sizes(total):
        qs = {f: absence_probability(total, f, m)
              for f, _ in grouped}
        expected = sum(c * (1 - qs[f]) for f, c in grouped)
        variance = sum(c * qs[f] * (1 - qs[f])
                       for f, c in grouped)
        pair_sum = Fraction(0)
        for i, (f_i, c_i) in enumerate(grouped):
            if c_i > 1:
                pair_sum += (c_i * (c_i - 1) // 2) * (
                    absence_probability(total, 2 * f_i, m)
                    - qs[f_i] * qs[f_i])
            for f_j, c_j in grouped[i + 1:]:
                pair_sum += c_i * c_j * (
                    absence_probability(total, f_i + f_j, m)
                    - qs[f_i] * qs[f_j])
        variance += 2 * pair_sum
        variance_float = float(variance)
        sd = math.sqrt(max(variance_float, 0.0))
        increment = (Fraction(0) if previous is None
                     else expected - previous)
        rows.append((m, float(expected), variance_float, sd,
                     float(expected / n) if n else 0.0,
                     float(expected / m), float(increment)))
        previous = expected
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
    return {"rarefaction": rows,
            "summary": [mu, med, std], "bands": bands}


def rounded_value(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def rounded_profile(ids):
    p = profile(ids)
    return {
        "rarefaction": [
            tuple(rounded_value(v) for v in row)
            for row in p["rarefaction"]],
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
        out += re.findall(r"config_check identifier-rarefaction",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-rarefaction", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_rarefaction_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_rarefaction_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_rarefaction_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_rarefaction_rows_exact():
    p = rounded_profile(identifier_stream())
    assert p["rarefaction"] == EXPECTED_RAREFACTION
    assert [row[0] for row in EXPECTED_RAREFACTION] \
        == sample_sizes(EXPECTED_TOTAL)


def test_config_check_identifier_rarefaction_core_identities():
    rows = EXPECTED_RAREFACTION
    assert rows[0][0] == 1
    assert rows[0][1] == 1.0
    assert rows[-1][0] == EXPECTED_TOTAL
    assert rows[-1][1] == float(EXPECTED_DISTINCT)
    assert rows[-1][2] == 0.0
    assert rows[-1][3] == 0.0
    assert rows[-1][4] == 1.0
    expected_values = [row[1] for row in rows]
    assert expected_values == sorted(expected_values)
    for row in rows:
        m, expected, variance, sd, frac_n, per_m, inc = row
        assert variance >= 0.0 and sd >= 0.0
        assert abs(sd - math.sqrt(max(variance, 0.0))) < 1e-9
        assert abs(frac_n - expected / EXPECTED_DISTINCT) \
            < 1e-9
        assert abs(per_m - expected / m) < 1e-9
        assert 0.0 <= frac_n <= 1.0
        assert inc >= 0.0
    assert rows[0][6] == 0.0
    for previous, row in zip(rows, rows[1:]):
        assert abs(row[6] - (row[1] - previous[1])) < 1e-9
    assert abs(sum(row[6] for row in rows)
               - (rows[-1][1] - rows[0][1])) < 1e-9


def test_config_check_identifier_rarefaction_summary_exact():
    p = rounded_profile(identifier_stream())
    assert p["summary"] == EXPECTED_SUMMARY
    mu, med, std = EXPECTED_SUMMARY
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert EXPECTED_MIN_FREQUENCY <= med \
        <= EXPECTED_MAX_FREQUENCY
    assert std >= 0.0


def test_config_check_identifier_rarefaction_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_config_check_identifier_rarefaction_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_config_check_identifier_rarefaction_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_config_check_identifier_rarefaction_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[1]
    assert EXPECTED_SUMMARY[1] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[0]
    assert EXPECTED_SUMMARY[0] <= EXPECTED_MAX_FREQUENCY
    for row in EXPECTED_RAREFACTION:
        assert 1.0 <= row[1] <= EXPECTED_DISTINCT
        assert row[2] >= 0.0 and row[3] >= 0.0
        assert 0.0 < row[4] <= 1.0
        assert 0.0 < row[5] <= 1.0


def test_config_check_identifier_rarefaction_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_config_check_identifier_rarefaction_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_rarefaction_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_config_check_identifier_rarefaction_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_rarefaction_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["rarefaction"] == [
        (1, 1.0, 0.0, 0.0, 0.25, 1.0, 0.0),
        (2, 1.809523809524, 0.154195011338, 0.392676726249,
         0.452380952381, 0.904761904762, 0.809523809524),
        (3, 2.457142857143, 0.305306122449, 0.552545131595,
         0.614285714286, 0.819047619048, 0.647619047619),
        (5, 3.380952380952, 0.331065759637, 0.5753831416,
         0.845238095238, 0.67619047619, 0.92380952381),
        (7, 4.0, 0.0, 0.0, 1.0, 0.571428571429,
         0.619047619048)]
    assert p["summary"] == [1.75, 1.5, 0.829156197589]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["rarefaction"] == [
        (1, 1.0, 0.0, 0.0, 0.2, 1.0, 0.0),
        (2, 1.710526315789, 0.20567867036, 0.453518103674,
         0.342105263158, 0.855263157895, 0.710526315789),
        (3, 2.241228070175, 0.402335333949, 0.634299088718,
         0.448245614035, 0.747076023392, 0.530701754386),
        (5, 3.000257997936, 0.588493225491, 0.767133121101,
         0.600051599587, 0.600051599587, 0.759029927761),
        (10, 4.114545671047, 0.477585951004, 0.691075937219,
         0.822909134209, 0.411454567105, 1.114287673111),
        (15, 4.687564499484, 0.234685399607, 0.48444339154,
         0.937512899897, 0.312504299966, 0.573018828437),
        (20, 5.0, 0.0, 0.0, 1.0, 0.25, 0.312435500516)]
    assert p["summary"] == [4.0, 3.0, 3.162277660168]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge.
    p = rounded_profile([])
    assert p["rarefaction"] == []
    assert p["summary"] == [0.0, 0.0, 0.0]
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    assert sample_sizes(0) == []
    # Single distinct identifier, N=2.
    p = rounded_profile(["a", "a"])
    assert p["rarefaction"] == [
        (1, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0),
        (2, 1.0, 0.0, 0.0, 1.0, 0.5, 0.0)]
    assert p["summary"] == [2.0, 2.0, 0.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    # Single identifier, N=1.
    p = rounded_profile(["a"])
    assert p["rarefaction"] == [
        (1, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0)]
    assert p["summary"] == [1.0, 1.0, 0.0]


def test_config_check_identifier_rarefaction_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
