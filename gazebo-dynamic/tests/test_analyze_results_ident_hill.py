"""Static parity contract (#5113): scripts/analyze_results.py
identifier-hill profile vs documented identifier-hill
anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, p_i = f_i/N
(0.0 if N==0), mean mu = N/n (0.0 if n==0), median is
type-7 Q(0.5), population std as usual; Hill numbers
(effective numbers) for orders q in
{0, 0.5, 1, 1.5, 2, 3, 4, inf} are
^qD = (sum_i p_i^q)^(1/(1-q)) for q not in {1, inf},
^0D = n, ^1D = exp(-sum_i p_i*ln(p_i)) (0.0 if n==0),
^infD = 1/max(p_i) (0.0 if N==0), and every ^qD is 0.0
if n==0; Renyi entropy H_q = ln(^qD) (0.0 if ^qD==0);
per q in the order above (inf labelled "inf") the pinned
row is (q, ^qD, H_q, ^qD/n (0.0 if n==0), ratio
^qD/^prevD to the previous order (1.0 for q=0, 0.0 if
the previous ^prevD is 0)); counts and sorted identifier
lists with f_i > mu, f_i == mu and f_i < mu use exact
comparisons before rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, hill rows, summary
[mu, median, population std], mean-band counts and sorted
lists, top-1/top-5/top-10 frequency shares (sum of largest
k frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10
identifiers ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-hill`` anchors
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
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['Iterable',
 'JSONDecodeError',
 'SystemExit',
 'ValueError',
 '__file__',
 'absolute',
 'all',
 'asdict',
 'colno',
 'dataclass',
 'description',
 'dumps',
 'encoding',
 'expanduser',
 'extend',
 'file',
 'glob_module',
 'hashlib',
 'hexdigest',
 'indent',
 'isfinite',
 'lineno',
 'ljust',
 'loads',
 'lower',
 'math',
 'max',
 'msg',
 'nargs',
 'parse_args',
 'property',
 'range',
 'read_bytes',
 'read_text',
 'rstrip',
 'search',
 'setattr',
 'setdefault',
 'sha256',
 'stderr',
 'strict_warnings',
 'sys',
 'values']
EXPECTED_HILL = [(0, 185.0, 5.220355825078, 1.0, 1.0),
 (0.5, 133.573079780169, 4.894648742148, 0.72201664746, 0.72201664746),
 (1, 94.625531195862, 4.549927325437, 0.511489357815, 0.708417679308),
 (1.5, 68.053107714132, 4.220288396154, 0.367854636293, 0.719183362609),
 (2, 50.775171795638, 3.92740749093, 0.274460388085, 0.746110993328),
 (3, 32.380318903268, 3.477550796974, 0.175028750828, 0.637719534138),
 (4, 24.318166668275, 3.191223670551, 0.131449549558, 0.751016898287),
 ('inf',
  11.211538461538,
  2.416943467769,
  0.060602910603,
  0.461035513675)]
EXPECTED_SUMMARY = [6.302702702703, 3.0, 10.247491096677]
EXPECTED_BANDS = {'above_mean': ['EXPECTED_COLORS',
                'FileReport',
                'Optional',
                'Path',
                '__name__',
                'add',
                'append',
                'color',
                'counts',
                'cube',
                'cube_index',
                'cubes',
                'data',
                'dict',
                'duplicate_of',
                'entry',
                'error',
                'event',
                'events',
                'float',
                'fmt',
                'get',
                'group',
                'int',
                'is_int',
                'isinstance',
                'label',
                'len',
                'lines',
                'list',
                'match',
                'matches',
                'name',
                'path',
                'r',
                'report',
                'reports',
                'seed',
                'sorted',
                'str',
                'summary',
                'value',
                'verified'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'EVENT_FIELDS',
                'FINAL_FIELDS',
                'FINAL_KEY_RE',
                'IGNORECASE',
                'Iterable',
                'JSONDecodeError',
                'OSError',
                'REQUIRED_FIELDS',
                'SEED_RE',
                'Sequence',
                'SystemExit',
                'ValueError',
                '__file__',
                'absolute',
                'action',
                'add_argument',
                'aggregate',
                'all',
                'analyze_file',
                'any',
                'argparse',
                'args',
                'argv',
                'asdict',
                'belt',
                'bool',
                'build_parser',
                'by_seed',
                'c',
                'candidates',
                'cell',
                'cells',
                'colno',
                'compile',
                'correct',
                'cwd',
                'dataclass',
                'default_factory',
                'deficient',
                'description',
                'digest',
                'directory',
                'discover_inputs',
                'dumps',
                'encoding',
                'enumerate',
                'errors',
                'event_colors',
                'exc',
                'expanduser',
                'expected_color',
                'extend',
                'field',
                'file',
                'filename_seed',
                'final',
                'final_entries',
                'final_in_correct_box',
                'found',
                'glob',
                'glob_module',
                'hashlib',
                'headers',
                'help',
                'hexdigest',
                'i',
                'in_box',
                'indent',
                'index',
                'inputs',
                'is_dir',
                'is_file',
                'is_number',
                'isfinite',
                'item',
                'items',
                'join',
                'json',
                'key',
                'key_color',
                'line',
                'lineno',
                'ljust',
                'loads',
                'lower',
                'main',
                'mark_duplicates',
                'math',
                'max',
                'message',
                'msg',
                'names',
                'nargs',
                'object',
                'p',
                'parent',
                'parse_args',
                'parse_filename_seed',
                'parser',
                'paths',
                'payload',
                'pos',
                'print',
                'property',
                'range',
                're',
                'read_bytes',
                'read_text',
                'render_text',
                'resolve',
                'resolved',
                'row',
                'rows',
                'rstrip',
                'script_dir',
                'search',
                'seen',
                'seen_cubes',
                'seen_final',
                'self',
                'set',
                'setattr',
                'setdefault',
                'sha256',
                'sim_time',
                'status',
                'stderr',
                'strict_warnings',
                'sum',
                'sys',
                'total_counted',
                'type',
                'unique',
                'v',
                'valid',
                'values',
                'verified_percent',
                'w',
                'warn',
                'warnings',
                'widths']}
EXPECTED_BAND_COUNTS = {'above_mean': 43, 'at_mean': 0, 'below_mean': 142}
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104),
 (2, 'error', 44),
 (3, 'name', 36),
 (4, 'r', 32),
 (5, 'cubes', 30),
 (6, 'path', 30),
 (7, 'value', 30),
 (8, 'data', 26),
 (9, 'color', 23),
 (10, 'get', 23)]
EXPECTED_BOTTOM10 = [(1, 'Iterable', 1),
 (2, 'JSONDecodeError', 1),
 (3, 'SystemExit', 1),
 (4, 'ValueError', 1),
 (5, '__file__', 1),
 (6, 'absolute', 1),
 (7, 'all', 1),
 (8, 'asdict', 1),
 (9, 'colno', 1),
 (10, 'dataclass', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 43,
 2: 37,
 3: 25,
 4: 17,
 5: 11,
 6: 9,
 7: 5,
 8: 3,
 9: 2,
 10: 2,
 11: 3,
 12: 3,
 13: 2,
 14: 2,
 15: 2,
 16: 1,
 17: 2,
 18: 2,
 19: 1,
 21: 2,
 22: 1,
 23: 2,
 26: 1,
 30: 3,
 32: 1,
 36: 1,
 44: 1,
 104: 1}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259")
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


ORDERS = [0, 0.5, 1, 1.5, 2, 3, 4, "inf"]


def hill_rows(freq, n, total):
    if n == 0 or total == 0:
        return [(q, 0.0, 0.0, 0.0,
                 1.0 if q == 0 else 0.0) for q in ORDERS]
    probs = [f / total for f in freq.values()]
    rows = []
    previous = None
    for q in ORDERS:
        if q == 0:
            effective = float(n)
        elif q == 1:
            effective = math.exp(
                -sum(p * math.log(p) for p in probs))
        elif q == "inf":
            effective = 1.0 / max(probs)
        else:
            effective = (sum(p ** q for p in probs)
                         ** (1.0 / (1.0 - q)))
        entropy = (math.log(effective)
                   if effective else 0.0)
        ratio = (1.0 if previous is None
                 else effective / previous
                 if previous else 0.0)
        rows.append((q, effective, entropy,
                     effective / n if n else 0.0, ratio))
        previous = effective
    return rows


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "hill": hill_rows(freq, n, total),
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
    return {"hill": hill_rows(freq, n, total),
            "summary": [mu, med, std], "bands": bands}


def rounded_value(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def rounded_profile(ids):
    p = profile(ids)
    return {
        "hill": [
            tuple(rounded_value(v) for v in row)
            for row in p["hill"]],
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
        out += re.findall(r"analyze_results identifier-hill",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-hill", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_hill_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_hill_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_hill_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_hill_rows_exact():
    p = rounded_profile(identifier_stream())
    assert p["hill"] == EXPECTED_HILL
    assert [row[0] for row in EXPECTED_HILL] == ORDERS


def test_analyze_results_identifier_hill_core_identities():
    rows = EXPECTED_HILL
    assert rows[0][0] == 0
    assert rows[0][1] == float(EXPECTED_DISTINCT)
    assert rows[0][3] == 1.0
    assert rows[0][4] == 1.0
    assert rows[-1][0] == "inf"
    assert abs(rows[-1][1]
               - EXPECTED_TOTAL / EXPECTED_MAX_FREQUENCY) \
        < 1e-9
    effective = [row[1] for row in rows]
    assert effective == sorted(effective, reverse=True)
    for row in rows:
        q, eff, entropy, frac_n, ratio = row
        assert eff > 0.0
        assert abs(entropy - math.log(eff)) < 1e-9
        assert abs(frac_n - eff / EXPECTED_DISTINCT) < 1e-9
        assert 0.0 < frac_n <= 1.0
        assert 0.0 < ratio <= 1.0
    for previous, row in zip(rows, rows[1:]):
        assert abs(row[4] - row[1] / previous[1]) < 1e-9
    assert abs(rows[1][4] - rows[1][3]) < 1e-12


def test_analyze_results_identifier_hill_summary_exact():
    p = rounded_profile(identifier_stream())
    assert p["summary"] == EXPECTED_SUMMARY
    mu, med, std = EXPECTED_SUMMARY
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert EXPECTED_MIN_FREQUENCY <= med \
        <= EXPECTED_MAX_FREQUENCY
    assert std >= 0.0


def test_analyze_results_identifier_hill_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_analyze_results_identifier_hill_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_analyze_results_identifier_hill_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_analyze_results_identifier_hill_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[1]
    assert EXPECTED_SUMMARY[1] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_SUMMARY[0]
    assert EXPECTED_SUMMARY[0] <= EXPECTED_MAX_FREQUENCY
    for row in EXPECTED_HILL:
        assert 1.0 <= row[1] <= EXPECTED_DISTINCT
        assert row[2] >= 0.0
        assert 0.0 < row[3] <= 1.0
        assert 0.0 < row[4] <= 1.0


def test_analyze_results_identifier_hill_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_hill_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_hill_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_hill_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_hill_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["hill"] == [
        (0, 4.0, 1.38629436112, 1.0, 1.0),
        (0.5, 3.783433852191, 1.330632023767,
         0.945858463048, 0.945858463048),
        (1, 3.585988827057, 1.277034259466,
         0.896497206764, 0.947813274172),
        (1.5, 3.413200394794, 1.227650383347,
         0.853300098699, 0.95181568025),
        (2, 3.266666666667, 1.183770097008,
         0.816666666667, 0.957068524792),
        (3, 3.044711853406, 1.113406267261,
         0.761177963351, 0.932054649002),
        (4, 2.894580653931, 1.062840248696,
         0.723645163483, 0.950691163334),
        ("inf", 2.333333333333, 0.847297860387,
         0.583333333333, 0.806104100145)]
    assert p["summary"] == [1.75, 1.5, 0.829156197589]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["hill"] == [
        (0, 5.0, 1.609437912434, 1.0, 1.0),
        (0.5, 4.332447736317, 1.466132679365,
         0.866489547263, 0.866489547263),
        (1, 3.792685310766, 1.333074293477,
         0.758537062153, 0.875413978794),
        (1.5, 3.380426533846, 1.218001894979,
         0.676085306769, 0.891301612673),
        (2, 3.076923076923, 1.123930096652,
         0.615384615385, 0.910217407808),
        (3, 2.696799449853, 0.992065680938,
         0.539359889971, 0.876459821202),
        (4, 2.490790920806, 0.912600298918,
         0.498158184161, 0.923609992928),
        ("inf", 2.0, 0.69314718056, 0.4, 0.802957800791)]
    assert p["summary"] == [4.0, 3.0, 3.162277660168]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge: every ^qD is 0.0, H_q 0.0, ^qD/n 0.0,
    # ratio 1.0 for q=0 then 0.0 (previous ^prevD is 0).
    p = rounded_profile([])
    assert p["hill"] == [
        (q, 0.0, 0.0, 0.0, 1.0 if q == 0 else 0.0)
        for q in ORDERS]
    assert p["summary"] == [0.0, 0.0, 0.0]
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier: every ^qD is 1.0.
    for single in (["a", "a"], ["a"]):
        p = rounded_profile(single)
        assert p["hill"] == [
            (q, 1.0, 0.0, 1.0, 1.0) for q in ORDERS]
    p = rounded_profile(["a", "a"])
    assert p["summary"] == [2.0, 2.0, 0.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    p = rounded_profile(["a"])
    assert p["summary"] == [1.0, 1.0, 0.0]
    # Uniform frequencies: every ^qD equals n.
    p = rounded_profile(["a", "b"])
    assert p["hill"] == [
        (q, 2.0, 0.69314718056, 1.0, 1.0) for q in ORDERS]


def test_analyze_results_identifier_hill_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
