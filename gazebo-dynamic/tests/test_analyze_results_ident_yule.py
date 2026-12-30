"""Static parity contract (#5353): scripts/analyze_results.py
identifier-yule lexical-diversity profile vs documented
identifier-yule anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; N = total
occurrences, n = distinct identifiers, f_i = frequency of
distinct identifier i, mu = N/n (0.0 if n==0), median is
type-7 Q(0.5), population std as usual, V_k = number of
distinct identifiers with f_i == k).

Lexical-diversity indices, in pinned order, each rounded
to 12 decimal places (0.0 whenever a denominator or log
argument is invalid or zero): type-token ratio TTR = n/N;
Herdan C = ln(n)/ln(N); Guiraud R = n/sqrt(N); corrected
Guiraud R_c = n/sqrt(2N); Dugast U = (ln N)^2 /
(ln N - ln n); Maas a2 = (ln N - ln n)/(ln N)^2; Summer
S = ln(ln n)/ln(ln N); Yule K = 10^4 *
(sum_k k^2*V_k - N)/N^2; Yule characteristic 1/K (0.0 if
K==0); repeat rate (N-n)/N; hapax share V_1/n; hapax
token share V_1/N; dis-legomena share V_2/n.

Pairwise values, in pinned order, from the raw (unrounded)
indices, rounded to 12dp (0.0 on zero denominator):
C-TTR, R-TTR, U-R, S-C, C/S, TTR/C, a2*U (product),
K/10^4.

Frequency-spectrum contributions, ordered by k
ascending: for each distinct frequency k present, pin
(k, V_k, type share V_k/n, token share k*V_k/N, squared
contribution share k^2*V_k / sum_j(j^2*V_j)), floats
rounded to 12dp (0.0 on zero denominator).

Per-identifier squared contribution c_i = f_i^2 /
sum_j(f_j^2) (0.0 if denominator 0), rounded to 12dp
where pinned per identifier. Aggregate over eligible
identifiers (f_i>=3; all zero/empty if none), computed
from raw c_i: eligible count, mean/median/minimum/
maximum c_i (12dp), counts and sorted identifier lists
by raw c_i in [0,0.001), [0.001,0.01), [0.01,0.05),
[0.05,1.0], top-10 eligible ranked by raw c_i descending
with identifier ascending tie-break including f_i and
rounded c_i, bottom-10 eligible ranked by raw c_i
ascending with identifier ascending tie-break including
f_i and rounded c_i.

Also summary [mu, median, population std] (12dp); counts
and sorted lists with f_i > mu, f_i == mu, f_i < mu;
total and distinct identifiers, maximum/minimum
frequency with sorted lists at each, top-1/top-5/top-10
frequency shares (sum of largest k frequencies / N, k
capped at n; 0.0 if N==0) rounded to 12dp, top-10 ranked
by frequency descending with identifier ascending
tie-break including frequency, bottom-10 ranked by
frequency ascending with identifier ascending tie-break
including frequency, full frequency-of-frequencies
distribution, first/last identifiers, a SHA-256 digest
of the ordered identifier stream, and documented
``identifier-yule`` anchors in repo Markdown docs (exact
set; no anchors invented). Integer counts stay exact.
Stdlib only; target script is parsed as text, never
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
EXPECTED_INDICES = (0.158662092624,
 0.739287442546,
 5.417793567081,
 3.830958570352,
 27.084749717771,
 0.036921146048,
 0.845460343791,
 188.370320898882,
 0.005308691917,
 0.841337907376,
 0.232432432432,
 0.036878216123,
 0.2)
EXPECTED_PAIRWISE = (0.580625349922,
 5.259131474457,
 21.66695615069,
 0.106172901245,
 0.874420010324,
 0.214614889275,
 1.0,
 0.01883703209)
EXPECTED_SPECTRUM = [(1, 43, 0.232432432432, 0.036878216123, 0.001605915745),
 (2, 37, 0.2, 0.06346483705, 0.005527337915),
 (3, 25, 0.135135135135, 0.064322469983, 0.008403047505),
 (4, 17, 0.091891891892, 0.058319039451, 0.010158350762),
 (5, 11, 0.059459459459, 0.047169811321, 0.010270391395),
 (6, 9, 0.048648648649, 0.046312178388, 0.012100388408),
 (7, 5, 0.027027027027, 0.030017152659, 0.009149985061),
 (8, 3, 0.016216216216, 0.020583190395, 0.007170600538),
 (9, 2, 0.010810810811, 0.015437392796, 0.006050194204),
 (10, 2, 0.010810810811, 0.017152658662, 0.00746937556),
 (11, 3, 0.016216216216, 0.028301886792, 0.013556916642),
 (12, 3, 0.016216216216, 0.030874785592, 0.01613385121),
 (13, 2, 0.010810810811, 0.022298456261, 0.012623244697),
 (14, 2, 0.010810810811, 0.024013722127, 0.014639976098),
 (15, 2, 0.010810810811, 0.025728987993, 0.01680609501),
 (16, 1, 0.005405405405, 0.01372212693, 0.009560800717),
 (17, 2, 0.010810810811, 0.029159519726, 0.021586495369),
 (18, 2, 0.010810810811, 0.030874785592, 0.024200776815),
 (19, 1, 0.005405405405, 0.016295025729, 0.013482222886),
 (21, 2, 0.010810810811, 0.03602058319, 0.03293994622),
 (22, 1, 0.005405405405, 0.018867924528, 0.018075888856),
 (23, 2, 0.010810810811, 0.039451114923, 0.039512996713),
 (26, 1, 0.005405405405, 0.022298456261, 0.025246489393),
 (30, 3, 0.016216216216, 0.077186963979, 0.100836570063),
 (32, 1, 0.005405405405, 0.027444253859, 0.038243202868),
 (36, 1, 0.005405405405, 0.030874785592, 0.04840155363),
 (44, 1, 0.005405405405, 0.037735849057, 0.072303555423),
 (104, 1, 0.005405405405, 0.089193825043, 0.403943830296)]
EXPECTED_AGGREGATE = (105,
 (0.009455873775, 0.000933671945, 0.0003361219, 0.403943830296),
 [(53,
   ['OSError',
    'REQUIRED_FIELDS',
    'Sequence',
    'add_argument',
    'aggregate',
    'args',
    'argv',
    'by_seed',
    'correct',
    'default_factory',
    'deficient',
    'digest',
    'directory',
    'errors',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
    'found',
    'glob',
    'headers',
    'help',
    'in_box',
    'inputs',
    'is_file',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'line',
    'message',
    'object',
    'parser',
    'paths',
    'pos',
    'print',
    're',
    'resolved',
    'row',
    'rows',
    'seen',
    'seen_cubes',
    'seen_final',
    'status',
    'total_counted',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (34,
   ['EXPECTED_COLORS',
    'FileReport',
    'Optional',
    '__name__',
    'add',
    'append',
    'bool',
    'counts',
    'cube',
    'cube_index',
    'dict',
    'duplicate_of',
    'entry',
    'event_colors',
    'events',
    'float',
    'fmt',
    'group',
    'i',
    'is_int',
    'is_number',
    'isinstance',
    'len',
    'lines',
    'list',
    'match',
    'matches',
    'seed',
    'set',
    'sum',
    'summary',
    'type',
    'unique',
    'valid']),
  (16,
   ['Path',
    'color',
    'cubes',
    'data',
    'event',
    'get',
    'int',
    'label',
    'name',
    'path',
    'r',
    'reports',
    'sorted',
    'str',
    'value',
    'verified']),
  (2, ['error', 'report'])],
 [('report', 104, 0.403943830296),
  ('error', 44, 0.072303555423),
  ('name', 36, 0.04840155363),
  ('r', 32, 0.038243202868),
  ('cubes', 30, 0.033612190021),
  ('path', 30, 0.033612190021),
  ('value', 30, 0.033612190021),
  ('data', 26, 0.025246489393),
  ('color', 23, 0.019756498357),
  ('get', 23, 0.019756498357)],
 [('OSError', 3, 0.0003361219),
  ('REQUIRED_FIELDS', 3, 0.0003361219),
  ('add_argument', 3, 0.0003361219),
  ('aggregate', 3, 0.0003361219),
  ('argv', 3, 0.0003361219),
  ('by_seed', 3, 0.0003361219),
  ('default_factory', 3, 0.0003361219),
  ('deficient', 3, 0.0003361219),
  ('directory', 3, 0.0003361219),
  ('field', 3, 0.0003361219)])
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
    "9148777b5557006514eae1be868e415d2bb23a4d603b8449944e8c6534db0015")
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def walk(node):
        ident = None
        if isinstance(node, ast.Name):
            ident = node.id
        elif isinstance(node, ast.arg):
            ident = node.arg
        elif isinstance(node, (ast.FunctionDef,
                               ast.AsyncFunctionDef,
                               ast.ClassDef)):
            ident = node.name
        elif isinstance(node, ast.Attribute):
            ident = node.attr
        elif isinstance(node, ast.keyword) \
                and node.arg is not None:
            ident = node.arg
        if ident is not None:
            found.append((node.lineno, node.col_offset,
                          len(found), ident))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    found.sort(key=lambda item: item[:3])
    return [item[3] for item in found]


def frequencies(ids):
    return Counter(ids)


def at_frequency(ids, frequency):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == frequency)


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def rounded(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def mean_of(vals):
    return sum(vals) / len(vals) if vals else 0.0


def pop_std(vals):
    if not vals:
        return 0.0
    mu = mean_of(vals)
    return math.sqrt(
        sum((v - mu) ** 2 for v in vals) / len(vals))


def stats4(vals):
    if not vals:
        return (0.0, 0.0, 0.0, 0.0)
    return (rounded(mean_of(vals)),
            rounded(float(median_of(vals))),
            rounded(float(min(vals))),
            rounded(float(max(vals))))


def safe_log(value):
    return math.log(value) if value > 0 else None


def yule_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    spectrum_counts = Counter(freq.values())
    ln_total = safe_log(total)
    ln_distinct = safe_log(distinct)
    ttr = distinct / total if total else 0.0
    if ln_distinct is not None and ln_total:
        herdan = ln_distinct / ln_total
    else:
        herdan = 0.0
    guiraud = distinct / math.sqrt(total) if total else 0.0
    guiraud_c = (distinct / math.sqrt(2 * total)
                 if total else 0.0)
    if (ln_total is not None and ln_distinct is not None
            and ln_total != ln_distinct):
        dugast = ln_total ** 2 / (ln_total - ln_distinct)
    else:
        dugast = 0.0
    if ln_total and ln_distinct is not None:
        maas = (ln_total - ln_distinct) / ln_total ** 2
    else:
        maas = 0.0
    ln_ln_distinct = (safe_log(ln_distinct)
                      if ln_distinct is not None else None)
    ln_ln_total = (safe_log(ln_total)
                   if ln_total is not None else None)
    if ln_ln_distinct is not None and ln_ln_total:
        summer = ln_ln_distinct / ln_ln_total
    else:
        summer = 0.0
    squared_sum = sum(k * k * v
                      for k, v in spectrum_counts.items())
    if total:
        yule_k = 10 ** 4 * (squared_sum - total) / total ** 2
    else:
        yule_k = 0.0
    indices_raw = (
        ttr, herdan, guiraud, guiraud_c, dugast, maas,
        summer, yule_k, 1.0 / yule_k if yule_k else 0.0,
        (total - distinct) / total if total else 0.0,
        spectrum_counts.get(1, 0) / distinct
        if distinct else 0.0,
        spectrum_counts.get(1, 0) / total if total else 0.0,
        spectrum_counts.get(2, 0) / distinct
        if distinct else 0.0)
    indices = tuple(rounded(float(v)) for v in indices_raw)
    pairwise = tuple(rounded(float(v)) for v in (
        herdan - ttr, guiraud - ttr, dugast - guiraud,
        summer - herdan,
        herdan / summer if summer else 0.0,
        ttr / herdan if herdan else 0.0,
        maas * dugast, yule_k / 10 ** 4))
    spectrum = [
        (k, spectrum_counts[k],
         rounded(spectrum_counts[k] / distinct
                 if distinct else 0.0),
         rounded(k * spectrum_counts[k] / total
                 if total else 0.0),
         rounded(k * k * spectrum_counts[k] / squared_sum
                 if squared_sum else 0.0))
        for k in sorted(spectrum_counts)]
    raw_c = {
        ident: (f * f / squared_sum if squared_sum else 0.0)
        for ident, f in freq.items()}
    eligible = sorted(x for x, f in freq.items() if f >= 3)
    if eligible:
        bands_c = [
            sorted(x for x in eligible if raw_c[x] < 0.001),
            sorted(x for x in eligible
                   if 0.001 <= raw_c[x] < 0.01),
            sorted(x for x in eligible
                   if 0.01 <= raw_c[x] < 0.05),
            sorted(x for x in eligible
                   if 0.05 <= raw_c[x] <= 1.0)]
        top = sorted(eligible,
                     key=lambda x: (-raw_c[x], x))[:10]
        bottom = sorted(eligible,
                        key=lambda x: (raw_c[x], x))[:10]
        aggregate = (
            len(eligible),
            stats4([raw_c[x] for x in eligible]),
            [(len(band), band) for band in bands_c],
            [(x, freq[x], rounded(raw_c[x])) for x in top],
            [(x, freq[x], rounded(raw_c[x]))
             for x in bottom])
    else:
        aggregate = (
            0, (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, [])],
            [], [])
    if total and distinct:
        mu = total / distinct
        vals = list(freq.values())
        summary = [rounded(mu),
                   rounded(float(median_of(vals))),
                   rounded(pop_std(vals))]
        bands = {
            "above_mean": sorted(
                x for x, f in freq.items()
                if f * distinct > total),
            "at_mean": sorted(
                x for x, f in freq.items()
                if f * distinct == total),
            "below_mean": sorted(
                x for x, f in freq.items()
                if f * distinct < total)}
    else:
        summary = [0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {
        "indices": indices,
        "pairwise": pairwise,
        "spectrum": spectrum,
        "aggregate": aggregate,
        "summary": summary,
        "bands": bands,
    }


def top_shares(ids):
    freq = frequencies(ids)
    total = len(ids)
    if not total:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [rounded(sum(desc[:min(k, len(desc))]) / total)
            for k in (1, 5, 10)]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(
            r"analyze_results identifier-yule",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-yule", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_yule_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_yule_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_yule_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_yule_indices_exact():
    profile = yule_profile(identifier_stream())
    assert profile["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 13


def test_analyze_results_identifier_yule_indices_sane():
    ttr, herdan = EXPECTED_INDICES[0], EXPECTED_INDICES[1]
    assert 0.0 < ttr <= 1.0
    assert 0.0 < herdan <= 1.0
    assert EXPECTED_INDICES[7] > 0.0
    assert EXPECTED_INDICES[8] > 0.0
    assert abs(EXPECTED_INDICES[9] - (1.0 - ttr)) < 1e-9


def test_analyze_results_identifier_yule_pairwise_exact():
    profile = yule_profile(identifier_stream())
    assert profile["pairwise"] == EXPECTED_PAIRWISE
    assert len(EXPECTED_PAIRWISE) == 8


def test_analyze_results_identifier_yule_pairwise_identity():
    # Maas a2 * Dugast U is identically 1 when both are
    # defined; K/10^4 rescales the pinned Yule K.
    assert abs(EXPECTED_PAIRWISE[6] - 1.0) < 1e-9
    assert abs(EXPECTED_PAIRWISE[7]
               - EXPECTED_INDICES[7] / 10 ** 4) < 1e-9


def test_analyze_results_identifier_yule_spectrum_exact():
    profile = yule_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    ks = [row[0] for row in EXPECTED_SPECTRUM]
    assert ks == sorted(ks)


def test_analyze_results_identifier_yule_spectrum_sums():
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert sum(row[0] * row[1]
               for row in EXPECTED_SPECTRUM) == (
                   EXPECTED_TOTAL)
    assert abs(sum(row[2] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9
    assert abs(sum(row[4] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_analyze_results_identifier_yule_aggregate_exact():
    profile = yule_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_analyze_results_identifier_yule_aggregate_ids():
    band_ids = []
    for count, band in EXPECTED_AGGREGATE[2]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(band_ids) == EXPECTED_AGGREGATE[0]
    assert len(set(band_ids)) == len(band_ids)
    top_ids = [e[0] for e in EXPECTED_AGGREGATE[3]]
    bottom_ids = [e[0] for e in EXPECTED_AGGREGATE[4]]
    assert set(top_ids) <= set(band_ids)
    assert set(bottom_ids) <= set(band_ids)
    assert all(e[1] >= 3 for e in EXPECTED_AGGREGATE[3])
    assert all(e[1] >= 3 for e in EXPECTED_AGGREGATE[4])


def test_analyze_results_identifier_yule_aggregate_order():
    top_c = [e[2] for e in EXPECTED_AGGREGATE[3]]
    bottom_c = [e[2] for e in EXPECTED_AGGREGATE[4]]
    assert top_c == sorted(top_c, reverse=True)
    assert bottom_c == sorted(bottom_c)
    stats = EXPECTED_AGGREGATE[1]
    assert stats[2] <= stats[1] <= stats[3]
    assert stats[2] <= stats[0] <= stats[3]


def test_analyze_results_identifier_yule_summary_exact():
    profile = yule_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_yule_bands_exact():
    profile = yule_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_yule_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_yule_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_yule_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_yule_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)
    # Spectrum V_k is the same distribution, by k.
    assert {row[0]: row[1]
            for row in EXPECTED_SPECTRUM} == dist


def test_analyze_results_identifier_yule_probes():
    empty = yule_profile([])
    assert empty["indices"] == (0.0,) * 13
    assert empty["pairwise"] == (0.0,) * 8
    assert empty["spectrum"] == []
    assert empty["aggregate"] == (
        0, (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [])
    single = yule_profile(["a"])
    assert single["indices"] == (
        1.0, 0.0, 1.0, 0.707106781187, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 1.0, 1.0, 0.0)
    assert single["spectrum"] == [(1, 1, 1.0, 1.0, 1.0)]
    trio = yule_profile(["a", "b", "a"])
    assert trio["indices"] == (
        0.666666666667, 0.630929753571, 1.154700538379,
        0.816496580928, 2.976702400964, 0.33594221568,
        -3.897090766152, 2222.222222222222, 0.00045,
        0.333333333333, 0.5, 0.333333333333, 0.5)
    assert trio["pairwise"][6] == 1.0
    assert trio["spectrum"] == [
        (1, 1, 0.5, 0.333333333333, 0.2),
        (2, 1, 0.5, 0.666666666667, 0.8)]
    assert trio["aggregate"][0] == 0
    sextet = yule_profile(["a", "a", "a", "b", "b", "c"])
    assert sextet["aggregate"][0] == 1
    assert sextet["aggregate"][3] == [
        ("a", 3, 0.642857142857)]
    assert sextet["aggregate"][2][3] == (1, ["a"])


def test_analyze_results_identifier_yule_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
