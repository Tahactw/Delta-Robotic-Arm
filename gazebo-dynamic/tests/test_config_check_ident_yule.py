"""Static parity contract (#5355): scripts/config_check.py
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
EXPECTED_INDICES = (0.243542435424,
 0.775630755153,
 5.669885490556,
 4.009214478923,
 28.057615497773,
 0.035640947467,
 0.861898581409,
 139.091243310957,
 0.007189525208,
 0.756457564576,
 0.234848484848,
 0.057195571956,
 0.242424242424)
EXPECTED_PAIRWISE = (0.532088319729,
 5.426343055131,
 22.387730007218,
 0.086267826256,
 0.899909539107,
 0.313992752101,
 1.0,
 0.013909124331)
EXPECTED_SPECTRUM = [(1, 31, 0.234848484848, 0.057195571956, 0.006698357822),
 (2, 32, 0.242424242424, 0.118081180812, 0.027657735523),
 (3, 19, 0.143939393939, 0.105166051661, 0.03694900605),
 (4, 8, 0.060606060606, 0.059040590406, 0.027657735523),
 (5, 13, 0.098484848485, 0.119926199262, 0.070224719101),
 (6, 7, 0.05303030303, 0.077490774908, 0.054451166811),
 (7, 6, 0.045454545455, 0.077490774908, 0.063526361279),
 (8, 3, 0.022727272727, 0.044280442804, 0.041486603284),
 (9, 6, 0.045454545455, 0.09963099631, 0.105012964564),
 (11, 1, 0.007575757576, 0.020295202952, 0.026145203111),
 (14, 1, 0.007575757576, 0.025830258303, 0.042350907519),
 (17, 1, 0.007575757576, 0.031365313653, 0.062445980985),
 (19, 1, 0.007575757576, 0.035055350554, 0.078003457217),
 (21, 1, 0.007575757576, 0.038745387454, 0.095289541919),
 (22, 1, 0.007575757576, 0.040590405904, 0.104580812446),
 (27, 1, 0.007575757576, 0.049815498155, 0.157519446845)]
EXPECTED_AGGREGATE = (69,
 (0.013994839227, 0.005401901469, 0.001944684529, 0.157519446845),
 [(0, []),
  (47,
   ['Report',
    'TOL',
    'all',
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
    'doc_seeds',
    'efforts',
    'elem',
    'failed',
    'failures',
    'floats',
    'get',
    'help',
    'high',
    'json',
    'low',
    'match',
    'object',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'seeds_match',
    'self',
    'sorted',
    'tag',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (17,
   ['ParseError',
    'Path',
    'add_argument',
    'args',
    'belt_default',
    'book',
    'doc',
    'exc',
    'group',
    'int',
    'list',
    'overrides',
    'parser',
    'root',
    'search_one',
    'seed_default',
    'suction']),
  (5, ['add', 'float', 'report', 'str', 'text'])],
 [('report', 27, 0.157519446845),
  ('float', 22, 0.104580812446),
  ('str', 21, 0.095289541919),
  ('text', 19, 0.078003457217),
  ('add', 17, 0.062445980985),
  ('int', 14, 0.042350907519),
  ('group', 11, 0.026145203111),
  ('ParseError', 9, 0.017502160761),
  ('Path', 9, 0.017502160761),
  ('args', 9, 0.017502160761)],
 [('Report', 3, 0.001944684529),
  ('all', 3, 0.001944684529),
  ('book_seeds', 3, 0.001944684529),
  ('defaults', 3, 0.001944684529),
  ('help', 3, 0.001944684529),
  ('high', 3, 0.001944684529),
  ('low', 3, 0.001944684529),
  ('match', 3, 0.001944684529),
  ('object', 3, 0.001944684529),
  ('path', 3, 0.001944684529)])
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
    "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614")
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
            r"config_check identifier-yule",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-yule", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_yule_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_yule_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_yule_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_yule_indices_exact():
    profile = yule_profile(identifier_stream())
    assert profile["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 13


def test_config_check_identifier_yule_indices_sane():
    ttr, herdan = EXPECTED_INDICES[0], EXPECTED_INDICES[1]
    assert 0.0 < ttr <= 1.0
    assert 0.0 < herdan <= 1.0
    assert EXPECTED_INDICES[7] > 0.0
    assert EXPECTED_INDICES[8] > 0.0
    assert abs(EXPECTED_INDICES[9] - (1.0 - ttr)) < 1e-9


def test_config_check_identifier_yule_pairwise_exact():
    profile = yule_profile(identifier_stream())
    assert profile["pairwise"] == EXPECTED_PAIRWISE
    assert len(EXPECTED_PAIRWISE) == 8


def test_config_check_identifier_yule_pairwise_identity():
    # Maas a2 * Dugast U is identically 1 when both are
    # defined; K/10^4 rescales the pinned Yule K.
    assert abs(EXPECTED_PAIRWISE[6] - 1.0) < 1e-9
    assert abs(EXPECTED_PAIRWISE[7]
               - EXPECTED_INDICES[7] / 10 ** 4) < 1e-9


def test_config_check_identifier_yule_spectrum_exact():
    profile = yule_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    ks = [row[0] for row in EXPECTED_SPECTRUM]
    assert ks == sorted(ks)


def test_config_check_identifier_yule_spectrum_sums():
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


def test_config_check_identifier_yule_aggregate_exact():
    profile = yule_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_config_check_identifier_yule_aggregate_ids():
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


def test_config_check_identifier_yule_aggregate_order():
    top_c = [e[2] for e in EXPECTED_AGGREGATE[3]]
    bottom_c = [e[2] for e in EXPECTED_AGGREGATE[4]]
    assert top_c == sorted(top_c, reverse=True)
    assert bottom_c == sorted(bottom_c)
    stats = EXPECTED_AGGREGATE[1]
    assert stats[2] <= stats[1] <= stats[3]
    assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_yule_summary_exact():
    profile = yule_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_yule_bands_exact():
    profile = yule_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_yule_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_yule_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_yule_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_yule_distribution():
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


def test_config_check_identifier_yule_probes():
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


def test_config_check_identifier_yule_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
