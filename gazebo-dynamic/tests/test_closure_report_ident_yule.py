"""Static parity contract (#5354): scripts/closure_report.py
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
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_INDICES = (0.295652173913,
 0.791467041785,
 5.491495400993,
 3.883073636897,
 28.022162381609,
 0.035686039727,
 0.867522761913,
 189.035916824197,
 0.00529,
 0.704347826087,
 0.343137254902,
 0.101449275362,
 0.225490196078)
EXPECTED_PAIRWISE = (0.495814867871,
 5.19584322708,
 22.530666980615,
 0.076055720128,
 0.912330000471,
 0.373549570992,
 1.0,
 0.018903591682)
EXPECTED_SPECTRUM = [(1, 35, 0.343137254902, 0.101449275362, 0.013487475915),
 (2, 23, 0.225490196078, 0.133333333333, 0.035452793834),
 (3, 15, 0.147058823529, 0.130434782609, 0.052023121387),
 (4, 7, 0.06862745098, 0.08115942029, 0.043159922929),
 (5, 6, 0.058823529412, 0.086956521739, 0.057803468208),
 (6, 3, 0.029411764706, 0.052173913043, 0.04161849711),
 (7, 5, 0.049019607843, 0.101449275362, 0.094412331407),
 (8, 2, 0.019607843137, 0.046376811594, 0.049325626204),
 (10, 1, 0.009803921569, 0.028985507246, 0.038535645472),
 (11, 1, 0.009803921569, 0.031884057971, 0.046628131021),
 (12, 1, 0.009803921569, 0.034782608696, 0.05549132948),
 (15, 1, 0.009803921569, 0.04347826087, 0.086705202312),
 (18, 1, 0.009803921569, 0.052173913043, 0.124855491329),
 (26, 1, 0.009803921569, 0.075362318841, 0.260500963391)]
EXPECTED_AGGREGATE = (44,
 (0.021614993869, 0.007899807322, 0.003468208092, 0.260500963391),
 [(0, []),
  (28,
   ['ValueError',
    'abs',
    'add_argument',
    'args',
    'basename',
    'count',
    'dict',
    'digests',
    'fieldnames',
    'handle',
    'header',
    'high',
    'int',
    'len',
    'line',
    'low',
    'match',
    'paths',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    'warn_mm']),
  (12,
   ['COLUMN',
    'digest',
    'fail_mm',
    'float',
    'list',
    'ordered',
    'os',
    'parser',
    'print',
    't',
    'thresholds',
    'worst']),
  (4, ['path', 'stats', 'str', 'values'])],
 [('path', 26, 0.260500963391),
  ('values', 18, 0.124855491329),
  ('stats', 15, 0.086705202312),
  ('str', 12, 0.05549132948),
  ('float', 11, 0.046628131021),
  ('print', 10, 0.038535645472),
  ('ordered', 8, 0.024662813102),
  ('os', 8, 0.024662813102),
  ('digest', 7, 0.018882466281),
  ('fail_mm', 7, 0.018882466281)],
 [('abs', 3, 0.003468208092),
  ('count', 3, 0.003468208092),
  ('dict', 3, 0.003468208092),
  ('digests', 3, 0.003468208092),
  ('fieldnames', 3, 0.003468208092),
  ('header', 3, 0.003468208092),
  ('high', 3, 0.003468208092),
  ('line', 3, 0.003468208092),
  ('match', 3, 0.003468208092),
  ('raw', 3, 0.003468208092)])
EXPECTED_SUMMARY = [3.382352941176, 2.0, 3.741772982411]
EXPECTED_BANDS = {'above_mean': ['COLUMN',
                'ValueError',
                'add_argument',
                'args',
                'basename',
                'digest',
                'fail_mm',
                'float',
                'handle',
                'int',
                'len',
                'list',
                'low',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'print',
                'rank',
                'reader',
                'seed_label',
                'seen',
                'stats',
                'str',
                't',
                'thresholds',
                'values',
                'worst'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'DictReader',
                'OSError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'abspath',
                'action',
                'append',
                'argparse',
                'argv',
                'ceil',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'description',
                'dict',
                'digests',
                'dirname',
                'encoding',
                'exc',
                'exit',
                'fieldnames',
                'file',
                'file_digest',
                'floor',
                'format',
                'get',
                'glob',
                'group',
                'hashlib',
                'header',
                'help',
                'here',
                'hexdigest',
                'high',
                'items',
                'iter',
                'join',
                'line',
                'main',
                'match',
                'math',
                'max',
                'md5',
                'nargs',
                'newline',
                'open',
                'parse_args',
                'pattern',
                'pct',
                'percentile',
                'raw',
                're',
                'read',
                'read_closure',
                'report',
                'row',
                'search',
                'self_test',
                'sorted',
                'stderr',
                'strip',
                'sum',
                'summarize',
                'sys',
                'type',
                'update',
                'v',
                'warn_mm']}
EXPECTED_BAND_COUNTS = {'above_mean': 29, 'at_mean': 0, 'below_mean': 73}
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26),
 (2, 'values', 18),
 (3, 'stats', 15),
 (4, 'str', 12),
 (5, 'float', 11),
 (6, 'print', 10),
 (7, 'ordered', 8),
 (8, 'os', 8),
 (9, 'digest', 7),
 (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'DictReader', 1),
 (3, 'OSError', 1),
 (4, '__doc__', 1),
 (5, '__file__', 1),
 (6, '__name__', 1),
 (7, 'abspath', 1),
 (8, 'action', 1),
 (9, 'append', 1),
 (10, 'argparse', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 35,
 2: 23,
 3: 15,
 4: 7,
 5: 6,
 6: 3,
 7: 5,
 8: 2,
 10: 1,
 11: 1,
 12: 1,
 15: 1,
 18: 1,
 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db")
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
            r"closure_report identifier-yule",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-yule", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_yule_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_yule_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_yule_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_yule_indices_exact():
    profile = yule_profile(identifier_stream())
    assert profile["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 13


def test_closure_report_identifier_yule_indices_sane():
    ttr, herdan = EXPECTED_INDICES[0], EXPECTED_INDICES[1]
    assert 0.0 < ttr <= 1.0
    assert 0.0 < herdan <= 1.0
    assert EXPECTED_INDICES[7] > 0.0
    assert EXPECTED_INDICES[8] > 0.0
    assert abs(EXPECTED_INDICES[9] - (1.0 - ttr)) < 1e-9


def test_closure_report_identifier_yule_pairwise_exact():
    profile = yule_profile(identifier_stream())
    assert profile["pairwise"] == EXPECTED_PAIRWISE
    assert len(EXPECTED_PAIRWISE) == 8


def test_closure_report_identifier_yule_pairwise_identity():
    # Maas a2 * Dugast U is identically 1 when both are
    # defined; K/10^4 rescales the pinned Yule K.
    assert abs(EXPECTED_PAIRWISE[6] - 1.0) < 1e-9
    assert abs(EXPECTED_PAIRWISE[7]
               - EXPECTED_INDICES[7] / 10 ** 4) < 1e-9


def test_closure_report_identifier_yule_spectrum_exact():
    profile = yule_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    ks = [row[0] for row in EXPECTED_SPECTRUM]
    assert ks == sorted(ks)


def test_closure_report_identifier_yule_spectrum_sums():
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


def test_closure_report_identifier_yule_aggregate_exact():
    profile = yule_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_yule_aggregate_ids():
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


def test_closure_report_identifier_yule_aggregate_order():
    top_c = [e[2] for e in EXPECTED_AGGREGATE[3]]
    bottom_c = [e[2] for e in EXPECTED_AGGREGATE[4]]
    assert top_c == sorted(top_c, reverse=True)
    assert bottom_c == sorted(bottom_c)
    stats = EXPECTED_AGGREGATE[1]
    assert stats[2] <= stats[1] <= stats[3]
    assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_yule_summary_exact():
    profile = yule_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_yule_bands_exact():
    profile = yule_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_yule_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_yule_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_yule_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_yule_distribution():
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


def test_closure_report_identifier_yule_probes():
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


def test_closure_report_identifier_yule_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
