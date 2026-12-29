"""Static parity contract (#5414): scripts/closure_report.py
identifier-brunet lexical-richness profile vs documented
identifier-brunet anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; N = total
occurrences, V = distinct identifiers, f_i = frequency of
distinct identifier i, V1 = number with f_i == 1,
V2 = number with f_i == 2, mu = N/V (0.0 if V == 0),
median is type-7 Q(0.5), population std as usual).

Brunet index: for each a in (0.165, 0.17, 0.20),
W_a = N ** (V ** (-a)) (0.0 if N == 0 or V == 0); pinned
a, W_a, ln(W_a), log10(W_a) and 1/W_a, floats rounded to
12 decimal places (ln/log10/inverse 0.0 when W_a is 0).
Also pairwise differences W_0.165-W_0.17, W_0.17-W_0.20,
W_0.165-W_0.20 and ratios W_0.17/W_0.165, W_0.20/W_0.17,
W_0.20/W_0.165 (12dp, 0.0 on zero denominator), from raw
values.

Honore statistic: R_ln = 100*ln(N)/(1-V1/V) and
R_log10 = 100*log10(N)/(1-V1/V), each 0.0 if N <= 1 or
V == 0 or V1 == V; pinned V1, V2, V1/V, V2/V (Sichel S),
(V-V1)/V, R_ln, R_log10, R_ln/R_log10 (12dp, 0.0 on zero
denominator), sensitivity R_ln recomputed with V1-1
(floored at 0) and with V1+1 (capped at V; 0.0 if that
makes V1 == V), and each sensitivity value minus R_ln
(12dp), from raw values.

Frequency spectrum: for each k in 1..10 pinned V_k =
number of distinct identifiers with f_i == k, type share
V_k/V and token share k*V_k/N (12dp, 0.0 on zero
denominator); the same three values aggregated for
f_i > 10 (token share = sum of those f_i over N), labelled
"gt10". Also hapax token share V1/N, dis token share
2*V2/N, repeat type share (V-V1)/V and repeat token share
(N-V1)/N (12dp).

Leave-one-occurrence-out influence, eligible identifiers
f_i >= 3 only (all zero/empty if none): removing one
occurrence gives N' = N-1, V' = V, V1' = V1, so pinned
per eligible identifier (sorted by identifier, with f_i)
delta_W = W_0.165(N', V') - W_0.165(N, V) and
delta_R = R_ln(N', V', V1') - R_ln(N, V, V1), rounded to
12dp. Aggregate over eligible: count, mean/median/
minimum/maximum of delta_W and of delta_R (12dp, from raw
values); counts and sorted identifier lists by raw
delta_W in bands (-inf, -0.01), [-0.01, -0.001),
[-0.001, 0), [0, inf); top-10 eligible ranked by raw
delta_W descending, identifier ascending tie-break,
including f_i, delta_W, delta_R; bottom-10 eligible
ranked by raw delta_W ascending, identifier ascending
tie-break, including f_i, delta_W, delta_R.

Also overall TTR V/N, mu, median, population std (12dp);
counts and sorted lists with f_i > mu, f_i == mu,
f_i < mu; total and distinct identifiers, maximum/
minimum frequency with sorted lists at each,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at V; 0.0 if N == 0) rounded
to 12dp, top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-brunet`` anchors in
repo Markdown docs (exact set; no anchors invented).
Integer counts stay exact. Stdlib only; target script
is parsed as text, never imported/executed.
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
EXPECTED_BRUNET = [(0.165,
  15.245966816273,
  2.724314997011,
  1.183154970168,
  0.065591117444),
 (0.17,
  14.325460760476,
  2.662038426864,
  1.156108599401,
  0.069805782636),
 (0.2, 10.146832210438, 2.317161559281, 1.006330478874, 0.098552925609)]
EXPECTED_BRUNET_PAIR = (0.920506055797,
 4.178628550038,
 5.099134605835,
 0.939622979186,
 0.708307563721,
 0.665542063204)
EXPECTED_HONORE = (35,
 23,
 0.343137254902,
 0.225490196078,
 0.656862745098,
 889.614224682386,
 386.3545488022,
 2.302585092994,
 876.531662554704,
 903.093228086665,
 -13.082562127682,
 13.479003404279)
EXPECTED_SPECTRUM = [(1, 35, 0.343137254902, 0.101449275362),
 (2, 23, 0.225490196078, 0.133333333333),
 (3, 15, 0.147058823529, 0.130434782609),
 (4, 7, 0.06862745098, 0.08115942029),
 (5, 6, 0.058823529412, 0.086956521739),
 (6, 3, 0.029411764706, 0.052173913043),
 (7, 5, 0.049019607843, 0.101449275362),
 (8, 2, 0.019607843137, 0.046376811594),
 (9, 0, 0.0, 0.0),
 (10, 1, 0.009803921569, 0.028985507246),
 ('gt10', 5, 0.049019607843, 0.23768115942)]
EXPECTED_SPECTRUM_SHARES = (0.101449275362,
 0.133333333333,
 0.656862745098,
 0.898550724638)
EXPECTED_LOO = (44,
 (-0.020618315918, -0.020618315918, -0.020618315918, -0.020618315918),
 (-0.441912664346, -0.441912664346, -0.441912664346, -0.441912664346),
 [(44,
   ['COLUMN',
    'ValueError',
    'abs',
    'add_argument',
    'args',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fail_mm',
    'fieldnames',
    'float',
    'handle',
    'header',
    'high',
    'int',
    'len',
    'line',
    'list',
    'low',
    'match',
    'ordered',
    'os',
    'parser',
    'path',
    'paths',
    'print',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'stats',
    'str',
    'summarize',
    'sys',
    't',
    'thresholds',
    'values',
    'warn_mm',
    'worst']),
  (0, []),
  (0, []),
  (0, [])],
 [('COLUMN', 6, -0.020618315918, -0.441912664346),
  ('ValueError', 4, -0.020618315918, -0.441912664346),
  ('abs', 3, -0.020618315918, -0.441912664346),
  ('add_argument', 4, -0.020618315918, -0.441912664346),
  ('args', 5, -0.020618315918, -0.441912664346),
  ('basename', 5, -0.020618315918, -0.441912664346),
  ('count', 3, -0.020618315918, -0.441912664346),
  ('dict', 3, -0.020618315918, -0.441912664346),
  ('digest', 7, -0.020618315918, -0.441912664346),
  ('digests', 3, -0.020618315918, -0.441912664346)],
 [('COLUMN', 6, -0.020618315918, -0.441912664346),
  ('ValueError', 4, -0.020618315918, -0.441912664346),
  ('abs', 3, -0.020618315918, -0.441912664346),
  ('add_argument', 4, -0.020618315918, -0.441912664346),
  ('args', 5, -0.020618315918, -0.441912664346),
  ('basename', 5, -0.020618315918, -0.441912664346),
  ('count', 3, -0.020618315918, -0.441912664346),
  ('dict', 3, -0.020618315918, -0.441912664346),
  ('digest', 7, -0.020618315918, -0.441912664346),
  ('digests', 3, -0.020618315918, -0.441912664346)],
 [('COLUMN', 6, -0.020618315918, -0.441912664346),
  ('ValueError', 4, -0.020618315918, -0.441912664346),
  ('abs', 3, -0.020618315918, -0.441912664346),
  ('add_argument', 4, -0.020618315918, -0.441912664346),
  ('args', 5, -0.020618315918, -0.441912664346),
  ('basename', 5, -0.020618315918, -0.441912664346),
  ('count', 3, -0.020618315918, -0.441912664346),
  ('dict', 3, -0.020618315918, -0.441912664346),
  ('digest', 7, -0.020618315918, -0.441912664346),
  ('digests', 3, -0.020618315918, -0.441912664346),
  ('fail_mm', 7, -0.020618315918, -0.441912664346),
  ('fieldnames', 3, -0.020618315918, -0.441912664346),
  ('float', 11, -0.020618315918, -0.441912664346),
  ('handle', 4, -0.020618315918, -0.441912664346),
  ('header', 3, -0.020618315918, -0.441912664346),
  ('high', 3, -0.020618315918, -0.441912664346),
  ('int', 4, -0.020618315918, -0.441912664346),
  ('len', 4, -0.020618315918, -0.441912664346),
  ('line', 3, -0.020618315918, -0.441912664346),
  ('list', 7, -0.020618315918, -0.441912664346),
  ('low', 5, -0.020618315918, -0.441912664346),
  ('match', 3, -0.020618315918, -0.441912664346),
  ('ordered', 8, -0.020618315918, -0.441912664346),
  ('os', 8, -0.020618315918, -0.441912664346),
  ('parser', 6, -0.020618315918, -0.441912664346),
  ('path', 26, -0.020618315918, -0.441912664346),
  ('paths', 5, -0.020618315918, -0.441912664346),
  ('print', 10, -0.020618315918, -0.441912664346),
  ('rank', 5, -0.020618315918, -0.441912664346),
  ('raw', 3, -0.020618315918, -0.441912664346),
  ('reader', 5, -0.020618315918, -0.441912664346),
  ('seed_label', 4, -0.020618315918, -0.441912664346),
  ('seen', 4, -0.020618315918, -0.441912664346),
  ('self_test', 3, -0.020618315918, -0.441912664346),
  ('sorted', 3, -0.020618315918, -0.441912664346),
  ('stats', 15, -0.020618315918, -0.441912664346),
  ('str', 12, -0.020618315918, -0.441912664346),
  ('summarize', 3, -0.020618315918, -0.441912664346),
  ('sys', 3, -0.020618315918, -0.441912664346),
  ('t', 7, -0.020618315918, -0.441912664346),
  ('thresholds', 7, -0.020618315918, -0.441912664346),
  ('values', 18, -0.020618315918, -0.441912664346),
  ('warn_mm', 3, -0.020618315918, -0.441912664346),
  ('worst', 6, -0.020618315918, -0.441912664346)])
EXPECTED_SUMMARY = [0.295652173913, 3.382352941176, 2.0, 3.741772982411]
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


def brunet_w(total, distinct, a):
    if total == 0 or distinct == 0:
        return 0.0
    return total ** (distinct ** (-a))


def honore_r(total, distinct, v1, log_fn):
    if total <= 1 or distinct == 0 or v1 == distinct:
        return 0.0
    return 100.0 * log_fn(total) / (1.0 - v1 / distinct)


def brunet_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    brunet = []
    raw_w = {}
    for a in (0.165, 0.17, 0.20):
        w = brunet_w(total, distinct, a)
        raw_w[a] = w
        brunet.append((
            a, rounded(float(w)),
            rounded(math.log(w)) if w > 0 else 0.0,
            rounded(math.log10(w)) if w > 0 else 0.0,
            rounded(1.0 / w) if w else 0.0))
    brunet_pair = (
        rounded(raw_w[0.165] - raw_w[0.17]),
        rounded(raw_w[0.17] - raw_w[0.20]),
        rounded(raw_w[0.165] - raw_w[0.20]),
        rounded(raw_w[0.17] / raw_w[0.165]
                if raw_w[0.165] else 0.0),
        rounded(raw_w[0.20] / raw_w[0.17]
                if raw_w[0.17] else 0.0),
        rounded(raw_w[0.20] / raw_w[0.165]
                if raw_w[0.165] else 0.0))
    r_ln = honore_r(total, distinct, v1, math.log)
    r_log10 = honore_r(total, distinct, v1, math.log10)
    r_minus = honore_r(total, distinct,
                       max(v1 - 1, 0), math.log)
    r_plus = honore_r(total, distinct,
                      min(v1 + 1, distinct), math.log)
    honore = (
        v1, v2,
        rounded(v1 / distinct if distinct else 0.0),
        rounded(v2 / distinct if distinct else 0.0),
        rounded((distinct - v1) / distinct
                if distinct else 0.0),
        rounded(float(r_ln)), rounded(float(r_log10)),
        rounded(r_ln / r_log10 if r_log10 else 0.0),
        rounded(float(r_minus)), rounded(float(r_plus)),
        rounded(r_minus - r_ln), rounded(r_plus - r_ln))
    spectrum = []
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        spectrum.append((
            k, vk,
            rounded(vk / distinct if distinct else 0.0),
            rounded(k * vk / total if total else 0.0)))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append((
        "gt10", len(gt),
        rounded(len(gt) / distinct if distinct else 0.0),
        rounded(sum(gt) / total if total else 0.0)))
    spectrum_shares = (
        rounded(v1 / total if total else 0.0),
        rounded(2 * v2 / total if total else 0.0),
        rounded((distinct - v1) / distinct
                if distinct else 0.0),
        rounded((total - v1) / total if total else 0.0))
    eligible = sorted(x for x, f in freq.items() if f >= 3)
    if eligible:
        delta_w = (brunet_w(total - 1, distinct, 0.165)
                   - raw_w[0.165])
        delta_r = (honore_r(total - 1, distinct, v1,
                            math.log) - r_ln)
        bands_w = [
            sorted(x for x in eligible
                   if delta_w < -0.01),
            sorted(x for x in eligible
                   if -0.01 <= delta_w < -0.001),
            sorted(x for x in eligible
                   if -0.001 <= delta_w < 0),
            sorted(x for x in eligible
                   if delta_w >= 0)]
        top = sorted(eligible,
                     key=lambda x: (-delta_w, x))[:10]
        bottom = sorted(eligible,
                        key=lambda x: (delta_w, x))[:10]
        loo = (
            len(eligible),
            stats4([delta_w] * len(eligible)),
            stats4([delta_r] * len(eligible)),
            [(len(band), band) for band in bands_w],
            [(x, freq[x], rounded(float(delta_w)),
              rounded(float(delta_r))) for x in top],
            [(x, freq[x], rounded(float(delta_w)),
              rounded(float(delta_r))) for x in bottom],
            [(x, freq[x], rounded(float(delta_w)),
              rounded(float(delta_r)))
             for x in eligible])
    else:
        loo = (
            0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, [])],
            [], [], [])
    if total and distinct:
        mu = total / distinct
        vals = list(freq.values())
        summary = [rounded(distinct / total), rounded(mu),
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
        summary = [0.0, 0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {
        "brunet": brunet,
        "brunet_pair": brunet_pair,
        "honore": honore,
        "spectrum": spectrum,
        "spectrum_shares": spectrum_shares,
        "loo": loo,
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
            r"closure_report identifier-brunet",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brunet", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_brunet_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_brunet_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_brunet_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_brunet_rows_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet"] == EXPECTED_BRUNET
    assert [row[0] for row in EXPECTED_BRUNET] == [
        0.165, 0.17, 0.20]


def test_closure_report_identifier_brunet_pair_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet_pair"] == EXPECTED_BRUNET_PAIR
    assert len(EXPECTED_BRUNET_PAIR) == 6


def test_closure_report_identifier_brunet_relations():
    for a, w, ln_w, log10_w, inv_w in EXPECTED_BRUNET:
        assert w > 0.0
        assert abs(ln_w - math.log(w)) < 1e-9
        assert abs(log10_w - math.log10(w)) < 1e-9
        assert abs(inv_w - 1.0 / w) < 1e-9
        expected = EXPECTED_TOTAL ** (
            EXPECTED_DISTINCT ** (-a))
        assert abs(w - expected) < 1e-9
    pair = EXPECTED_BRUNET_PAIR
    assert abs(pair[2] - (pair[0] + pair[1])) < 1e-9
    assert abs(pair[5] - pair[3] * pair[4]) < 1e-9


def test_closure_report_identifier_brunet_honore_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["honore"] == EXPECTED_HONORE
    assert len(EXPECTED_HONORE) == 12


def test_closure_report_identifier_brunet_honore_relations():
    honore = EXPECTED_HONORE
    assert honore[0] == EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    assert honore[1] == EXPECTED_FREQUENCY_OF_FREQUENCIES[2]
    assert abs(honore[2]
               - honore[0] / EXPECTED_DISTINCT) < 1e-9
    assert abs(honore[4] - (1.0 - honore[2])) < 1e-9
    if honore[6]:
        assert abs(honore[7]
                   - honore[5] / honore[6]) < 1e-9
        assert abs(honore[7] - math.log(10)) < 1e-9
    assert abs(honore[10] - (honore[8] - honore[5])) < 1e-9
    assert abs(honore[11] - (honore[9] - honore[5])) < 1e-9


def test_closure_report_identifier_brunet_spectrum_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_closure_report_identifier_brunet_spectrum_shares():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum_shares"] == (
        EXPECTED_SPECTRUM_SHARES)
    shares = EXPECTED_SPECTRUM_SHARES
    assert abs(shares[0] - EXPECTED_SPECTRUM[0][3]) < 1e-12
    assert abs(shares[1] - EXPECTED_SPECTRUM[1][3]) < 1e-12
    assert abs(shares[2] - (1.0 - EXPECTED_HONORE[2])) < 1e-9
    assert abs(shares[3] - (1.0 - shares[0])) < 1e-9


def test_closure_report_identifier_brunet_loo_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["loo"] == EXPECTED_LOO


def test_closure_report_identifier_brunet_loo_ids():
    band_ids = []
    for count, band in EXPECTED_LOO[3]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(band_ids) == EXPECTED_LOO[0]
    assert len(set(band_ids)) == len(band_ids)
    per_id = EXPECTED_LOO[6]
    assert [e[0] for e in per_id] == sorted(band_ids)
    assert all(e[1] >= 3 for e in per_id)
    top_ids = [e[0] for e in EXPECTED_LOO[4]]
    bottom_ids = [e[0] for e in EXPECTED_LOO[5]]
    assert set(top_ids) <= set(band_ids)
    assert set(bottom_ids) <= set(band_ids)


def test_closure_report_identifier_brunet_loo_order():
    top_w = [e[2] for e in EXPECTED_LOO[4]]
    bottom_w = [e[2] for e in EXPECTED_LOO[5]]
    assert top_w == sorted(top_w, reverse=True)
    assert bottom_w == sorted(bottom_w)
    for stats in (EXPECTED_LOO[1], EXPECTED_LOO[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    if EXPECTED_LOO[6]:
        assert len(set(e[2] for e in EXPECTED_LOO[6])) == 1
        assert len(set(e[3] for e in EXPECTED_LOO[6])) == 1


def test_closure_report_identifier_brunet_summary_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_brunet_bands_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_brunet_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_brunet_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_brunet_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_brunet_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_brunet_probes():
    empty = brunet_profile([])
    assert empty["brunet"] == [
        (0.165, 0.0, 0.0, 0.0, 0.0),
        (0.17, 0.0, 0.0, 0.0, 0.0),
        (0.2, 0.0, 0.0, 0.0, 0.0)]
    assert empty["brunet_pair"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["honore"] == (
        0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0)
    assert empty["spectrum"][-1] == ("gt10", 0, 0.0, 0.0)
    assert empty["spectrum_shares"] == (0.0, 0.0, 0.0, 0.0)
    assert empty["loo"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = brunet_profile(["a"])
    assert single["brunet"] == [
        (0.165, 1.0, 0.0, 0.0, 1.0),
        (0.17, 1.0, 0.0, 0.0, 1.0),
        (0.2, 1.0, 0.0, 0.0, 1.0)]
    assert single["brunet_pair"] == (
        0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
    assert single["honore"] == (
        1, 0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0)
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = brunet_profile(["a", "b", "a"])
    assert trio["brunet"][0] == (
        0.165, 2.664146202654, 0.979883632048,
        0.425558054306, 0.375354775576)
    assert trio["brunet_pair"] == (
        0.00901653585, 0.05282478131, 0.06184131716,
        0.99661560021, 0.980104632188, 0.976787566276)
    assert trio["honore"] == (
        1, 1, 0.5, 0.5, 0.5, 219.722457733622,
        95.424250943932, 2.302585092994,
        109.861228866811, 0.0, -109.861228866811,
        -219.722457733622)
    assert trio["spectrum_shares"] == (
        0.333333333333, 0.666666666667, 0.5,
        0.666666666667)
    assert trio["loo"][0] == 0
    repeated = brunet_profile(["a"] * 10)
    assert repeated["brunet"] == [
        (0.165, 10.0, 2.302585092994, 1.0, 0.1),
        (0.17, 10.0, 2.302585092994, 1.0, 0.1),
        (0.2, 10.0, 2.302585092994, 1.0, 0.1)]
    assert repeated["honore"] == (
        0, 0, 0.0, 0.0, 1.0, 230.258509299405, 100.0,
        2.302585092994, 230.258509299405, 0.0, 0.0,
        -230.258509299405)
    assert repeated["spectrum"][9] == (10, 1, 1.0, 1.0)
    assert repeated["loo"][0] == 1
    assert repeated["loo"][4] == [
        ("a", 10, -1.0, -10.536051565783)]
    assert repeated["loo"][3][0] == (1, ["a"])
    mixed = brunet_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["brunet"][0] == (
        0.165, 4.45800918311, 1.494702294879,
        0.649140958754, 0.224315374627)
    assert mixed["honore"][5] == 268.763920384208
    assert mixed["honore"][8] == 179.175946922806
    assert mixed["honore"][9] == 537.527840768416
    assert mixed["loo"][4] == [
        ("a", 3, -0.628992733333, -27.348233519093)]


def test_closure_report_identifier_brunet_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
