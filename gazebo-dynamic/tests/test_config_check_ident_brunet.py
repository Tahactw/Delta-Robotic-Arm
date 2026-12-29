"""Static parity contract (#5415): scripts/config_check.py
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
EXPECTED_BRUNET = [(0.165,
  16.654391314818,
  2.812673924284,
  1.22152876471,
  0.060044223838),
 (0.17,
  15.562072973941,
  2.744836734423,
  1.192067447485,
  0.064258791337),
 (0.2, 10.706209654927, 2.370823914717, 1.029635743726, 0.093403737852)]
EXPECTED_BRUNET_PAIR = (1.092318340877,
 4.855863319014,
 5.948181659891,
 0.934412593038,
 0.687968092224,
 0.642846048982)
EXPECTED_HONORE = (31,
 32,
 0.234848484848,
 0.242424242424,
 0.765151515152,
 822.747635831716,
 357.31475824066,
 2.302585092994,
 814.681482539248,
 830.975112190033,
 -8.066153292468,
 8.227476358317)
EXPECTED_SPECTRUM = [(1, 31, 0.234848484848, 0.057195571956),
 (2, 32, 0.242424242424, 0.118081180812),
 (3, 19, 0.143939393939, 0.105166051661),
 (4, 8, 0.060606060606, 0.059040590406),
 (5, 13, 0.098484848485, 0.119926199262),
 (6, 7, 0.05303030303, 0.077490774908),
 (7, 6, 0.045454545455, 0.077490774908),
 (8, 3, 0.022727272727, 0.044280442804),
 (9, 6, 0.045454545455, 0.09963099631),
 (10, 0, 0.0, 0.0),
 ('gt10', 7, 0.05303030303, 0.241697416974)]
EXPECTED_SPECTRUM_SHARES = (0.057195571956,
 0.118081180812,
 0.765151515152,
 0.942804428044)
EXPECTED_LOO = (69,
 (-0.01373588267, -0.01373588267, -0.01373588267, -0.01373588267),
 (-0.241353843859, -0.241353843859, -0.241353843859, -0.241353843859),
 [(69,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
    'add',
    'add_argument',
    'all',
    'args',
    'belt_default',
    'book',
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
    'doc',
    'doc_seeds',
    'efforts',
    'elem',
    'exc',
    'failed',
    'failures',
    'float',
    'floats',
    'get',
    'group',
    'help',
    'high',
    'int',
    'json',
    'list',
    'low',
    'match',
    'object',
    'overrides',
    'parser',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'report',
    'root',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'seed_default',
    'seeds_match',
    'self',
    'sorted',
    'str',
    'suction',
    'tag',
    'text',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (0, []),
  (0, []),
  (0, [])],
 [('ParseError', 9, -0.01373588267, -0.241353843859),
  ('Path', 9, -0.01373588267, -0.241353843859),
  ('Report', 3, -0.01373588267, -0.241353843859),
  ('TOL', 4, -0.01373588267, -0.241353843859),
  ('add', 17, -0.01373588267, -0.241353843859),
  ('add_argument', 7, -0.01373588267, -0.241353843859),
  ('all', 3, -0.01373588267, -0.241353843859),
  ('args', 9, -0.01373588267, -0.241353843859),
  ('belt_default', 8, -0.01373588267, -0.241353843859),
  ('book', 7, -0.01373588267, -0.241353843859)],
 [('ParseError', 9, -0.01373588267, -0.241353843859),
  ('Path', 9, -0.01373588267, -0.241353843859),
  ('Report', 3, -0.01373588267, -0.241353843859),
  ('TOL', 4, -0.01373588267, -0.241353843859),
  ('add', 17, -0.01373588267, -0.241353843859),
  ('add_argument', 7, -0.01373588267, -0.241353843859),
  ('all', 3, -0.01373588267, -0.241353843859),
  ('args', 9, -0.01373588267, -0.241353843859),
  ('belt_default', 8, -0.01373588267, -0.241353843859),
  ('book', 7, -0.01373588267, -0.241353843859)],
 [('ParseError', 9, -0.01373588267, -0.241353843859),
  ('Path', 9, -0.01373588267, -0.241353843859),
  ('Report', 3, -0.01373588267, -0.241353843859),
  ('TOL', 4, -0.01373588267, -0.241353843859),
  ('add', 17, -0.01373588267, -0.241353843859),
  ('add_argument', 7, -0.01373588267, -0.241353843859),
  ('all', 3, -0.01373588267, -0.241353843859),
  ('args', 9, -0.01373588267, -0.241353843859),
  ('belt_default', 8, -0.01373588267, -0.241353843859),
  ('book', 7, -0.01373588267, -0.241353843859),
  ('book_seeds', 3, -0.01373588267, -0.241353843859),
  ('bounds', 6, -0.01373588267, -0.241353843859),
  ('c', 6, -0.01373588267, -0.241353843859),
  ('caps', 5, -0.01373588267, -0.241353843859),
  ('check', 4, -0.01373588267, -0.241353843859),
  ('checks', 6, -0.01373588267, -0.241353843859),
  ('close', 5, -0.01373588267, -0.241353843859),
  ('default', 5, -0.01373588267, -0.241353843859),
  ('defaults', 3, -0.01373588267, -0.241353843859),
  ('dict', 5, -0.01373588267, -0.241353843859),
  ('doc', 7, -0.01373588267, -0.241353843859),
  ('doc_seeds', 5, -0.01373588267, -0.241353843859),
  ('efforts', 5, -0.01373588267, -0.241353843859),
  ('elem', 5, -0.01373588267, -0.241353843859),
  ('exc', 7, -0.01373588267, -0.241353843859),
  ('failed', 4, -0.01373588267, -0.241353843859),
  ('failures', 4, -0.01373588267, -0.241353843859),
  ('float', 22, -0.01373588267, -0.241353843859),
  ('floats', 4, -0.01373588267, -0.241353843859),
  ('get', 5, -0.01373588267, -0.241353843859),
  ('group', 11, -0.01373588267, -0.241353843859),
  ('help', 3, -0.01373588267, -0.241353843859),
  ('high', 3, -0.01373588267, -0.241353843859),
  ('int', 14, -0.01373588267, -0.241353843859),
  ('json', 4, -0.01373588267, -0.241353843859),
  ('list', 8, -0.01373588267, -0.241353843859),
  ('low', 3, -0.01373588267, -0.241353843859),
  ('match', 3, -0.01373588267, -0.241353843859),
  ('object', 3, -0.01373588267, -0.241353843859),
  ('overrides', 7, -0.01373588267, -0.241353843859),
  ('parser', 9, -0.01373588267, -0.241353843859),
  ('path', 3, -0.01373588267, -0.241353843859),
  ('plugin', 4, -0.01373588267, -0.241353843859),
  ('print', 5, -0.01373588267, -0.241353843859),
  ('re', 3, -0.01373588267, -0.241353843859),
  ('read_text', 6, -0.01373588267, -0.241353843859),
  ('readme', 3, -0.01373588267, -0.241353843859),
  ('report', 27, -0.01373588267, -0.241353843859),
  ('root', 9, -0.01373588267, -0.241353843859),
  ('run_sh', 3, -0.01373588267, -0.241353843859),
  ('runbook', 3, -0.01373588267, -0.241353843859),
  ('sdf', 5, -0.01373588267, -0.241353843859),
  ('sdf_seeds', 5, -0.01373588267, -0.241353843859),
  ('search_one', 9, -0.01373588267, -0.241353843859),
  ('seed_default', 8, -0.01373588267, -0.241353843859),
  ('seeds_match', 6, -0.01373588267, -0.241353843859),
  ('self', 6, -0.01373588267, -0.241353843859),
  ('sorted', 3, -0.01373588267, -0.241353843859),
  ('str', 21, -0.01373588267, -0.241353843859),
  ('suction', 7, -0.01373588267, -0.241353843859),
  ('tag', 5, -0.01373588267, -0.241353843859),
  ('text', 19, -0.01373588267, -0.241353843859),
  ('torque', 6, -0.01373588267, -0.241353843859),
  ('track_bounds', 3, -0.01373588267, -0.241353843859),
  ('type', 5, -0.01373588267, -0.241353843859),
  ('value', 3, -0.01373588267, -0.241353843859),
  ('values', 3, -0.01373588267, -0.241353843859),
  ('warnings', 4, -0.01373588267, -0.241353843859),
  ('world', 3, -0.01373588267, -0.241353843859)])
EXPECTED_SUMMARY = [0.243542435424, 4.106060606061, 3.0, 4.26624804248]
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
            r"config_check identifier-brunet",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brunet", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_brunet_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_brunet_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_brunet_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_brunet_rows_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet"] == EXPECTED_BRUNET
    assert [row[0] for row in EXPECTED_BRUNET] == [
        0.165, 0.17, 0.20]


def test_config_check_identifier_brunet_pair_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet_pair"] == EXPECTED_BRUNET_PAIR
    assert len(EXPECTED_BRUNET_PAIR) == 6


def test_config_check_identifier_brunet_relations():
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


def test_config_check_identifier_brunet_honore_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["honore"] == EXPECTED_HONORE
    assert len(EXPECTED_HONORE) == 12


def test_config_check_identifier_brunet_honore_relations():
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


def test_config_check_identifier_brunet_spectrum_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_config_check_identifier_brunet_spectrum_shares():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum_shares"] == (
        EXPECTED_SPECTRUM_SHARES)
    shares = EXPECTED_SPECTRUM_SHARES
    assert abs(shares[0] - EXPECTED_SPECTRUM[0][3]) < 1e-12
    assert abs(shares[1] - EXPECTED_SPECTRUM[1][3]) < 1e-12
    assert abs(shares[2] - (1.0 - EXPECTED_HONORE[2])) < 1e-9
    assert abs(shares[3] - (1.0 - shares[0])) < 1e-9


def test_config_check_identifier_brunet_loo_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["loo"] == EXPECTED_LOO


def test_config_check_identifier_brunet_loo_ids():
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


def test_config_check_identifier_brunet_loo_order():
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


def test_config_check_identifier_brunet_summary_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_brunet_bands_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_brunet_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_brunet_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_brunet_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_brunet_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_brunet_probes():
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


def test_config_check_identifier_brunet_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
