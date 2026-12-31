"""Static parity contract (#5324): scripts/closure_report.py
identifier-heaps vocabulary-growth profile vs documented
identifier-heaps anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; let
x[0..N-1] be the ordered sequence, N = total occurrences,
n = distinct identifiers, f_i = frequency of distinct
identifier i, mean mu = N/n (0.0 if n==0), median is
type-7 Q(0.5), population std as usual). Vocabulary growth
V(m) = distinct identifiers in the first m occurrences,
pinned with V(m)/m and V(m)/n at checkpoints
{1,2,3,5,10,25,50,100,ceil(N/8),ceil(N/4),ceil(3N/8),
ceil(N/2),ceil(5N/8),ceil(3N/4),ceil(7N/8),N} restricted
to 1 <= m <= N, plus increments and new-identifier rates
between consecutive checkpoints. Heaps-law fit: ordinary
least squares of ln V(m) on ln m over checkpoints with
m >= 10 and V(m) > 0 (fallback m > 1; slope/intercept/R2
0.0 if still fewer than 2): slope beta, intercept ln K,
K = exp(intercept), R2, predicted K*N^beta and ratio
n/(K*N^beta). First-occurrence profile: per distinct
identifier first index (0-based) and normalized position
index/(N-1) (0.0 if N<2); sorted singleton (f_i==1),
exactly-two (f_i==2) and eligible (f_i>=3) lists with
counts; gaps between successive sorted first-occurrence
indices (count, mean, median, minimum, maximum).
Half-prefix at m_half = floor(N/2): V(m_half), hapax and
dis legomena counts within the prefix, and distinct
identifiers first occurring in the second half (count and
sorted list). Aggregate over eligible identifiers (all
zero/empty if none): count, mean/median/minimum/maximum
normalized first position, counts and sorted lists by
normalized position in [0,0.25), [0.25,0.5), [0.5,0.75),
[0.75,1.0], top-10 by normalized position descending and
bottom-10 ascending (identifier ascending tie-break)
including f_i and normalized position. Also summary
[mu, median, population std]; counts and sorted lists
with f_i > mu, f_i == mu, f_i < mu; total and distinct
identifiers, maximum/minimum frequency with sorted lists
at each, top-1/top-5/top-10 frequency shares (sum of
largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10 ranked
by frequency ascending with identifier ascending tie-break
including frequency, full frequency-of-frequencies
distribution, first/last identifiers, a SHA-256 digest of
the ordered identifier stream, and documented
``identifier-heaps`` anchors in repo Markdown docs (exact
set; no anchors invented). Floats are rounded to 12
decimals; integer counts stay exact. Stdlib only; target
script is parsed as text, never imported/executed.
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
EXPECTED_CHECKPOINTS = [(1, 1, 1.0, 0.009803921569),
 (2, 2, 1.0, 0.019607843137),
 (3, 3, 1.0, 0.029411764706),
 (5, 5, 1.0, 0.049019607843),
 (10, 7, 0.7, 0.06862745098),
 (25, 15, 0.6, 0.147058823529),
 (44, 18, 0.409090909091, 0.176470588235),
 (50, 20, 0.4, 0.196078431373),
 (87, 34, 0.390804597701, 0.333333333333),
 (100, 42, 0.42, 0.411764705882),
 (130, 48, 0.369230769231, 0.470588235294),
 (173, 64, 0.369942196532, 0.627450980392),
 (216, 68, 0.314814814815, 0.666666666667),
 (259, 72, 0.277992277992, 0.705882352941),
 (302, 91, 0.301324503311, 0.892156862745),
 (345, 102, 0.295652173913, 1.0)]
EXPECTED_INCREMENTS = [(1, 2, 1, 1.0),
 (2, 3, 1, 1.0),
 (3, 5, 2, 1.0),
 (5, 10, 2, 0.4),
 (10, 25, 8, 0.533333333333),
 (25, 44, 3, 0.157894736842),
 (44, 50, 2, 0.333333333333),
 (50, 87, 14, 0.378378378378),
 (87, 100, 8, 0.615384615385),
 (100, 130, 6, 0.2),
 (130, 173, 16, 0.372093023256),
 (173, 216, 4, 0.093023255814),
 (216, 259, 4, 0.093023255814),
 (259, 302, 19, 0.441860465116),
 (302, 345, 11, 0.255813953488)]
EXPECTED_HEAPS = (0.756909783929,
 0.16590139691,
 1.180456699306,
 0.98973981694,
 98.389819563483,
 1.036692621783,
 [10, 25, 44, 50, 87, 100, 130, 173, 216, 259, 302, 345])
EXPECTED_FIRST_DETAIL = {'ArgumentParser': (291, 0.845930232558),
 'COLUMN': (0, 0.0),
 'DictReader': (96, 0.279069767442),
 'OSError': (334, 0.970930232558),
 'ValueError': (9, 0.026162790698),
 '__doc__': (294, 0.854651162791),
 '__file__': (275, 0.799418604651),
 '__name__': (341, 0.991279069767),
 'abs': (254, 0.738372093023),
 'abspath': (272, 0.790697674419),
 'action': (311, 0.904069767442),
 'add_argument': (295, 0.857558139535),
 'append': (118, 0.343023255814),
 'argparse': (292, 0.848837209302),
 'args': (312, 0.906976744186),
 'argv': (286, 0.831395348837),
 'basename': (74, 0.21511627907),
 'ceil': (25, 0.072674418605),
 'chunk': (137, 0.398255813953),
 'count': (203, 0.59011627907),
 'csv': (97, 0.281976744186),
 'default': (303, 0.880813953488),
 'default_paths': (265, 0.770348837209),
 'description': (293, 0.851744186047),
 'dict': (48, 0.139534883721),
 'digest': (131, 0.380813953488),
 'digests': (172, 0.5),
 'dirname': (269, 0.781976744186),
 'encoding': (93, 0.270348837209),
 'exc': (337, 0.979651162791),
 'exit': (342, 0.994186046512),
 'fail_mm': (152, 0.441860465116),
 'fieldnames': (99, 0.287790697674),
 'file': (325, 0.94476744186),
 'file_digest': (127, 0.369186046512),
 'float': (4, 0.011627906977),
 'floor': (21, 0.061046511628),
 'format': (168, 0.488372093023),
 'get': (114, 0.331395348837),
 'glob': (282, 0.81976744186),
 'group': (78, 0.226744186047),
 'handle': (94, 0.273255813953),
 'hashlib': (133, 0.386627906977),
 'header': (164, 0.476744186047),
 'help': (298, 0.866279069767),
 'here': (268, 0.779069767442),
 'hexdigest': (144, 0.418604651163),
 'high': (24, 0.06976744186),
 'int': (31, 0.09011627907),
 'items': (222, 0.645348837209),
 'iter': (138, 0.401162790698),
 'join': (277, 0.80523255814),
 'len': (13, 0.037790697674),
 'line': (190, 0.552325581395),
 'list': (3, 0.008720930233),
 'low': (20, 0.058139534884),
 'main': (285, 0.828488372093),
 'match': (71, 0.206395348837),
 'math': (22, 0.063953488372),
 'max': (57, 0.165697674419),
 'md5': (132, 0.383720930233),
 'nargs': (297, 0.863372093023),
 'newline': (92, 0.267441860465),
 'open': (90, 0.261627906977),
 'ordered': (10, 0.029069767442),
 'os': (76, 0.220930232558),
 'parse_args': (313, 0.90988372093),
 'parser': (290, 0.843023255814),
 'path': (68, 0.197674418605),
 'paths': (147, 0.427325581395),
 'pattern': (276, 0.802325581395),
 'pct': (5, 0.014534883721),
 'percentile': (1, 0.002906976744),
 'print': (159, 0.462209302326),
 'rank': (16, 0.046511627907),
 'raw': (112, 0.325581395349),
 're': (73, 0.212209302326),
 'read': (139, 0.404069767442),
 'read_closure': (85, 0.247093023256),
 'reader': (95, 0.276162790698),
 'report': (146, 0.424418604651),
 'row': (110, 0.31976744186),
 'search': (72, 0.209302325581),
 'seed_label': (67, 0.19476744186),
 'seen': (216, 0.627906976744),
 'self_test': (247, 0.718023255814),
 'sorted': (11, 0.031976744186),
 'stats': (182, 0.529069767442),
 'stderr': (326, 0.947674418605),
 'str': (69, 0.200581395349),
 'strip': (113, 0.328488372093),
 'sum': (51, 0.148255813953),
 'summarize': (41, 0.119186046512),
 'sys': (327, 0.950581395349),
 't': (59, 0.171511627907),
 'thresholds': (45, 0.130813953488),
 'type': (301, 0.875),
 'update': (141, 0.40988372093),
 'v': (61, 0.177325581395),
 'values': (2, 0.005813953488),
 'warn_mm': (150, 0.436046511628),
 'worst': (176, 0.511627906977)}
EXPECTED_SINGLETONS = ['ArgumentParser',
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
EXPECTED_EXACTLY_TWO = ['argv',
 'chunk',
 'csv',
 'default',
 'default_paths',
 'file',
 'file_digest',
 'glob',
 'here',
 'main',
 'math',
 'max',
 'open',
 'pattern',
 'pct',
 'percentile',
 'read_closure',
 'report',
 'row',
 'stderr',
 'sum',
 'type',
 'v']
EXPECTED_ELIGIBLE = ['COLUMN',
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
 'worst']
EXPECTED_GAPS = (101, 3.386138613861, 2.0, 1.0, 25.0)
EXPECTED_HALF = (172,
 63,
 27,
 13,
 39,
 ['ArgumentParser',
  'OSError',
  '__doc__',
  '__file__',
  '__name__',
  'abs',
  'abspath',
  'action',
  'add_argument',
  'argparse',
  'args',
  'argv',
  'count',
  'default',
  'default_paths',
  'description',
  'digests',
  'dirname',
  'exc',
  'exit',
  'file',
  'glob',
  'help',
  'here',
  'items',
  'join',
  'line',
  'main',
  'nargs',
  'parse_args',
  'parser',
  'pattern',
  'seen',
  'self_test',
  'stats',
  'stderr',
  'sys',
  'type',
  'worst'])
EXPECTED_AGGREGATE = (44,
 (0.325581395349, 0.247093023256, 0.0, 0.950581395349),
 [(22,
   ['COLUMN',
    'ValueError',
    'basename',
    'dict',
    'float',
    'high',
    'int',
    'len',
    'list',
    'low',
    'match',
    'ordered',
    'os',
    'path',
    'rank',
    'seed_label',
    'sorted',
    'str',
    'summarize',
    't',
    'thresholds',
    'values']),
  (10,
   ['digest',
    'fail_mm',
    'fieldnames',
    'handle',
    'header',
    'paths',
    'print',
    'raw',
    'reader',
    'warn_mm']),
  (8,
   ['abs',
    'count',
    'digests',
    'line',
    'seen',
    'self_test',
    'stats',
    'worst']),
  (4, ['add_argument', 'args', 'parser', 'sys'])],
 [('sys', 3, 0.950581395349),
  ('args', 5, 0.906976744186),
  ('add_argument', 4, 0.857558139535),
  ('parser', 6, 0.843023255814),
  ('abs', 3, 0.738372093023),
  ('self_test', 3, 0.718023255814),
  ('seen', 4, 0.627906976744),
  ('count', 3, 0.59011627907),
  ('line', 3, 0.552325581395),
  ('stats', 15, 0.529069767442)],
 [('COLUMN', 6, 0.0),
  ('values', 18, 0.005813953488),
  ('list', 7, 0.008720930233),
  ('float', 11, 0.011627906977),
  ('ValueError', 4, 0.026162790698),
  ('ordered', 8, 0.029069767442),
  ('sorted', 3, 0.031976744186),
  ('len', 4, 0.037790697674),
  ('rank', 5, 0.046511627907),
  ('low', 5, 0.058139534884)])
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


def heaps_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    first_index = {}
    for pos, ident in enumerate(ids):
        if ident not in first_index:
            first_index[ident] = pos
    raw_norm = {
        ident: (pos / (total - 1) if total >= 2 else 0.0)
        for ident, pos in first_index.items()}
    checkpoints_m = sorted({
        m for m in (1, 2, 3, 5, 10, 25, 50, 100,
                    math.ceil(total / 8),
                    math.ceil(total / 4),
                    math.ceil(3 * total / 8),
                    math.ceil(total / 2),
                    math.ceil(5 * total / 8),
                    math.ceil(3 * total / 4),
                    math.ceil(7 * total / 8), total)
        if 1 <= m <= total})
    vocab = {}
    seen = set()
    pos = 0
    for m in checkpoints_m:
        while pos < m:
            seen.add(ids[pos])
            pos += 1
        vocab[m] = len(seen)
    checkpoints = [
        (m, vocab[m], rounded(vocab[m] / m if m else 0.0),
         rounded(vocab[m] / distinct if distinct else 0.0))
        for m in checkpoints_m]
    increments = []
    for m, m_next in zip(checkpoints_m,
                         checkpoints_m[1:]):
        inc = vocab[m_next] - vocab[m]
        increments.append(
            (m, m_next, inc,
             rounded(inc / (m_next - m))))
    fit_m = [m for m in checkpoints_m
             if m >= 10 and vocab[m] > 0]
    if len(fit_m) < 2:
        fit_m = [m for m in checkpoints_m
                 if m > 1 and vocab[m] > 0]
    if len(fit_m) >= 2:
        xs = [math.log(m) for m in fit_m]
        ys = [math.log(vocab[m]) for m in fit_m]
        xbar = mean_of(xs)
        ybar = mean_of(ys)
        sxx = sum((x - xbar) ** 2 for x in xs)
        slope = (sum((x - xbar) * (y - ybar)
                     for x, y in zip(xs, ys)) / sxx
                 if sxx else 0.0)
        intercept = ybar - slope * xbar
        ss_res = sum((y - (intercept + slope * x)) ** 2
                     for x, y in zip(xs, ys))
        ss_tot = sum((y - ybar) ** 2 for y in ys)
        if ss_tot:
            r2 = 1.0 - ss_res / ss_tot
        else:
            r2 = 1.0 if ss_res == 0 else 0.0
    else:
        slope = intercept = r2 = 0.0
    k_const = math.exp(intercept)
    predicted = k_const * total ** slope if total else 0.0
    ratio = distinct / predicted if predicted else 0.0
    heaps = (rounded(slope), rounded(intercept),
             rounded(k_const), rounded(r2),
             rounded(predicted), rounded(ratio), fit_m)
    first_detail = {
        ident: (first_index[ident],
                rounded(raw_norm[ident]))
        for ident in sorted(freq)}
    singletons = sorted(x for x, f in freq.items()
                        if f == 1)
    exactly_two = sorted(x for x, f in freq.items()
                         if f == 2)
    eligible = sorted(x for x, f in freq.items()
                      if f >= 3)
    sorted_first = sorted(first_index.values())
    gap_vals = [b - a for a, b in zip(sorted_first,
                                      sorted_first[1:])]
    if gap_vals:
        gaps = (len(gap_vals), rounded(mean_of(gap_vals)),
                rounded(float(median_of(gap_vals))),
                rounded(float(min(gap_vals))),
                rounded(float(max(gap_vals))))
    else:
        gaps = (0, 0.0, 0.0, 0.0, 0.0)
    m_half = total // 2
    prefix_freq = Counter(ids[:m_half])
    second = sorted(x for x in freq
                    if first_index[x] >= m_half)
    half = (m_half, len(prefix_freq),
            sum(1 for f in prefix_freq.values() if f == 1),
            sum(1 for f in prefix_freq.values() if f == 2),
            len(second), second)
    if eligible:
        bands = [
            sorted(x for x in eligible
                   if raw_norm[x] < 0.25),
            sorted(x for x in eligible
                   if 0.25 <= raw_norm[x] < 0.5),
            sorted(x for x in eligible
                   if 0.5 <= raw_norm[x] < 0.75),
            sorted(x for x in eligible
                   if raw_norm[x] >= 0.75)]
        top = sorted(eligible,
                     key=lambda x: (-raw_norm[x], x))[:10]
        bottom = sorted(eligible,
                        key=lambda x: (raw_norm[x], x))[:10]
        aggregate = (
            len(eligible),
            stats4([raw_norm[x] for x in eligible]),
            [(len(band), band) for band in bands],
            [(x, freq[x], rounded(raw_norm[x]))
             for x in top],
            [(x, freq[x], rounded(raw_norm[x]))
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
        "checkpoints": checkpoints,
        "increments": increments,
        "heaps": heaps,
        "first_detail": first_detail,
        "singletons": singletons,
        "exactly_two": exactly_two,
        "eligible": eligible,
        "gaps": gaps,
        "half": half,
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
            r"closure_report identifier-heaps",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-heaps", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_heaps_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_heaps_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_heaps_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_heaps_checkpoints_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["checkpoints"] == EXPECTED_CHECKPOINTS
    assert EXPECTED_CHECKPOINTS[-1][0] == EXPECTED_TOTAL
    assert EXPECTED_CHECKPOINTS[-1][1] == EXPECTED_DISTINCT
    vocabs = [c[1] for c in EXPECTED_CHECKPOINTS]
    assert vocabs == sorted(vocabs)


def test_closure_report_identifier_heaps_increments_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["increments"] == EXPECTED_INCREMENTS
    assert sum(i[2] for i in EXPECTED_INCREMENTS) == (
        EXPECTED_CHECKPOINTS[-1][1]
        - EXPECTED_CHECKPOINTS[0][1])


def test_closure_report_identifier_heaps_fit_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["heaps"] == EXPECTED_HEAPS
    assert EXPECTED_HEAPS[2] > 0
    assert EXPECTED_HEAPS[4] > 0
    assert len(EXPECTED_HEAPS[6]) >= 2


def test_closure_report_identifier_heaps_first_detail_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["first_detail"] == EXPECTED_FIRST_DETAIL
    assert len(EXPECTED_FIRST_DETAIL) == EXPECTED_DISTINCT
    firsts = [v[0] for v in EXPECTED_FIRST_DETAIL.values()]
    assert min(firsts) == 0
    assert len(set(firsts)) == EXPECTED_DISTINCT


def test_closure_report_identifier_heaps_classes_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["singletons"] == EXPECTED_SINGLETONS
    assert profile["exactly_two"] == EXPECTED_EXACTLY_TWO
    assert profile["eligible"] == EXPECTED_ELIGIBLE
    assert len(EXPECTED_SINGLETONS) + len(
        EXPECTED_EXACTLY_TWO) + len(EXPECTED_ELIGIBLE) == (
            EXPECTED_DISTINCT)


def test_closure_report_identifier_heaps_gaps_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["gaps"] == EXPECTED_GAPS
    assert EXPECTED_GAPS[0] == EXPECTED_DISTINCT - 1


def test_closure_report_identifier_heaps_half_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["half"] == EXPECTED_HALF
    assert EXPECTED_HALF[0] == EXPECTED_TOTAL // 2
    assert EXPECTED_HALF[4] == len(EXPECTED_HALF[5])
    assert EXPECTED_HALF[1] + EXPECTED_HALF[4] == (
        EXPECTED_DISTINCT)


def test_closure_report_identifier_heaps_aggregate_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["aggregate"] == EXPECTED_AGGREGATE
    assert EXPECTED_AGGREGATE[0] == len(EXPECTED_ELIGIBLE)


def test_closure_report_identifier_heaps_aggregate_ids():
    band_ids = []
    for count, band in EXPECTED_AGGREGATE[2]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert sorted(band_ids) == EXPECTED_ELIGIBLE
    top_ids = [e[0] for e in EXPECTED_AGGREGATE[3]]
    bottom_ids = [e[0] for e in EXPECTED_AGGREGATE[4]]
    assert set(top_ids) <= set(EXPECTED_ELIGIBLE)
    assert set(bottom_ids) <= set(EXPECTED_ELIGIBLE)


def test_closure_report_identifier_heaps_summary_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["summary"] == EXPECTED_SUMMARY


def test_closure_report_identifier_heaps_bands_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_heaps_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_heaps_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_heaps_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_heaps_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_heaps_probes():
    empty = heaps_profile([])
    assert empty["checkpoints"] == []
    assert empty["increments"] == []
    assert empty["heaps"][:6] == (
        0.0, 0.0, 1.0, 0.0, 0.0, 0.0)
    assert empty["gaps"] == (0, 0.0, 0.0, 0.0, 0.0)
    assert empty["half"] == (0, 0, 0, 0, 0, [])
    single = heaps_profile(["a"])
    assert single["checkpoints"] == [(1, 1, 1.0, 1.0)]
    assert single["heaps"][:6] == (
        0.0, 0.0, 1.0, 0.0, 1.0, 1.0)
    assert single["first_detail"] == {"a": (0, 0.0)}
    trio = heaps_profile(["a", "b", "a"])
    assert trio["checkpoints"] == [
        (1, 1, 1.0, 0.5), (2, 2, 1.0, 1.0),
        (3, 2, 0.666666666667, 1.0)]
    assert trio["increments"] == [
        (1, 2, 1, 1.0), (2, 3, 0, 0.0)]
    assert trio["heaps"][0] == 0.0
    assert trio["heaps"][2] == 2.0
    assert trio["heaps"][3] == 1.0
    assert trio["half"] == (1, 1, 1, 0, 1, ["b"])


def test_closure_report_identifier_heaps_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
