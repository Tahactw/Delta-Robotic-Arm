"""Static parity contract (#5294): scripts/closure_report.py
identifier-recurrence profile vs documented
identifier-recurrence anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; let
x[0..N-1] be the ordered sequence, N = total occurrences,
n = distinct identifiers, f_i = frequency of distinct
identifier i, p_i = f_i/N (0.0 if N==0), mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual). Recurrence matrix R[i][j] = 1 iff x[i] == x[j].
Pins total recurrence points RP = sum_i f_i^2, recurrence
rate RR = RP/N^2 (0.0 if N==0), off-diagonal points RP-N,
off-diagonal rate (RP-N)/(N*(N-1)) (0.0 if N<2), expected
rate sum_i p_i^2 and ratio RR/sum_i p_i^2 (0.0 if the
denominator is 0). Diagonal lines are maximal runs
(i,j),(i+1,j+1),... of recurrence points with offset
j-i != 0 and length l >= 2: full length distribution,
total lines, points in lines, determinism DET = points in
diagonal lines / off-diagonal points (0.0 if denominator
0), mean length Lmean, maximum Lmax, divergence
DIV = 1/Lmax (0.0 if Lmax==0) and entropy
ENTR = -sum_l q_l*ln(q_l) over diagonal-line length
shares q_l (0.0 if none). Vertical lines are, per column
j, maximal runs of consecutive i with R[i][j] == 1 with
i<j and i>j as separate segments (i==j excluded and
splits the column), length v >= 2: full length
distribution, total lines, points in lines, laminarity
LAM = points in vertical lines / off-diagonal points
(0.0 if denominator 0), trapping time TT = mean vertical
length (0.0 if none) and maximum Vmax. Lag profile for
each lag d in 1..20 with d < N: match count of i with
x[i] == x[i+d] and rate count/(N-d), plus the lag with
maximum and with minimum match rate (smallest lag on
ties, None if N<2). Per distinct identifier: f_i,
contribution f_i^2 and share f_i^2/RP (0.0 if RP==0).
Sorted singleton (f_i==1), exactly-two (f_i==2) and
recurrence-eligible (f_i>=3) lists with counts. Aggregate
over eligible identifiers (all zero/empty if none):
eligible count, sum of f_i^2, eligible share of RP,
mean/median/minimum/maximum contribution share, counts
and sorted lists for share < 0.01, 0.01 <= share < 0.05,
0.05 <= share < 0.10 and share >= 0.10, top-10 eligible
by share descending and bottom-10 by share ascending
(identifier ascending tie-break) including f_i and share.
Also summary [mu, median, population std]; counts and
sorted lists with f_i > mu, f_i == mu, f_i < mu; total
and distinct identifiers, maximum/minimum frequency with
sorted lists at each, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-recurrence`` anchors
in repo Markdown docs (exact set; no anchors invented).
Floats are rounded to 12 decimals; integer counts stay
exact. Stdlib only; target script is parsed as text,
never imported/executed.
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
EXPECTED_RECURRENCE = (2595, 0.021802142407, 2250, 0.018958543984, 0.021802142407, 1.0)
EXPECTED_DIAGONAL = ({2: 144, 3: 30, 4: 12, 5: 4, 7: 2},
 192,
 460,
 0.204444444444,
 2.395833333333,
 7,
 0.142857142857,
 0.807290225195)
EXPECTED_VERTICAL = ({2: 76, 3: 14, 4: 11}, 101, 238, 0.105777777778, 2.356435643564, 4)
EXPECTED_LAG = ([(1, 17, 0.049418604651),
  (2, 31, 0.090379008746),
  (3, 23, 0.067251461988),
  (4, 38, 0.111436950147),
  (5, 34, 0.1),
  (6, 17, 0.050147492625),
  (7, 20, 0.059171597633),
  (8, 16, 0.047477744807),
  (9, 19, 0.056547619048),
  (10, 18, 0.053731343284),
  (11, 16, 0.047904191617),
  (12, 12, 0.036036036036),
  (13, 8, 0.024096385542),
  (14, 12, 0.036253776435),
  (15, 10, 0.030303030303),
  (16, 14, 0.042553191489),
  (17, 8, 0.024390243902),
  (18, 10, 0.030581039755),
  (19, 12, 0.036809815951),
  (20, 9, 0.027692307692)],
 4,
 13)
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
EXPECTED_DETAIL = {'ArgumentParser': (1, 1, 0.000385356455),
 'COLUMN': (6, 36, 0.01387283237),
 'DictReader': (1, 1, 0.000385356455),
 'OSError': (1, 1, 0.000385356455),
 'ValueError': (4, 16, 0.006165703276),
 '__doc__': (1, 1, 0.000385356455),
 '__file__': (1, 1, 0.000385356455),
 '__name__': (1, 1, 0.000385356455),
 'abs': (3, 9, 0.003468208092),
 'abspath': (1, 1, 0.000385356455),
 'action': (1, 1, 0.000385356455),
 'add_argument': (4, 16, 0.006165703276),
 'append': (1, 1, 0.000385356455),
 'argparse': (1, 1, 0.000385356455),
 'args': (5, 25, 0.009633911368),
 'argv': (2, 4, 0.001541425819),
 'basename': (5, 25, 0.009633911368),
 'ceil': (1, 1, 0.000385356455),
 'chunk': (2, 4, 0.001541425819),
 'count': (3, 9, 0.003468208092),
 'csv': (2, 4, 0.001541425819),
 'default': (2, 4, 0.001541425819),
 'default_paths': (2, 4, 0.001541425819),
 'description': (1, 1, 0.000385356455),
 'dict': (3, 9, 0.003468208092),
 'digest': (7, 49, 0.018882466281),
 'digests': (3, 9, 0.003468208092),
 'dirname': (1, 1, 0.000385356455),
 'encoding': (1, 1, 0.000385356455),
 'exc': (1, 1, 0.000385356455),
 'exit': (1, 1, 0.000385356455),
 'fail_mm': (7, 49, 0.018882466281),
 'fieldnames': (3, 9, 0.003468208092),
 'file': (2, 4, 0.001541425819),
 'file_digest': (2, 4, 0.001541425819),
 'float': (11, 121, 0.046628131021),
 'floor': (1, 1, 0.000385356455),
 'format': (1, 1, 0.000385356455),
 'get': (1, 1, 0.000385356455),
 'glob': (2, 4, 0.001541425819),
 'group': (1, 1, 0.000385356455),
 'handle': (4, 16, 0.006165703276),
 'hashlib': (1, 1, 0.000385356455),
 'header': (3, 9, 0.003468208092),
 'help': (1, 1, 0.000385356455),
 'here': (2, 4, 0.001541425819),
 'hexdigest': (1, 1, 0.000385356455),
 'high': (3, 9, 0.003468208092),
 'int': (4, 16, 0.006165703276),
 'items': (1, 1, 0.000385356455),
 'iter': (1, 1, 0.000385356455),
 'join': (1, 1, 0.000385356455),
 'len': (4, 16, 0.006165703276),
 'line': (3, 9, 0.003468208092),
 'list': (7, 49, 0.018882466281),
 'low': (5, 25, 0.009633911368),
 'main': (2, 4, 0.001541425819),
 'match': (3, 9, 0.003468208092),
 'math': (2, 4, 0.001541425819),
 'max': (2, 4, 0.001541425819),
 'md5': (1, 1, 0.000385356455),
 'nargs': (1, 1, 0.000385356455),
 'newline': (1, 1, 0.000385356455),
 'open': (2, 4, 0.001541425819),
 'ordered': (8, 64, 0.024662813102),
 'os': (8, 64, 0.024662813102),
 'parse_args': (1, 1, 0.000385356455),
 'parser': (6, 36, 0.01387283237),
 'path': (26, 676, 0.260500963391),
 'paths': (5, 25, 0.009633911368),
 'pattern': (2, 4, 0.001541425819),
 'pct': (2, 4, 0.001541425819),
 'percentile': (2, 4, 0.001541425819),
 'print': (10, 100, 0.038535645472),
 'rank': (5, 25, 0.009633911368),
 'raw': (3, 9, 0.003468208092),
 're': (1, 1, 0.000385356455),
 'read': (1, 1, 0.000385356455),
 'read_closure': (2, 4, 0.001541425819),
 'reader': (5, 25, 0.009633911368),
 'report': (2, 4, 0.001541425819),
 'row': (2, 4, 0.001541425819),
 'search': (1, 1, 0.000385356455),
 'seed_label': (4, 16, 0.006165703276),
 'seen': (4, 16, 0.006165703276),
 'self_test': (3, 9, 0.003468208092),
 'sorted': (3, 9, 0.003468208092),
 'stats': (15, 225, 0.086705202312),
 'stderr': (2, 4, 0.001541425819),
 'str': (12, 144, 0.05549132948),
 'strip': (1, 1, 0.000385356455),
 'sum': (2, 4, 0.001541425819),
 'summarize': (3, 9, 0.003468208092),
 'sys': (3, 9, 0.003468208092),
 't': (7, 49, 0.018882466281),
 'thresholds': (7, 49, 0.018882466281),
 'type': (2, 4, 0.001541425819),
 'update': (1, 1, 0.000385356455),
 'v': (2, 4, 0.001541425819),
 'values': (18, 324, 0.124855491329),
 'warn_mm': (3, 9, 0.003468208092),
 'worst': (6, 36, 0.01387283237)}
EXPECTED_AGGREGATE = (44,
 2468,
 0.95105973025,
 (0.021614993869, 0.007899807322, 0.003468208092, 0.260500963391),
 [(28,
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
  (2, ['stats', 'str']),
  (2, ['path', 'values'])],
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


def recurrence_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    rp = sum(f * f for f in freq.values())
    rr = rp / (total * total) if total else 0.0
    off = rp - total
    off_rate = off / (total * (total - 1)) \
        if total >= 2 else 0.0
    expected = sum((f / total) ** 2
                   for f in freq.values()) if total else 0.0
    ratio = rr / expected if expected else 0.0
    recurrence = (rp, rounded(rr), off, rounded(off_rate),
                  rounded(expected), rounded(ratio))
    # Diagonal lines: for lag d > 0 a maximal run of
    # consecutive i with x[i] == x[i+d] is a diagonal line
    # at offset +d, and its mirror is one at offset -d.
    diag_dist = Counter()
    for d in range(1, total):
        run = 0
        for i in range(total - d):
            if ids[i] == ids[i + d]:
                run += 1
            else:
                if run >= 2:
                    diag_dist[run] += 2
                run = 0
        if run >= 2:
            diag_dist[run] += 2
    diag_dist = dict(sorted(diag_dist.items()))
    diag_lines = sum(diag_dist.values())
    diag_points = sum(length * count
                      for length, count in diag_dist.items())
    det = diag_points / off if off else 0.0
    lmean = diag_points / diag_lines if diag_lines else 0.0
    lmax = max(diag_dist) if diag_dist else 0
    div = 1 / lmax if lmax else 0.0
    entr = -sum((count / diag_lines)
                * math.log(count / diag_lines)
                for count in diag_dist.values()) \
        if diag_lines else 0.0
    diagonal = (diag_dist, diag_lines, diag_points,
                rounded(det), rounded(lmean), lmax,
                rounded(div), rounded(entr))
    # Vertical lines: positions of each identifier form
    # consecutive runs; a column j keeps every other run
    # whole and splits its own run at j.
    positions = {}
    for pos, ident in enumerate(ids):
        positions.setdefault(ident, []).append(pos)
    vert_dist = Counter()
    for ident, pos_list in positions.items():
        runs = []
        start = prev = pos_list[0]
        for pos in pos_list[1:]:
            if pos == prev + 1:
                prev = pos
            else:
                runs.append(prev - start + 1)
                start = prev = pos
        runs.append(prev - start + 1)
        f_i = len(pos_list)
        for length in runs:
            if length >= 2 and f_i > length:
                vert_dist[length] += f_i - length
            for t in range(length):
                if t >= 2:
                    vert_dist[t] += 1
                if length - 1 - t >= 2:
                    vert_dist[length - 1 - t] += 1
    vert_dist = dict(sorted(vert_dist.items()))
    vert_lines = sum(vert_dist.values())
    vert_points = sum(length * count
                      for length, count in vert_dist.items())
    lam = vert_points / off if off else 0.0
    tt = vert_points / vert_lines if vert_lines else 0.0
    vmax = max(vert_dist) if vert_dist else 0
    vertical = (vert_dist, vert_lines, vert_points,
                rounded(lam), rounded(tt), vmax)
    lag_entries = []
    for d in range(1, 21):
        if d >= total:
            break
        count = sum(1 for i in range(total - d)
                    if ids[i] == ids[i + d])
        lag_entries.append(
            (d, count, rounded(count / (total - d))))
    if total >= 2:
        max_lag = max(lag_entries,
                      key=lambda e: (e[2], -e[0]))[0]
        min_lag = min(lag_entries,
                      key=lambda e: (e[2], e[0]))[0]
    else:
        max_lag = min_lag = None
    lag = (lag_entries, max_lag, min_lag)
    singletons = sorted(x for x, f in freq.items()
                        if f == 1)
    exactly_two = sorted(x for x, f in freq.items()
                         if f == 2)
    eligible = sorted(x for x, f in freq.items()
                      if f >= 3)
    detail = {}
    raw_share = {}
    for ident in sorted(freq):
        f_i = freq[ident]
        share = f_i * f_i / rp if rp else 0.0
        raw_share[ident] = share
        detail[ident] = (f_i, f_i * f_i, rounded(share))
    if eligible:
        bands = [
            sorted(x for x in eligible
                   if raw_share[x] < 0.01),
            sorted(x for x in eligible
                   if 0.01 <= raw_share[x] < 0.05),
            sorted(x for x in eligible
                   if 0.05 <= raw_share[x] < 0.10),
            sorted(x for x in eligible
                   if raw_share[x] >= 0.10)]
        top = sorted(eligible,
                     key=lambda x: (-raw_share[x], x))[:10]
        bottom = sorted(eligible,
                        key=lambda x: (raw_share[x], x))[:10]
        sum_f2 = sum(freq[x] ** 2 for x in eligible)
        aggregate = (
            len(eligible), sum_f2,
            rounded(sum_f2 / rp if rp else 0.0),
            stats4([raw_share[x] for x in eligible]),
            [(len(band), band) for band in bands],
            [(x, freq[x], rounded(raw_share[x]))
             for x in top],
            [(x, freq[x], rounded(raw_share[x]))
             for x in bottom])
    else:
        aggregate = (
            0, 0, 0.0, (0.0, 0.0, 0.0, 0.0),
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
        "recurrence": recurrence,
        "diagonal": diagonal,
        "vertical": vertical,
        "lag": lag,
        "singletons": singletons,
        "exactly_two": exactly_two,
        "eligible": eligible,
        "detail": detail,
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
            r"closure_report identifier-recurrence",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-recurrence", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_recurrence_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_recurrence_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_recurrence_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_closure_report_identifier_recurrence_recurrence_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["recurrence"] == EXPECTED_RECURRENCE
    rp, rr, off, off_rate, expected, ratio = \
        EXPECTED_RECURRENCE
    assert off == rp - EXPECTED_TOTAL
    assert 0.0 <= rr <= 1.0
    assert 0.0 <= off_rate <= 1.0
    assert expected == rr
    assert ratio == 1.0


def test_closure_report_identifier_recurrence_diagonal_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["diagonal"] == EXPECTED_DIAGONAL
    dist, lines, points = EXPECTED_DIAGONAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_closure_report_identifier_recurrence_vertical_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["vertical"] == EXPECTED_VERTICAL
    dist, lines, points = EXPECTED_VERTICAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_closure_report_identifier_recurrence_lag_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["lag"] == EXPECTED_LAG
    entries, max_lag, min_lag = EXPECTED_LAG
    assert [e[0] for e in entries] == \
        list(range(1, min(20, EXPECTED_TOTAL - 1) + 1))
    for d, count, rate in entries:
        assert 0 <= count <= EXPECTED_TOTAL - d
        assert rate == rounded(count / (EXPECTED_TOTAL - d))
    assert max_lag in [e[0] for e in entries]
    assert min_lag in [e[0] for e in entries]


def test_closure_report_identifier_recurrence_classes_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["singletons"] == EXPECTED_SINGLETONS
    assert len(EXPECTED_SINGLETONS) == \
        len(profile["singletons"])
    assert profile["exactly_two"] == EXPECTED_EXACTLY_TWO
    assert len(EXPECTED_EXACTLY_TWO) == \
        len(profile["exactly_two"])
    assert profile["eligible"] == EXPECTED_ELIGIBLE
    assert len(EXPECTED_ELIGIBLE) == \
        len(profile["eligible"])
    assert len(EXPECTED_SINGLETONS) + \
        len(EXPECTED_EXACTLY_TWO) + \
        len(EXPECTED_ELIGIBLE) == EXPECTED_DISTINCT


def test_closure_report_identifier_recurrence_detail_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_closure_report_identifier_recurrence_detail_ids():
    freq = frequencies(identifier_stream())
    rp = EXPECTED_RECURRENCE[0]
    for ident, entry in EXPECTED_DETAIL.items():
        f_i, contrib, share = entry
        assert f_i == freq[ident]
        assert contrib == f_i * f_i
        assert share == rounded(contrib / rp)
        if f_i == 1:
            assert ident in EXPECTED_SINGLETONS
        if f_i == 2:
            assert ident in EXPECTED_EXACTLY_TWO
        if f_i >= 3:
            assert ident in EXPECTED_ELIGIBLE
    assert sum(e[1] for e in EXPECTED_DETAIL.values()) == rp


def test_closure_report_identifier_recurrence_aggregate_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_recurrence_aggregate_ids():
    count = EXPECTED_AGGREGATE[0]
    assert count == len(EXPECTED_ELIGIBLE)
    bands = EXPECTED_AGGREGATE[4]
    assert sum(band[0] for band in bands) == count
    merged = sorted(x for _, band in bands for x in band)
    assert merged == EXPECTED_ELIGIBLE
    for ranked in EXPECTED_AGGREGATE[5:]:
        assert len(ranked) == min(10, count)
        assert all(x in EXPECTED_ELIGIBLE
                   for x, _, _ in ranked)


def test_closure_report_identifier_recurrence_summary_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_closure_report_identifier_recurrence_bands_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_closure_report_identifier_recurrence_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_recurrence_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_closure_report_identifier_recurrence_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_closure_report_identifier_recurrence_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_recurrence_probes():
    # Alternating pair: diagonal run at lag 2, no vertical.
    ids = ["a", "b", "a", "b", "a"]
    profile = recurrence_profile(ids)
    assert profile["recurrence"] == \
        (13, 0.52, 8, 0.4, 0.52, 1.0)
    assert profile["diagonal"] == \
        ({3: 2}, 2, 6, 0.75, 3.0, 3, 0.333333333333, 0.0)
    assert profile["vertical"] == \
        ({}, 0, 0, 0.0, 0.0, 0)
    assert profile["lag"] == \
        ([(1, 0, 0.0), (2, 3, 1.0), (3, 0, 0.0),
          (4, 1, 1.0)], 2, 1)
    assert profile["singletons"] == []
    assert profile["exactly_two"] == ["b"]
    assert profile["eligible"] == ["a"]
    assert profile["detail"] == {
        "a": (3, 9, 0.692307692308),
        "b": (2, 4, 0.307692307692)}
    assert profile["aggregate"] == (
        1, 9, 0.692307692308,
        (0.692307692308, 0.692307692308,
         0.692307692308, 0.692307692308),
        [(0, []), (0, []), (0, []), (1, ["a"])],
        [("a", 3, 0.692307692308)],
        [("a", 3, 0.692307692308)])
    assert profile["summary"] == [2.5, 2.5, 0.5]
    assert profile["bands"] == {
        "above_mean": ["a"], "at_mean": [],
        "below_mean": ["b"]}
    # Consecutive repeats: column split at i == j.
    profile = recurrence_profile(["a", "a", "a"])
    assert profile["recurrence"] == \
        (9, 1.0, 6, 1.0, 1.0, 1.0)
    assert profile["diagonal"] == \
        ({2: 2}, 2, 4, 0.666666666667, 2.0, 2, 0.5, 0.0)
    assert profile["vertical"] == \
        ({2: 2}, 2, 4, 0.666666666667, 2.0, 2)
    assert profile["lag"] == \
        ([(1, 2, 1.0), (2, 1, 1.0)], 1, 1)
    # Empty edge: every float 0.0, lags None.
    empty = recurrence_profile([])
    assert empty["recurrence"] == \
        (0, 0.0, 0, 0.0, 0.0, 0.0)
    assert empty["diagonal"] == \
        ({}, 0, 0, 0.0, 0.0, 0, 0.0, 0.0)
    assert empty["vertical"] == ({}, 0, 0, 0.0, 0.0, 0)
    assert empty["lag"] == ([], None, None)
    assert empty["detail"] == {}
    assert empty["aggregate"] == (
        0, 0, 0.0, (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0]
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == \
        {"a": 2, "b": 1, "C": 1, "c": 3}
    profile = recurrence_profile(ids)
    assert profile["summary"] == \
        [1.75, 1.5, 0.829156197589]
    assert profile["bands"] == {
        "above_mean": ["a", "c"],
        "at_mean": [],
        "below_mean": ["C", "b"]}


def test_closure_report_identifier_recurrence_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
