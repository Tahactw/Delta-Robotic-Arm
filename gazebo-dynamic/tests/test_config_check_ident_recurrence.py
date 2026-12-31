"""Static parity contract (#5295): scripts/config_check.py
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
EXPECTED_RECURRENCE = (4628, 0.015754142781, 4086, 0.013934834358, 0.015754142781, 1.0)
EXPECTED_DIAGONAL = ({2: 382, 3: 68, 4: 28, 5: 18, 6: 4, 7: 4, 12: 2, 17: 2},
 508,
 1280,
 0.313264806657,
 2.51968503937,
 17,
 0.058823529412,
 0.881527593291)
EXPECTED_VERTICAL = ({2: 55, 3: 2}, 57, 116, 0.028389623103, 2.035087719298, 3)
EXPECTED_LAG = ([(1, 10, 0.018484288355),
  (2, 26, 0.048148148148),
  (3, 31, 0.057513914657),
  (4, 61, 0.113382899628),
  (5, 65, 0.12104283054),
  (6, 22, 0.041044776119),
  (7, 20, 0.03738317757),
  (8, 39, 0.073033707865),
  (9, 36, 0.067542213884),
  (10, 42, 0.078947368421),
  (11, 20, 0.037664783427),
  (12, 31, 0.058490566038),
  (13, 30, 0.056710775047),
  (14, 17, 0.032196969697),
  (15, 32, 0.060721062619),
  (16, 30, 0.057034220532),
  (17, 19, 0.03619047619),
  (18, 21, 0.040076335878),
  (19, 14, 0.026768642447),
  (20, 38, 0.072796934866)],
 5,
 1)
EXPECTED_SINGLETONS = ['ArgumentParser',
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
EXPECTED_EXACTLY_TWO = ['ET',
 'a',
 'action',
 'append',
 'argv',
 'b',
 'belt',
 'belt_mm',
 'detail',
 'dumps',
 'e',
 'findtext',
 'flags',
 'iter',
 'main',
 'name',
 'parent',
 'parse_readme',
 'parse_run_sh',
 'parse_runbook',
 'parse_world',
 'pattern',
 'property',
 'run_checks',
 's',
 'seed',
 'seed_values',
 'set',
 'status',
 'sum',
 'tuple',
 'what']
EXPECTED_ELIGIBLE = ['ParseError',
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
 'world']
EXPECTED_DETAIL = {'ArgumentParser': (1, 1, 0.000216076059),
 'ET': (2, 4, 0.000864304235),
 'Exception': (1, 1, 0.000216076059),
 'I': (1, 1, 0.000216076059),
 'Match': (1, 1, 0.000216076059),
 'OSError': (1, 1, 0.000216076059),
 'ParseError': (9, 81, 0.017502160761),
 'Path': (9, 81, 0.017502160761),
 'Report': (3, 9, 0.001944684529),
 'TOL': (4, 16, 0.00345721694),
 'ValueError': (1, 1, 0.000216076059),
 '__doc__': (1, 1, 0.000216076059),
 '__file__': (1, 1, 0.000216076059),
 '__name__': (1, 1, 0.000216076059),
 'a': (2, 4, 0.000864304235),
 'abs': (1, 1, 0.000216076059),
 'action': (2, 4, 0.000864304235),
 'add': (17, 289, 0.062445980985),
 'add_argument': (7, 49, 0.01058772688),
 'all': (3, 9, 0.001944684529),
 'append': (2, 4, 0.000864304235),
 'argparse': (1, 1, 0.000216076059),
 'args': (9, 81, 0.017502160761),
 'argv': (2, 4, 0.000864304235),
 'b': (2, 4, 0.000864304235),
 'belt': (2, 4, 0.000864304235),
 'belt_default': (8, 64, 0.013828867761),
 'belt_mm': (2, 4, 0.000864304235),
 'book': (7, 49, 0.01058772688),
 'book_seeds': (3, 9, 0.001944684529),
 'bool': (1, 1, 0.000216076059),
 'bounds': (6, 36, 0.007778738116),
 'c': (6, 36, 0.007778738116),
 'caps': (5, 25, 0.005401901469),
 'check': (4, 16, 0.00345721694),
 'checks': (6, 36, 0.007778738116),
 'close': (5, 25, 0.005401901469),
 'dataclass': (1, 1, 0.000216076059),
 'default': (5, 25, 0.005401901469),
 'default_factory': (1, 1, 0.000216076059),
 'defaults': (3, 9, 0.001944684529),
 'description': (1, 1, 0.000216076059),
 'detail': (2, 4, 0.000864304235),
 'dict': (5, 25, 0.005401901469),
 'doc': (7, 49, 0.01058772688),
 'doc_seeds': (5, 25, 0.005401901469),
 'dumps': (2, 4, 0.000864304235),
 'e': (2, 4, 0.000864304235),
 'efforts': (5, 25, 0.005401901469),
 'elem': (5, 25, 0.005401901469),
 'encoding': (1, 1, 0.000216076059),
 'ensure_ascii': (1, 1, 0.000216076059),
 'exc': (7, 49, 0.01058772688),
 'exit': (1, 1, 0.000216076059),
 'failed': (4, 16, 0.00345721694),
 'failures': (4, 16, 0.00345721694),
 'field': (1, 1, 0.000216076059),
 'findtext': (2, 4, 0.000864304235),
 'flags': (2, 4, 0.000864304235),
 'float': (22, 484, 0.104580812446),
 'floats': (4, 16, 0.00345721694),
 'fromstring': (1, 1, 0.000216076059),
 'get': (5, 25, 0.005401901469),
 'group': (11, 121, 0.026145203111),
 'help': (3, 9, 0.001944684529),
 'high': (3, 9, 0.001944684529),
 'indent': (1, 1, 0.000216076059),
 'int': (14, 196, 0.042350907519),
 'isfinite': (1, 1, 0.000216076059),
 'iter': (2, 4, 0.000864304235),
 'json': (4, 16, 0.00345721694),
 'len': (1, 1, 0.000216076059),
 'list': (8, 64, 0.013828867761),
 'low': (3, 9, 0.001944684529),
 'main': (2, 4, 0.000864304235),
 'match': (3, 9, 0.001944684529),
 'math': (1, 1, 0.000216076059),
 'name': (2, 4, 0.000864304235),
 'object': (3, 9, 0.001944684529),
 'overrides': (7, 49, 0.01058772688),
 'parent': (2, 4, 0.000864304235),
 'parse_args': (1, 1, 0.000216076059),
 'parse_readme': (2, 4, 0.000864304235),
 'parse_run_sh': (2, 4, 0.000864304235),
 'parse_runbook': (2, 4, 0.000864304235),
 'parse_world': (2, 4, 0.000864304235),
 'parser': (9, 81, 0.017502160761),
 'path': (3, 9, 0.001944684529),
 'pattern': (2, 4, 0.000864304235),
 'plugin': (4, 16, 0.00345721694),
 'print': (5, 25, 0.005401901469),
 'property': (2, 4, 0.000864304235),
 're': (3, 9, 0.001944684529),
 'read_text': (6, 36, 0.007778738116),
 'readme': (3, 9, 0.001944684529),
 'report': (27, 729, 0.157519446845),
 'resolve': (1, 1, 0.000216076059),
 'root': (9, 81, 0.017502160761),
 'run_checks': (2, 4, 0.000864304235),
 'run_sh': (3, 9, 0.001944684529),
 'runbook': (3, 9, 0.001944684529),
 's': (2, 4, 0.000864304235),
 'sdf': (5, 25, 0.005401901469),
 'sdf_seeds': (5, 25, 0.005401901469),
 'search': (1, 1, 0.000216076059),
 'search_one': (9, 81, 0.017502160761),
 'seed': (2, 4, 0.000864304235),
 'seed_default': (8, 64, 0.013828867761),
 'seed_values': (2, 4, 0.000864304235),
 'seeds_match': (6, 36, 0.007778738116),
 'self': (6, 36, 0.007778738116),
 'set': (2, 4, 0.000864304235),
 'sorted': (3, 9, 0.001944684529),
 'splitlines': (1, 1, 0.000216076059),
 'status': (2, 4, 0.000864304235),
 'str': (21, 441, 0.095289541919),
 'strict': (1, 1, 0.000216076059),
 'strip': (1, 1, 0.000216076059),
 'suction': (7, 49, 0.01058772688),
 'sum': (2, 4, 0.000864304235),
 'sys': (1, 1, 0.000216076059),
 'tag': (5, 25, 0.005401901469),
 'text': (19, 361, 0.078003457217),
 'torque': (6, 36, 0.007778738116),
 'track_bounds': (3, 9, 0.001944684529),
 'tuple': (2, 4, 0.000864304235),
 'type': (5, 25, 0.005401901469),
 'value': (3, 9, 0.001944684529),
 'values': (3, 9, 0.001944684529),
 'warnings': (4, 16, 0.00345721694),
 'what': (2, 4, 0.000864304235),
 'world': (3, 9, 0.001944684529)}
EXPECTED_AGGREGATE = (69,
 4469,
 0.965643906655,
 (0.013994839227, 0.005401901469, 0.001944684529, 0.157519446845),
 [(47,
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
  (3, ['add', 'str', 'text']),
  (2, ['float', 'report'])],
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
            r"config_check identifier-recurrence",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-recurrence", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_recurrence_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_recurrence_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_recurrence_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_config_check_identifier_recurrence_recurrence_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["recurrence"] == EXPECTED_RECURRENCE
    rp, rr, off, off_rate, expected, ratio = \
        EXPECTED_RECURRENCE
    assert off == rp - EXPECTED_TOTAL
    assert 0.0 <= rr <= 1.0
    assert 0.0 <= off_rate <= 1.0
    assert expected == rr
    assert ratio == 1.0


def test_config_check_identifier_recurrence_diagonal_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["diagonal"] == EXPECTED_DIAGONAL
    dist, lines, points = EXPECTED_DIAGONAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_config_check_identifier_recurrence_vertical_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["vertical"] == EXPECTED_VERTICAL
    dist, lines, points = EXPECTED_VERTICAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_config_check_identifier_recurrence_lag_exact():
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


def test_config_check_identifier_recurrence_classes_exact():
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


def test_config_check_identifier_recurrence_detail_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_config_check_identifier_recurrence_detail_ids():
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


def test_config_check_identifier_recurrence_aggregate_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_config_check_identifier_recurrence_aggregate_ids():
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


def test_config_check_identifier_recurrence_summary_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_config_check_identifier_recurrence_bands_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_config_check_identifier_recurrence_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_recurrence_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_config_check_identifier_recurrence_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_config_check_identifier_recurrence_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_recurrence_probes():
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


def test_config_check_identifier_recurrence_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
