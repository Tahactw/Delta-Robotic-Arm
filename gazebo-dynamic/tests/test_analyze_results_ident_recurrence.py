"""Static parity contract (#5293): scripts/analyze_results.py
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
EXPECTED_RECURRENCE = (26776, 0.019694665023, 25610, 0.018853201216, 0.019694665023, 1.0)
EXPECTED_DIAGONAL = ({2: 1582, 3: 320, 4: 90, 5: 40, 6: 4, 7: 8, 8: 4, 13: 2, 14: 2},
 2052,
 4850,
 0.18937914877,
 2.363547758285,
 14,
 0.071428571429,
 0.763697171326)
EXPECTED_VERTICAL = ({2: 1291, 3: 2, 4: 2, 5: 2, 6: 2, 7: 2},
 1301,
 2632,
 0.102772354549,
 2.023059185242,
 7)
EXPECTED_LAG = ([(1, 58, 0.049785407725),
  (2, 102, 0.087628865979),
  (3, 129, 0.110920034394),
  (4, 125, 0.107573149742),
  (5, 132, 0.113695090439),
  (6, 137, 0.118103448276),
  (7, 96, 0.082830025884),
  (8, 89, 0.076856649396),
  (9, 122, 0.105445116681),
  (10, 118, 0.102076124567),
  (11, 80, 0.069264069264),
  (12, 62, 0.053726169844),
  (13, 102, 0.088464874241),
  (14, 63, 0.0546875),
  (15, 70, 0.060816681147),
  (16, 70, 0.060869565217),
  (17, 72, 0.062663185379),
  (18, 62, 0.054006968641),
  (19, 75, 0.065387968614),
  (20, 53, 0.046247818499)],
 6,
 20)
EXPECTED_SINGLETONS = ['Iterable',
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
EXPECTED_EXACTLY_TWO = ['ArgumentParser',
 'EVENT_FIELDS',
 'FINAL_FIELDS',
 'FINAL_KEY_RE',
 'IGNORECASE',
 'SEED_RE',
 'action',
 'analyze_file',
 'any',
 'argparse',
 'belt',
 'build_parser',
 'c',
 'candidates',
 'cell',
 'cells',
 'compile',
 'cwd',
 'discover_inputs',
 'enumerate',
 'final_in_correct_box',
 'index',
 'is_dir',
 'main',
 'mark_duplicates',
 'names',
 'p',
 'parent',
 'parse_filename_seed',
 'payload',
 'render_text',
 'resolve',
 'script_dir',
 'self',
 'sim_time',
 'v',
 'w']
EXPECTED_ELIGIBLE = ['EXPECTED_COLORS',
 'FileReport',
 'OSError',
 'Optional',
 'Path',
 'REQUIRED_FIELDS',
 'Sequence',
 '__name__',
 'add',
 'add_argument',
 'aggregate',
 'append',
 'args',
 'argv',
 'bool',
 'by_seed',
 'color',
 'correct',
 'counts',
 'cube',
 'cube_index',
 'cubes',
 'data',
 'default_factory',
 'deficient',
 'dict',
 'digest',
 'directory',
 'duplicate_of',
 'entry',
 'error',
 'errors',
 'event',
 'event_colors',
 'events',
 'exc',
 'expected_color',
 'field',
 'filename_seed',
 'final',
 'final_entries',
 'float',
 'fmt',
 'found',
 'get',
 'glob',
 'group',
 'headers',
 'help',
 'i',
 'in_box',
 'inputs',
 'int',
 'is_file',
 'is_int',
 'is_number',
 'isinstance',
 'item',
 'items',
 'join',
 'json',
 'key',
 'key_color',
 'label',
 'len',
 'line',
 'lines',
 'list',
 'match',
 'matches',
 'message',
 'name',
 'object',
 'parser',
 'path',
 'paths',
 'pos',
 'print',
 'r',
 're',
 'report',
 'reports',
 'resolved',
 'row',
 'rows',
 'seed',
 'seen',
 'seen_cubes',
 'seen_final',
 'set',
 'sorted',
 'status',
 'str',
 'sum',
 'summary',
 'total_counted',
 'type',
 'unique',
 'valid',
 'value',
 'verified',
 'verified_percent',
 'warn',
 'warnings',
 'widths']
EXPECTED_DETAIL = {'ArgumentParser': (2, 4, 0.000149387511),
 'EVENT_FIELDS': (2, 4, 0.000149387511),
 'EXPECTED_COLORS': (9, 81, 0.003025097102),
 'FINAL_FIELDS': (2, 4, 0.000149387511),
 'FINAL_KEY_RE': (2, 4, 0.000149387511),
 'FileReport': (7, 49, 0.001829997012),
 'IGNORECASE': (2, 4, 0.000149387511),
 'Iterable': (1, 1, 3.7346878e-05),
 'JSONDecodeError': (1, 1, 3.7346878e-05),
 'OSError': (3, 9, 0.0003361219),
 'Optional': (15, 225, 0.008403047505),
 'Path': (17, 289, 0.010793247684),
 'REQUIRED_FIELDS': (3, 9, 0.0003361219),
 'SEED_RE': (2, 4, 0.000149387511),
 'Sequence': (4, 16, 0.000597550045),
 'SystemExit': (1, 1, 3.7346878e-05),
 'ValueError': (1, 1, 3.7346878e-05),
 '__file__': (1, 1, 3.7346878e-05),
 '__name__': (7, 49, 0.001829997012),
 'absolute': (1, 1, 3.7346878e-05),
 'action': (2, 4, 0.000149387511),
 'add': (8, 64, 0.002390200179),
 'add_argument': (3, 9, 0.0003361219),
 'aggregate': (3, 9, 0.0003361219),
 'all': (1, 1, 3.7346878e-05),
 'analyze_file': (2, 4, 0.000149387511),
 'any': (2, 4, 0.000149387511),
 'append': (11, 121, 0.004518972214),
 'argparse': (2, 4, 0.000149387511),
 'args': (4, 16, 0.000597550045),
 'argv': (3, 9, 0.0003361219),
 'asdict': (1, 1, 3.7346878e-05),
 'belt': (2, 4, 0.000149387511),
 'bool': (6, 36, 0.001344487601),
 'build_parser': (2, 4, 0.000149387511),
 'by_seed': (3, 9, 0.0003361219),
 'c': (2, 4, 0.000149387511),
 'candidates': (2, 4, 0.000149387511),
 'cell': (2, 4, 0.000149387511),
 'cells': (2, 4, 0.000149387511),
 'colno': (1, 1, 3.7346878e-05),
 'color': (23, 529, 0.019756498357),
 'compile': (2, 4, 0.000149387511),
 'correct': (5, 25, 0.000933671945),
 'counts': (16, 256, 0.009560800717),
 'cube': (14, 196, 0.007319988049),
 'cube_index': (12, 144, 0.005377950403),
 'cubes': (30, 900, 0.033612190021),
 'cwd': (2, 4, 0.000149387511),
 'data': (26, 676, 0.025246489393),
 'dataclass': (1, 1, 3.7346878e-05),
 'default_factory': (3, 9, 0.0003361219),
 'deficient': (3, 9, 0.0003361219),
 'description': (1, 1, 3.7346878e-05),
 'dict': (11, 121, 0.004518972214),
 'digest': (4, 16, 0.000597550045),
 'directory': (3, 9, 0.0003361219),
 'discover_inputs': (2, 4, 0.000149387511),
 'dumps': (1, 1, 3.7346878e-05),
 'duplicate_of': (7, 49, 0.001829997012),
 'encoding': (1, 1, 3.7346878e-05),
 'entry': (8, 64, 0.002390200179),
 'enumerate': (2, 4, 0.000149387511),
 'error': (44, 1936, 0.072303555423),
 'errors': (5, 25, 0.000933671945),
 'event': (17, 289, 0.010793247684),
 'event_colors': (6, 36, 0.001344487601),
 'events': (10, 100, 0.00373468778),
 'exc': (4, 16, 0.000597550045),
 'expanduser': (1, 1, 3.7346878e-05),
 'expected_color': (5, 25, 0.000933671945),
 'extend': (1, 1, 3.7346878e-05),
 'field': (3, 9, 0.0003361219),
 'file': (1, 1, 3.7346878e-05),
 'filename_seed': (5, 25, 0.000933671945),
 'final': (5, 25, 0.000933671945),
 'final_entries': (5, 25, 0.000933671945),
 'final_in_correct_box': (2, 4, 0.000149387511),
 'float': (10, 100, 0.00373468778),
 'fmt': (12, 144, 0.005377950403),
 'found': (5, 25, 0.000933671945),
 'get': (23, 529, 0.019756498357),
 'glob': (3, 9, 0.0003361219),
 'glob_module': (1, 1, 3.7346878e-05),
 'group': (7, 49, 0.001829997012),
 'hashlib': (1, 1, 3.7346878e-05),
 'headers': (5, 25, 0.000933671945),
 'help': (3, 9, 0.0003361219),
 'hexdigest': (1, 1, 3.7346878e-05),
 'i': (6, 36, 0.001344487601),
 'in_box': (4, 16, 0.000597550045),
 'indent': (1, 1, 3.7346878e-05),
 'index': (2, 4, 0.000149387511),
 'inputs': (4, 16, 0.000597550045),
 'int': (21, 441, 0.01646997311),
 'is_dir': (2, 4, 0.000149387511),
 'is_file': (4, 16, 0.000597550045),
 'is_int': (11, 121, 0.004518972214),
 'is_number': (6, 36, 0.001344487601),
 'isfinite': (1, 1, 3.7346878e-05),
 'isinstance': (14, 196, 0.007319988049),
 'item': (3, 9, 0.0003361219),
 'items': (3, 9, 0.0003361219),
 'join': (4, 16, 0.000597550045),
 'json': (4, 16, 0.000597550045),
 'key': (3, 9, 0.0003361219),
 'key_color': (3, 9, 0.0003361219),
 'label': (18, 324, 0.012100388408),
 'len': (13, 169, 0.006311622348),
 'line': (4, 16, 0.000597550045),
 'lineno': (1, 1, 3.7346878e-05),
 'lines': (8, 64, 0.002390200179),
 'list': (13, 169, 0.006311622348),
 'ljust': (1, 1, 3.7346878e-05),
 'loads': (1, 1, 3.7346878e-05),
 'lower': (1, 1, 3.7346878e-05),
 'main': (2, 4, 0.000149387511),
 'mark_duplicates': (2, 4, 0.000149387511),
 'match': (15, 225, 0.008403047505),
 'matches': (7, 49, 0.001829997012),
 'math': (1, 1, 3.7346878e-05),
 'max': (1, 1, 3.7346878e-05),
 'message': (4, 16, 0.000597550045),
 'msg': (1, 1, 3.7346878e-05),
 'name': (36, 1296, 0.04840155363),
 'names': (2, 4, 0.000149387511),
 'nargs': (1, 1, 3.7346878e-05),
 'object': (4, 16, 0.000597550045),
 'p': (2, 4, 0.000149387511),
 'parent': (2, 4, 0.000149387511),
 'parse_args': (1, 1, 3.7346878e-05),
 'parse_filename_seed': (2, 4, 0.000149387511),
 'parser': (5, 25, 0.000933671945),
 'path': (30, 900, 0.033612190021),
 'paths': (3, 9, 0.0003361219),
 'payload': (2, 4, 0.000149387511),
 'pos': (5, 25, 0.000933671945),
 'print': (3, 9, 0.0003361219),
 'property': (1, 1, 3.7346878e-05),
 'r': (32, 1024, 0.038243202868),
 'range': (1, 1, 3.7346878e-05),
 're': (4, 16, 0.000597550045),
 'read_bytes': (1, 1, 3.7346878e-05),
 'read_text': (1, 1, 3.7346878e-05),
 'render_text': (2, 4, 0.000149387511),
 'report': (104, 10816, 0.403943830296),
 'reports': (19, 361, 0.013482222886),
 'resolve': (2, 4, 0.000149387511),
 'resolved': (4, 16, 0.000597550045),
 'row': (4, 16, 0.000597550045),
 'rows': (5, 25, 0.000933671945),
 'rstrip': (1, 1, 3.7346878e-05),
 'script_dir': (2, 4, 0.000149387511),
 'search': (1, 1, 3.7346878e-05),
 'seed': (12, 144, 0.005377950403),
 'seen': (4, 16, 0.000597550045),
 'seen_cubes': (3, 9, 0.0003361219),
 'seen_final': (3, 9, 0.0003361219),
 'self': (2, 4, 0.000149387511),
 'set': (6, 36, 0.001344487601),
 'setattr': (1, 1, 3.7346878e-05),
 'setdefault': (1, 1, 3.7346878e-05),
 'sha256': (1, 1, 3.7346878e-05),
 'sim_time': (2, 4, 0.000149387511),
 'sorted': (21, 441, 0.01646997311),
 'status': (3, 9, 0.0003361219),
 'stderr': (1, 1, 3.7346878e-05),
 'str': (22, 484, 0.018075888856),
 'strict_warnings': (1, 1, 3.7346878e-05),
 'sum': (6, 36, 0.001344487601),
 'summary': (9, 81, 0.003025097102),
 'sys': (1, 1, 3.7346878e-05),
 'total_counted': (3, 9, 0.0003361219),
 'type': (6, 36, 0.001344487601),
 'unique': (6, 36, 0.001344487601),
 'v': (2, 4, 0.000149387511),
 'valid': (6, 36, 0.001344487601),
 'value': (30, 900, 0.033612190021),
 'values': (1, 1, 3.7346878e-05),
 'verified': (18, 324, 0.012100388408),
 'verified_percent': (3, 9, 0.0003361219),
 'w': (2, 4, 0.000149387511),
 'warn': (3, 9, 0.0003361219),
 'warnings': (4, 16, 0.000597550045),
 'widths': (3, 9, 0.0003361219)}
EXPECTED_AGGREGATE = (105,
 26585,
 0.99286674634,
 (0.009455873775, 0.000933671945, 0.0003361219, 0.403943830296),
 [(87,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
    'Optional',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
    'add',
    'add_argument',
    'aggregate',
    'append',
    'args',
    'argv',
    'bool',
    'by_seed',
    'correct',
    'counts',
    'cube',
    'cube_index',
    'default_factory',
    'deficient',
    'dict',
    'digest',
    'directory',
    'duplicate_of',
    'entry',
    'errors',
    'event_colors',
    'events',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
    'float',
    'fmt',
    'found',
    'glob',
    'group',
    'headers',
    'help',
    'i',
    'in_box',
    'inputs',
    'is_file',
    'is_int',
    'is_number',
    'isinstance',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'len',
    'line',
    'lines',
    'list',
    'match',
    'matches',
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
    'seed',
    'seen',
    'seen_cubes',
    'seen_final',
    'set',
    'status',
    'sum',
    'summary',
    'total_counted',
    'type',
    'unique',
    'valid',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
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
  (1, ['error']),
  (1, ['report'])],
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
            r"analyze_results identifier-recurrence",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-recurrence", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_recurrence_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_recurrence_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_recurrence_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_recurrence_recurrence_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["recurrence"] == EXPECTED_RECURRENCE
    rp, rr, off, off_rate, expected, ratio = \
        EXPECTED_RECURRENCE
    assert off == rp - EXPECTED_TOTAL
    assert 0.0 <= rr <= 1.0
    assert 0.0 <= off_rate <= 1.0
    assert expected == rr
    assert ratio == 1.0


def test_analyze_results_identifier_recurrence_diagonal_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["diagonal"] == EXPECTED_DIAGONAL
    dist, lines, points = EXPECTED_DIAGONAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_analyze_results_identifier_recurrence_vertical_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["vertical"] == EXPECTED_VERTICAL
    dist, lines, points = EXPECTED_VERTICAL[:3]
    assert sum(dist.values()) == lines
    assert sum(length * count
               for length, count in dist.items()) == points
    assert all(length >= 2 for length in dist)
    assert points <= EXPECTED_RECURRENCE[2]


def test_analyze_results_identifier_recurrence_lag_exact():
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


def test_analyze_results_identifier_recurrence_classes_exact():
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


def test_analyze_results_identifier_recurrence_detail_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_analyze_results_identifier_recurrence_detail_ids():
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


def test_analyze_results_identifier_recurrence_aggregate_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_analyze_results_identifier_recurrence_aggregate_ids():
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


def test_analyze_results_identifier_recurrence_summary_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_analyze_results_identifier_recurrence_bands_exact():
    profile = recurrence_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_analyze_results_identifier_recurrence_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_recurrence_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_analyze_results_identifier_recurrence_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_analyze_results_identifier_recurrence_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_recurrence_probes():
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


def test_analyze_results_identifier_recurrence_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
