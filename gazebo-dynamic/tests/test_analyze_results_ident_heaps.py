"""Static parity contract (#5323): scripts/analyze_results.py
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
EXPECTED_CHECKPOINTS = [(1, 1, 1.0, 0.005405405405),
 (2, 2, 1.0, 0.010810810811),
 (3, 3, 1.0, 0.016216216216),
 (5, 5, 1.0, 0.027027027027),
 (10, 9, 0.9, 0.048648648649),
 (25, 18, 0.72, 0.097297297297),
 (50, 29, 0.58, 0.156756756757),
 (100, 44, 0.44, 0.237837837838),
 (146, 63, 0.431506849315, 0.340540540541),
 (292, 98, 0.335616438356, 0.52972972973),
 (438, 101, 0.230593607306, 0.545945945946),
 (583, 111, 0.190394511149, 0.6),
 (729, 122, 0.167352537723, 0.659459459459),
 (875, 137, 0.156571428571, 0.740540540541),
 (1021, 155, 0.15181194907, 0.837837837838),
 (1166, 185, 0.158662092624, 1.0)]
EXPECTED_INCREMENTS = [(1, 2, 1, 1.0),
 (2, 3, 1, 1.0),
 (3, 5, 2, 1.0),
 (5, 10, 4, 0.8),
 (10, 25, 9, 0.6),
 (25, 50, 11, 0.44),
 (50, 100, 15, 0.3),
 (100, 146, 19, 0.413043478261),
 (146, 292, 35, 0.239726027397),
 (292, 438, 3, 0.020547945205),
 (438, 583, 10, 0.068965517241),
 (583, 729, 11, 0.075342465753),
 (729, 875, 15, 0.102739726027),
 (875, 1021, 18, 0.123287671233),
 (1021, 1166, 30, 0.206896551724)]
EXPECTED_HEAPS = (0.595528890777,
 0.988742760563,
 2.687853072297,
 0.985027413578,
 180.182708534617,
 1.026735592469,
 [10, 25, 50, 100, 146, 292, 438, 583, 729, 875, 1021, 1166])
EXPECTED_FIRST_DETAIL = {'ArgumentParser': (1082, 0.928755364807),
 'EVENT_FIELDS': (2, 0.001716738197),
 'EXPECTED_COLORS': (1, 0.000858369099),
 'FINAL_FIELDS': (3, 0.002575107296),
 'FINAL_KEY_RE': (9, 0.007725321888),
 'FileReport': (15, 0.012875536481),
 'IGNORECASE': (7, 0.006008583691),
 'Iterable': (1104, 0.947639484979),
 'JSONDecodeError': (250, 0.214592274678),
 'OSError': (133, 0.114163090129),
 'Optional': (19, 0.016309012876),
 'Path': (106, 0.090987124464),
 'REQUIRED_FIELDS': (0, 0.0),
 'SEED_RE': (4, 0.003433476395),
 'Sequence': (120, 0.103004291845),
 'SystemExit': (1164, 0.999141630901),
 'ValueError': (170, 0.145922746781),
 '__file__': (186, 0.159656652361),
 '__name__': (264, 0.22660944206),
 'absolute': (135, 0.115879828326),
 'action': (1094, 0.939055793991),
 'add': (127, 0.109012875536),
 'add_argument': (1088, 0.933905579399),
 'aggregate': (854, 0.7330472103),
 'all': (714, 0.612875536481),
 'analyze_file': (216, 0.185407725322),
 'any': (1149, 0.986266094421),
 'append': (139, 0.119313304721),
 'argparse': (1083, 0.929613733906),
 'args': (1107, 0.950214592275),
 'argv': (1102, 0.945922746781),
 'asdict': (1132, 0.971673819742),
 'belt': (52, 0.044635193133),
 'bool': (76, 0.065236051502),
 'build_parser': (1081, 0.927896995708),
 'by_seed': (816, 0.700429184549),
 'c': (939, 0.806008583691),
 'candidates': (187, 0.160515021459),
 'cell': (1009, 0.866094420601),
 'cells': (1002, 0.86008583691),
 'colno': (257, 0.220600858369),
 'color': (414, 0.355364806867),
 'compile': (5, 0.004291845494),
 'correct': (634, 0.544206008584),
 'counts': (36, 0.030901287554),
 'cube': (502, 0.430901287554),
 'cube_index': (209, 0.179399141631),
 'cubes': (24, 0.020600858369),
 'cwd': (190, 0.163090128755),
 'data': (240, 0.206008583691),
 'dataclass': (14, 0.012017167382),
 'default_factory': (41, 0.035193133047),
 'deficient': (1148, 0.985407725322),
 'description': (1087, 0.9330472103),
 'dict': (37, 0.031759656652),
 'digest': (800, 0.68669527897),
 'directory': (194, 0.16652360515),
 'discover_inputs': (118, 0.101287553648),
 'dumps': (1141, 0.979399141631),
 'duplicate_of': (58, 0.049785407725),
 'encoding': (245, 0.210300429185),
 'entry': (640, 0.549356223176),
 'enumerate': (483, 0.414592274678),
 'error': (228, 0.195708154506),
 'errors': (61, 0.052360515021),
 'event': (482, 0.413733905579),
 'event_colors': (461, 0.395708154506),
 'events': (43, 0.036909871245),
 'exc': (248, 0.212875536481),
 'expanduser': (146, 0.125321888412),
 'expected_color': (208, 0.178540772532),
 'extend': (1023, 0.878111587983),
 'field': (40, 0.034334763948),
 'file': (1119, 0.960515021459),
 'filename_seed': (21, 0.018025751073),
 'final': (619, 0.531330472103),
 'final_entries': (46, 0.039484978541),
 'final_in_correct_box': (49, 0.042060085837),
 'float': (35, 0.030042918455),
 'fmt': (910, 0.781115879828),
 'found': (124, 0.10643776824),
 'get': (284, 0.243776824034),
 'glob': (153, 0.131330472103),
 'glob_module': (167, 0.143347639485),
 'group': (115, 0.098712446352),
 'hashlib': (803, 0.689270386266),
 'headers': (926, 0.794849785408),
 'help': (1091, 0.936480686695),
 'hexdigest': (801, 0.687553648069),
 'i': (987, 0.847210300429),
 'in_box': (722, 0.61974248927),
 'indent': (1144, 0.981974248927),
 'index': (481, 0.412875536481),
 'inputs': (119, 0.102145922747),
 'int': (20, 0.017167381974),
 'is_dir': (149, 0.127896995708),
 'is_file': (157, 0.134763948498),
 'is_int': (79, 0.067811158798),
 'is_number': (89, 0.076394849785),
 'isfinite': (100, 0.085836909871),
 'isinstance': (83, 0.071244635193),
 'item': (143, 0.122746781116),
 'items': (422, 0.362231759657),
 'join': (840, 0.721030042918),
 'json': (242, 0.207725321888),
 'key': (639, 0.548497854077),
 'key_color': (660, 0.56652360515),
 'label': (485, 0.416309012876),
 'len': (214, 0.183690987124),
 'line': (1001, 0.859227467811),
 'lineno': (255, 0.218884120172),
 'lines': (1016, 0.872103004292),
 'list': (62, 0.05321888412),
 'ljust': (1008, 0.865236051502),
 'loads': (241, 0.20686695279),
 'lower': (661, 0.567381974249),
 'main': (1101, 0.945064377682),
 'mark_duplicates': (784, 0.672961373391),
 'match': (109, 0.09356223176),
 'matches': (161, 0.138197424893),
 'math': (101, 0.08669527897),
 'max': (984, 0.844635193133),
 'message': (1043, 0.895278969957),
 'msg': (253, 0.217167381974),
 'name': (112, 0.096137339056),
 'names': (839, 0.72017167382),
 'nargs': (1090, 0.935622317597),
 'object': (81, 0.069527896996),
 'p': (164, 0.140772532189),
 'parent': (183, 0.157081545064),
 'parse_args': (1108, 0.951072961373),
 'parse_filename_seed': (104, 0.089270386266),
 'parser': (1084, 0.930472103004),
 'path': (16, 0.013733905579),
 'paths': (1113, 0.955364806867),
 'payload': (1131, 0.970815450644),
 'pos': (705, 0.605150214592),
 'print': (1118, 0.959656652361),
 'property': (73, 0.062660944206),
 'r': (844, 0.724463519313),
 'range': (998, 0.856652360515),
 're': (6, 0.005150214592),
 'read_bytes': (804, 0.690128755365),
 'read_text': (243, 0.208583690987),
 'render_text': (921, 0.790557939914),
 'report': (220, 0.188841201717),
 'reports': (785, 0.673819742489),
 'resolve': (131, 0.112446351931),
 'resolved': (130, 0.111587982833),
 'row': (989, 0.848927038627),
 'rows': (927, 0.795708154506),
 'rstrip': (1006, 0.863519313305),
 'script_dir': (182, 0.156223175966),
 'search': (110, 0.094420600858),
 'seed': (18, 0.015450643777),
 'seen': (788, 0.676394849785),
 'seen_cubes': (477, 0.409442060086),
 'seen_final': (635, 0.545064377682),
 'self': (75, 0.064377682403),
 'set': (276, 0.236909871245),
 'setattr': (351, 0.301287553648),
 'setdefault': (828, 0.710729613734),
 'sha256': (802, 0.688412017167),
 'sim_time': (55, 0.047210300429),
 'sorted': (27, 0.023175965665),
 'status': (942, 0.808583690987),
 'stderr': (1120, 0.961373390558),
 'str': (17, 0.014592274678),
 'strict_warnings': (1154, 0.990557939914),
 'sum': (447, 0.383690987124),
 'summary': (1063, 0.912446351931),
 'sys': (1121, 0.962231759657),
 'total_counted': (446, 0.382832618026),
 'type': (265, 0.227467811159),
 'unique': (861, 0.739055793991),
 'v': (716, 0.614592274678),
 'valid': (74, 0.063519313305),
 'value': (80, 0.068669527897),
 'values': (448, 0.384549356223),
 'verified': (30, 0.025751072961),
 'verified_percent': (33, 0.028326180258),
 'w': (1020, 0.875536480687),
 'warn': (232, 0.199141630901),
 'warnings': (67, 0.057510729614),
 'widths': (983, 0.843776824034)}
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
EXPECTED_GAPS = (184, 6.326086956522, 3.0, 1.0, 117.0)
EXPECTED_HALF = (583,
 111,
 34,
 19,
 74,
 ['ArgumentParser',
  'Iterable',
  'SystemExit',
  'action',
  'add_argument',
  'aggregate',
  'all',
  'any',
  'argparse',
  'args',
  'argv',
  'asdict',
  'build_parser',
  'by_seed',
  'c',
  'cell',
  'cells',
  'correct',
  'deficient',
  'description',
  'digest',
  'dumps',
  'entry',
  'extend',
  'file',
  'final',
  'fmt',
  'hashlib',
  'headers',
  'help',
  'hexdigest',
  'i',
  'in_box',
  'indent',
  'join',
  'key',
  'key_color',
  'line',
  'lines',
  'ljust',
  'lower',
  'main',
  'mark_duplicates',
  'max',
  'message',
  'names',
  'nargs',
  'parse_args',
  'parser',
  'paths',
  'payload',
  'pos',
  'print',
  'r',
  'range',
  'read_bytes',
  'render_text',
  'reports',
  'row',
  'rows',
  'rstrip',
  'seen',
  'seen_final',
  'setdefault',
  'sha256',
  'status',
  'stderr',
  'strict_warnings',
  'summary',
  'sys',
  'unique',
  'v',
  'w',
  'widths'])
EXPECTED_AGGREGATE = (105,
 (0.345170651952, 0.195708154506, 0.0, 0.985407725322),
 [(61,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
    'Optional',
    'Path',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
    'add',
    'append',
    'bool',
    'counts',
    'cube_index',
    'cubes',
    'data',
    'default_factory',
    'dict',
    'directory',
    'duplicate_of',
    'error',
    'errors',
    'events',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final_entries',
    'float',
    'found',
    'get',
    'glob',
    'group',
    'inputs',
    'int',
    'is_file',
    'is_int',
    'is_number',
    'isinstance',
    'item',
    'json',
    'len',
    'list',
    'match',
    'matches',
    'name',
    'object',
    'path',
    're',
    'report',
    'resolved',
    'seed',
    'set',
    'sorted',
    'str',
    'type',
    'valid',
    'value',
    'verified',
    'verified_percent',
    'warn',
    'warnings']),
  (9,
   ['color',
    'cube',
    'event',
    'event_colors',
    'items',
    'label',
    'seen_cubes',
    'sum',
    'total_counted']),
  (16,
   ['aggregate',
    'by_seed',
    'correct',
    'digest',
    'entry',
    'final',
    'in_box',
    'join',
    'key',
    'key_color',
    'pos',
    'r',
    'reports',
    'seen',
    'seen_final',
    'unique']),
  (19,
   ['add_argument',
    'args',
    'argv',
    'deficient',
    'fmt',
    'headers',
    'help',
    'i',
    'line',
    'lines',
    'message',
    'parser',
    'paths',
    'print',
    'row',
    'rows',
    'status',
    'summary',
    'widths'])],
 [('deficient', 3, 0.985407725322),
  ('print', 3, 0.959656652361),
  ('paths', 3, 0.955364806867),
  ('args', 4, 0.950214592275),
  ('argv', 3, 0.945922746781),
  ('help', 3, 0.936480686695),
  ('add_argument', 3, 0.933905579399),
  ('parser', 5, 0.930472103004),
  ('summary', 9, 0.912446351931),
  ('message', 4, 0.895278969957)],
 [('REQUIRED_FIELDS', 3, 0.0),
  ('EXPECTED_COLORS', 9, 0.000858369099),
  ('re', 4, 0.005150214592),
  ('FileReport', 7, 0.012875536481),
  ('path', 30, 0.013733905579),
  ('str', 22, 0.014592274678),
  ('seed', 12, 0.015450643777),
  ('Optional', 15, 0.016309012876),
  ('int', 21, 0.017167381974),
  ('filename_seed', 5, 0.018025751073)])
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
            r"analyze_results identifier-heaps",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-heaps", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_heaps_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_heaps_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_heaps_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_heaps_checkpoints_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["checkpoints"] == EXPECTED_CHECKPOINTS
    assert EXPECTED_CHECKPOINTS[-1][0] == EXPECTED_TOTAL
    assert EXPECTED_CHECKPOINTS[-1][1] == EXPECTED_DISTINCT
    vocabs = [c[1] for c in EXPECTED_CHECKPOINTS]
    assert vocabs == sorted(vocabs)


def test_analyze_results_identifier_heaps_increments_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["increments"] == EXPECTED_INCREMENTS
    assert sum(i[2] for i in EXPECTED_INCREMENTS) == (
        EXPECTED_CHECKPOINTS[-1][1]
        - EXPECTED_CHECKPOINTS[0][1])


def test_analyze_results_identifier_heaps_fit_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["heaps"] == EXPECTED_HEAPS
    assert EXPECTED_HEAPS[2] > 0
    assert EXPECTED_HEAPS[4] > 0
    assert len(EXPECTED_HEAPS[6]) >= 2


def test_analyze_results_identifier_heaps_first_detail_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["first_detail"] == EXPECTED_FIRST_DETAIL
    assert len(EXPECTED_FIRST_DETAIL) == EXPECTED_DISTINCT
    firsts = [v[0] for v in EXPECTED_FIRST_DETAIL.values()]
    assert min(firsts) == 0
    assert len(set(firsts)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_heaps_classes_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["singletons"] == EXPECTED_SINGLETONS
    assert profile["exactly_two"] == EXPECTED_EXACTLY_TWO
    assert profile["eligible"] == EXPECTED_ELIGIBLE
    assert len(EXPECTED_SINGLETONS) + len(
        EXPECTED_EXACTLY_TWO) + len(EXPECTED_ELIGIBLE) == (
            EXPECTED_DISTINCT)


def test_analyze_results_identifier_heaps_gaps_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["gaps"] == EXPECTED_GAPS
    assert EXPECTED_GAPS[0] == EXPECTED_DISTINCT - 1


def test_analyze_results_identifier_heaps_half_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["half"] == EXPECTED_HALF
    assert EXPECTED_HALF[0] == EXPECTED_TOTAL // 2
    assert EXPECTED_HALF[4] == len(EXPECTED_HALF[5])
    assert EXPECTED_HALF[1] + EXPECTED_HALF[4] == (
        EXPECTED_DISTINCT)


def test_analyze_results_identifier_heaps_aggregate_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["aggregate"] == EXPECTED_AGGREGATE
    assert EXPECTED_AGGREGATE[0] == len(EXPECTED_ELIGIBLE)


def test_analyze_results_identifier_heaps_aggregate_ids():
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


def test_analyze_results_identifier_heaps_summary_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["summary"] == EXPECTED_SUMMARY


def test_analyze_results_identifier_heaps_bands_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_heaps_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_heaps_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_heaps_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_heaps_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_heaps_probes():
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


def test_analyze_results_identifier_heaps_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
