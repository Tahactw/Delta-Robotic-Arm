"""Static parity contract (#5413): scripts/analyze_results.py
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
EXPECTED_BRUNET = [(0.165,
  19.767353460857,
  2.984031761801,
  1.295948527974,
  0.050588461525),
 (0.17, 18.304573592149, 2.90715095169, 1.262559616379, 0.054631155157),
 (0.2, 12.009779589777, 2.485721283698, 1.07953503706, 0.083265474818)]
EXPECTED_BRUNET_PAIR = (1.462779868708,
 6.294794002372,
 7.75757387108,
 0.926000216893,
 0.656108132174,
 0.607556272698)
EXPECTED_HONORE = (43,
 37,
 0.232432432432,
 0.2,
 0.767567567568,
 919.962575970726,
 399.534670301587,
 2.302585092994,
 913.529271243658,
 926.487133247114,
 -6.433304727068,
 6.524557276388)
EXPECTED_SPECTRUM = [(1, 43, 0.232432432432, 0.036878216123),
 (2, 37, 0.2, 0.06346483705),
 (3, 25, 0.135135135135, 0.064322469983),
 (4, 17, 0.091891891892, 0.058319039451),
 (5, 11, 0.059459459459, 0.047169811321),
 (6, 9, 0.048648648649, 0.046312178388),
 (7, 5, 0.027027027027, 0.030017152659),
 (8, 3, 0.016216216216, 0.020583190395),
 (9, 2, 0.010810810811, 0.015437392796),
 (10, 2, 0.010810810811, 0.017152658662),
 ('gt10', 31, 0.167567567568, 0.600343053173)]
EXPECTED_SPECTRUM_SHARES = (0.036878216123,
 0.06346483705,
 0.767567567568,
 0.963121783877)
EXPECTED_LOO = (105,
 (-0.007165957211, -0.007165957211, -0.007165957211, -0.007165957211),
 (-0.11178180878, -0.11178180878, -0.11178180878, -0.11178180878),
 [(0, []),
  (105,
   ['EXPECTED_COLORS',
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
    'widths']),
  (0, []),
  (0, [])],
 [('EXPECTED_COLORS', 9, -0.007165957211, -0.11178180878),
  ('FileReport', 7, -0.007165957211, -0.11178180878),
  ('OSError', 3, -0.007165957211, -0.11178180878),
  ('Optional', 15, -0.007165957211, -0.11178180878),
  ('Path', 17, -0.007165957211, -0.11178180878),
  ('REQUIRED_FIELDS', 3, -0.007165957211, -0.11178180878),
  ('Sequence', 4, -0.007165957211, -0.11178180878),
  ('__name__', 7, -0.007165957211, -0.11178180878),
  ('add', 8, -0.007165957211, -0.11178180878),
  ('add_argument', 3, -0.007165957211, -0.11178180878)],
 [('EXPECTED_COLORS', 9, -0.007165957211, -0.11178180878),
  ('FileReport', 7, -0.007165957211, -0.11178180878),
  ('OSError', 3, -0.007165957211, -0.11178180878),
  ('Optional', 15, -0.007165957211, -0.11178180878),
  ('Path', 17, -0.007165957211, -0.11178180878),
  ('REQUIRED_FIELDS', 3, -0.007165957211, -0.11178180878),
  ('Sequence', 4, -0.007165957211, -0.11178180878),
  ('__name__', 7, -0.007165957211, -0.11178180878),
  ('add', 8, -0.007165957211, -0.11178180878),
  ('add_argument', 3, -0.007165957211, -0.11178180878)],
 [('EXPECTED_COLORS', 9, -0.007165957211, -0.11178180878),
  ('FileReport', 7, -0.007165957211, -0.11178180878),
  ('OSError', 3, -0.007165957211, -0.11178180878),
  ('Optional', 15, -0.007165957211, -0.11178180878),
  ('Path', 17, -0.007165957211, -0.11178180878),
  ('REQUIRED_FIELDS', 3, -0.007165957211, -0.11178180878),
  ('Sequence', 4, -0.007165957211, -0.11178180878),
  ('__name__', 7, -0.007165957211, -0.11178180878),
  ('add', 8, -0.007165957211, -0.11178180878),
  ('add_argument', 3, -0.007165957211, -0.11178180878),
  ('aggregate', 3, -0.007165957211, -0.11178180878),
  ('append', 11, -0.007165957211, -0.11178180878),
  ('args', 4, -0.007165957211, -0.11178180878),
  ('argv', 3, -0.007165957211, -0.11178180878),
  ('bool', 6, -0.007165957211, -0.11178180878),
  ('by_seed', 3, -0.007165957211, -0.11178180878),
  ('color', 23, -0.007165957211, -0.11178180878),
  ('correct', 5, -0.007165957211, -0.11178180878),
  ('counts', 16, -0.007165957211, -0.11178180878),
  ('cube', 14, -0.007165957211, -0.11178180878),
  ('cube_index', 12, -0.007165957211, -0.11178180878),
  ('cubes', 30, -0.007165957211, -0.11178180878),
  ('data', 26, -0.007165957211, -0.11178180878),
  ('default_factory', 3, -0.007165957211, -0.11178180878),
  ('deficient', 3, -0.007165957211, -0.11178180878),
  ('dict', 11, -0.007165957211, -0.11178180878),
  ('digest', 4, -0.007165957211, -0.11178180878),
  ('directory', 3, -0.007165957211, -0.11178180878),
  ('duplicate_of', 7, -0.007165957211, -0.11178180878),
  ('entry', 8, -0.007165957211, -0.11178180878),
  ('error', 44, -0.007165957211, -0.11178180878),
  ('errors', 5, -0.007165957211, -0.11178180878),
  ('event', 17, -0.007165957211, -0.11178180878),
  ('event_colors', 6, -0.007165957211, -0.11178180878),
  ('events', 10, -0.007165957211, -0.11178180878),
  ('exc', 4, -0.007165957211, -0.11178180878),
  ('expected_color', 5, -0.007165957211, -0.11178180878),
  ('field', 3, -0.007165957211, -0.11178180878),
  ('filename_seed', 5, -0.007165957211, -0.11178180878),
  ('final', 5, -0.007165957211, -0.11178180878),
  ('final_entries', 5, -0.007165957211, -0.11178180878),
  ('float', 10, -0.007165957211, -0.11178180878),
  ('fmt', 12, -0.007165957211, -0.11178180878),
  ('found', 5, -0.007165957211, -0.11178180878),
  ('get', 23, -0.007165957211, -0.11178180878),
  ('glob', 3, -0.007165957211, -0.11178180878),
  ('group', 7, -0.007165957211, -0.11178180878),
  ('headers', 5, -0.007165957211, -0.11178180878),
  ('help', 3, -0.007165957211, -0.11178180878),
  ('i', 6, -0.007165957211, -0.11178180878),
  ('in_box', 4, -0.007165957211, -0.11178180878),
  ('inputs', 4, -0.007165957211, -0.11178180878),
  ('int', 21, -0.007165957211, -0.11178180878),
  ('is_file', 4, -0.007165957211, -0.11178180878),
  ('is_int', 11, -0.007165957211, -0.11178180878),
  ('is_number', 6, -0.007165957211, -0.11178180878),
  ('isinstance', 14, -0.007165957211, -0.11178180878),
  ('item', 3, -0.007165957211, -0.11178180878),
  ('items', 3, -0.007165957211, -0.11178180878),
  ('join', 4, -0.007165957211, -0.11178180878),
  ('json', 4, -0.007165957211, -0.11178180878),
  ('key', 3, -0.007165957211, -0.11178180878),
  ('key_color', 3, -0.007165957211, -0.11178180878),
  ('label', 18, -0.007165957211, -0.11178180878),
  ('len', 13, -0.007165957211, -0.11178180878),
  ('line', 4, -0.007165957211, -0.11178180878),
  ('lines', 8, -0.007165957211, -0.11178180878),
  ('list', 13, -0.007165957211, -0.11178180878),
  ('match', 15, -0.007165957211, -0.11178180878),
  ('matches', 7, -0.007165957211, -0.11178180878),
  ('message', 4, -0.007165957211, -0.11178180878),
  ('name', 36, -0.007165957211, -0.11178180878),
  ('object', 4, -0.007165957211, -0.11178180878),
  ('parser', 5, -0.007165957211, -0.11178180878),
  ('path', 30, -0.007165957211, -0.11178180878),
  ('paths', 3, -0.007165957211, -0.11178180878),
  ('pos', 5, -0.007165957211, -0.11178180878),
  ('print', 3, -0.007165957211, -0.11178180878),
  ('r', 32, -0.007165957211, -0.11178180878),
  ('re', 4, -0.007165957211, -0.11178180878),
  ('report', 104, -0.007165957211, -0.11178180878),
  ('reports', 19, -0.007165957211, -0.11178180878),
  ('resolved', 4, -0.007165957211, -0.11178180878),
  ('row', 4, -0.007165957211, -0.11178180878),
  ('rows', 5, -0.007165957211, -0.11178180878),
  ('seed', 12, -0.007165957211, -0.11178180878),
  ('seen', 4, -0.007165957211, -0.11178180878),
  ('seen_cubes', 3, -0.007165957211, -0.11178180878),
  ('seen_final', 3, -0.007165957211, -0.11178180878),
  ('set', 6, -0.007165957211, -0.11178180878),
  ('sorted', 21, -0.007165957211, -0.11178180878),
  ('status', 3, -0.007165957211, -0.11178180878),
  ('str', 22, -0.007165957211, -0.11178180878),
  ('sum', 6, -0.007165957211, -0.11178180878),
  ('summary', 9, -0.007165957211, -0.11178180878),
  ('total_counted', 3, -0.007165957211, -0.11178180878),
  ('type', 6, -0.007165957211, -0.11178180878),
  ('unique', 6, -0.007165957211, -0.11178180878),
  ('valid', 6, -0.007165957211, -0.11178180878),
  ('value', 30, -0.007165957211, -0.11178180878),
  ('verified', 18, -0.007165957211, -0.11178180878),
  ('verified_percent', 3, -0.007165957211, -0.11178180878),
  ('warn', 3, -0.007165957211, -0.11178180878),
  ('warnings', 4, -0.007165957211, -0.11178180878),
  ('widths', 3, -0.007165957211, -0.11178180878)])
EXPECTED_SUMMARY = [0.158662092624, 6.302702702703, 3.0, 10.247491096677]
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
            r"analyze_results identifier-brunet",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brunet", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_brunet_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_brunet_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_brunet_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_brunet_rows_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet"] == EXPECTED_BRUNET
    assert [row[0] for row in EXPECTED_BRUNET] == [
        0.165, 0.17, 0.20]


def test_analyze_results_identifier_brunet_pair_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["brunet_pair"] == EXPECTED_BRUNET_PAIR
    assert len(EXPECTED_BRUNET_PAIR) == 6


def test_analyze_results_identifier_brunet_relations():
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


def test_analyze_results_identifier_brunet_honore_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["honore"] == EXPECTED_HONORE
    assert len(EXPECTED_HONORE) == 12


def test_analyze_results_identifier_brunet_honore_relations():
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


def test_analyze_results_identifier_brunet_spectrum_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_analyze_results_identifier_brunet_spectrum_shares():
    profile = brunet_profile(identifier_stream())
    assert profile["spectrum_shares"] == (
        EXPECTED_SPECTRUM_SHARES)
    shares = EXPECTED_SPECTRUM_SHARES
    assert abs(shares[0] - EXPECTED_SPECTRUM[0][3]) < 1e-12
    assert abs(shares[1] - EXPECTED_SPECTRUM[1][3]) < 1e-12
    assert abs(shares[2] - (1.0 - EXPECTED_HONORE[2])) < 1e-9
    assert abs(shares[3] - (1.0 - shares[0])) < 1e-9


def test_analyze_results_identifier_brunet_loo_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["loo"] == EXPECTED_LOO


def test_analyze_results_identifier_brunet_loo_ids():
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


def test_analyze_results_identifier_brunet_loo_order():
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


def test_analyze_results_identifier_brunet_summary_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_brunet_bands_exact():
    profile = brunet_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_brunet_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_brunet_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_brunet_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_brunet_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_brunet_probes():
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


def test_analyze_results_identifier_brunet_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
