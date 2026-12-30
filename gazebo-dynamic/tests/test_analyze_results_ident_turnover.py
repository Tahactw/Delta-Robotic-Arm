"""Static parity contract (#5173): scripts/analyze_results.py
identifier-turnover profile vs documented
identifier-turnover anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency
of distinct identifier i, p_i = f_i/N (0.0 if N==0),
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual). The occurrence sequence is split
into 4 contiguous quartile segments as evenly as possible
(segment sizes differ by at most 1, earlier segments get
the remainder). Per segment: occurrence count, distinct
count, distinct/occurrence ratio, sorted distinct list,
top-5 by segment frequency descending with identifier
ascending tie-break including frequency. Per unordered
segment pair: intersection size, union size, Jaccard
|A&B|/|A|B| (0.0 if union empty), Sorensen-Dice
2|A&B|/(|A|+|B|) (0.0 if both empty), Simpson overlap
|A&B|/min(|A|,|B|) (0.0 if min empty), Bray-Curtis
dissimilarity on segment frequency vectors over the union
(sum|a_i-b_i|/(sum a_i+sum b_i), 0.0 if denominator 0),
Morisita-Horn similarity on segment frequency vectors
(2*sum(a_i*b_i)/(((sum a_i^2)/A^2+(sum b_i^2)/B^2)*A*B),
0.0 if either segment empty), cosine similarity on
segment frequency vectors (0.0 if either norm 0). Also:
sorted identifiers present in all 4 segments and count,
sorted identifiers present in exactly 1 segment and count,
count present in exactly k segments for k=1..4, mean
pairwise Jaccard, mean pairwise Bray-Curtis, first-half
(segments 1-2) vs second-half (segments 3-4) Jaccard and
Bray-Curtis; summary [mu, median, population std];
counts and sorted lists with f_i > mu, f_i == mu,
f_i < mu (exact comparisons before rounding); total and
distinct identifiers, maximum/minimum frequency with
sorted lists at each, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-turnover`` anchors
in repo Markdown docs (exact set; no anchors invented).
Floats are rounded to 12 decimals; integer counts stay
exact. Stdlib only; target script is parsed as text,
never imported/executed.
"""
import ast
import hashlib
import itertools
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
EXPECTED_SEGMENTS = [(292,
  98,
  0.335616438356,
  ['EVENT_FIELDS',
   'EXPECTED_COLORS',
   'FINAL_FIELDS',
   'FINAL_KEY_RE',
   'FileReport',
   'IGNORECASE',
   'JSONDecodeError',
   'OSError',
   'Optional',
   'Path',
   'REQUIRED_FIELDS',
   'SEED_RE',
   'Sequence',
   'ValueError',
   '__file__',
   '__name__',
   'absolute',
   'add',
   'analyze_file',
   'append',
   'belt',
   'bool',
   'candidates',
   'colno',
   'compile',
   'counts',
   'cube_index',
   'cubes',
   'cwd',
   'data',
   'dataclass',
   'default_factory',
   'dict',
   'directory',
   'discover_inputs',
   'duplicate_of',
   'encoding',
   'error',
   'errors',
   'events',
   'exc',
   'expanduser',
   'expected_color',
   'field',
   'filename_seed',
   'final_entries',
   'final_in_correct_box',
   'float',
   'found',
   'get',
   'glob',
   'glob_module',
   'group',
   'inputs',
   'int',
   'is_dir',
   'is_file',
   'is_int',
   'is_number',
   'isfinite',
   'isinstance',
   'item',
   'json',
   'len',
   'lineno',
   'list',
   'loads',
   'match',
   'matches',
   'math',
   'msg',
   'name',
   'object',
   'p',
   'parent',
   'parse_filename_seed',
   'path',
   'property',
   're',
   'read_text',
   'report',
   'resolve',
   'resolved',
   'script_dir',
   'search',
   'seed',
   'self',
   'set',
   'sim_time',
   'sorted',
   'str',
   'type',
   'valid',
   'value',
   'verified',
   'verified_percent',
   'warn',
   'warnings'],
  [('path', 18),
   ('int', 14),
   ('Optional', 13),
   ('Path', 10),
   ('match', 10)]),
 (292,
  44,
  0.150684931507,
  ['EVENT_FIELDS',
   'EXPECTED_COLORS',
   '__name__',
   'add',
   'color',
   'counts',
   'cube',
   'cubes',
   'data',
   'dict',
   'enumerate',
   'error',
   'event',
   'event_colors',
   'events',
   'expected_color',
   'filename_seed',
   'float',
   'get',
   'index',
   'int',
   'is_int',
   'is_number',
   'isinstance',
   'items',
   'label',
   'len',
   'list',
   'name',
   'report',
   'seed',
   'seen_cubes',
   'set',
   'setattr',
   'sorted',
   'str',
   'sum',
   'total_counted',
   'type',
   'value',
   'values',
   'verified',
   'verified_percent',
   'warn'],
  [('report', 37),
   ('error', 22),
   ('name', 18),
   ('data', 17),
   ('color', 16)]),
 (291,
  74,
  0.254295532646,
  ['EXPECTED_COLORS',
   'FINAL_FIELDS',
   'FINAL_KEY_RE',
   'FileReport',
   'Optional',
   'Path',
   'Sequence',
   '__name__',
   'add',
   'aggregate',
   'all',
   'append',
   'bool',
   'by_seed',
   'color',
   'correct',
   'counts',
   'cube_index',
   'cubes',
   'data',
   'dict',
   'digest',
   'duplicate_of',
   'entry',
   'error',
   'errors',
   'event',
   'event_colors',
   'events',
   'expected_color',
   'final',
   'final_entries',
   'final_in_correct_box',
   'get',
   'group',
   'hashlib',
   'hexdigest',
   'in_box',
   'int',
   'is_file',
   'is_number',
   'isinstance',
   'items',
   'join',
   'key',
   'key_color',
   'label',
   'len',
   'list',
   'lower',
   'mark_duplicates',
   'match',
   'name',
   'names',
   'object',
   'path',
   'pos',
   'r',
   'read_bytes',
   'report',
   'reports',
   'seed',
   'seen',
   'seen_final',
   'set',
   'setdefault',
   'sha256',
   'sorted',
   'str',
   'sum',
   'type',
   'unique',
   'v',
   'verified'],
  [('report', 45),
   ('error', 15),
   ('cubes', 14),
   ('cube_index', 10),
   ('label', 9)]),
 (291,
  93,
  0.319587628866,
  ['ArgumentParser',
   'EXPECTED_COLORS',
   'FileReport',
   'Iterable',
   'Optional',
   'Path',
   'Sequence',
   'SystemExit',
   '__name__',
   'action',
   'add_argument',
   'aggregate',
   'analyze_file',
   'any',
   'append',
   'argparse',
   'args',
   'argv',
   'asdict',
   'belt',
   'build_parser',
   'c',
   'cell',
   'cells',
   'counts',
   'cubes',
   'deficient',
   'description',
   'discover_inputs',
   'dumps',
   'duplicate_of',
   'enumerate',
   'errors',
   'events',
   'extend',
   'file',
   'final_entries',
   'float',
   'fmt',
   'get',
   'headers',
   'help',
   'i',
   'indent',
   'inputs',
   'int',
   'isinstance',
   'join',
   'json',
   'len',
   'line',
   'lines',
   'list',
   'ljust',
   'main',
   'mark_duplicates',
   'max',
   'message',
   'name',
   'nargs',
   'object',
   'parse_args',
   'parser',
   'path',
   'paths',
   'payload',
   'print',
   'r',
   'range',
   'render_text',
   'report',
   'reports',
   'row',
   'rows',
   'rstrip',
   'seed',
   'sim_time',
   'sorted',
   'status',
   'stderr',
   'str',
   'strict_warnings',
   'sum',
   'summary',
   'sys',
   'unique',
   'valid',
   'value',
   'verified',
   'verified_percent',
   'w',
   'warnings',
   'widths'],
  [('r', 25),
   ('report', 15),
   ('reports', 14),
   ('fmt', 12),
   ('summary', 9)])]
EXPECTED_PAIRS = [((1, 2),
  31,
  111,
  0.279279279279,
  0.43661971831,
  0.704545454545,
  0.708904109589,
  0.358898721731,
  0.393244490756),
 ((1, 3),
  42,
  130,
  0.323076923077,
  0.488372093023,
  0.567567567568,
  0.691252144082,
  0.363728556261,
  0.383370758374),
 ((1, 4),
  37,
  154,
  0.24025974026,
  0.387434554974,
  0.397849462366,
  0.746140651801,
  0.289428842767,
  0.290090229854),
 ((2, 3),
  30,
  88,
  0.340909090909,
  0.508474576271,
  0.681818181818,
  0.499142367067,
  0.724865478492,
  0.729010560207),
 ((2, 4),
  21,
  116,
  0.181034482759,
  0.306569343066,
  0.477272727273,
  0.797598627787,
  0.295521651712,
  0.315590233786),
 ((3, 4),
  33,
  134,
  0.246268656716,
  0.395209580838,
  0.445945945946,
  0.690721649485,
  0.449618042925,
  0.464852315797)]
EXPECTED_PRESENCE = (['EXPECTED_COLORS',
  '__name__',
  'counts',
  'cubes',
  'events',
  'get',
  'int',
  'isinstance',
  'len',
  'list',
  'name',
  'report',
  'seed',
  'sorted',
  'str',
  'verified'],
 16,
 ['ArgumentParser',
  'IGNORECASE',
  'Iterable',
  'JSONDecodeError',
  'OSError',
  'REQUIRED_FIELDS',
  'SEED_RE',
  'SystemExit',
  'ValueError',
  '__file__',
  'absolute',
  'action',
  'add_argument',
  'all',
  'any',
  'argparse',
  'args',
  'argv',
  'asdict',
  'build_parser',
  'by_seed',
  'c',
  'candidates',
  'cell',
  'cells',
  'colno',
  'compile',
  'correct',
  'cube',
  'cwd',
  'dataclass',
  'default_factory',
  'deficient',
  'description',
  'digest',
  'directory',
  'dumps',
  'encoding',
  'entry',
  'exc',
  'expanduser',
  'extend',
  'field',
  'file',
  'final',
  'fmt',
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
  'is_dir',
  'isfinite',
  'item',
  'key',
  'key_color',
  'line',
  'lineno',
  'lines',
  'ljust',
  'loads',
  'lower',
  'main',
  'matches',
  'math',
  'max',
  'message',
  'msg',
  'names',
  'nargs',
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
  'setattr',
  'setdefault',
  'sha256',
  'status',
  'stderr',
  'strict_warnings',
  'summary',
  'sys',
  'total_counted',
  'v',
  'values',
  'w',
  'widths'],
 115,
 [115, 32, 22, 16],
 0.268471362167,
 0.688959924969,
 0.324324324324,
 0.56089193825)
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


def ranked(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (-kv[1], kv[0]))


def ranked_bottom(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (kv[1], kv[0]))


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


def segments_of(ids):
    total = len(ids)
    base, remainder = divmod(total, 4)
    sizes = [base + 1 if i < remainder else base
             for i in range(4)]
    segments = []
    start = 0
    for size in sizes:
        segments.append(ids[start:start + size])
        start += size
    return segments


def segment_profile(segment):
    freq = frequencies(segment)
    top5 = sorted(freq.items(),
                  key=lambda kv: (-kv[1], kv[0]))[:5]
    ratio = len(freq) / len(segment) if segment else 0.0
    return (len(segment), len(freq), rounded(ratio),
            sorted(freq), top5)


def pair_raw(left, right):
    left_freq = frequencies(left)
    right_freq = frequencies(right)
    left_set = set(left_freq)
    right_set = set(right_freq)
    inter = len(left_set & right_set)
    union = len(left_set | right_set)
    jaccard = inter / union if union else 0.0
    dice = (2 * inter / (len(left_set) + len(right_set))
            if left_set or right_set else 0.0)
    smaller = min(len(left_set), len(right_set))
    simpson = inter / smaller if smaller else 0.0
    keys = left_set | right_set
    denom = len(left) + len(right)
    bray = (sum(abs(left_freq.get(k, 0)
                    - right_freq.get(k, 0)) for k in keys)
            / denom if denom else 0.0)
    if not left or not right:
        morisita = 0.0
    else:
        left_sq = sum(f * f for f in left_freq.values())
        right_sq = sum(f * f for f in right_freq.values())
        dot = sum(left_freq.get(k, 0) * right_freq.get(k, 0)
                  for k in keys)
        morisita = (2 * dot
                    / ((left_sq / len(left) ** 2
                        + right_sq / len(right) ** 2)
                       * len(left) * len(right)))
    left_norm = math.sqrt(
        sum(f * f for f in left_freq.values()))
    right_norm = math.sqrt(
        sum(f * f for f in right_freq.values()))
    if not left_norm or not right_norm:
        cosine = 0.0
    else:
        dot = sum(left_freq.get(k, 0) * right_freq.get(k, 0)
                  for k in keys)
        cosine = dot / (left_norm * right_norm)
    return (inter, union, jaccard, dice, simpson, bray,
            morisita, cosine)


def pair_profile(left, right):
    raw = pair_raw(left, right)
    return raw[:2] + tuple(rounded(v) for v in raw[2:])


def turnover_profile(ids):
    segments = segments_of(ids)
    seg_profiles = [segment_profile(s) for s in segments]
    pairs = []
    for i, j in itertools.combinations(range(4), 2):
        pairs.append(((i + 1, j + 1),)
                     + pair_profile(segments[i],
                                    segments[j]))
    presence = Counter()
    for segment in segments:
        for ident in set(segment):
            presence[ident] += 1
    all_four = sorted(x for x, c in presence.items()
                      if c == 4)
    exactly_one = sorted(x for x, c in presence.items()
                         if c == 1)
    exact_counts = [sum(1 for c in presence.values()
                        if c == k) for k in range(1, 5)]
    raw_pairs = [pair_raw(segments[i], segments[j])
                 for i, j in itertools.combinations(range(4), 2)]
    mean_jaccard = sum(p[2] for p in raw_pairs) / 6
    mean_bray = sum(p[5] for p in raw_pairs) / 6
    half = pair_profile(segments[0] + segments[1],
                        segments[2] + segments[3])
    presence_profile = (
        all_four, len(all_four), exactly_one,
        len(exactly_one), exact_counts,
        rounded(mean_jaccard), rounded(mean_bray),
        half[2], half[5])
    return seg_profiles, pairs, presence_profile


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {"summary": [0.0, 0.0, 0.0],
                "bands": {k: [] for k in band_keys}}
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    bands = {
        "above_mean": sorted(
            x for x, f in freq.items() if f * n > total),
        "at_mean": sorted(
            x for x, f in freq.items() if f * n == total),
        "below_mean": sorted(
            x for x, f in freq.items() if f * n < total),
    }
    return {"summary": [mu, med, std], "bands": bands}


def rounded_profile(ids):
    p = profile(ids)
    return {
        "summary": [rounded(v) for v in p["summary"]],
        "bands": p["bands"],
    }


def top_shares(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [sum(desc[:min(k, len(freq))]) / len(ids)
            for k in (1, 5, 10)]


def top10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def bottom10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f)
            in enumerate(ranked_bottom(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-turnover",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-turnover", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_turnover_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_turnover_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_turnover_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_turnover_segments_exact():
    seg_profiles, _, _ = turnover_profile(identifier_stream())
    assert seg_profiles == EXPECTED_SEGMENTS
    assert len(EXPECTED_SEGMENTS) == 4
    sizes = [s[0] for s in EXPECTED_SEGMENTS]
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sizes == sorted(sizes, reverse=True)


def test_analyze_results_identifier_turnover_segment_contents():
    for occ, distinct, ratio, idents, top5 \
            in EXPECTED_SEGMENTS:
        assert distinct == len(idents)
        assert idents == sorted(idents)
        assert len(set(idents)) == distinct
        assert ratio == rounded(
            distinct / occ if occ else 0.0)
        assert len(top5) == min(5, distinct)
        assert top5 == sorted(top5,
                              key=lambda kv: (-kv[1], kv[0]))
        assert all(ident in idents for ident, _ in top5)


def test_analyze_results_identifier_turnover_pairs_exact():
    _, pairs, _ = turnover_profile(identifier_stream())
    assert pairs == EXPECTED_PAIRS
    assert [p[0] for p in EXPECTED_PAIRS] == [
        (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def test_analyze_results_identifier_turnover_pair_identities():
    seg_sets = [set(s[3]) for s in EXPECTED_SEGMENTS]
    for pair in EXPECTED_PAIRS:
        (i, j), inter, union = pair[0], pair[1], pair[2]
        assert inter == len(seg_sets[i - 1] & seg_sets[j - 1])
        assert union == len(seg_sets[i - 1] | seg_sets[j - 1])
        jaccard, dice, simpson = pair[3], pair[4], pair[5]
        bray, morisita, cosine = pair[6], pair[7], pair[8]
        assert 0.0 <= jaccard <= 1.0
        assert 0.0 <= dice <= 1.0
        assert 0.0 <= simpson <= 1.0
        assert 0.0 <= bray <= 1.0
        assert 0.0 <= morisita <= 1.0 + 1e-9
        assert 0.0 <= cosine <= 1.0 + 1e-9
        if union:
            assert abs(jaccard - inter / union) < 1e-9
        assert simpson >= jaccard - 1e-9


def test_analyze_results_identifier_turnover_presence_exact():
    _, _, presence = turnover_profile(identifier_stream())
    assert presence == EXPECTED_PRESENCE


def test_analyze_results_identifier_turnover_presence_identities():
    (all_four, all_count, exactly_one, one_count,
     exact_counts, mean_jaccard, mean_bray,
     half_jaccard, half_bray) = EXPECTED_PRESENCE
    assert all_count == len(all_four)
    assert one_count == len(exactly_one)
    assert all_four == sorted(all_four)
    assert exactly_one == sorted(exactly_one)
    assert exact_counts[0] == one_count
    assert exact_counts[3] == all_count
    assert sum(exact_counts) == EXPECTED_DISTINCT
    seg_sets = [set(s[3]) for s in EXPECTED_SEGMENTS]
    assert set(all_four) == set.intersection(*seg_sets)
    counts = Counter()
    for seg_set in seg_sets:
        counts.update(seg_set)
    assert exactly_one == sorted(
        x for x, c in counts.items() if c == 1)
    assert [sum(1 for c in counts.values() if c == k)
            for k in range(1, 5)] == exact_counts
    for value in (mean_jaccard, mean_bray,
                  half_jaccard, half_bray):
        assert 0.0 <= value <= 1.0


def test_analyze_results_identifier_turnover_summary_exact():
    p = rounded_profile(identifier_stream())
    assert p["summary"] == EXPECTED_SUMMARY
    mu, med, std = EXPECTED_SUMMARY
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert EXPECTED_MIN_FREQUENCY <= med \
        <= EXPECTED_MAX_FREQUENCY
    assert std >= 0.0


def test_analyze_results_identifier_turnover_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_analyze_results_identifier_turnover_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_turnover_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_turnover_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_turnover_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_turnover_probes():
    # One identifier per segment: a, b, a, c.
    seg_profiles, pairs, presence = turnover_profile(
        ["a", "b", "a", "c"])
    assert seg_profiles == [
        (1, 1, 1.0, ["a"], [("a", 1)]),
        (1, 1, 1.0, ["b"], [("b", 1)]),
        (1, 1, 1.0, ["a"], [("a", 1)]),
        (1, 1, 1.0, ["c"], [("c", 1)])]
    zero = (0, 2, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    assert pairs == [
        ((1, 2),) + zero,
        ((1, 3), 1, 1, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0),
        ((1, 4),) + zero,
        ((2, 3),) + zero,
        ((2, 4),) + zero,
        ((3, 4),) + zero]
    assert presence == (
        [], 0, ["b", "c"], 2, [2, 1, 0, 0],
        0.166666666667, 0.833333333333,
        0.333333333333, 0.5)
    # Identical segments: every similarity is 1.0.
    seg_profiles, pairs, presence = turnover_profile(
        ["a", "b"] * 4)
    assert all(s == (2, 2, 1.0, ["a", "b"],
                     [("a", 1), ("b", 1)])
               for s in seg_profiles)
    assert all(p[1:] == (2, 2, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0)
               for p in pairs)
    assert presence == (
        ["a", "b"], 2, [], 0, [0, 0, 0, 2],
        1.0, 0.0, 1.0, 0.0)
    # Remainder goes to earlier segments.
    assert [len(s) for s in segments_of(list(range(10)))] \
        == [3, 3, 2, 2]
    assert [len(s) for s in segments_of(list(range(6)))] \
        == [2, 2, 1, 1]
    # Empty edge: every pinned float is 0.0.
    seg_profiles, pairs, presence = turnover_profile([])
    assert seg_profiles == [(0, 0, 0.0, [], [])] * 4
    assert all(p[1:] == (0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
               for p in pairs)
    assert presence == ([], 0, [], 0, [0, 0, 0, 0],
                        0.0, 0.0, 0.0, 0.0)
    p = rounded_profile([])
    assert p["summary"] == [0.0, 0.0, 0.0]
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["summary"] == [1.75, 1.5, 0.829156197589]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}


def test_analyze_results_identifier_turnover_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
