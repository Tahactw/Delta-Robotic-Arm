"""Static parity contract (#5325): scripts/config_check.py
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
EXPECTED_CHECKPOINTS = [(1, 1, 1.0, 0.007575757576),
 (2, 2, 1.0, 0.015151515152),
 (3, 3, 1.0, 0.022727272727),
 (5, 5, 1.0, 0.037878787879),
 (10, 9, 0.9, 0.068181818182),
 (25, 15, 0.6, 0.113636363636),
 (50, 26, 0.52, 0.19696969697),
 (68, 36, 0.529411764706, 0.272727272727),
 (100, 45, 0.45, 0.340909090909),
 (136, 52, 0.382352941176, 0.393939393939),
 (204, 67, 0.328431372549, 0.507575757576),
 (271, 86, 0.317343173432, 0.651515151515),
 (339, 95, 0.280235988201, 0.719696969697),
 (407, 102, 0.250614250614, 0.772727272727),
 (475, 119, 0.250526315789, 0.901515151515),
 (542, 132, 0.243542435424, 1.0)]
EXPECTED_INCREMENTS = [(1, 2, 1, 1.0),
 (2, 3, 1, 1.0),
 (3, 5, 2, 1.0),
 (5, 10, 4, 0.8),
 (10, 25, 6, 0.4),
 (25, 50, 11, 0.44),
 (50, 68, 10, 0.555555555556),
 (68, 100, 9, 0.28125),
 (100, 136, 7, 0.194444444444),
 (136, 204, 15, 0.220588235294),
 (204, 271, 19, 0.283582089552),
 (271, 339, 9, 0.132352941176),
 (339, 407, 7, 0.102941176471),
 (407, 475, 17, 0.25),
 (475, 542, 13, 0.194029850746)]
EXPECTED_HEAPS = (0.674216187184,
 0.636739207537,
 1.890306920217,
 0.99609838014,
 131.776782347324,
 1.001693907293,
 [10, 25, 50, 68, 100, 136, 204, 271, 339, 407, 475, 542])
EXPECTED_FIRST_DETAIL = {'ArgumentParser': (431, 0.796672828096),
 'ET': (164, 0.30314232902),
 'Exception': (44, 0.081330868762),
 'I': (108, 0.199630314233),
 'Match': (66, 0.121996303142),
 'OSError': (52, 0.096118299445),
 'ParseError': (43, 0.079482439926),
 'Path': (47, 0.086876155268),
 'Report': (2, 0.003696857671),
 'TOL': (0, 0.0),
 'ValueError': (192, 0.354898336414),
 '__doc__': (435, 0.804066543438),
 '__file__': (445, 0.822550831793),
 '__name__': (538, 0.994454713494),
 'a': (238, 0.439926062847),
 'abs': (243, 0.449168207024),
 'action': (469, 0.866913123845),
 'add': (11, 0.02033271719),
 'add_argument': (436, 0.805914972274),
 'all': (336, 0.621072088725),
 'append': (19, 0.035120147874),
 'argparse': (432, 0.798521256932),
 'args': (475, 0.878003696858),
 'argv': (426, 0.787430683919),
 'b': (240, 0.443622920518),
 'belt': (90, 0.166358595194),
 'belt_default': (274, 0.506469500924),
 'belt_mm': (103, 0.190388170055),
 'book': (282, 0.521256931608),
 'book_seeds': (380, 0.702402957486),
 'bool': (242, 0.447319778189),
 'bounds': (308, 0.569316081331),
 'c': (30, 0.055452865065),
 'caps': (351, 0.648798521257),
 'check': (524, 0.968576709797),
 'checks': (3, 0.005545286506),
 'close': (237, 0.438077634011),
 'dataclass': (1, 0.001848428835),
 'default': (440, 0.813308687616),
 'default_factory': (9, 0.016635859519),
 'defaults': (138, 0.255083179298),
 'description': (433, 0.800369685767),
 'detail': (17, 0.031423290203),
 'dict': (5, 0.009242144177),
 'doc': (278, 0.513863216266),
 'doc_seeds': (376, 0.695009242144),
 'dumps': (497, 0.918669131238),
 'e': (338, 0.624768946396),
 'efforts': (326, 0.60258780037),
 'elem': (179, 0.330868761553),
 'encoding': (51, 0.09426987061),
 'ensure_ascii': (522, 0.964879852126),
 'exc': (55, 0.101663585952),
 'exit': (539, 0.996303142329),
 'failed': (503, 0.929759704251),
 'failures': (26, 0.048059149723),
 'field': (8, 0.014787430684),
 'findtext': (219, 0.404805914972),
 'flags': (64, 0.118299445471),
 'float': (84, 0.155268022181),
 'floats': (171, 0.316081330869),
 'fromstring': (163, 0.301293900185),
 'get': (216, 0.399260628466),
 'group': (87, 0.160813308688),
 'help': (446, 0.824399260628),
 'high': (221, 0.408502772643),
 'indent': (523, 0.966728280961),
 'int': (28, 0.051756007394),
 'isfinite': (198, 0.365988909427),
 'iter': (180, 0.332717190388),
 'json': (494, 0.913123844732),
 'len': (345, 0.637707948244),
 'list': (4, 0.007393715342),
 'low': (218, 0.402957486137),
 'main': (425, 0.785582255083),
 'match': (69, 0.127541589649),
 'math': (199, 0.367837338262),
 'name': (15, 0.027726432532),
 'object': (102, 0.18853974122),
 'overrides': (250, 0.462107208872),
 'parent': (441, 0.815157116451),
 'parse_args': (476, 0.879852125693),
 'parse_readme': (97, 0.179297597043),
 'parse_run_sh': (79, 0.146025878004),
 'parse_runbook': (132, 0.243992606285),
 'parse_world': (156, 0.288354898336),
 'parser': (430, 0.794824399261),
 'path': (46, 0.085027726433),
 'pattern': (58, 0.107208872458),
 'plugin': (213, 0.393715341959),
 'print': (496, 0.916820702403),
 'property': (25, 0.046210720887),
 're': (67, 0.123844731978),
 'read_text': (45, 0.083179297597),
 'readme': (261, 0.482439926063),
 'report': (255, 0.47134935305),
 'resolve': (443, 0.818853974122),
 'root': (162, 0.299445471349),
 'run_checks': (247, 0.456561922366),
 'run_sh': (257, 0.475046210721),
 'runbook': (265, 0.489833641405),
 's': (412, 0.761552680222),
 'sdf': (286, 0.52865064695),
 'sdf_seeds': (403, 0.744916820702),
 'search': (70, 0.129390018484),
 'search_one': (57, 0.105360443623),
 'seed': (85, 0.157116451017),
 'seed_default': (273, 0.504621072089),
 'seed_values': (231, 0.426987060998),
 'seeds_match': (110, 0.203327171904),
 'self': (12, 0.022181146026),
 'set': (377, 0.69685767098),
 'sorted': (393, 0.726432532348),
 'splitlines': (434, 0.802218114603),
 'status': (13, 0.024029574861),
 'str': (6, 0.011090573013),
 'strict': (506, 0.935304990758),
 'strip': (189, 0.349353049908),
 'suction': (118, 0.218114602588),
 'sum': (29, 0.053604436229),
 'sys': (540, 0.998151571165),
 'tag': (172, 0.317929759704),
 'text': (60, 0.110905730129),
 'torque': (113, 0.20887245841),
 'track_bounds': (209, 0.386321626617),
 'tuple': (82, 0.15157116451),
 'type': (438, 0.809611829945),
 'value': (187, 0.345656192237),
 'values': (176, 0.325323475046),
 'warnings': (35, 0.064695009242),
 'what': (62, 0.1146025878),
 'world': (269, 0.497227356747)}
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
EXPECTED_GAPS = (131, 4.12213740458, 2.0, 1.0, 25.0)
EXPECTED_HALF = (271,
 86,
 30,
 23,
 46,
 ['ArgumentParser',
  '__doc__',
  '__file__',
  '__name__',
  'action',
  'add_argument',
  'all',
  'argparse',
  'args',
  'argv',
  'belt_default',
  'book',
  'book_seeds',
  'bounds',
  'caps',
  'check',
  'default',
  'description',
  'doc',
  'doc_seeds',
  'dumps',
  'e',
  'efforts',
  'ensure_ascii',
  'exit',
  'failed',
  'help',
  'indent',
  'json',
  'len',
  'main',
  'parent',
  'parse_args',
  'parser',
  'print',
  'resolve',
  's',
  'sdf',
  'sdf_seeds',
  'seed_default',
  'set',
  'sorted',
  'splitlines',
  'strict',
  'sys',
  'type'])
EXPECTED_AGGREGATE = (69,
 (0.382249725415, 0.386321626617, 0.0, 0.968576709797),
 [(27,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
    'add',
    'c',
    'checks',
    'dict',
    'exc',
    'failures',
    'float',
    'group',
    'int',
    'list',
    'match',
    'object',
    'path',
    're',
    'read_text',
    'search_one',
    'seeds_match',
    'self',
    'str',
    'suction',
    'text',
    'torque',
    'warnings']),
  (19,
   ['close',
    'defaults',
    'elem',
    'floats',
    'get',
    'high',
    'low',
    'overrides',
    'plugin',
    'readme',
    'report',
    'root',
    'run_sh',
    'runbook',
    'tag',
    'track_bounds',
    'value',
    'values',
    'world']),
  (13,
   ['all',
    'belt_default',
    'book',
    'book_seeds',
    'bounds',
    'caps',
    'doc',
    'doc_seeds',
    'efforts',
    'sdf',
    'sdf_seeds',
    'seed_default',
    'sorted']),
  (10,
   ['add_argument',
    'args',
    'check',
    'default',
    'failed',
    'help',
    'json',
    'parser',
    'print',
    'type'])],
 [('check', 4, 0.968576709797),
  ('failed', 4, 0.929759704251),
  ('print', 5, 0.916820702403),
  ('json', 4, 0.913123844732),
  ('args', 9, 0.878003696858),
  ('help', 3, 0.824399260628),
  ('default', 5, 0.813308687616),
  ('type', 5, 0.809611829945),
  ('add_argument', 7, 0.805914972274),
  ('parser', 9, 0.794824399261)],
 [('TOL', 4, 0.0),
  ('Report', 3, 0.003696857671),
  ('checks', 6, 0.005545286506),
  ('list', 8, 0.007393715342),
  ('dict', 5, 0.009242144177),
  ('str', 21, 0.011090573013),
  ('add', 17, 0.02033271719),
  ('self', 6, 0.022181146026),
  ('failures', 4, 0.048059149723),
  ('int', 14, 0.051756007394)])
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
            r"config_check identifier-heaps",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-heaps", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_heaps_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_heaps_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_heaps_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_heaps_checkpoints_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["checkpoints"] == EXPECTED_CHECKPOINTS
    assert EXPECTED_CHECKPOINTS[-1][0] == EXPECTED_TOTAL
    assert EXPECTED_CHECKPOINTS[-1][1] == EXPECTED_DISTINCT
    vocabs = [c[1] for c in EXPECTED_CHECKPOINTS]
    assert vocabs == sorted(vocabs)


def test_config_check_identifier_heaps_increments_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["increments"] == EXPECTED_INCREMENTS
    assert sum(i[2] for i in EXPECTED_INCREMENTS) == (
        EXPECTED_CHECKPOINTS[-1][1]
        - EXPECTED_CHECKPOINTS[0][1])


def test_config_check_identifier_heaps_fit_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["heaps"] == EXPECTED_HEAPS
    assert EXPECTED_HEAPS[2] > 0
    assert EXPECTED_HEAPS[4] > 0
    assert len(EXPECTED_HEAPS[6]) >= 2


def test_config_check_identifier_heaps_first_detail_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["first_detail"] == EXPECTED_FIRST_DETAIL
    assert len(EXPECTED_FIRST_DETAIL) == EXPECTED_DISTINCT
    firsts = [v[0] for v in EXPECTED_FIRST_DETAIL.values()]
    assert min(firsts) == 0
    assert len(set(firsts)) == EXPECTED_DISTINCT


def test_config_check_identifier_heaps_classes_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["singletons"] == EXPECTED_SINGLETONS
    assert profile["exactly_two"] == EXPECTED_EXACTLY_TWO
    assert profile["eligible"] == EXPECTED_ELIGIBLE
    assert len(EXPECTED_SINGLETONS) + len(
        EXPECTED_EXACTLY_TWO) + len(EXPECTED_ELIGIBLE) == (
            EXPECTED_DISTINCT)


def test_config_check_identifier_heaps_gaps_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["gaps"] == EXPECTED_GAPS
    assert EXPECTED_GAPS[0] == EXPECTED_DISTINCT - 1


def test_config_check_identifier_heaps_half_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["half"] == EXPECTED_HALF
    assert EXPECTED_HALF[0] == EXPECTED_TOTAL // 2
    assert EXPECTED_HALF[4] == len(EXPECTED_HALF[5])
    assert EXPECTED_HALF[1] + EXPECTED_HALF[4] == (
        EXPECTED_DISTINCT)


def test_config_check_identifier_heaps_aggregate_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["aggregate"] == EXPECTED_AGGREGATE
    assert EXPECTED_AGGREGATE[0] == len(EXPECTED_ELIGIBLE)


def test_config_check_identifier_heaps_aggregate_ids():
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


def test_config_check_identifier_heaps_summary_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["summary"] == EXPECTED_SUMMARY


def test_config_check_identifier_heaps_bands_exact():
    ids = identifier_stream()
    profile = heaps_profile(ids)
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_heaps_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_heaps_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_heaps_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_heaps_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_heaps_probes():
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


def test_config_check_identifier_heaps_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
