"""Static parity contract (#5474): scripts/closure_report.py
identifier-margalef richness profile vs documented
identifier-margalef anchors.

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

Richness indices (12dp, 0.0 on zero/non-positive
denominator): Margalef D_Mg = (V-1)/ln(N), log-base
variants (V-1)/log10(N) and (V-1)/log2(N), Gleason-style
V/ln(N), Menhinick D_Mn = V/sqrt(N), TTR = V/N, ln(N),
log10(N), log2(N), sqrt(N); pairwise differences then
pairwise ratios among D_Mg, D_Mn, V/ln(N) and TTR in pair
order (D_Mg, D_Mn), (D_Mg, V/ln(N)), (D_Mg, TTR),
(D_Mn, V/ln(N)), (D_Mn, TTR), (V/ln(N), TTR), each
difference first-listed minus second-listed and each ratio
first-listed over second-listed; hapax share V1/V, dis
share V2/V, repeat share (V-V1)/V, token shares V1/N and
2*V2/N.

Margalef sensitivity (12dp, 0.0 where undefined):
dD_Mg/dV = 1/ln(N); dD_Mg/dN = -(V-1)/(N*(ln(N))**2);
elasticity wrt V = V/(V-1) (0.0 if V <= 1); elasticity
wrt N = -1/ln(N); one-token finite difference
D_Mg(N+1, V)-D_Mg(N, V); one-type finite difference
D_Mg(N, V+1)-D_Mg(N, V); ratio and difference of those
two finite differences (token over type, token minus
type). D_Mg(n, v) itself is 0.0 when ln(n) is not
positive.

Frequency spectrum: for each k in 1..10 pinned observed
V_k = number of distinct identifiers with f_i == k, type
share V_k/V, token share k*V_k/N, cumulative type share
sum_{j<=k} V_j/V, cumulative token share
sum_{j<=k} j*V_j/N (12dp, 0.0 on zero denominator). The
same five values aggregated for f_i > 10, labelled
"gt10", where cumulative values equal the full totals.

Eligible identifiers f_i >= 3 only (all zero/empty if
none): pinned per eligible identifier (sorted by
identifier) f_i, token share f_i/N, leave-one-occurrence
Margalef D_occ = (V-1)/ln(N-1) with delta D_occ-D_Mg and
ratio D_occ/D_Mg, and leave-one-type Margalef
D_type = (V-2)/ln(N-f_i) with delta D_type-D_Mg and
ratio D_type/D_Mg (12dp, 0.0 on zero/non-positive
denominator). Aggregate over eligible: count,
mean/median/minimum/maximum of D_type delta and of
D_type ratio (12dp, from raw values); counts and sorted
identifier lists by raw D_type delta in bands
(-inf, -0.1), [-0.1, -0.01), [-0.01, 0), [0, inf);
top-10 eligible ranked by raw D_type delta descending,
identifier ascending tie-break, including f_i, D_type
delta, D_type ratio; bottom-10 eligible ranked by raw
D_type delta ascending, identifier ascending tie-break,
including f_i, D_type delta, D_type ratio.

Also overall TTR V/N, mu, median, population std
(12dp); counts and sorted lists with f_i > mu,
f_i == mu, f_i < mu; total and distinct identifiers,
maximum/minimum frequency with sorted lists at each,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at V; 0.0 if N == 0) rounded
to 12dp, top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-margalef`` anchors
in repo Markdown docs (exact set; no anchors invented).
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
EXPECTED_RICHNESS = (17.284030511624,
 39.79795100292,
 11.980377017844,
 17.455159526591,
 5.491495400993,
 0.295652173913,
 5.843544417031,
 2.537819095073,
 8.430452551666,
 18.574175621007,
 11.792535110631,
 -0.171129014967,
 16.988378337711,
 -11.963664125597,
 5.19584322708,
 17.159507352678,
 3.147417825115,
 0.990196078431,
 58.460691436375,
 0.3146058558,
 18.574175621007,
 59.039510163468,
 0.343137254902,
 0.225490196078,
 0.656862745098,
 0.101449275362,
 0.133333333333)
EXPECTED_SENSITIVITY = (0.171129014967,
 -0.008573330771,
 1.009900990099,
 -0.171129014967,
 -0.008556691409,
 0.171129014967,
 -0.050001406311,
 -0.179685706375)
EXPECTED_SPECTRUM = [(1,
  35,
  0.343137254902,
  0.101449275362,
  0.343137254902,
  0.101449275362),
 (2, 23, 0.225490196078, 0.133333333333, 0.56862745098, 0.234782608696),
 (3, 15, 0.147058823529, 0.130434782609, 0.71568627451, 0.365217391304),
 (4, 7, 0.06862745098, 0.08115942029, 0.78431372549, 0.446376811594),
 (5, 6, 0.058823529412, 0.086956521739, 0.843137254902, 0.533333333333),
 (6, 3, 0.029411764706, 0.052173913043, 0.872549019608, 0.585507246377),
 (7, 5, 0.049019607843, 0.101449275362, 0.921568627451, 0.686956521739),
 (8, 2, 0.019607843137, 0.046376811594, 0.941176470588, 0.733333333333),
 (9, 0, 0.0, 0.0, 0.941176470588, 0.733333333333),
 (10, 1, 0.009803921569, 0.028985507246, 0.950980392157, 0.76231884058),
 ('gt10', 5, 0.049019607843, 0.23768115942, 1.0, 1.0)]
EXPECTED_ELIGIBLE = (44,
 (-0.1192395677, -0.132588859383, -0.14551402731, 0.061448279477),
 (0.993101171187, 0.992328822881, 0.991581013051, 1.00355520545),
 [(38,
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
    't',
    'thresholds',
    'warn_mm',
    'worst']),
  (5, ['float', 'print', 'stats', 'str', 'values']),
  (0, []),
  (1, ['path'])],
 [('path', 26, 0.061448279477, 1.00355520545),
  ('values', 18, -0.012754535903, 0.999262062405),
  ('stats', 15, -0.039953557088, 0.997688412025),
  ('str', 12, -0.066822054271, 0.996133884731),
  ('float', 11, -0.07570599827, 0.99561988749),
  ('print', 10, -0.084554261026, 0.995107954654),
  ('ordered', 8, -0.102144755583, 0.994090223602),
  ('os', 8, -0.102144755583, 0.994090223602),
  ('digest', 7, -0.110887487357, 0.993584396459),
  ('fail_mm', 7, -0.110887487357, 0.993584396459)],
 [('abs', 3, -0.14551402731, 0.991581013051),
  ('count', 3, -0.14551402731, 0.991581013051),
  ('dict', 3, -0.14551402731, 0.991581013051),
  ('digests', 3, -0.14551402731, 0.991581013051),
  ('fieldnames', 3, -0.14551402731, 0.991581013051),
  ('header', 3, -0.14551402731, 0.991581013051),
  ('high', 3, -0.14551402731, 0.991581013051),
  ('line', 3, -0.14551402731, 0.991581013051),
  ('match', 3, -0.14551402731, 0.991581013051),
  ('raw', 3, -0.14551402731, 0.991581013051)],
 [('COLUMN',
   6,
   0.017391304348,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.164434973717,
   -0.119595537907,
   0.993080575863),
  ('ValueError',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('abs',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('add_argument',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('args',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('basename',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('count',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('dict',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('digest',
   7,
   0.020289855072,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.173143024267,
   -0.110887487357,
   0.993584396459),
  ('digests',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('fail_mm',
   7,
   0.020289855072,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.173143024267,
   -0.110887487357,
   0.993584396459),
  ('fieldnames',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('float',
   11,
   0.031884057971,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.208324513354,
   -0.07570599827,
   0.99561988749),
  ('handle',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('header',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('high',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('int',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('len',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('line',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('list',
   7,
   0.020289855072,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.173143024267,
   -0.110887487357,
   0.993584396459),
  ('low',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('match',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('ordered',
   8,
   0.023188405797,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.181885756041,
   -0.102144755583,
   0.994090223602),
  ('os',
   8,
   0.023188405797,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.181885756041,
   -0.102144755583,
   0.994090223602),
  ('parser',
   6,
   0.017391304348,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.164434973717,
   -0.119595537907,
   0.993080575863),
  ('path',
   26,
   0.075362318841,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.345478791101,
   0.061448279477,
   1.00355520545),
  ('paths',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('print',
   10,
   0.028985507246,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.199476250598,
   -0.084554261026,
   0.995107954654),
  ('rank',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('raw',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('reader',
   5,
   0.014492753623,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.155761360662,
   -0.128269150962,
   0.992578747713),
  ('seed_label',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('seen',
   4,
   0.011594202899,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.147121943819,
   -0.136908567805,
   0.992078898049),
  ('self_test',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('sorted',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('stats',
   15,
   0.04347826087,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.244076954536,
   -0.039953557088,
   0.997688412025),
  ('str',
   12,
   0.034782608696,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.217208457353,
   -0.066822054271,
   0.996133884731),
  ('summarize',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('sys',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('t',
   7,
   0.020289855072,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.173143024267,
   -0.110887487357,
   0.993584396459),
  ('thresholds',
   7,
   0.020289855072,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.173143024267,
   -0.110887487357,
   0.993584396459),
  ('values',
   18,
   0.052173913043,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.271275975721,
   -0.012754535903,
   0.999262062405),
  ('warn_mm',
   3,
   0.008695652174,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.138516484314,
   -0.14551402731,
   0.991581013051),
  ('worst',
   6,
   0.017391304348,
   17.29262055865,
   0.008590047026,
   1.000496993281,
   17.164434973717,
   -0.119595537907,
   0.993080575863)])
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


def safe_div(num, den):
    return num / den if den > 0 else 0.0


def margalef(total, distinct):
    if total <= 1:
        return 0.0
    return (distinct - 1) / math.log(total)


def margalef_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    ln_n = math.log(total) if total > 0 else 0.0
    log10_n = math.log10(total) if total > 0 else 0.0
    log2_n = math.log2(total) if total > 0 else 0.0
    sqrt_n = math.sqrt(total) if total > 0 else 0.0
    d_mg = safe_div(distinct - 1, ln_n)
    d_mn = safe_div(distinct, sqrt_n)
    gleason = safe_div(distinct, ln_n)
    ttr = safe_div(distinct, total)
    core = [d_mg, d_mn, gleason, ttr]
    pairs = [(0, 1), (0, 2), (0, 3),
             (1, 2), (1, 3), (2, 3)]
    richness = tuple(rounded(float(x)) for x in (
        [d_mg,
         safe_div(distinct - 1, log10_n),
         safe_div(distinct - 1, log2_n),
         gleason, d_mn, ttr,
         ln_n, log10_n, log2_n, sqrt_n]
        + [core[a] - core[b] for a, b in pairs]
        + [safe_div(core[a], core[b]) for a, b in pairs]
        + [safe_div(v1, distinct),
           safe_div(v2, distinct),
           safe_div(distinct - v1, distinct),
           safe_div(v1, total),
           safe_div(2 * v2, total)]))
    fd_token = (margalef(total + 1, distinct)
                - margalef(total, distinct))
    fd_type = (margalef(total, distinct + 1)
               - margalef(total, distinct))
    sensitivity = tuple(rounded(float(x)) for x in (
        safe_div(1.0, ln_n),
        safe_div(-(distinct - 1),
                 total * ln_n ** 2) if total else 0.0,
        distinct / (distinct - 1) if distinct > 1 else 0.0,
        safe_div(-1.0, ln_n) if ln_n > 0 else 0.0,
        fd_token,
        fd_type,
        safe_div(fd_token, fd_type),
        fd_token - fd_type))
    spectrum = []
    cum_types = 0
    cum_tokens = 0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        cum_types += vk
        cum_tokens += k * vk
        spectrum.append((
            k, vk,
            rounded(safe_div(vk, distinct)),
            rounded(safe_div(k * vk, total)),
            rounded(safe_div(cum_types, distinct)),
            rounded(safe_div(cum_tokens, total))))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append((
        "gt10", len(gt),
        rounded(safe_div(len(gt), distinct)),
        rounded(safe_div(sum(gt), total)),
        rounded(safe_div(distinct, distinct)),
        rounded(safe_div(total, total))))
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id = []
    raw_delta = {}
    raw_ratio = {}
    d_occ = safe_div(distinct - 1,
                     math.log(total - 1)
                     if total - 1 > 0 else 0.0)
    for ident in eligible_ids:
        f = freq[ident]
        rest = total - f
        d_type = safe_div(
            distinct - 2,
            math.log(rest) if rest > 0 else 0.0)
        delta_type = d_type - d_mg
        ratio_type = safe_div(d_type, d_mg)
        raw_delta[ident] = delta_type
        raw_ratio[ident] = ratio_type
        per_id.append((
            ident, f,
            rounded(safe_div(f, total)),
            rounded(float(d_occ)),
            rounded(d_occ - d_mg),
            rounded(safe_div(d_occ, d_mg)),
            rounded(float(d_type)),
            rounded(float(delta_type)),
            rounded(float(ratio_type))))
    if eligible_ids:
        deltas = [raw_delta[x] for x in eligible_ids]
        ratios = [raw_ratio[x] for x in eligible_ids]
        bands_e = [
            sorted(x for x in eligible_ids
                   if raw_delta[x] < -0.1),
            sorted(x for x in eligible_ids
                   if -0.1 <= raw_delta[x] < -0.01),
            sorted(x for x in eligible_ids
                   if -0.01 <= raw_delta[x] < 0),
            sorted(x for x in eligible_ids
                   if raw_delta[x] >= 0)]
        top = sorted(eligible_ids,
                     key=lambda x: (-raw_delta[x], x))[:10]
        bottom = sorted(
            eligible_ids,
            key=lambda x: (raw_delta[x], x))[:10]
        eligible = (
            len(eligible_ids),
            stats4(deltas), stats4(ratios),
            [(len(band), band) for band in bands_e],
            [(x, freq[x],
              rounded(float(raw_delta[x])),
              rounded(float(raw_ratio[x]))) for x in top],
            [(x, freq[x],
              rounded(float(raw_delta[x])),
              rounded(float(raw_ratio[x])))
             for x in bottom],
            per_id)
    else:
        eligible = (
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
        "richness": richness,
        "sensitivity": sensitivity,
        "spectrum": spectrum,
        "eligible": eligible,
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
            r"closure_report identifier-margalef",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-margalef", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_margalef_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_margalef_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_margalef_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_margalef_richness_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["richness"] == EXPECTED_RICHNESS
    assert len(EXPECTED_RICHNESS) == 27


def test_closure_report_identifier_margalef_richness_relations():
    r = EXPECTED_RICHNESS
    total, distinct = EXPECTED_TOTAL, EXPECTED_DISTINCT
    assert abs(r[0] - (distinct - 1)
               / math.log(total)) < 1e-9
    assert abs(r[1] - (distinct - 1)
               / math.log10(total)) < 1e-9
    assert abs(r[2] - (distinct - 1)
               / math.log2(total)) < 1e-9
    assert abs(r[3] - distinct / math.log(total)) < 1e-9
    assert abs(r[4] - distinct / math.sqrt(total)) < 1e-9
    assert abs(r[5] - distinct / total) < 1e-9
    assert abs(r[6] - math.log(total)) < 1e-9
    assert abs(r[7] - math.log10(total)) < 1e-9
    assert abs(r[8] - math.log2(total)) < 1e-9
    assert abs(r[9] - math.sqrt(total)) < 1e-9
    core = [r[0], r[4], r[3], r[5]]
    pairs = [(0, 1), (0, 2), (0, 3),
             (1, 2), (1, 3), (2, 3)]
    for i, (a, b) in enumerate(pairs):
        assert abs(r[10 + i] - (core[a] - core[b])) < 1e-9
        assert abs(r[16 + i] - core[a] / core[b]) < 1e-9


def test_closure_report_identifier_margalef_share_relations():
    r = EXPECTED_RICHNESS
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert abs(r[22] - v1 / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[23] - v2 / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[24] - (EXPECTED_DISTINCT - v1)
               / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[22] + r[24] - 1.0) < 1e-9
    assert abs(r[25] - v1 / EXPECTED_TOTAL) < 1e-9
    assert abs(r[26] - 2 * v2 / EXPECTED_TOTAL) < 1e-9


def test_closure_report_identifier_margalef_sensitivity_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["sensitivity"] == EXPECTED_SENSITIVITY
    assert len(EXPECTED_SENSITIVITY) == 8


def test_closure_report_identifier_margalef_sensitivity_rel():
    s = EXPECTED_SENSITIVITY
    total, distinct = EXPECTED_TOTAL, EXPECTED_DISTINCT
    ln_n = math.log(total)
    assert abs(s[0] - 1.0 / ln_n) < 1e-9
    assert abs(s[1] - (-(distinct - 1)
                       / (total * ln_n ** 2))) < 1e-9
    assert abs(s[2] - distinct / (distinct - 1)) < 1e-9
    assert abs(s[3] - (-1.0 / ln_n)) < 1e-9
    d_mg = (distinct - 1) / ln_n
    fd_token = (distinct - 1) / math.log(total + 1) - d_mg
    fd_type = distinct / ln_n - d_mg
    assert abs(s[4] - fd_token) < 1e-9
    assert abs(s[5] - fd_type) < 1e-9
    assert abs(s[5] - s[0]) < 1e-9
    assert abs(s[6] - fd_token / fd_type) < 1e-9
    assert abs(s[7] - (fd_token - fd_type)) < 1e-9


def test_closure_report_identifier_margalef_spectrum_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_closure_report_identifier_margalef_spectrum_relations():
    cum_types = 0
    cum_tokens = 0
    for row in EXPECTED_SPECTRUM[:10]:
        k, vk = row[0], row[1]
        cum_types += vk
        cum_tokens += k * vk
        assert abs(row[2] - vk / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[3] - k * vk / EXPECTED_TOTAL) < 1e-9
        assert abs(row[4]
                   - cum_types / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[5]
                   - cum_tokens / EXPECTED_TOTAL) < 1e-9
    gt = EXPECTED_SPECTRUM[10]
    assert gt[4] == 1.0
    assert gt[5] == 1.0
    assert abs(gt[2] + EXPECTED_SPECTRUM[9][4]
               - 1.0) < 1e-9
    assert abs(gt[3] + EXPECTED_SPECTRUM[9][5]
               - 1.0) < 1e-9


def test_closure_report_identifier_margalef_eligible_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_margalef_eligible_ids():
    band_ids = []
    for count, band in EXPECTED_ELIGIBLE[3]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(band_ids) == EXPECTED_ELIGIBLE[0]
    assert len(set(band_ids)) == len(band_ids)
    per_id = EXPECTED_ELIGIBLE[6]
    assert [e[0] for e in per_id] == sorted(band_ids)
    assert all(e[1] >= 3 for e in per_id)
    top_ids = [e[0] for e in EXPECTED_ELIGIBLE[4]]
    bottom_ids = [e[0] for e in EXPECTED_ELIGIBLE[5]]
    assert set(top_ids) <= set(band_ids)
    assert set(bottom_ids) <= set(band_ids)


def test_closure_report_identifier_margalef_eligible_order():
    top_delta = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_delta = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_delta == sorted(top_delta, reverse=True)
    assert bottom_delta == sorted(bottom_delta)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    d_mg = EXPECTED_RICHNESS[0]
    for entry in EXPECTED_ELIGIBLE[6]:
        assert abs(entry[2]
                   - entry[1] / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[4] - (entry[3] - d_mg)) < 1e-9
        assert abs(entry[5] - entry[3] / d_mg) < 1e-9
        assert abs(entry[7] - (entry[6] - d_mg)) < 1e-9
        assert abs(entry[8] - entry[6] / d_mg) < 1e-9


def test_closure_report_identifier_margalef_summary_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_margalef_bands_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_margalef_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_margalef_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_margalef_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_margalef_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_margalef_probes():
    empty = margalef_profile([])
    assert empty["richness"] == (0.0,) * 27
    assert empty["sensitivity"] == (0.0,) * 8
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = margalef_profile(["a"])
    assert single["richness"][0] == 0.0
    assert single["richness"][4] == 1.0
    assert single["richness"][5] == 1.0
    assert single["sensitivity"][2] == 0.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = margalef_profile(["a", "b", "a"])
    assert trio["richness"][0] == 0.910239226627
    assert trio["richness"][3] == 1.820478453254
    assert trio["richness"][4] == 1.154700538379
    assert trio["sensitivity"][0] == 0.910239226627
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["eligible"][0] == 0
    repeated = margalef_profile(["a"] * 10)
    assert repeated["richness"][0] == 0.0
    assert repeated["richness"][3] == 0.434294481903
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = margalef_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["richness"][0] == 1.116221253102
    assert mixed["sensitivity"][4] == -0.088424568363
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["eligible"][6][0][6] == 0.910239226627


def test_closure_report_identifier_margalef_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
