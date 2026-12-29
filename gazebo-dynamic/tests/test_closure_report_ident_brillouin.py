"""Static parity contract (#5504): scripts/closure_report.py
identifier-brillouin diversity profile vs documented
identifier-brillouin anchors.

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

Brillouin diversity (12dp, 0.0 on zero/non-positive
denominator): H_B = (ln(N!) - sum_i ln(f_i!))/N computed
exactly via math.lgamma as
(lgamma(N+1) - sum_i lgamma(f_i+1))/N; log-base variants
H_B_bits = H_B/ln(2) and H_B_log10 = H_B/ln(10);
gamma-uniform reference
H_B_uniform = (lgamma(N+1) - V*lgamma(mu+1))/N;
Brillouin evenness E_B = H_B/H_B_uniform; Shannon
H = -sum_i (f_i/N)*ln(f_i/N) in nats and bits H/ln(2);
differences and ratios H-H_B, H/H_B, H_B_uniform-H_B;
Miller-Madow correction (V-1)/(2N), H_MM = H+(V-1)/(2N),
difference H_MM-H_B and ratio H_MM/H_B; effective numbers
exp(H_B), exp(H), 2**H_B_bits and their pairwise ratios
in order exp(H_B)/exp(H), exp(H_B)/(2**H_B_bits),
exp(H)/(2**H_B_bits); hapax share V1/V, dis share V2/V,
repeat share (V-V1)/V, token shares V1/N and 2*V2/N.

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
Brillouin H_occ = (lgamma(N) - [sum_j lgamma(f_j+1)
- lgamma(f_i+1) + lgamma(f_i)])/(N-1) with delta
H_occ-H_B and ratio H_occ/H_B, and leave-one-type
Brillouin H_type = (lgamma(N-f_i+1)
- [sum_j lgamma(f_j+1) - lgamma(f_i+1)])/(N-f_i) with
delta H_type-H_B and ratio H_type/H_B (12dp, 0.0 on
zero/non-positive denominator). Aggregate over eligible:
count, mean/median/minimum/maximum of H_type delta and
of H_type ratio (12dp, from raw values); counts and
sorted identifier lists by raw H_type delta in bands
(-inf, -0.01), [-0.01, -0.001), [-0.001, 0), [0, inf);
top-10 eligible ranked by raw H_type delta descending,
identifier ascending tie-break, including f_i, H_type
delta, H_type ratio; bottom-10 eligible ranked by raw
H_type delta ascending, identifier ascending tie-break,
including f_i, H_type delta, H_type ratio.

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
stream, and documented ``identifier-brillouin`` anchors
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
EXPECTED_DIVERSITY = (3.824204499097,
 5.517160866193,
 1.660830911628,
 4.177019702245,
 0.915534225764,
 4.224324630117,
 6.094412194975,
 0.400120131019,
 1.104628330183,
 0.352815203148,
 0.146376811594,
 4.370701441711,
 0.546496942614,
 1.14290473816,
 45.796354830424,
 68.328341058215,
 45.796354830424,
 0.670239524642,
 1.0,
 1.492003922828,
 0.343137254902,
 0.225490196078,
 0.656862745098,
 0.101449275362,
 0.133333333333)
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
 (-0.012685469582, -0.014316291589, -0.016417049131, 0.030485892414),
 (0.996682847482, 0.996256400098, 0.995707068193, 1.007971825885),
 [(41,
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
    'paths',
    'print',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'str',
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm',
    'worst']),
  (1, ['stats']),
  (0, []),
  (2, ['path', 'values'])],
 [('path', 26, 0.030485892414, 1.007971825885),
  ('values', 18, 0.001524462913, 1.000398635301),
  ('stats', 15, -0.006309466471, 0.99835012315),
  ('str', 12, -0.012166361822, 0.99681859016),
  ('abs', 3, -0.012448957763, 0.9967446935),
  ('count', 3, -0.012448957763, 0.9967446935),
  ('dict', 3, -0.012448957763, 0.9967446935),
  ('digests', 3, -0.012448957763, 0.9967446935),
  ('fieldnames', 3, -0.012448957763, 0.9967446935),
  ('header', 3, -0.012448957763, 0.9967446935)],
 [('digest', 7, -0.016417049131, 0.995707068193),
  ('fail_mm', 7, -0.016417049131, 0.995707068193),
  ('list', 7, -0.016417049131, 0.995707068193),
  ('t', 7, -0.016417049131, 0.995707068193),
  ('thresholds', 7, -0.016417049131, 0.995707068193),
  ('ordered', 8, -0.016226594839, 0.995756870522),
  ('os', 8, -0.016226594839, 0.995756870522),
  ('COLUMN', 6, -0.016203767395, 0.995762839723),
  ('parser', 6, -0.016203767395, 0.995762839723),
  ('worst', 6, -0.016203767395, 0.995762839723)],
 [('COLUMN',
   6,
   0.017391304348,
   3.823542928026,
   -0.000661571072,
   0.999827004264,
   3.808000731702,
   -0.016203767395,
   0.995762839723),
  ('ValueError',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('abs',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('add_argument',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('args',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('basename',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('count',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('dict',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('digest',
   7,
   0.020289855072,
   3.823991040467,
   -0.00021345863,
   0.999944182213,
   3.807787449967,
   -0.016417049131,
   0.995707068193),
  ('digests',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('fail_mm',
   7,
   0.020289855072,
   3.823991040467,
   -0.00021345863,
   0.999944182213,
   3.807787449967,
   -0.016417049131,
   0.995707068193),
  ('fieldnames',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('float',
   11,
   0.031884057971,
   3.82530495071,
   0.001100451613,
   1.000287759615,
   3.810583634898,
   -0.013620864199,
   0.996438249),
  ('handle',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('header',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('high',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('int',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('len',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('line',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('list',
   7,
   0.020289855072,
   3.823991040467,
   -0.00021345863,
   0.999944182213,
   3.807787449967,
   -0.016417049131,
   0.995707068193),
  ('low',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('match',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('ordered',
   8,
   0.023188405797,
   3.82437921312,
   0.000174714023,
   1.00004568637,
   3.807977904258,
   -0.016226594839,
   0.995756870522),
  ('os',
   8,
   0.023188405797,
   3.82437921312,
   0.000174714023,
   1.00004568637,
   3.807977904258,
   -0.016226594839,
   0.995756870522),
  ('parser',
   6,
   0.017391304348,
   3.823542928026,
   -0.000661571072,
   0.999827004264,
   3.808000731702,
   -0.016203767395,
   0.995762839723),
  ('path',
   26,
   0.075362318841,
   3.827805535784,
   0.003601036686,
   1.000941643337,
   3.854690391511,
   0.030485892414,
   1.007971825885),
  ('paths',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('print',
   10,
   0.028985507246,
   3.825027886234,
   0.000823387137,
   1.00021530939,
   3.809406475567,
   -0.01479802353,
   0.996130430908),
  ('rank',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('raw',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('reader',
   5,
   0.014492753623,
   3.8230129235,
   -0.001191575597,
   0.999688412166,
   3.808674806457,
   -0.01552969264,
   0.995939105076),
  ('seed_label',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('seen',
   4,
   0.011594202899,
   3.822364250386,
   -0.001840248712,
   0.999518789146,
   3.809888207508,
   -0.014316291589,
   0.996256400098),
  ('self_test',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('sorted',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('stats',
   15,
   0.04347826087,
   3.826206563874,
   0.002002064777,
   1.000523524507,
   3.817895032626,
   -0.006309466471,
   0.99835012315),
  ('str',
   12,
   0.034782608696,
   3.82555789076,
   0.001353391662,
   1.000353901488,
   3.812038137276,
   -0.012166361822,
   0.99681859016),
  ('summarize',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('sys',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('t',
   7,
   0.020289855072,
   3.823991040467,
   -0.00021345863,
   0.999944182213,
   3.807787449967,
   -0.016417049131,
   0.995707068193),
  ('thresholds',
   7,
   0.020289855072,
   3.823991040467,
   -0.00021345863,
   0.999944182213,
   3.807787449967,
   -0.016417049131,
   0.995707068193),
  ('values',
   18,
   0.052173913043,
   3.8267365684,
   0.002532069302,
   1.000662116606,
   3.82572896201,
   0.001524462913,
   1.000398635301),
  ('warn_mm',
   3,
   0.008695652174,
   3.821527965291,
   -0.002676533806,
   0.99930010704,
   3.811755541334,
   -0.012448957763,
   0.9967446935),
  ('worst',
   6,
   0.017391304348,
   3.823542928026,
   -0.000661571072,
   0.999827004264,
   3.808000731702,
   -0.016203767395,
   0.995762839723)])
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


def brillouin_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    mu = total / distinct if distinct else 0.0
    lg_sum = sum(math.lgamma(f + 1)
                 for f in freq.values())
    lg_total = math.lgamma(total + 1) if total else 0.0
    h_b = safe_div(lg_total - lg_sum, total)
    h_b_bits = h_b / math.log(2)
    h_b_log10 = h_b / math.log(10)
    h_uniform = safe_div(
        lg_total - distinct * math.lgamma(mu + 1),
        total) if distinct else 0.0
    evenness = safe_div(h_b, h_uniform)
    shannon = -sum((f / total) * math.log(f / total)
                   for f in freq.values()) if total \
        else 0.0
    shannon_bits = shannon / math.log(2)
    mm_corr = safe_div(distinct - 1, 2 * total)
    h_mm = shannon + mm_corr
    eff_b = math.exp(h_b)
    eff_h = math.exp(shannon)
    eff_bits = 2 ** h_b_bits
    diversity = tuple(rounded(float(x)) for x in (
        h_b, h_b_bits, h_b_log10, h_uniform, evenness,
        shannon, shannon_bits,
        shannon - h_b, safe_div(shannon, h_b),
        h_uniform - h_b,
        mm_corr, h_mm, h_mm - h_b,
        safe_div(h_mm, h_b),
        eff_b, eff_h, eff_bits,
        safe_div(eff_b, eff_h),
        safe_div(eff_b, eff_bits),
        safe_div(eff_h, eff_bits),
        safe_div(v1, distinct),
        safe_div(v2, distinct),
        safe_div(distinct - v1, distinct),
        safe_div(v1, total),
        safe_div(2 * v2, total)))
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
    for ident in eligible_ids:
        f = freq[ident]
        h_occ = safe_div(
            math.lgamma(total)
            - (lg_sum - math.lgamma(f + 1)
               + math.lgamma(f)),
            total - 1) if total > 1 else 0.0
        rest = total - f
        h_type = safe_div(
            math.lgamma(rest + 1)
            - (lg_sum - math.lgamma(f + 1)),
            rest) if rest > 0 else 0.0
        delta_type = h_type - h_b
        ratio_type = safe_div(h_type, h_b)
        raw_delta[ident] = delta_type
        raw_ratio[ident] = ratio_type
        per_id.append((
            ident, f,
            rounded(safe_div(f, total)),
            rounded(float(h_occ)),
            rounded(h_occ - h_b),
            rounded(safe_div(h_occ, h_b)),
            rounded(float(h_type)),
            rounded(float(delta_type)),
            rounded(float(ratio_type))))
    if eligible_ids:
        deltas = [raw_delta[x] for x in eligible_ids]
        ratios = [raw_ratio[x] for x in eligible_ids]
        bands_e = [
            sorted(x for x in eligible_ids
                   if raw_delta[x] < -0.01),
            sorted(x for x in eligible_ids
                   if -0.01 <= raw_delta[x] < -0.001),
            sorted(x for x in eligible_ids
                   if -0.001 <= raw_delta[x] < 0),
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
        "diversity": diversity,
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
            r"closure_report identifier-brillouin",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brillouin", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_brillouin_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_brillouin_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_brillouin_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_brillouin_diversity_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["diversity"] == EXPECTED_DIVERSITY
    assert len(EXPECTED_DIVERSITY) == 25


def test_closure_report_identifier_brillouin_diversity_rel():
    d = EXPECTED_DIVERSITY
    assert abs(d[1] - d[0] / math.log(2)) < 1e-9
    assert abs(d[2] - d[0] / math.log(10)) < 1e-9
    assert abs(d[4] - d[0] / d[3]) < 1e-9
    assert abs(d[6] - d[5] / math.log(2)) < 1e-9
    assert abs(d[7] - (d[5] - d[0])) < 1e-9
    assert abs(d[8] - d[5] / d[0]) < 1e-9
    assert abs(d[9] - (d[3] - d[0])) < 1e-9
    assert abs(d[10] - (EXPECTED_DISTINCT - 1)
               / (2 * EXPECTED_TOTAL)) < 1e-9
    assert abs(d[11] - (d[5] + d[10])) < 1e-9
    assert abs(d[12] - (d[11] - d[0])) < 1e-9
    assert abs(d[13] - d[11] / d[0]) < 1e-9
    assert abs(d[14] - math.exp(d[0])) < 1e-6
    assert abs(d[15] - math.exp(d[5])) < 1e-6
    assert abs(d[16] - 2 ** d[1]) < 1e-6
    assert abs(d[17] - d[14] / d[15]) < 1e-9
    assert abs(d[18] - d[14] / d[16]) < 1e-9
    assert abs(d[19] - d[15] / d[16]) < 1e-9
    assert d[5] >= d[0]
    assert 0.0 < d[4] <= 1.0


def test_closure_report_identifier_brillouin_share_relations():
    d = EXPECTED_DIVERSITY
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert abs(d[20] - v1 / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[21] - v2 / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[22] - (EXPECTED_DISTINCT - v1)
               / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[20] + d[22] - 1.0) < 1e-9
    assert abs(d[23] - v1 / EXPECTED_TOTAL) < 1e-9
    assert abs(d[24] - 2 * v2 / EXPECTED_TOTAL) < 1e-9


def test_closure_report_identifier_brillouin_spectrum_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_closure_report_identifier_brillouin_spectrum_rel():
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


def test_closure_report_identifier_brillouin_eligible_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_brillouin_eligible_ids():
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


def test_closure_report_identifier_brillouin_eligible_order():
    top_delta = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_delta = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_delta == sorted(top_delta, reverse=True)
    assert bottom_delta == sorted(bottom_delta)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    h_b = EXPECTED_DIVERSITY[0]
    for entry in EXPECTED_ELIGIBLE[6]:
        assert abs(entry[2]
                   - entry[1] / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[4] - (entry[3] - h_b)) < 1e-9
        assert abs(entry[5] - entry[3] / h_b) < 1e-9
        assert abs(entry[7] - (entry[6] - h_b)) < 1e-9
        assert abs(entry[8] - entry[6] / h_b) < 1e-9


def test_closure_report_identifier_brillouin_summary_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_brillouin_bands_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_brillouin_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_brillouin_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_brillouin_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_brillouin_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_brillouin_probes():
    empty = brillouin_profile([])
    assert empty["diversity"][:14] == (0.0,) * 14
    assert empty["diversity"][14:17] == (1.0, 1.0, 1.0)
    assert empty["diversity"][17:20] == (1.0, 1.0, 1.0)
    assert empty["diversity"][20:] == (0.0,) * 5
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = brillouin_profile(["a"])
    assert single["diversity"][0] == 0.0
    assert single["diversity"][5] == 0.0
    assert single["diversity"][14] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = brillouin_profile(["a", "b", "a"])
    assert trio["diversity"][0] == 0.366204096223
    assert trio["diversity"][1] == 0.528320833574
    assert trio["diversity"][3] == 0.407464576094
    assert trio["diversity"][4] == 0.898738486013
    assert trio["diversity"][5] == 0.636514168295
    assert trio["diversity"][10] == 0.166666666667
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["eligible"][0] == 0
    repeated = brillouin_profile(["a"] * 10)
    assert repeated["diversity"][0] == 0.0
    assert repeated["diversity"][5] == 0.0
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = brillouin_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["diversity"][0] == 0.68239076037
    assert mixed["diversity"][5] == 1.011404264707
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    uniform = brillouin_profile(["a", "b", "c", "d"])
    assert uniform["diversity"][0] == 0.794513457587
    assert uniform["diversity"][4] == 1.0
    assert uniform["diversity"][6] == 2.0


def test_closure_report_identifier_brillouin_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
