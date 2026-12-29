"""Static parity contract (#5444): scripts/closure_report.py
identifier-fisher log-series diversity profile vs documented
identifier-fisher anchors.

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

Fisher alpha: if 0 < V < N, solve V = alpha*ln(1+N/alpha)
for alpha > 0 by deterministic bisection, exactly 200
iterations on interval [1e-12, 1e12] (move lo up when
alpha*ln(1+N/alpha) < V, else move hi down; alpha is the
final midpoint). If not 0 < V < N, alpha = 0.0. Pinned
alpha, alpha/N, alpha/V, predicted
V_hat = alpha*ln(1+N/alpha), residual V-V_hat, and
x = N/(N+alpha), 1-x, -ln(1-x), V/alpha (each 0.0 on zero
denominator / alpha == 0), floats rounded to 12 decimal
places, from raw values.

Fisher log-series spectrum: for each k in 1..10 pinned
observed V_k = number of distinct identifiers with
f_i == k, type share V_k/V, token share k*V_k/N,
expected E_k = alpha*x**k/k, difference V_k-E_k, ratio
V_k/E_k, and chi contribution (V_k-E_k)**2/E_k (12dp,
0.0 on zero denominator). The same seven values
aggregated for f_i > 10 (token share = sum of those f_i
over N), labelled "gt10", where expected is V_hat minus
sum of E_k for k = 1..10. Also total chi contribution
summed over k = 1..10 plus the >10 cell (12dp).

Coverage and unseen richness: pinned Good-Turing
coverage C = 1-V1/N, unseen mass V1/N,
Chao1 = V + V1**2/(2*V2) (0.0 if V2 == 0),
bias-corrected Chao1_bc = V + V1*(V1-1)/(2*(V2+1)),
unseen estimates Chao1-V and Chao1_bc-V, and ratios
Chao1/V and Chao1_bc/V (12dp, 0.0 on zero denominator).

Eligible identifiers f_i >= 3 only (all zero/empty if
none): pinned per eligible identifier (sorted by
identifier) f_i, its spectrum-cell expected
E_{f_i} = alpha*x**f_i/f_i, observed cell V_{f_i},
ratio V_{f_i}/E_{f_i}, log-series tail expected
T_i = sum_{k=f_i}^{10000} alpha*x**k/k stopping early
before adding a term < 1e-15, tail share T_i/V, and
-log10(tail share) (12dp, 0.0 on zero denominator /
non-positive tail share). Aggregate over eligible:
count, mean/median/minimum/maximum of tail share and of
-log10(tail share) (12dp, from raw values); counts and
sorted identifier lists by raw tail share in bands
[0, 0.001), [0.001, 0.01), [0.01, 0.05), [0.05, inf);
top-10 eligible ranked by raw tail share descending,
identifier ascending tie-break, including f_i, tail
share, -log10(tail share); bottom-10 eligible ranked
by raw tail share ascending, identifier ascending
tie-break, including f_i, tail share, -log10(tail
share).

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
stream, and documented ``identifier-fisher`` anchors in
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
EXPECTED_FISHER = (48.882626756378,
 0.141688773207,
 0.479241438788,
 102.0,
 0.0,
 0.875895448451,
 0.124104551549,
 2.086630910985,
 2.086630910985)
EXPECTED_SPECTRUM = [(1,
  35,
  0.343137254902,
  0.101449275362,
  42.816070284261,
  -7.816070284261,
  0.817450078151,
  1.426823019556),
 (2,
  23,
  0.225490196078,
  0.133333333333,
  18.75120054128,
  4.24879945872,
  1.226588129617,
  0.962727522469),
 (3,
  15,
  0.147058823529,
  0.130434782609,
  10.949394138071,
  4.050605861929,
  1.369938812217,
  1.498476321319),
 (4,
  7,
  0.06862745098,
  0.08115942029,
  7.192893366628,
  -0.192893366628,
  0.973182785175,
  0.005172862851),
 (5,
  6,
  0.058823529412,
  0.086956521739,
  5.040178048821,
  0.959821951179,
  1.190434135835,
  0.182782863828),
 (6,
  3,
  0.029411764706,
  0.052173913043,
  3.678890843622,
  -0.678890843622,
  0.815463172875,
  0.125280362246),
 (7,
  5,
  0.049019607843,
  0.101449275362,
  2.761991781667,
  2.238008218333,
  1.810287790568,
  1.813430734505),
 (8,
  2,
  0.019607843137,
  0.046376811594,
  2.116814026445,
  -0.116814026445,
  0.944816112807,
  0.006446252058),
 (9, 0, 0.0, 0.0, 1.648095796428, -1.648095796428, 0.0, 1.648095796428),
 (10,
  1,
  0.009803921569,
  0.028985507246,
  1.299203646033,
  -0.299203646033,
  0.76970227343,
  0.068905919463),
 ('gt10',
  5,
  0.049019607843,
  0.23768115942,
  5.745267526744,
  -0.745267526744,
  0.87028149285,
  0.096674990996)]
EXPECTED_TOTAL_CHI = 7.834816645719
EXPECTED_COVERAGE = (0.898550724638,
 0.101449275362,
 128.630434782609,
 126.791666666667,
 26.630434782609,
 24.791666666667,
 1.261082693947,
 1.243055555556)
EXPECTED_ELIGIBLE = (44,
 (0.247314748366, 0.253793023069, 0.003877398758, 0.396399305632),
 (0.726555414823, 0.59975253105, 0.401867114935, 2.411459533094),
 [(0, []),
  (1, ['path']),
  (3, ['stats', 'str', 'values']),
  (40,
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
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm',
    'worst'])],
 [('abs', 3, 0.396399305632, 0.401867114935),
  ('count', 3, 0.396399305632, 0.401867114935),
  ('dict', 3, 0.396399305632, 0.401867114935),
  ('digests', 3, 0.396399305632, 0.401867114935),
  ('fieldnames', 3, 0.396399305632, 0.401867114935),
  ('header', 3, 0.396399305632, 0.401867114935),
  ('high', 3, 0.396399305632, 0.401867114935),
  ('line', 3, 0.396399305632, 0.401867114935),
  ('match', 3, 0.396399305632, 0.401867114935),
  ('raw', 3, 0.396399305632, 0.401867114935)],
 [('path', 26, 0.003877398758, 2.411459533094),
  ('values', 18, 0.015165652001, 1.819138913793),
  ('stats', 15, 0.026101555744, 1.583333606426),
  ('str', 12, 0.046183847765, 1.335509887063),
  ('float', 11, 0.056326152223, 1.249289915468),
  ('print', 10, 0.06906344287, 1.160751775504),
  ('ordered', 8, 0.105974323487, 0.974799347177),
  ('os', 8, 0.105974323487, 0.974799347177),
  ('digest', 7, 0.133052674287, 0.875976391939),
  ('fail_mm', 7, 0.133052674287, 0.875976391939)],
 [('COLUMN',
   6,
   3.678890843622,
   3,
   0.815463172875,
   17.250263620938,
   0.169120231578,
   0.771804435353),
  ('ValueError',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('abs',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('add_argument',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('args',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('basename',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('count',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('dict',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('digest',
   7,
   2.761991781667,
   5,
   1.810287790568,
   13.571372777316,
   0.133052674287,
   0.875976391939),
  ('digests',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('fail_mm',
   7,
   2.761991781667,
   5,
   1.810287790568,
   13.571372777316,
   0.133052674287,
   0.875976391939),
  ('fieldnames',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('float',
   11,
   1.034515054701,
   1,
   0.966636488716,
   5.745267526744,
   0.056326152223,
   1.249289915468),
  ('handle',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('header',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('high',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('int',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('len',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('line',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('list',
   7,
   2.761991781667,
   5,
   1.810287790568,
   13.571372777316,
   0.133052674287,
   0.875976391939),
  ('low',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('match',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('ordered',
   8,
   2.116814026445,
   2,
   0.944816112807,
   10.809380995649,
   0.105974323487,
   0.974799347177),
  ('os',
   8,
   2.116814026445,
   2,
   0.944816112807,
   10.809380995649,
   0.105974323487,
   0.974799347177),
  ('parser',
   6,
   3.678890843622,
   3,
   0.815463172875,
   17.250263620938,
   0.169120231578,
   0.771804435353),
  ('path',
   26,
   0.059970848794,
   1,
   16.674768160102,
   0.395494673362,
   0.003877398758,
   2.411459533094),
  ('paths',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('print',
   10,
   1.299203646033,
   1,
   0.76970227343,
   7.044471172777,
   0.06906344287,
   1.160751775504),
  ('rank',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('raw',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('reader',
   5,
   5.040178048821,
   6,
   1.190434135835,
   22.290441669759,
   0.21853374186,
   0.66048149795),
  ('seed_label',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('seen',
   4,
   7.192893366628,
   7,
   0.973182785175,
   29.483335036387,
   0.289052304278,
   0.53902356415),
  ('self_test',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('sorted',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('stats',
   15,
   0.446526583655,
   1,
   2.2395083218,
   2.662358685855,
   0.026101555744,
   1.583333606426),
  ('str',
   12,
   0.83061644212,
   1,
   1.203925120297,
   4.710752472043,
   0.046183847765,
   1.335509887063),
  ('summarize',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('sys',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('t',
   7,
   2.761991781667,
   5,
   1.810287790568,
   13.571372777316,
   0.133052674287,
   0.875976391939),
  ('thresholds',
   7,
   2.761991781667,
   5,
   1.810287790568,
   13.571372777316,
   0.133052674287,
   0.875976391939),
  ('values',
   18,
   0.250047710301,
   1,
   3.999236780844,
   1.546896504069,
   0.015165652001,
   1.819138913793),
  ('warn_mm',
   3,
   10.949394138071,
   15,
   1.369938812217,
   40.432729174459,
   0.396399305632,
   0.401867114935),
  ('worst',
   6,
   3.678890843622,
   3,
   0.815463172875,
   17.250263620938,
   0.169120231578,
   0.771804435353)])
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


def fisher_alpha(total, distinct):
    if not 0 < distinct < total:
        return 0.0
    lo, hi = 1e-12, 1e12
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if mid * math.log(1.0 + total / mid) < distinct:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def tail_expected(alpha, x, start):
    total = 0.0
    if not alpha:
        return 0.0
    for k in range(start, 10001):
        term = alpha * x ** k / k
        if term < 1e-15:
            break
        total += term
    return total


def fisher_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    alpha = fisher_alpha(total, distinct)
    if alpha:
        v_hat = alpha * math.log(1.0 + total / alpha)
        x = total / (total + alpha)
        fisher = (
            rounded(float(alpha)),
            rounded(alpha / total if total else 0.0),
            rounded(alpha / distinct if distinct else 0.0),
            rounded(float(v_hat)),
            rounded(distinct - v_hat),
            rounded(float(x)),
            rounded(1.0 - x),
            rounded(-math.log(1.0 - x)),
            rounded(distinct / alpha))
    else:
        v_hat = 0.0
        x = 0.0
        fisher = (
            0.0, 0.0, 0.0, 0.0, rounded(float(distinct)),
            0.0, 0.0, 0.0, 0.0)
    spectrum = []
    expected_sum = 0.0
    chi_sum = 0.0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        ek = alpha * x ** k / k if alpha else 0.0
        expected_sum += ek
        chi = (vk - ek) ** 2 / ek if ek else 0.0
        chi_sum += chi
        spectrum.append((
            k, vk,
            rounded(vk / distinct if distinct else 0.0),
            rounded(k * vk / total if total else 0.0),
            rounded(float(ek)),
            rounded(vk - ek),
            rounded(vk / ek if ek else 0.0),
            rounded(float(chi))))
    gt = [f for f in freq.values() if f > 10]
    e_gt = v_hat - expected_sum
    chi_gt = (len(gt) - e_gt) ** 2 / e_gt if e_gt else 0.0
    chi_sum += chi_gt
    spectrum.append((
        "gt10", len(gt),
        rounded(len(gt) / distinct if distinct else 0.0),
        rounded(sum(gt) / total if total else 0.0),
        rounded(float(e_gt)),
        rounded(len(gt) - e_gt),
        rounded(len(gt) / e_gt if e_gt else 0.0),
        rounded(float(chi_gt))))
    total_chi = rounded(float(chi_sum))
    chao1 = (distinct + v1 ** 2 / (2 * v2)) if v2 else 0.0
    chao1_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1))
    coverage = (
        rounded(1.0 - v1 / total if total else 0.0),
        rounded(v1 / total if total else 0.0),
        rounded(float(chao1)),
        rounded(float(chao1_bc)),
        rounded(chao1 - distinct),
        rounded(chao1_bc - distinct),
        rounded(chao1 / distinct if distinct else 0.0),
        rounded(chao1_bc / distinct
                if distinct else 0.0))
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id = []
    raw_share = {}
    raw_neglog = {}
    for ident in eligible_ids:
        f = freq[ident]
        e_f = alpha * x ** f / f if alpha else 0.0
        v_f = sum(1 for g in freq.values() if g == f)
        tail = tail_expected(alpha, x, f)
        share = tail / distinct if distinct else 0.0
        neglog = (-math.log10(share)
                  if share > 0 else 0.0)
        raw_share[ident] = share
        raw_neglog[ident] = neglog
        per_id.append((
            ident, f, rounded(float(e_f)), v_f,
            rounded(v_f / e_f if e_f else 0.0),
            rounded(float(tail)),
            rounded(float(share)),
            rounded(float(neglog))))
    if eligible_ids:
        shares = [raw_share[x] for x in eligible_ids]
        neglogs = [raw_neglog[x] for x in eligible_ids]
        bands_e = [
            sorted(x for x in eligible_ids
                   if 0 <= raw_share[x] < 0.001),
            sorted(x for x in eligible_ids
                   if 0.001 <= raw_share[x] < 0.01),
            sorted(x for x in eligible_ids
                   if 0.01 <= raw_share[x] < 0.05),
            sorted(x for x in eligible_ids
                   if raw_share[x] >= 0.05)]
        top = sorted(eligible_ids,
                     key=lambda x: (-raw_share[x], x))[:10]
        bottom = sorted(
            eligible_ids,
            key=lambda x: (raw_share[x], x))[:10]
        eligible = (
            len(eligible_ids),
            stats4(shares), stats4(neglogs),
            [(len(band), band) for band in bands_e],
            [(x, freq[x], rounded(float(raw_share[x])),
              rounded(float(raw_neglog[x]))) for x in top],
            [(x, freq[x], rounded(float(raw_share[x])),
              rounded(float(raw_neglog[x])))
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
        "fisher": fisher,
        "spectrum": spectrum,
        "total_chi": total_chi,
        "coverage": coverage,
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
            r"closure_report identifier-fisher",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-fisher", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_fisher_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_fisher_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_fisher_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_fisher_alpha_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["fisher"] == EXPECTED_FISHER
    assert len(EXPECTED_FISHER) == 9


def test_closure_report_identifier_fisher_alpha_relations():
    fisher = EXPECTED_FISHER
    alpha = fisher[0]
    assert alpha > 0.0
    assert abs(fisher[1]
               - alpha / EXPECTED_TOTAL) < 1e-9
    assert abs(fisher[2]
               - alpha / EXPECTED_DISTINCT) < 1e-9
    assert abs(fisher[3] - EXPECTED_DISTINCT) < 1e-6
    assert abs(fisher[4]
               - (EXPECTED_DISTINCT - fisher[3])) < 1e-9
    assert abs(fisher[5] - EXPECTED_TOTAL
               / (EXPECTED_TOTAL + alpha)) < 1e-9
    assert abs(fisher[6] - (1.0 - fisher[5])) < 1e-9
    assert abs(fisher[7]
               - (-math.log(1.0 - fisher[5]))) < 1e-9
    assert abs(fisher[8]
               - EXPECTED_DISTINCT / alpha) < 1e-9


def test_closure_report_identifier_fisher_spectrum_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_closure_report_identifier_fisher_spectrum_relations():
    alpha, x = EXPECTED_FISHER[0], EXPECTED_FISHER[5]
    for row in EXPECTED_SPECTRUM[:10]:
        k, vk = row[0], row[1]
        assert abs(row[2]
                   - vk / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[3]
                   - k * vk / EXPECTED_TOTAL) < 1e-9
        assert abs(row[4] - alpha * x ** k / k) < 1e-9
        assert abs(row[5] - (vk - row[4])) < 1e-9
        if row[4]:
            assert abs(row[6] - vk / row[4]) < 1e-9
            assert abs(row[7]
                       - row[5] ** 2 / row[4]) < 1e-6
    gt = EXPECTED_SPECTRUM[10]
    assert abs(gt[4] - (EXPECTED_FISHER[3] - sum(
        row[4] for row in EXPECTED_SPECTRUM[:10]))) < 1e-9


def test_closure_report_identifier_fisher_total_chi():
    profile = fisher_profile(identifier_stream())
    assert profile["total_chi"] == EXPECTED_TOTAL_CHI
    assert abs(EXPECTED_TOTAL_CHI - sum(
        row[7] for row in EXPECTED_SPECTRUM)) < 1e-6


def test_closure_report_identifier_fisher_coverage_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_closure_report_identifier_fisher_coverage_relations():
    cov = EXPECTED_COVERAGE
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert abs(cov[0] - (1.0 - v1 / EXPECTED_TOTAL)) < 1e-9
    assert abs(cov[1] - v1 / EXPECTED_TOTAL) < 1e-9
    assert abs(cov[0] + cov[1] - 1.0) < 1e-9
    if v2:
        assert abs(cov[2] - (EXPECTED_DISTINCT
                             + v1 ** 2 / (2 * v2))) < 1e-9
    assert abs(cov[3] - (EXPECTED_DISTINCT
                         + v1 * (v1 - 1)
                         / (2 * (v2 + 1)))) < 1e-9
    assert abs(cov[4] - (cov[2] - EXPECTED_DISTINCT)) < 1e-9
    assert abs(cov[5] - (cov[3] - EXPECTED_DISTINCT)) < 1e-9
    assert abs(cov[6]
               - cov[2] / EXPECTED_DISTINCT) < 1e-9
    assert abs(cov[7]
               - cov[3] / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_fisher_eligible_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_fisher_eligible_ids():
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


def test_closure_report_identifier_fisher_eligible_order():
    top_share = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_share = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_share == sorted(top_share, reverse=True)
    assert bottom_share == sorted(bottom_share)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    for entry in EXPECTED_ELIGIBLE[6]:
        if entry[6] > 0:
            assert abs(entry[7]
                       - (-math.log10(entry[6]))) < 1e-9
            assert abs(entry[6] - entry[5]
                       / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_fisher_summary_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_fisher_bands_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_fisher_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_fisher_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_fisher_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_fisher_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_fisher_probes():
    empty = fisher_profile([])
    assert empty["fisher"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["total_chi"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = fisher_profile(["a"])
    assert single["fisher"] == (
        0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
    assert single["coverage"][0] == 0.0
    assert single["coverage"][1] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = fisher_profile(["a", "b", "a"])
    assert trio["fisher"][0] == 2.622302342873
    assert trio["fisher"][1] == 0.874100780958
    assert trio["fisher"][2] == 1.311151171436
    assert abs(trio["fisher"][3] - 2.0) < 1e-9
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["coverage"][0] == 0.666666666667
    assert trio["eligible"][0] == 0
    repeated = fisher_profile(["a"] * 10)
    assert repeated["fisher"][0] == 0.276628966336
    assert abs(repeated["fisher"][3] - 1.0) < 1e-9
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = fisher_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["fisher"][0] == 2.387715283895
    assert abs(mixed["fisher"][3] - 3.0) < 1e-9
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["coverage"][2] == 3.5


def test_closure_report_identifier_fisher_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
