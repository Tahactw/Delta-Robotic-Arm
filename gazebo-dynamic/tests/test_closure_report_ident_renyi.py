"""Static parity contract (#5564): scripts/closure_report.py
identifier-renyi diversity profile vs documented
identifier-renyi anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; N = total
occurrences, V = distinct identifiers, f_i = frequency of
distinct identifier i, p_i = f_i/N, V1 = number with
f_i == 1, V2 = number with f_i == 2, mu = N/V (0.0 if
V == 0), median is type-7 Q(0.5), population std).

Renyi profile: H_alpha = ln(sum p_i**alpha)/(1-alpha)
for alpha 0, 0.5, 2; H_0 = ln V, H_1 = Shannon limit
-sum p_i ln p_i, H_inf = -ln(max p_i); effective
numbers D_alpha = exp(H_alpha) for alpha
0, 0.5, 1, 2, inf; then ln V, evenness H_1/ln V
(0.0 if V<=1), D_1/V, D_2/V, spread H_0-H_inf
(each 0.0 on zero denominator / empty), floats
rounded to 12dp from raw values. Note H_2 = -ln
lambda with lambda = sum p_i**2, D_2 = 1/lambda.

Spectrum: k=1..10 plus gt10 aggregate: observed V_k,
type share V_k/V, token share, lambda contribution
V_k*k**2/N**2 (gt10: sum f_i**2/N**2 over f_i>10),
contribution share of lambda, cumulative contribution
share in row order, and uniform-expected contribution
(V_k/V)*(1/V) for k rows ((gt count/V)*(1/V) for gt10)
(12dp, 0.0 on zero denominator). Total lambda summed
over spectrum contributions (12dp).

Coverage: Good-Turing C=1-V1/N, unseen mass V1/N,
Chao1, bias-corrected Chao1, unseen estimates and
ratios as pinned (12dp, 0.0 on zero denominator).

Eligible f_i>=3: per identifier f_i, p_i, p_i**2,
share of lambda p_i**2/lambda, leave-one-occurrence-out
lambda (one occurrence of that identifier removed),
delta lambda minus leave-one-out, -log10(share of
lambda) (12dp). Aggregate count, mean/median/min/max
of share and of -log10(share); bands by raw share
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 by raw share.

Also TTR, mu, median, pop std, mean bands, top shares,
top/bottom-10, frequency-of-frequencies, first/last,
SHA-256 of ordered stream, documented
``identifier-renyi`` anchors in repo Markdown (exact
set; none invented). Stdlib only; target parsed as
text, never imported/executed.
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
EXPECTED_RENYI = (4.624972813284,
 4.431764416851,
 4.224324630117,
 3.825747038463,
 2.58544787901,
 102.0,
 84.07963763968,
 68.328341058215,
 45.867052023121,
 13.269230769231,
 4.624972813284,
 0.913372856589,
 0.669885696649,
 0.449676980619,
 2.039524934274)
EXPECTED_SPECTRUM = [(1,
  35,
  0.343137254902,
  0.101449275362,
  0.000294055871,
  0.013487475915,
  0.013487475915,
  0.003364090734),
 (2,
  23,
  0.225490196078,
  0.133333333333,
  0.00077294686,
  0.035452793834,
  0.04894026975,
  0.002210688197),
 (3,
  15,
  0.147058823529,
  0.130434782609,
  0.001134215501,
  0.052023121387,
  0.100963391137,
  0.001441753172),
 (4,
  7,
  0.06862745098,
  0.08115942029,
  0.000940978786,
  0.043159922929,
  0.144123314066,
  0.000672818147),
 (5,
  6,
  0.058823529412,
  0.086956521739,
  0.001260239445,
  0.057803468208,
  0.201926782274,
  0.000576701269),
 (6,
  3,
  0.029411764706,
  0.052173913043,
  0.000907372401,
  0.04161849711,
  0.243545279383,
  0.000288350634),
 (7,
  5,
  0.049019607843,
  0.101449275362,
  0.002058391094,
  0.094412331407,
  0.33795761079,
  0.000480584391),
 (8,
  2,
  0.019607843137,
  0.046376811594,
  0.001075404327,
  0.049325626204,
  0.387283236994,
  0.000192233756),
 (9, 0, 0.0, 0.0, 0.0, 0.0, 0.387283236994, 0.0),
 (10,
  1,
  0.009803921569,
  0.028985507246,
  0.00084015963,
  0.038535645472,
  0.425818882466,
  9.6116878e-05),
 ('gt10',
  5,
  0.049019607843,
  0.23768115942,
  0.012518378492,
  0.574181117534,
  1.0,
  0.000480584391)]
EXPECTED_TOTAL_LAMBDA = 0.021802142407
EXPECTED_COVERAGE = (0.898550724638,
 0.101449275362,
 128.630434782609,
 126.791666666667,
 26.630434782609,
 24.791666666667,
 1.261082693947,
 1.243055555556)
EXPECTED_ELIGIBLE = (44,
 (0.021614993869, 0.007899807322, 0.003468208092, 0.260500963391),
 (2.009678555155, 2.11310736652, 0.584190666243, 2.459894852745),
 [(0, []),
  (28,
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
  (4, ['path', 'stats', 'str', 'values'])],
 [('path', 26, 0.260500963391, 0.584190666243),
  ('values', 18, 0.124855491329, 0.903592351978),
  ('stats', 15, 0.086705202312, 1.061954844073),
  ('str', 12, 0.05549132948, 1.255774870089),
  ('float', 11, 0.046628131021, 1.331351991868),
  ('print', 10, 0.038535645472, 1.414137362184),
  ('ordered', 8, 0.024662813102, 1.607957388201),
  ('os', 8, 0.024662813102, 1.607957388201),
  ('digest', 7, 0.018882466281, 1.723941282156),
  ('fail_mm', 7, 0.018882466281, 1.723941282156)],
 [('abs', 3, 0.003468208092, 2.459894852745),
  ('count', 3, 0.003468208092, 2.459894852745),
  ('dict', 3, 0.003468208092, 2.459894852745),
  ('digests', 3, 0.003468208092, 2.459894852745),
  ('fieldnames', 3, 0.003468208092, 2.459894852745),
  ('header', 3, 0.003468208092, 2.459894852745),
  ('high', 3, 0.003468208092, 2.459894852745),
  ('line', 3, 0.003468208092, 2.459894852745),
  ('match', 3, 0.003468208092, 2.459894852745),
  ('raw', 3, 0.003468208092, 2.459894852745)],
 [('COLUMN',
   6,
   0.017391304348,
   0.000302457467,
   0.01387283237,
   0.021836127637,
   -3.398523e-05,
   1.857834861417),
  ('ValueError',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('abs',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('add_argument',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('args',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('basename',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('count',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('dict',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('digest',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   0.021819226609,
   -1.7084202e-05,
   1.723941282156),
  ('digests',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('fail_mm',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   0.021819226609,
   -1.7084202e-05,
   1.723941282156),
  ('fieldnames',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('float',
   11,
   0.031884057971,
   0.001016593153,
   0.046628131021,
   0.021751622499,
   5.0519908e-05,
   1.331351991868),
  ('handle',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('header',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('high',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('int',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('len',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('line',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('list',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   0.021819226609,
   -1.7084202e-05,
   1.723941282156),
  ('low',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('match',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('ordered',
   8,
   0.023188405797,
   0.000537702163,
   0.024662813102,
   0.021802325581,
   -1.83174e-07,
   1.607957388201),
  ('os',
   8,
   0.023188405797,
   0.000537702163,
   0.024662813102,
   0.021802325581,
   -1.83174e-07,
   1.607957388201),
  ('parser',
   6,
   0.017391304348,
   0.000302457467,
   0.01387283237,
   0.021836127637,
   -3.398523e-05,
   1.857834861417),
  ('path',
   26,
   0.075362318841,
   0.005679479101,
   0.260500963391,
   0.021498107085,
   0.000304035322,
   0.584190666243),
  ('paths',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('print',
   10,
   0.028985507246,
   0.00084015963,
   0.038535645472,
   0.021768523526,
   3.3618881e-05,
   1.414137362184),
  ('rank',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('raw',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('reader',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   0.021853028664,
   -5.0886257e-05,
   2.016197353512),
  ('seed_label',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('seen',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   0.021869929692,
   -6.7787285e-05,
   2.210017379529),
  ('self_test',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('sorted',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('stats',
   15,
   0.04347826087,
   0.001890359168,
   0.086705202312,
   0.021684018388,
   0.000118124019,
   1.061954844073),
  ('str',
   12,
   0.034782608696,
   0.001209829868,
   0.05549132948,
   0.021734721471,
   6.7420936e-05,
   1.255774870089),
  ('summarize',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('sys',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('t',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   0.021819226609,
   -1.7084202e-05,
   1.723941282156),
  ('thresholds',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   0.021819226609,
   -1.7084202e-05,
   1.723941282156),
  ('values',
   18,
   0.052173913043,
   0.002722117202,
   0.124855491329,
   0.021633315306,
   0.000168827101,
   0.903592351978),
  ('warn_mm',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   0.021886830719,
   -8.4688312e-05,
   2.459894852745),
  ('worst',
   6,
   0.017391304348,
   0.000302457467,
   0.01387283237,
   0.021836127637,
   -3.398523e-05,
   1.857834861417)])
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


def renyi_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    lam = (sum((f / total) ** 2 for f in freq.values())
           if total and distinct else 0.0)
    if total and distinct:
        probs = [f / total for f in freq.values()]
        h0 = math.log(distinct)
        h05 = 2.0 * math.log(
            sum(math.sqrt(p) for p in probs))
        h1 = -sum(p * math.log(p) for p in probs)
        h2 = -math.log(lam) if lam else 0.0
        hinf = -math.log(max(probs))
        hs = [h0, h05, h1, h2, hinf]
        ds = [math.exp(h) for h in hs]
        renyi = tuple(
            rounded(float(x)) for x in
            hs + ds + [
                math.log(distinct),
                h1 / math.log(distinct)
                if distinct > 1 else 0.0,
                ds[2] / distinct,
                ds[3] / distinct,
                h0 - hinf])
    else:
        renyi = (0.0,) * 15
    spectrum = []
    contrib_sum = 0.0
    cum_share = 0.0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        contrib = vk * k ** 2 / total ** 2 if total else 0.0
        contrib_sum += contrib
        share = contrib / lam if lam else 0.0
        cum_share += share
        spectrum.append((
            k, vk,
            rounded(vk / distinct if distinct else 0.0),
            rounded(k * vk / total if total else 0.0),
            rounded(float(contrib)),
            rounded(float(share)),
            rounded(float(cum_share)),
            rounded((vk / distinct) * (1.0 / distinct)
                    if distinct else 0.0)))
    gt = [f for f in freq.values() if f > 10]
    contrib_gt = (sum(f ** 2 for f in gt) / total ** 2
                  if total else 0.0)
    contrib_sum += contrib_gt
    share_gt = contrib_gt / lam if lam else 0.0
    cum_share += share_gt
    spectrum.append((
        "gt10", len(gt),
        rounded(len(gt) / distinct if distinct else 0.0),
        rounded(sum(gt) / total if total else 0.0),
        rounded(float(contrib_gt)),
        rounded(float(share_gt)),
        rounded(float(cum_share)),
        rounded((len(gt) / distinct) * (1.0 / distinct)
                if distinct else 0.0)))
    total_lambda = rounded(float(contrib_sum))
    chao1 = (distinct + v1 ** 2 / (2 * v2)) if v2 else 0.0
    chao1_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1)) if distinct else 0.0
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
        p_i = f / total if total else 0.0
        p2 = p_i ** 2
        share = p2 / lam if lam else 0.0
        if total > 1:
            loo = ((sum(g ** 2 for g in freq.values())
                    - f ** 2 + (f - 1) ** 2)
                   / (total - 1) ** 2)
        else:
            loo = 0.0
        neglog = (-math.log10(share)
                  if share > 0 else 0.0)
        raw_share[ident] = share
        raw_neglog[ident] = neglog
        per_id.append((
            ident, f, rounded(float(p_i)),
            rounded(float(p2)),
            rounded(float(share)),
            rounded(float(loo)),
            rounded(lam - loo),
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
        "renyi": renyi,
        "spectrum": spectrum,
        "total_lambda": total_lambda,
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
            r"closure_report identifier-renyi",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-renyi", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_renyi_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_renyi_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_renyi_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_renyi_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["renyi"] == EXPECTED_RENYI
    assert len(EXPECTED_RENYI) == 15

def test_closure_report_identifier_renyi_relations():
    hs = EXPECTED_RENYI[:5]
    ds = EXPECTED_RENYI[5:10]
    assert hs == tuple(sorted(hs, reverse=True))
    assert abs(hs[0] - math.log(EXPECTED_DISTINCT)) < 1e-9
    for h, d in zip(hs, ds):
        assert abs(d - math.exp(h)) < 1e-6
    assert abs(ds[0] - EXPECTED_DISTINCT) < 1e-6
    assert abs(hs[3]
               - (-math.log(EXPECTED_TOTAL_LAMBDA))) < 1e-9
    assert abs(ds[3] - 1.0 / EXPECTED_TOTAL_LAMBDA) < 1e-6
    assert abs(hs[4] - (-math.log(
        EXPECTED_MAX_FREQUENCY / EXPECTED_TOTAL))) < 1e-9
    assert abs(EXPECTED_RENYI[10]
               - math.log(EXPECTED_DISTINCT)) < 1e-9
    assert abs(EXPECTED_RENYI[11]
               - hs[2] / EXPECTED_RENYI[10]) < 1e-9
    assert abs(EXPECTED_RENYI[12]
               - ds[2] / EXPECTED_DISTINCT) < 1e-9
    assert abs(EXPECTED_RENYI[13]
               - ds[3] / EXPECTED_DISTINCT) < 1e-9
    assert abs(EXPECTED_RENYI[14] - (hs[0] - hs[4])) < 1e-9
    assert all(d <= EXPECTED_DISTINCT + 1e-6 for d in ds)


def test_closure_report_identifier_renyi_spectrum_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_closure_report_identifier_renyi_spectrum_relations():
    lam = EXPECTED_TOTAL_LAMBDA
    for row in EXPECTED_SPECTRUM[:10]:
        k, vk = row[0], row[1]
        assert abs(row[2] - vk / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[3] - k * vk / EXPECTED_TOTAL) < 1e-9
        assert abs(row[4] - vk * k ** 2
                   / EXPECTED_TOTAL ** 2) < 1e-9
        assert abs(row[5] - row[4] / lam) < 1e-9
        assert abs(row[7] - (vk / EXPECTED_DISTINCT)
                   * (1.0 / EXPECTED_DISTINCT)) < 1e-9
    gt = EXPECTED_SPECTRUM[10]
    assert abs(gt[5] - gt[4] / lam) < 1e-9
    assert abs(EXPECTED_SPECTRUM[-1][6] - 1.0) < 1e-9
    shares = [row[6] for row in EXPECTED_SPECTRUM]
    assert shares == sorted(shares)

def test_closure_report_identifier_renyi_total_lambda():
    profile = renyi_profile(identifier_stream())
    assert profile["total_lambda"] == EXPECTED_TOTAL_LAMBDA
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9
    assert abs(EXPECTED_TOTAL_LAMBDA
               - math.exp(-EXPECTED_RENYI[3])) < 1e-9

def test_closure_report_identifier_renyi_coverage_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_closure_report_identifier_renyi_coverage_relations():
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


def test_closure_report_identifier_renyi_eligible_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_renyi_eligible_ids():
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


def test_closure_report_identifier_renyi_eligible_order():
    top_share = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_share = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_share == sorted(top_share, reverse=True)
    assert bottom_share == sorted(bottom_share)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    for entry in EXPECTED_ELIGIBLE[6]:
        if entry[4] > 0:
            assert abs(entry[7]
                       - (-math.log10(entry[4]))) < 1e-9
            assert abs(entry[4] - entry[3]
                       / EXPECTED_TOTAL_LAMBDA) < 1e-9
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[3] - entry[2] ** 2) < 1e-9
        assert abs(entry[6] - (EXPECTED_TOTAL_LAMBDA
                               - entry[5])) < 1e-9


def test_closure_report_identifier_renyi_summary_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_renyi_bands_exact():
    profile = renyi_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_renyi_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_renyi_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_renyi_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_renyi_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_renyi_probes():
    empty = renyi_profile([])
    assert empty["renyi"] == (0.0,) * 15
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["total_lambda"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = renyi_profile(["a"])
    assert single["renyi"] == (0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0)
    assert single["coverage"][0] == 0.0
    assert single["coverage"][1] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = renyi_profile(["a", "b", "a"])
    assert trio["renyi"] == (0.69314718056, 0.664134885371, 0.636514168295, 0.587786664902, 0.405465108108, 2.0, 1.942809041582, 1.889881574842, 1.8, 1.5, 0.69314718056, 0.918295834054, 0.944940787421, 0.9, 0.287682072452)
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["coverage"][0] == 0.666666666667
    assert trio["eligible"][0] == 0
    repeated = renyi_profile(["a"] * 10)
    assert repeated["renyi"] == (0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0)
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][4] == 1.0
    mixed = renyi_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["renyi"] == (1.098612288668, 1.052656084855, 1.011404264707, 0.944461608841, 0.69314718056, 3.0, 2.865251370908, 2.749459273997, 2.571428571429, 2.0, 1.098612288668, 0.920619835714, 0.916486424666, 0.857142857143, 0.405465108108)
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["coverage"][2] == 3.5
    uniform = renyi_profile(["a", "b", "c", "d"])
    assert uniform["renyi"] == (1.38629436112, 1.38629436112, 1.38629436112, 1.38629436112, 1.38629436112, 4.0, 4.0, 4.0, 4.0, 4.0, 1.38629436112, 1.0, 1.0, 1.0, 0.0)

def test_closure_report_identifier_renyi_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
