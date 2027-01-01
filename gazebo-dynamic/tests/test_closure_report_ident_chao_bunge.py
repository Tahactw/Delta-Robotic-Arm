"""Static parity contract (#5744): scripts/closure_report.py
identifier-chao-bunge gamma-Poisson richness profile
vs documented identifier-chao-bunge anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Chao-Bunge tuple: V_1, V_2, S_rare=#{f_i<=10},
S_abund=#{f_i>10}, D2_rare=#{2<=f_i<=10},
n_rare=sum_{k=1}^{10} k*V_k,
Q_rare=sum_{k=1}^{10} k^2*V_k,
theta_10=1-V_1*Q_rare/n_rare^2 (0.0 if n_rare==0;
duplication fraction P(X>=2) estimator under the
gamma-Poisson model, cutoff delta=10),
S_cb=S_abund+D2_rare/theta_10 (fallback V if
theta_10<=0), unseen S_cb-V, completeness V/S_cb,
unseen share (S_cb-V)/S_cb, unseen/observed
(S_cb-V)/V, log S_cb, log unseen (0.0 if
unseen<=0), full-sample theta_full=
1-V_1*sum_i f_i^2/N^2 (0.0 if N==0),
S_full=(V-V_1)/theta_full (fallback V if
theta_full<=0), unseen_full S_full-V, ratio
S_full/S_cb, cutoff sensitivity for delta in
(3,5,10,20) each (delta, theta_delta, S_delta,
unseen_delta) with the same definitions at that
cutoff (S_abund/D2/n/Q restricted to f_i<=delta,
fallback V if theta_delta<=0). 12dp, 0.0 on
zero/non-positive denominator unless fallback stated.

Comparators in order: Chao1 classic
V+V_1^2/(2*V_2) if V_2>0 else V+V_1*(V_1-1)/2,
Chao1 bias-corrected V+V_1*(V_1-1)/(2*(V_2+1)),
abundance jackknife-1 V+V_1*(N-1)/N, abundance
jackknife-2 V+V_1*(2*N-3)/N-V_2*(N-2)^2/(N*(N-1))
(0.0 if N<2), abundance bootstrap
V+sum_i (1-p_i)^N, Good-Turing coverage 1-V_1/N,
coverage-implied V/(1-V_1/N) (fallback V if
denominator<=0), Margalef (V-1)/ln(N) (0.0 if
N<=1), Menhinick V/sqrt(N), TTR V/N. Pairwise
S_cb vs each comparator (label, diff, ratio).
Shares: hapax V_1/V, dis V_2/V, repeat (V-V_1)/V,
token V_1/N, 2*V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type, cumulative token
(gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i,
leave-one-occurrence-out S_cb (f_i decreased by 1,
N-1, V unchanged), delta, ratio, leave-one-type-out
S_cb (identifier excluded, N-f_i, V-1), delta, ratio.
Aggregates: count, mean/median/min/max of type
delta, type ratio, occurrence delta; bands by type
delta (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf)
counts+sorted lists; top/bottom-10 eligible by f_i
desc/asc, ident asc tie-break, with f_i, type
delta/ratio, occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands
(f_i>mu, f_i==mu, f_i<mu counts+sorted lists),
top-1/5/10 shares, top/bottom-10,
frequency-of-frequencies, first/last, SHA-256 of
ordered stream, documented ``identifier-chao-bunge``
anchors in repo Markdown (exact; none invented).
Stdlib only; target parsed as text, never
imported/executed.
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
EXPECTED_CHAO_BUNGE = (35,
 23,
 97,
 5,
 62,
 263,
 1105,
 0.440862235973,
 145.63350167246,
 43.63350167246,
 0.700388295472,
 0.299611704528,
 0.427779428161,
 4.981093203199,
 3.77582524228,
 0.236925015753,
 282.789893617021,
 180.789893617021,
 1.941791485952,
 ((3, 0.422398589065, 118.9624217119, 16.9624217119),
  (5, 0.458293950851, 127.282289249807, 25.282289249807),
  (10, 0.440862235973, 145.63350167246, 43.63350167246),
  (20, 0.339973074164, 195.133021158515, 93.133021158515)))
EXPECTED_COMPARATORS = (128.630434782609,
 126.791666666667,
 136.898550724638,
 148.895458375463,
 118.865007843543,
 0.898550724638,
 113.516129032258,
 17.284030511624,
 5.491495400993,
 0.295652173913)
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 17.003066889851, 1.132185411008),
 ('chao1_bc', 18.841835005793, 1.148604679638),
 ('jackknife1', 8.734950947822, 1.063806014758),
 ('jackknife2', -3.261956703003, 0.978092302219),
 ('bootstrap', 26.768493828917, 1.225200791339),
 ('good_turing_coverage', 144.734950947822, 162.07599379677),
 ('coverage_implied', 32.117372640202, 1.282932239797),
 ('margalef', 128.349471160836, 8.425899362682),
 ('menhinick', 140.142006271467, 26.51982584673),
 ('ttr', 145.337849498547, 492.583902715674)]
EXPECTED_SHARES = (0.343137254902,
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
 (-0.090358587949, 0.392490119606, -5.218748256354, 0.633535543586),
 (0.999379548065, 1.002695053783, 0.964165194159, 1.004350204701),
 (0.089257974343, 0.225967447815, -1.705252015217, 3.49003792079),
 ((3, ['ordered', 'os', 'print']),
  (10,
   ['digest',
    'fail_mm',
    'float',
    'list',
    'path',
    'stats',
    'str',
    't',
    'thresholds',
    'values']),
  (0, []),
  (3, ['COLUMN', 'parser', 'worst']),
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
    'warn_mm'])),
 [('path', 26, -1.0, 0.993133448084, 0.0),
  ('values', 18, -1.0, 0.993133448084, 0.0),
  ('stats', 15, -1.0, 0.993133448084, 0.0),
  ('str', 12, -1.0, 0.993133448084, 0.0),
  ('float', 11, -1.0, 0.993133448084, 3.49003792079),
  ('print', 10, -5.218748256354, 0.964165194159, -1.705252015217),
  ('ordered', 8, -1.895306499323, 0.986985779525, -1.067423099626),
  ('os', 8, -1.895306499323, 0.986985779525, -1.067423099626),
  ('digest', 7, -0.736525188698, 0.994942611554, -0.746307352187),
  ('fail_mm', 7, -0.736525188698, 0.994942611554, -0.746307352187)],
 [('abs', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('count', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('dict', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('digests', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('fieldnames', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('header', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('high', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('line', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('match', 3, 0.392490119606, 1.002695053783, 0.553069452805),
  ('raw', 3, 0.392490119606, 1.002695053783, 0.553069452805)],
 [('COLUMN',
   6,
   0.017391304348,
   145.209791131317,
   -0.423710541143,
   0.997090569572,
   145.70646783544,
   0.07296616298,
   1.000501025946),
  ('ValueError',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('abs',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('add_argument',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('args',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('basename',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('count',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('dict',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('digest',
   7,
   0.020289855072,
   144.887194320273,
   -0.746307352187,
   0.994875441821,
   144.896976483763,
   -0.736525188698,
   0.994942611554),
  ('digests',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('fail_mm',
   7,
   0.020289855072,
   144.887194320273,
   -0.746307352187,
   0.994875441821,
   144.896976483763,
   -0.736525188698,
   0.994942611554),
  ('fieldnames',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('float',
   11,
   0.031884057971,
   149.12353959325,
   3.49003792079,
   1.023964526573,
   144.63350167246,
   -1.0,
   0.993133448084),
  ('handle',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('header',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('high',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('int',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('len',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('line',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('list',
   7,
   0.020289855072,
   144.887194320273,
   -0.746307352187,
   0.994875441821,
   144.896976483763,
   -0.736525188698,
   0.994942611554),
  ('low',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('match',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('ordered',
   8,
   0.023188405797,
   144.566078572834,
   -1.067423099626,
   0.99267048387,
   143.738195173137,
   -1.895306499323,
   0.986985779525),
  ('os',
   8,
   0.023188405797,
   144.566078572834,
   -1.067423099626,
   0.99267048387,
   143.738195173137,
   -1.895306499323,
   0.986985779525),
  ('parser',
   6,
   0.017391304348,
   145.209791131317,
   -0.423710541143,
   0.997090569572,
   145.70646783544,
   0.07296616298,
   1.000501025946),
  ('path',
   26,
   0.075362318841,
   145.63350167246,
   0.0,
   1.0,
   144.63350167246,
   -1.0,
   0.993133448084),
  ('paths',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('print',
   10,
   0.028985507246,
   143.928249657244,
   -1.705252015217,
   0.988290798507,
   140.414753416106,
   -5.218748256354,
   0.964165194159),
  ('rank',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('raw',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('reader',
   5,
   0.014492753623,
   145.533879276185,
   -0.099622396275,
   0.999315937644,
   146.162703379224,
   0.529201706764,
   1.003633790994),
  ('seed_label',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('seen',
   4,
   0.011594202899,
   145.859469120275,
   0.225967447815,
   1.001551617212,
   146.267037216046,
   0.633535543586,
   1.004350204701),
  ('self_test',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('sorted',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('stats',
   15,
   0.04347826087,
   145.63350167246,
   0.0,
   1.0,
   144.63350167246,
   -1.0,
   0.993133448084),
  ('str',
   12,
   0.034782608696,
   145.63350167246,
   0.0,
   1.0,
   144.63350167246,
   -1.0,
   0.993133448084),
  ('summarize',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('sys',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('t',
   7,
   0.020289855072,
   144.887194320273,
   -0.746307352187,
   0.994875441821,
   144.896976483763,
   -0.736525188698,
   0.994942611554),
  ('thresholds',
   7,
   0.020289855072,
   144.887194320273,
   -0.746307352187,
   0.994875441821,
   144.896976483763,
   -0.736525188698,
   0.994942611554),
  ('values',
   18,
   0.052173913043,
   145.63350167246,
   0.0,
   1.0,
   144.63350167246,
   -1.0,
   0.993133448084),
  ('warn_mm',
   3,
   0.008695652174,
   146.186571125265,
   0.553069452805,
   1.003797680111,
   146.025991792066,
   0.392490119606,
   1.002695053783),
  ('worst',
   6,
   0.017391304348,
   145.209791131317,
   -0.423710541143,
   0.997090569572,
   145.70646783544,
   0.07296616298,
   1.000501025946)])
EXPECTED_SUMMARY = [0.295652173913, 3.382352941176, 2.0, 3.741772982411]
EXPECTED_BANDS = {'above': ['COLUMN',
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
 'equal': [],
 'below': ['ArgumentParser',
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
EXPECTED_BAND_COUNTS = {'above': 29, 'equal': 0, 'below': 73}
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
EXPECTED_FOF = {1: 35,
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
EXPECTED_SHA256 = "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def r12(x):
    return round(float(x), 12)


def ratio(a, b):
    return a / b if b > 0 else 0.0


def median7(values):
    vals = sorted(values)
    if not vals:
        return 0.0
    pos = 0.5 * (len(vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return float(vals[lo])
    return vals[lo] + (vals[hi] - vals[lo]) * (pos - lo)


def stats(values):
    if not values:
        return (0.0, 0.0, 0.0, 0.0)
    return (r12(sum(values) / len(values)),
            r12(median7(values)), r12(min(values)),
            r12(max(values)))


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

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
        elif isinstance(node, ast.keyword):
            if node.arg is not None:
                ident = node.arg
        if ident is not None:
            out.append((node.lineno, node.col_offset,
                        len(out), ident))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    out.sort(key=lambda x: x[:3])
    return [x[3] for x in out]


def frequencies(ids):
    return Counter(ids)


def chao_bunge_at_cutoff(freq, delta):
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    s_abund = sum(1 for f in freq.values() if f > delta)
    d2 = sum(1 for f in freq.values()
             if 2 <= f <= delta)
    n_rare = sum(f for f in freq.values() if f <= delta)
    q_rare = sum(f * f for f in freq.values()
                 if f <= delta)
    theta = (1 - v1 * q_rare / n_rare ** 2
             if n_rare else 0.0)
    s_cb = (s_abund + d2 / theta
            if theta > 0 else float(v))
    return theta, s_cb


def chao_bunge_from_freqs(freq):
    return chao_bunge_at_cutoff(freq, 10)[1]


def chao_bunge_profile(ids):
    freq = frequencies(ids)
    n = len(ids)
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    s_rare = sum(1 for f in freq.values() if f <= 10)
    s_abund = v - s_rare
    d2_rare = sum(1 for f in freq.values()
                  if 2 <= f <= 10)
    n_rare = sum(f for f in freq.values() if f <= 10)
    q_rare = sum(f * f for f in freq.values()
                 if f <= 10)
    theta, s_cb = chao_bunge_at_cutoff(freq, 10)
    unseen = s_cb - v
    theta_full = (1 - v1 * sum(f * f
                               for f in freq.values())
                  / n ** 2 if n else 0.0)
    s_full = ((v - v1) / theta_full
              if theta_full > 0 else float(v))
    sensitivity = []
    for delta in (3, 5, 10, 20):
        th_d, s_d = chao_bunge_at_cutoff(freq, delta)
        sensitivity.append((delta, r12(th_d), r12(s_d),
                            r12(s_d - v)))
    chao_bunge = (
        v1, v2, s_rare, s_abund, d2_rare, n_rare,
        q_rare, r12(theta), r12(s_cb), r12(unseen),
        r12(ratio(v, s_cb)), r12(ratio(unseen, s_cb)),
        r12(ratio(unseen, v)),
        r12(math.log(s_cb) if s_cb > 0 else 0.0),
        r12(math.log(unseen) if unseen > 0 else 0.0),
        r12(theta_full), r12(s_full),
        r12(s_full - v), r12(ratio(s_full, s_cb)),
        tuple(sensitivity))
    chao1 = (v + v1 ** 2 / (2 * v2) if v2 > 0
             else v + v1 * (v1 - 1) / 2)
    chao1_bc = v + v1 * (v1 - 1) / (2 * (v2 + 1))
    jack1 = v + v1 * (n - 1) / n if n else 0.0
    jack2 = (v + v1 * (2 * n - 3) / n
             - v2 * (n - 2) ** 2 / (n * (n - 1))
             if n >= 2 else 0.0)
    bootstrap = v + sum((1 - f / n) ** n
                        for f in freq.values()) if n else 0.0
    gt_cov = 1 - v1 / n if n else 0.0
    gt_impl = v / gt_cov if gt_cov > 0 else float(v)
    margalef = (v - 1) / math.log(n) if n > 1 else 0.0
    menhinick = v / math.sqrt(n) if n else 0.0
    ttr = ratio(v, n)
    comp_raw = [chao1, chao1_bc, jack1, jack2,
                bootstrap, gt_cov, gt_impl, margalef,
                menhinick, ttr]
    labels = ["chao1", "chao1_bc", "jackknife1",
              "jackknife2", "bootstrap",
              "good_turing_coverage",
              "coverage_implied", "margalef",
              "menhinick", "ttr"]
    comparators = tuple(r12(x) for x in comp_raw)
    pairwise = [(label, r12(s_cb - x),
                 r12(ratio(s_cb, x)))
                for label, x in zip(labels, comp_raw)]
    shares = (r12(ratio(v1, v)), r12(ratio(v2, v)),
              r12(ratio(v - v1, v)), r12(ratio(v1, n)),
              r12(ratio(2 * v2, n)))
    spectrum = []
    cum_type = 0
    cum_token = 0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        cum_type += vk
        cum_token += k * vk
        spectrum.append((k, vk, r12(ratio(vk, v)),
                         r12(ratio(k * vk, n)),
                         r12(ratio(cum_type, v)),
                         r12(ratio(cum_token, n))))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append(("gt10", len(gt),
                     r12(ratio(len(gt), v)),
                     r12(ratio(sum(gt), n)),
                     r12(ratio(cum_type + len(gt), v)),
                     r12(ratio(cum_token + sum(gt), n))))
    eligible_ids = sorted(x for x, f in freq.items()
                          if f >= 3)
    per = []
    for ident in eligible_ids:
        f = freq[ident]
        occ_freq = dict(freq)
        occ_freq[ident] = f - 1
        occ_s = chao_bunge_from_freqs(occ_freq)
        type_freq = {x: g for x, g in freq.items()
                     if x != ident}
        type_s = chao_bunge_from_freqs(type_freq)
        per.append((ident, f, r12(ratio(f, n)),
                    r12(occ_s), r12(occ_s - s_cb),
                    r12(ratio(occ_s, s_cb)), r12(type_s),
                    r12(type_s - s_cb),
                    r12(ratio(type_s, s_cb)),
                    occ_s - s_cb, type_s - s_cb,
                    ratio(type_s, s_cb)))
    type_deltas = [p[10] for p in per]
    type_ratios = [p[11] for p in per]
    occ_deltas = [p[9] for p in per]
    band_defs = [lambda d: d < -1,
                 lambda d: -1 <= d < -0.1,
                 lambda d: -0.1 <= d < 0,
                 lambda d: 0 <= d < 0.1,
                 lambda d: d >= 0.1]
    bands = tuple(
        (sum(1 for p in per if pred(p[10])),
         sorted(p[0] for p in per if pred(p[10])))
        for pred in band_defs)
    top = sorted(per, key=lambda p: (-p[1], p[0]))[:10]
    bottom = sorted(per, key=lambda p: (p[1], p[0]))[:10]
    eligible = (
        len(per), stats(type_deltas),
        stats(type_ratios), stats(occ_deltas), bands,
        [(p[0], p[1], p[7], p[8], p[4]) for p in top],
        [(p[0], p[1], p[7], p[8], p[4])
         for p in bottom],
        [p[:9] for p in per])
    mu = ratio(n, v)
    vals = list(freq.values())
    pop_std = (math.sqrt(sum((f - mu) ** 2
                             for f in vals) / v)
               if v else 0.0)
    summary = [r12(ttr), r12(mu),
               r12(median7(vals)), r12(pop_std)]
    mean_bands = {
        "above": sorted(x for x, f in freq.items()
                        if f > mu),
        "equal": sorted(x for x, f in freq.items()
                        if f == mu),
        "below": sorted(x for x, f in freq.items()
                        if f < mu)}
    return {"chao_bunge": chao_bunge,
            "comparators": comparators,
            "comparator_pairwise": pairwise,
            "shares": shares, "spectrum": spectrum,
            "eligible": eligible, "summary": summary,
            "bands": mean_bands}


def top_shares(ids):
    freq = frequencies(ids)
    ranked = sorted(freq.values(), reverse=True)
    n = len(ids)
    return [r12(ratio(sum(ranked[:k]), n))
            for k in (1, 5, 10)]


def at_frequency(ids, target):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == target)


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-chao-bunge",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-bunge", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_chao_bunge_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_bunge_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_closure_report_identifier_chao_bunge_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_closure_report_identifier_chao_bunge_core_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][:15] == (
        EXPECTED_CHAO_BUNGE[:15])


def test_closure_report_identifier_chao_bunge_fit_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][15:19] == (
        EXPECTED_CHAO_BUNGE[15:19])


def test_closure_report_identifier_chao_bunge_sensitivity():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][19:] == (
        EXPECTED_CHAO_BUNGE[19:])


def test_closure_report_identifier_chao_bunge_comparators():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_closure_report_identifier_chao_bunge_pairwise():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_closure_report_identifier_chao_bunge_shares_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_closure_report_identifier_chao_bunge_spectrum_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_closure_report_identifier_chao_bunge_eligible_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_chao_bunge_eligible_ids():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_closure_report_identifier_chao_bunge_eligible_order():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_closure_report_identifier_chao_bunge_summary_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_closure_report_identifier_chao_bunge_bands_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_closure_report_identifier_chao_bunge_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_closure_report_identifier_chao_bunge_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_closure_report_identifier_chao_bunge_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_closure_report_identifier_chao_bunge_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_closure_report_identifier_chao_bunge_probes():
    empty = chao_bunge_profile([])
    assert empty["chao_bunge"][7:9] == (0.0, 0.0)
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    probe = chao_bunge_profile(["a", "a", "b"])
    assert probe["chao_bunge"][:9] == (
        1, 1, 2, 0, 1, 3, 5,
        round(1 - 5 / 9, 12), 2.25)
    singletons = chao_bunge_profile(["a", "b"])
    assert singletons["chao_bunge"][7:9] == (0.0, 2.0)


def test_closure_report_identifier_chao_bunge_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
