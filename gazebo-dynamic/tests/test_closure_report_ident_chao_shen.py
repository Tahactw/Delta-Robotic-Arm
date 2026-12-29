"""Static parity contract (#5864): scripts/closure_report.py
identifier-chao-shen coverage-adjusted entropy
profile vs
documented identifier-chao-shen anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively. N total, V distinct, f_i frequency,
p_i=f_i/N, V_k=#{f_i=k}, mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std.

Chao-Shen coverage-adjusted entropy estimator
(nats): sample coverage C=1-V_1/N, adjusted
probabilities p_hat_i=C*f_i/N (sum p_hat=C),
primary H_cs=-sum_i p_hat_i*ln(p_hat_i)/
(1-(1-p_hat_i)**N), terms with p_hat_i<=0 or
denominator<=0 contribute 0.0 (empty stream
primary 0.0). Variants pinned: plug-in Shannon
H_plug=-sum p_i ln p_i, Miller-Madow
H_mm=H_plug+(V-1)/(2N), and H_cs in bits
H_cs/ln(2). Coverage tuple: V_1..V_10, C, 1-C,
sum p_hat, H_plug, H_cs, exp(H_cs) (12dp).
Chao-Shen tuple: V_1, V_2, C, 1-C, sum p_hat,
H_plug, H_mm, H_cs bits, primary H_cs,
H_cs-H_plug, H_cs/H_plug, exp(H_cs), V_1/V,
V_2/V, H_cs/ln(V), variant rows
(label,value,value-H_plug) for
cs/plugin/mm/bits (12dp). Pairwise rows
(a,b,a-b,a/b) for cs, plugin, mm, bits.

Incidence (comparator design): ordered sequence split
into m=10 contiguous blocks as equal as possible
(first N%10 one extra; N<10: m=N; N=0: m=0).
g_i=#blocks containing i, Q_k=#{g_i=k}. Incidence
tuple: m, block sizes, Q_1..Q_10, type shares,
cumulative type shares, mean/median/pop-std of g_i,
Q_1/V, Q_m/V (12dp, 0.0 zero denominator).

Comparators in order (nats unless noted): plug-in
Shannon, Miller-Madow, leave-one-occurrence jackknife
entropy N*H_plug-(N-1)*mean(H_plug without one
occurrence), Renyi alpha=0.5, Renyi alpha=2,
min-entropy -ln(max p_i), Hartley ln(V), Brillouin
(ln(N!)-sum ln(f_i!))/N via lgamma, Pielou
H_plug/ln(V), effective exp(H_plug), coverage C
(12dp, 0.0 zero/non-positive denominator).
Pairwise H_cs vs each
comparator (label, diff, ratio). Shares tuple: hapax
V_1/V, dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out H_cs (LAST occurrence
removed), its delta (recomputed-primary) and ratio,
leave-one-type-out H_cs (all occurrences excluded),
delta, ratio (12dp). Aggregates: count,
mean/median/min/max of type delta, type ratio,
occurrence delta; bands by type delta (-inf,-0.1),
[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,inf)
counts+sorted
lists; top/bottom-10 eligible by f_i desc/asc, ident
asc tie-break, with f_i,g_i,type delta/ratio,
occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands,
top-1/5/10 shares, top/bottom-10, frequency-of-
frequencies, incidence-of-incidences (g->count),
first/last, SHA-256 of ordered stream, documented
``identifier-chao-shen`` anchors in repo Markdown
(exact; none invented). Stdlib only; target parsed as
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
EXPECTED_INCIDENCE = (10,
 (35, 35, 35, 35, 35, 34, 34, 34, 34, 34),
 (54, 25, 12, 5, 2, 2, 1, 1, 0, 0),
 (0.529411764706,
  0.245098039216,
  0.117647058824,
  0.049019607843,
  0.019607843137,
  0.019607843137,
  0.009803921569,
  0.009803921569,
  0.0,
  0.0),
 (0.529411764706,
  0.774509803922,
  0.892156862745,
  0.941176470588,
  0.960784313725,
  0.980392156863,
  0.990196078431,
  1.0,
  1.0,
  1.0),
 1.93137254902,
 1.0,
 1.388042802651,
 0.529411764706,
 0.0)
EXPECTED_COVERAGE = ((35, 23, 15, 7, 6, 3, 5, 2, 0, 1),
 0.898550724638,
 0.101449275362,
 0.898550724638,
 4.224324630117,
 4.443434099365,
 85.066567696953)
EXPECTED_CHAO_SHEN = (35,
 23,
 0.898550724638,
 0.101449275362,
 0.898550724638,
 4.224324630117,
 4.370701441711,
 6.41052033967,
 4.443434099365,
 0.219109469248,
 1.051868520635,
 85.066567696953,
 0.343137254902,
 0.225490196078,
 0.960748155449,
 (('cs', 4.443434099365, 0.219109469248),
  ('plugin', 4.224324630117, 0.0),
  ('mm', 4.370701441711, 0.146376811594),
  ('bits', 6.41052033967, 2.186195709554)))
EXPECTED_CHAO_SHEN_PAIRWISE = [('cs', 'plugin', 0.219109469248, 1.051868520635),
 ('cs', 'mm', 0.072732657654, 1.016640957664),
 ('cs', 'bits', -1.967086240306, 0.69314718056),
 ('plugin', 'mm', -0.146376811594, 0.96650953776),
 ('plugin', 'bits', -2.186195709554, 0.658967510636),
 ('mm', 'bits', -2.039818897959, 0.681801353108)]
EXPECTED_COMPARATORS = (4.224324630117,
 4.370701441711,
 4.434526827019,
 4.431764416851,
 3.825747038463,
 2.58544787901,
 4.624972813284,
 3.824204499097,
 0.913372856589,
 68.328341058215,
 0.898550724638)
EXPECTED_COMPARATOR_PAIRWISE = [('plugin', 0.219109469248, 1.051868520635),
 ('miller_madow', 0.072732657654, 1.016640957664),
 ('jackknife', 0.008907272346, 1.002008618437),
 ('renyi05', 0.011669682514, 1.002633191076),
 ('renyi2', 0.617687060902, 1.161455280418),
 ('min_entropy', 1.857986220355, 1.718632247604),
 ('hartley', -0.181538713919, 0.960748155449),
 ('brillouin', 0.619229600267, 1.161923767522),
 ('pielou', 3.530061242776, 4.864863311088),
 ('effective', -63.884906958851, 0.065030615855),
 ('coverage', 3.544883374727, 4.945112142841)]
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
 (-0.007686491073, -0.011718117448, -0.013126527134, 0.063586799557),
 (0.998270146265, 0.997362824071, 0.997045859837, 1.014310283023),
 (0.001473946322, 0.001369824461, 0.000910514836, 0.004746062089),
 [(0, []),
  (31,
   ['COLUMN',
    'ValueError',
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
    'warn_mm',
    'worst']),
  (9,
   ['digest',
    'fail_mm',
    'float',
    'list',
    'ordered',
    'os',
    'print',
    't',
    'thresholds']),
  (1, ['str']),
  (3, ['path', 'stats', 'values'])],
 [('path', 26, 7, 0.063586799557, 1.014310283023, 0.004746062089),
  ('values', 18, 5, 0.02436848898, 1.005484156721, 0.003762826066),
  ('stats', 15, 3, 0.012543123229, 1.002822844437, 0.003271800621),
  ('str', 12, 8, 0.002604953611, 1.000586247833, 0.002668629417),
  ('float', 11, 6, -0.000232736083, 0.999947622474, 0.002434405027),
  ('print', 10, 4, -0.002807268723, 0.999368220917, 0.002180825459),
  ('ordered', 8, 2, -0.007096716596, 0.998402875695, 0.001620541354),
  ('os', 8, 5, -0.007096716596, 0.998402875695, 0.001620541354),
  ('digest', 7, 3, -0.008781774683, 0.998023651418, 0.001331965289),
  ('fail_mm', 7, 4, -0.008781774683, 0.998023651418, 0.001331965289)],
 [('abs', 3, 1, -0.013126527134, 0.997045859837, 0.001369824461),
  ('count', 3, 1, -0.013126527134, 0.997045859837, 0.001369824461),
  ('dict', 3, 3, -0.013126527134, 0.997045859837, 0.001369824461),
  ('digests', 3, 2, -0.013126527134, 0.997045859837, 0.001369824461),
  ('fieldnames', 3, 2, -0.013126527134, 0.997045859837, 0.001369824461),
  ('header', 3, 1, -0.013126527134, 0.997045859837, 0.001369824461),
  ('high', 3, 2, -0.013126527134, 0.997045859837, 0.001369824461),
  ('line', 3, 2, -0.013126527134, 0.997045859837, 0.001369824461),
  ('match', 3, 1, -0.013126527134, 0.997045859837, 0.001369824461),
  ('raw', 3, 1, -0.013126527134, 0.997045859837, 0.001369824461)],
 [('COLUMN',
   6,
   0.017391304348,
   4,
   4.444508323106,
   0.001074223742,
   1.0002417553,
   4.43327651974,
   -0.010157579624,
   0.997714024919),
  ('ValueError',
   4,
   0.011594202899,
   4,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('abs',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('add_argument',
   4,
   0.011594202899,
   1,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('args',
   5,
   0.014492753623,
   1,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('basename',
   5,
   0.014492753623,
   3,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('count',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('dict',
   3,
   0.008695652174,
   3,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('digest',
   7,
   0.020289855072,
   3,
   4.444766064654,
   0.001331965289,
   1.000299760334,
   4.434652324682,
   -0.008781774683,
   0.998023651418),
  ('digests',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('fail_mm',
   7,
   0.020289855072,
   4,
   4.444766064654,
   0.001331965289,
   1.000299760334,
   4.434652324682,
   -0.008781774683,
   0.998023651418),
  ('fieldnames',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('float',
   11,
   0.031884057971,
   6,
   4.445868504392,
   0.002434405027,
   1.000547865676,
   4.443201363282,
   -0.000232736083,
   0.999947622474),
  ('handle',
   4,
   0.011594202899,
   3,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('header',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('high',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('int',
   4,
   0.011594202899,
   4,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('len',
   4,
   0.011594202899,
   2,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('line',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('list',
   7,
   0.020289855072,
   6,
   4.444766064654,
   0.001331965289,
   1.000299760334,
   4.434652324682,
   -0.008781774683,
   0.998023651418),
  ('low',
   5,
   0.014492753623,
   2,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('match',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('ordered',
   8,
   0.023188405797,
   2,
   4.445054640719,
   0.001620541354,
   1.000364704712,
   4.436337382769,
   -0.007096716596,
   0.998402875695),
  ('os',
   8,
   0.023188405797,
   5,
   4.445054640719,
   0.001620541354,
   1.000364704712,
   4.436337382769,
   -0.007096716596,
   0.998402875695),
  ('parser',
   6,
   0.017391304348,
   2,
   4.444508323106,
   0.001074223742,
   1.0002417553,
   4.43327651974,
   -0.010157579624,
   0.997714024919),
  ('path',
   26,
   0.075362318841,
   7,
   4.448180161454,
   0.004746062089,
   1.00106810678,
   4.507020898921,
   0.063586799557,
   1.014310283023),
  ('paths',
   5,
   0.014492753623,
   3,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('print',
   10,
   0.028985507246,
   4,
   4.445614924824,
   0.002180825459,
   1.0004907973,
   4.440626830642,
   -0.002807268723,
   0.999368220917),
  ('rank',
   5,
   0.014492753623,
   2,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('raw',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('reader',
   5,
   0.014492753623,
   2,
   4.444344614201,
   0.000910514836,
   1.00020491242,
   4.43217647037,
   -0.011257628995,
   0.997466457532),
  ('seed_label',
   4,
   0.011594202899,
   3,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('seen',
   4,
   0.011594202899,
   1,
   4.444384821245,
   0.00095072188,
   1.000213961062,
   4.431255493463,
   -0.012178605902,
   0.99725919061),
  ('self_test',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('sorted',
   3,
   0.008695652174,
   3,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('stats',
   15,
   0.04347826087,
   3,
   4.446705899986,
   0.003271800621,
   1.000736322526,
   4.455977222594,
   0.012543123229,
   1.002822844437),
  ('str',
   12,
   0.034782608696,
   8,
   4.446102728782,
   0.002668629417,
   1.000600578147,
   4.446039052976,
   0.002604953611,
   1.000586247833),
  ('summarize',
   3,
   0.008695652174,
   3,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('sys',
   3,
   0.008695652174,
   1,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('t',
   7,
   0.020289855072,
   3,
   4.444766064654,
   0.001331965289,
   1.000299760334,
   4.434652324682,
   -0.008781774683,
   0.998023651418),
  ('thresholds',
   7,
   0.020289855072,
   3,
   4.444766064654,
   0.001331965289,
   1.000299760334,
   4.434652324682,
   -0.008781774683,
   0.998023651418),
  ('values',
   18,
   0.052173913043,
   5,
   4.44719692543,
   0.003762826066,
   1.000846828372,
   4.467802588344,
   0.02436848898,
   1.005484156721),
  ('warn_mm',
   3,
   0.008695652174,
   2,
   4.444803923826,
   0.001369824461,
   1.000308280585,
   4.43030757223,
   -0.013126527134,
   0.997045859837),
  ('worst',
   6,
   0.017391304348,
   3,
   4.444508323106,
   0.001074223742,
   1.0002417553,
   4.43327651974,
   -0.010157579624,
   0.997714024919)])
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
EXPECTED_INCIDENCE_OF_INCIDENCES = {1: 54, 2: 25, 3: 12, 4: 5, 5: 2, 6: 2, 7: 1, 8: 1}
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
    h = (len(vals) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def rounded(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def r12(value):
    return rounded(float(value))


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
    return (r12(mean_of(vals)),
            r12(median_of(vals)),
            r12(min(vals)), r12(max(vals)))


def ratio(a, b):
    return a / b if b > 0 else 0.0


def blocks_of(ids, target=10):
    n = len(ids)
    if n == 0:
        return []
    m = target if n >= target else n
    base, extra = divmod(n, m)
    sizes = [base + 1 if i < extra else base
             for i in range(m)]
    blocks, pos = [], 0
    for size in sizes:
        blocks.append(ids[pos:pos + size])
        pos += size
    return blocks


def incidence_g(ids, target=10):
    g = {}
    for block in blocks_of(ids, target):
        for ident in set(block):
            g[ident] = g.get(ident, 0) + 1
    return g


def ice_raw(ids, t):
    """Raw (unrounded) ICE values dict for threshold t."""
    g = incidence_g(ids)
    distinct = len(set(ids))
    q = Counter(g.values())
    q1 = q.get(1, 0)
    s_infreq = sum(1 for v in g.values() if v <= t)
    s_freq = distinct - s_infreq
    n_infreq = sum(v for v in g.values() if v <= t)
    total_g = sum(g.values())
    c_ice = 1.0 - q1 / n_infreq if n_infreq else 0.0
    if c_ice > 0 and n_infreq >= 2:
        kk = sum(k * (k - 1) * q.get(k, 0)
                 for k in range(1, t + 1))
        gamma2 = max(s_infreq / c_ice * kk
                     / (n_infreq * (n_infreq - 1)) - 1.0,
                     0.0)
    else:
        gamma2 = 0.0
    if c_ice > 0:
        s_ice = (s_freq + s_infreq / c_ice
                 + q1 / c_ice * gamma2)
    else:
        s_ice = float(distinct)
    return {
        "t": t, "s_infreq": s_infreq, "s_freq": s_freq,
        "n_infreq": n_infreq, "c_ice": c_ice,
        "gamma2": gamma2, "s_ice": s_ice,
        "unseen": s_ice - distinct,
        "completeness": ratio(distinct, s_ice),
        "unseen_share": ratio(s_ice - distinct, s_ice),
        "infreq_type": ratio(s_infreq, distinct),
        "infreq_inc": ratio(n_infreq, total_g),
        "freq_type": ratio(s_freq, distinct),
        "freq_inc": ratio(total_g - n_infreq, total_g),
        "distinct": distinct, "q": q, "g": g,
    }


def ice_row(ids, t):
    d = ice_raw(ids, t)
    return (t, d["s_infreq"], d["s_freq"], d["n_infreq"],
            r12(d["c_ice"]), r12(d["gamma2"]),
            r12(d["s_ice"]), r12(d["unseen"]),
            r12(d["completeness"]),
            r12(d["unseen_share"]),
            r12(d["infreq_type"]), r12(d["infreq_inc"]),
            r12(d["freq_type"]), r12(d["freq_inc"]))


def chao2_raw(ids, target=10):
    """Raw Chao2 classic/bc for target block count."""
    distinct = len(set(ids))
    blocks = blocks_of(ids, target)
    m = len(blocks)
    g = incidence_g(ids, target)
    q = Counter(g.values())
    q1, q2 = q.get(1, 0), q.get(2, 0)
    factor = (m - 1) / m if m else 0.0
    if m:
        classic = (distinct + factor * q1 ** 2 / (2 * q2)
                   if q2 > 0 else
                   distinct + factor * q1 * (q1 - 1) / 2)
        bc = (distinct + factor * q1 * (q1 - 1)
              / (2 * (q2 + 1)))
    else:
        classic = bc = 0.0
    return {"m": m, "q1": q1, "q2": q2,
            "factor": factor, "classic": classic,
            "bc": bc, "distinct": distinct}


def comparators_raw(ids):
    freq = frequencies(ids)
    total, distinct = len(ids), len(freq)
    if not total or not distinct:
        return [(label, 0.0) for label in (
            "plugin", "miller_madow", "jackknife",
            "renyi05", "renyi2", "min_entropy",
            "hartley", "brillouin", "pielou",
            "effective", "coverage")]
    ps = [f / total for f in freq.values()]
    h_plug = -sum(p * math.log(p) for p in ps)
    h_mm = h_plug + (distinct - 1) / (2 * total)
    if total > 1:
        loo = []
        for f in freq.values():
            rest = [x for x in freq.values()]
            # entropy without one occurrence of a type
            # with frequency f, weighted by f below
            vals = []
            used = False
            for x in rest:
                if x == f and not used:
                    used = True
                    if x - 1 > 0:
                        vals.append(x - 1)
                else:
                    vals.append(x)
            n1 = total - 1
            h1 = -sum((x / n1) * math.log(x / n1)
                      for x in vals)
            loo.append(f * h1)
        jack = total * h_plug - (total - 1) * (
            sum(loo) / total)
    else:
        jack = 0.0
    renyi05 = 2.0 * math.log(
        sum(math.sqrt(p) for p in ps))
    renyi2 = -math.log(sum(p * p for p in ps))
    min_ent = -math.log(max(ps))
    hartley = math.log(distinct) if distinct > 1 else 0.0
    brillouin = (math.lgamma(total + 1)
                 - sum(math.lgamma(f + 1)
                       for f in freq.values())) / total
    pielou = ratio(h_plug, hartley)
    v1 = sum(1 for f in freq.values() if f == 1)
    coverage = 1.0 - v1 / total
    return [
        ("plugin", h_plug), ("miller_madow", h_mm),
        ("jackknife", jack), ("renyi05", renyi05),
        ("renyi2", renyi2), ("min_entropy", min_ent),
        ("hartley", hartley), ("brillouin", brillouin),
        ("pielou", pielou),
        ("effective", math.exp(h_plug)),
        ("coverage", coverage),
    ]


def cs_raw(ids):
    freq = frequencies(ids)
    total, distinct = len(ids), len(freq)
    vk = Counter(freq.values())
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    coverage = 1.0 - v1 / total if total else 0.0
    if total and distinct:
        ps = [f / total for f in freq.values()]
        h_plug = -sum(p * math.log(p) for p in ps)
        h_mm = h_plug + (distinct - 1) / (2 * total)
        phats = [coverage * p for p in ps]
        h_cs = 0.0
        for ph in phats:
            denom = 1.0 - (1.0 - ph) ** total
            if ph > 0 and denom > 0:
                h_cs -= ph * math.log(ph) / denom
        sum_phat = sum(phats)
    else:
        h_plug = h_mm = h_cs = sum_phat = 0.0
    return {"distinct": distinct, "vk": vk, "v1": v1,
            "v2": v2, "coverage": coverage,
            "sum_phat": sum_phat, "h_plug": h_plug,
            "h_mm": h_mm, "h_bits": h_cs / math.log(2),
            "total": h_cs}


def cs_profile(ids):
    freq = frequencies(ids)
    total, distinct = len(ids), len(freq)
    blocks = blocks_of(ids)
    m = len(blocks)
    g = incidence_g(ids)
    q = Counter(g.values())
    q_list = [q.get(k, 0) for k in range(1, 11)]
    shares, cum, running = [], [], 0.0
    for qk in q_list:
        share = ratio(qk, distinct)
        shares.append(r12(share))
        running += share
        cum.append(r12(running))
    g_vals = list(g.values())
    incidence = (
        m, tuple(len(b) for b in blocks), tuple(q_list),
        tuple(shares), tuple(cum),
        r12(mean_of(g_vals)), r12(median_of(g_vals)),
        r12(pop_std(g_vals)),
        r12(ratio(q.get(1, 0), distinct)),
        r12(ratio(q.get(m, 0), distinct)) if m else 0.0)
    cl = cs_raw(ids)
    primary = cl["total"]
    classic = primary
    vk = cl["vk"]
    v1_cl, v2_cl = cl["v1"], cl["v2"]
    variants = tuple(
        (label, r12(val), r12(val - cl["h_plug"]))
        for label, val in (("cs", primary),
                           ("plugin", cl["h_plug"]),
                           ("mm", cl["h_mm"]),
                           ("bits", cl["h_bits"])))
    coverage_tuple = (
        tuple(vk.get(k, 0) for k in range(1, 11)),
        r12(cl["coverage"]), r12(1.0 - cl["coverage"]
                                 if total else 0.0),
        r12(cl["sum_phat"]), r12(cl["h_plug"]),
        r12(primary), r12(math.exp(primary)
                          if primary else 0.0))
    chao_shen = (
        v1_cl, v2_cl, r12(cl["coverage"]),
        r12(1.0 - cl["coverage"] if total else 0.0),
        r12(cl["sum_phat"]), r12(cl["h_plug"]),
        r12(cl["h_mm"]), r12(cl["h_bits"]),
        r12(primary), r12(primary - cl["h_plug"]),
        r12(ratio(primary, cl["h_plug"])),
        r12(math.exp(primary) if primary else 0.0),
        r12(ratio(v1_cl, distinct)),
        r12(ratio(v2_cl, distinct)),
        r12(ratio(primary, math.log(distinct))
            if distinct > 1 else 0.0),
        variants)
    named = [("cs", primary),
             ("plugin", cl["h_plug"]),
             ("mm", cl["h_mm"]),
             ("bits", cl["h_bits"])]
    pairwise = []
    for i in range(len(named)):
        for j in range(i + 1, len(named)):
            a, b = named[i], named[j]
            pairwise.append((a[0], b[0], r12(a[1] - b[1]),
                             r12(ratio(a[1], b[1]))))
    comp_raw = comparators_raw(ids)
    comparators = tuple(r12(v) for _, v in comp_raw)
    comp_pairwise = [
        (label, r12(classic - v), r12(ratio(classic, v)))
        for label, v in comp_raw]
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    shares_tuple = (
        r12(ratio(v1, distinct)),
        r12(ratio(v2, distinct)),
        r12(ratio(distinct - v1, distinct)),
        r12(ratio(v1, total)),
        r12(ratio(2 * v2, total)))
    spectrum, cum_type, cum_token = [], 0.0, 0.0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        cum_type += ratio(vk, distinct)
        cum_token += ratio(k * vk, total)
        spectrum.append((
            k, vk, r12(ratio(vk, distinct)),
            r12(ratio(k * vk, total)),
            r12(cum_type), r12(cum_token)))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append((
        "gt10", len(gt), r12(ratio(len(gt), distinct)),
        r12(ratio(sum(gt), total)),
        r12(ratio(distinct, distinct)),
        r12(ratio(total, total))))
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id, raw_td, raw_tr, raw_od = [], {}, {}, {}
    for ident in eligible_ids:
        last = max(i for i, x in enumerate(ids)
                   if x == ident)
        occ_seq = ids[:last] + ids[last + 1:]
        type_seq = [x for x in ids if x != ident]
        occ_est = cs_raw(occ_seq)["total"]
        type_est = cs_raw(type_seq)["total"]
        raw_td[ident] = type_est - primary
        raw_tr[ident] = ratio(type_est, primary)
        raw_od[ident] = occ_est - primary
        per_id.append((
            ident, freq[ident],
            r12(ratio(freq[ident], total)),
            g.get(ident, 0), r12(occ_est),
            r12(raw_od[ident]),
            r12(ratio(occ_est, primary)),
            r12(type_est), r12(raw_td[ident]),
            r12(raw_tr[ident])))
    if eligible_ids:
        band_defs = [
            lambda d: d < -0.1,
            lambda d: -0.1 <= d < -0.01,
            lambda d: -0.01 <= d < 0,
            lambda d: 0 <= d < 0.01,
            lambda d: d >= 0.01]
        bands_e = [sorted(x for x in eligible_ids
                          if test(raw_td[x]))
                   for test in band_defs]
        by_f_desc = sorted(eligible_ids,
                           key=lambda x: (-freq[x], x))
        by_f_asc = sorted(eligible_ids,
                          key=lambda x: (freq[x], x))

        def entry(x):
            return (x, freq[x], g.get(x, 0),
                    r12(raw_td[x]), r12(raw_tr[x]),
                    r12(raw_od[x]))

        eligible = (
            len(eligible_ids),
            stats4([raw_td[x] for x in eligible_ids]),
            stats4([raw_tr[x] for x in eligible_ids]),
            stats4([raw_od[x] for x in eligible_ids]),
            [(len(b), b) for b in bands_e],
            [entry(x) for x in by_f_desc[:10]],
            [entry(x) for x in by_f_asc[:10]],
            per_id)
    else:
        eligible = (
            0, (0.0,) * 4, (0.0,) * 4, (0.0,) * 4,
            [(0, [])] * 5, [], [], [])
    if total and distinct:
        vals = list(freq.values())
        summary = [r12(distinct / total),
                   r12(total / distinct),
                   r12(median_of(vals)),
                   r12(pop_std(vals))]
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
        "incidence": incidence, "coverage": coverage_tuple,
        "chao_shen": chao_shen,
        "chao_shen_pairwise": pairwise,
        "comparators": comparators,
        "comparator_pairwise": comp_pairwise,
        "shares": shares_tuple, "spectrum": spectrum,
        "eligible": eligible, "summary": summary,
        "bands": bands,
    }


def top_shares(ids):
    freq = frequencies(ids)
    total = len(ids)
    if not total:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [r12(sum(desc[:min(k, len(desc))]) / total)
            for k in (1, 5, 10)]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(
            r"closure_report identifier-chao-shen",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-shen", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_chao_shen_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_shen_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_chao_shen_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_chao_shen_incidence_exact():
    profile = cs_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_closure_report_identifier_chao_shen_exact():
    profile = cs_profile(identifier_stream())
    assert profile["chao_shen"] == (
        EXPECTED_CHAO_SHEN)
    et = EXPECTED_CHAO_SHEN
    assert et[8] > 0.0
    assert abs(et[9] - (et[8] - et[5])) < 1e-9
    assert abs(et[10] - et[8] / et[5]) < 1e-9
    assert [row[0] for row in et[15]] == [
        "cs", "plugin", "mm", "bits"]
    assert et[15][0][1] == et[8]
    assert abs(et[15][0][2] - et[9]) < 1e-9
    assert abs(et[2] - (1.0 - et[0]
                         / EXPECTED_TOTAL)) < 1e-9
    assert abs(et[4] - et[2]) < 1e-9
    assert abs(et[7] * 0.6931471805599453
               - et[8]) < 1e-9


def test_closure_report_identifier_chao_shen_coverage_exact():
    profile = cs_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    vk = EXPECTED_COVERAGE[0]
    assert len(vk) == 10
    assert vk[0] == EXPECTED_CHAO_SHEN[0]
    assert vk[1] == EXPECTED_CHAO_SHEN[1]
    assert EXPECTED_COVERAGE[1] == EXPECTED_CHAO_SHEN[2]
    assert EXPECTED_COVERAGE[3] == EXPECTED_CHAO_SHEN[4]
    assert abs(EXPECTED_COVERAGE[1]
               + EXPECTED_COVERAGE[2] - 1.0) < 1e-9


def test_closure_report_identifier_chao_shen_pairwise_exact():
    profile = cs_profile(identifier_stream())
    assert profile["chao_shen_pairwise"] == (
        EXPECTED_CHAO_SHEN_PAIRWISE)
    assert len(EXPECTED_CHAO_SHEN_PAIRWISE) == 6


def test_closure_report_identifier_chao_shen_comparators_exact():
    profile = cs_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 11
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_CHAO_SHEN[8]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_closure_report_identifier_chao_shen_spectrum_exact():
    profile = cs_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_closure_report_identifier_chao_shen_eligible_exact():
    profile = cs_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_chao_shen_eligible_ids():
    band_ids = []
    for count, band in EXPECTED_ELIGIBLE[4]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(band_ids) == EXPECTED_ELIGIBLE[0]
    assert len(set(band_ids)) == len(band_ids)
    per_id = EXPECTED_ELIGIBLE[7]
    assert [e[0] for e in per_id] == sorted(band_ids)
    assert all(e[1] >= 3 for e in per_id)
    primary = EXPECTED_CHAO_SHEN[8]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_closure_report_identifier_chao_shen_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_chao_shen_summary_exact():
    profile = cs_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_chao_shen_bands_exact():
    profile = cs_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_shen_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_chao_shen_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_chao_shen_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_chao_shen_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)
    g = incidence_g(ids)
    ioi = dict(sorted(Counter(g.values()).items()))
    assert ioi == EXPECTED_INCIDENCE_OF_INCIDENCES
    assert sum(ioi.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_shen_probes():
    empty = cs_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["chao_shen"][8] == 0.0
    assert empty["comparators"] == (0.0,) * 11
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = cs_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["chao_shen"][0] == 1
    repeated = cs_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert abs(repeated["chao_shen"][8]) < 0.01
    assert repeated["eligible"][0] == 1
    mixed = cs_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert 0.0 < mixed["chao_shen"][8] < 2.0


def test_closure_report_identifier_chao_shen_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
