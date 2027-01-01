"""Static parity contract (#5804): scripts/closure_report.py
identifier-efron-thisted unseen-richness profile vs
documented identifier-efron-thisted anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively. N total, V distinct, f_i frequency,
p_i=f_i/N, V_k=#{f_i=k}, mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std.

Efron-Thisted / Good-Toulmin unseen richness: with
a_j=V_{j+1} (zero beyond max frequency), the raw
alternating unseen estimate is U_alt=sum_k (-1)^(k+1)
V_k over all k>=1. The Euler-smoothed unseen estimate
truncated at order M is U_euler(M)=sum_{n=0}^M
(-1)^n Delta^n a_0 / 2^(n+1), Delta^n a_0 =
sum_{j=0}^n (-1)^(n-j) C(n,j) a_j. Primary estimator
S_et=V+U_euler(10); sensitivity orders 5/10/20 are
pinned (truncation order is part of this contract).
Unseen tuple: V_1..V_10, Good-Toulmin partial unseen
sums for K=1..10, partial totals V+partial, U_alt,
U_euler(5), U_euler(10), U_euler(20) (12dp).
Efron-Thisted tuple: V_1, V_2, U_alt, U_euler(5),
U_euler(10), U_euler(20), S_et, unseen U_euler(10),
completeness V/S_et, unseen share U_euler(10)/S_et,
V_1/V, V_2/V, V_1/V_2, log S_et, log unseen (0.0 if
unseen<=0), sensitivity rows (M,U_euler(M),V+U) for
M=5/10/20 (12dp, 0.0 zero/non-positive denominator).
Pairwise rows (a,b,a-b,a/b) for a,b in et, euler20
total, alt total, V in that pair order.

Incidence (comparator design): ordered sequence split
into m=10 contiguous blocks as equal as possible
(first N%10 one extra; N<10: m=N; N=0: m=0).
g_i=#blocks containing i, Q_k=#{g_i=k}. Incidence
tuple: m, block sizes, Q_1..Q_10, type shares,
cumulative type shares, mean/median/pop-std of g_i,
Q_1/V, Q_m/V (12dp, 0.0 zero denominator).

Comparators in order: ICE(5), incidence jackknife-1/2,
incidence bootstrap, abundance ACE(10), Chao1 classic,
Chao1 bias-corrected, Good-Turing 1-V_1/N, Margalef
(V-1)/ln(N), Menhinick V/sqrt(N), TTR V/N (12dp, 0.0
zero/non-positive denominator). Pairwise S_et vs each
comparator (label, diff, ratio). Shares tuple: hapax
V_1/V, dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out S_et (LAST occurrence
removed), its delta (recomputed-primary) and ratio,
leave-one-type-out S_et (all occurrences excluded),
delta, ratio (12dp). Aggregates: count,
mean/median/min/max of type delta, type ratio,
occurrence delta; bands by type delta (-inf,-1),
[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf) counts+sorted
lists; top/bottom-10 eligible by f_i desc/asc, ident
asc tie-break, with f_i,g_i,type delta/ratio,
occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands,
top-1/5/10 shares, top/bottom-10, frequency-of-
frequencies, incidence-of-incidences (g->count),
first/last, SHA-256 of ordered stream, documented
``identifier-efron-thisted`` anchors in repo Markdown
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
EXPECTED_UNSEEN = ((35, 23, 15, 7, 6, 3, 5, 2, 0, 1),
 (35.0, 12.0, 27.0, 20.0, 26.0, 23.0, 28.0, 26.0, 26.0, 25.0),
 (137.0, 114.0, 129.0, 122.0, 128.0, 125.0, 130.0, 128.0, 128.0, 127.0),
 24.0,
 22.015625,
 24.41357421875,
 25.553886890411)
EXPECTED_EFRON_THISTED = (35,
 23,
 24.0,
 22.015625,
 24.41357421875,
 25.553886890411,
 126.41357421875,
 24.41357421875,
 0.806875374186,
 0.193124625814,
 0.343137254902,
 0.225490196078,
 1.521739130435,
 4.839558866918,
 3.195139298051,
 ((5, 22.015625, 124.015625),
  (10, 24.41357421875, 126.41357421875),
  (20, 25.553886890411, 127.553886890411)))
EXPECTED_EFRON_THISTED_PAIRWISE = [('et', 'euler20', -1.140312671661, 0.991060149561),
 ('et', 'alt', 0.41357421875, 1.003282335069),
 ('et', 'v', 24.41357421875, 1.23934876685),
 ('euler20', 'alt', 1.553886890411, 1.012332435638),
 ('euler20', 'v', 25.553886890411, 1.250528302847),
 ('alt', 'v', 24.0, 1.235294117647)]
EXPECTED_COMPARATORS = (156.307938562855,
 150.6,
 176.022222222222,
 123.8843625597,
 131.717233165108,
 128.630434782609,
 126.791666666667,
 0.898550724638,
 17.284030511624,
 5.491495400993,
 0.295652173913)
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', -29.894364344105, 0.808746986116),
 ('jackknife1', -24.18642578125, 0.839399563206),
 ('jackknife2', -49.608648003472, 0.718168266613),
 ('bootstrap', 2.52921165905, 1.020415907277),
 ('ace10', -5.303658946358, 0.959734509913),
 ('chao1', -2.216860563859, 0.982765660649),
 ('chao1_bc', -0.378092447917, 0.997018002383),
 ('good_turing', 125.515023494112, 140.68607453377),
 ('margalef', 109.129543707126, 7.313894414485),
 ('menhinick', 120.922078817757, 23.019881651159),
 ('ttr', 126.117922044837, 427.575324563419)]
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
 (-1.279452237216, -1.2744140625, -1.96728515625, -0.11328125),
 (0.989878838209, 0.989918692906, 0.984437706406, 0.999103883814),
 (-0.579645330256, -0.7744140625, -1.96142578125, 1.85400390625),
 [(27,
   ['abs',
    'args',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fail_mm',
    'fieldnames',
    'float',
    'header',
    'high',
    'line',
    'list',
    'low',
    'match',
    'paths',
    'rank',
    'raw',
    'reader',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm']),
  (17,
   ['COLUMN',
    'ValueError',
    'add_argument',
    'handle',
    'int',
    'len',
    'ordered',
    'os',
    'parser',
    'path',
    'print',
    'seed_label',
    'seen',
    'stats',
    'str',
    'values',
    'worst']),
  (0, []),
  (0, []),
  (0, [])],
 [('path', 26, 7, -1.0, 0.992089457116, 0.0),
  ('values', 18, 5, -1.0, 0.992089457116, 0.0),
  ('stats', 15, 3, -1.0, 0.992089457116, 0.0),
  ('str', 12, 8, -1.0, 0.992089457116, 0.00048828125),
  ('float', 11, 6, -1.00048828125, 0.992085594546, -0.00634765625),
  ('print', 10, 4, -0.994140625, 0.992135807953, 0.03857421875),
  ('ordered', 8, 2, -0.88671875, 0.992985573302, 0.3876953125),
  ('os', 8, 5, -0.88671875, 0.992985573302, 0.3876953125),
  ('digest', 7, 3, -1.2744140625, 0.989918692906, -0.7744140625),
  ('fail_mm', 7, 4, -1.2744140625, 0.989918692906, -0.7744140625)],
 [('abs', 3, 1, -1.96728515625, 0.984437706406, -1.96142578125),
  ('count', 3, 1, -1.96728515625, 0.984437706406, -1.96142578125),
  ('dict', 3, 3, -1.96728515625, 0.984437706406, -1.96142578125),
  ('digests', 3, 2, -1.96728515625, 0.984437706406, -1.96142578125),
  ('fieldnames', 3, 2, -1.96728515625, 0.984437706406, -1.96142578125),
  ('header', 3, 1, -1.96728515625, 0.984437706406, -1.96142578125),
  ('high', 3, 2, -1.96728515625, 0.984437706406, -1.96142578125),
  ('line', 3, 2, -1.96728515625, 0.984437706406, -1.96142578125),
  ('match', 3, 1, -1.96728515625, 0.984437706406, -1.96142578125),
  ('raw', 3, 1, -1.96728515625, 0.984437706406, -1.96142578125)],
 [('COLUMN',
   6,
   0.017391304348,
   4,
   127.63916015625,
   1.2255859375,
   1.009695050117,
   125.91357421875,
   -0.5,
   0.996044728558),
  ('ValueError',
   4,
   0.011594202899,
   4,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('abs',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('add_argument',
   4,
   0.011594202899,
   1,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('args',
   5,
   0.014492753623,
   1,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('basename',
   5,
   0.014492753623,
   3,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('count',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('dict',
   3,
   0.008695652174,
   3,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('digest',
   7,
   0.020289855072,
   3,
   125.63916015625,
   -0.7744140625,
   0.993873964348,
   125.13916015625,
   -1.2744140625,
   0.989918692906),
  ('digests',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('fail_mm',
   7,
   0.020289855072,
   4,
   125.63916015625,
   -0.7744140625,
   0.993873964348,
   125.13916015625,
   -1.2744140625,
   0.989918692906),
  ('fieldnames',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('float',
   11,
   0.031884057971,
   6,
   126.4072265625,
   -0.00634765625,
   0.999949786593,
   125.4130859375,
   -1.00048828125,
   0.992085594546),
  ('handle',
   4,
   0.011594202899,
   3,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('header',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('high',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('int',
   4,
   0.011594202899,
   4,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('len',
   4,
   0.011594202899,
   2,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('line',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('list',
   7,
   0.020289855072,
   6,
   125.63916015625,
   -0.7744140625,
   0.993873964348,
   125.13916015625,
   -1.2744140625,
   0.989918692906),
  ('low',
   5,
   0.014492753623,
   2,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('match',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('ordered',
   8,
   0.023188405797,
   2,
   126.80126953125,
   0.3876953125,
   1.003066880396,
   125.52685546875,
   -0.88671875,
   0.992985573302),
  ('os',
   8,
   0.023188405797,
   5,
   126.80126953125,
   0.3876953125,
   1.003066880396,
   125.52685546875,
   -0.88671875,
   0.992985573302),
  ('parser',
   6,
   0.017391304348,
   2,
   127.63916015625,
   1.2255859375,
   1.009695050117,
   125.91357421875,
   -0.5,
   0.996044728558),
  ('path',
   26,
   0.075362318841,
   7,
   126.41357421875,
   0.0,
   1.0,
   125.41357421875,
   -1.0,
   0.992089457116),
  ('paths',
   5,
   0.014492753623,
   3,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('print',
   10,
   0.028985507246,
   4,
   126.4521484375,
   0.03857421875,
   1.000305143012,
   125.41943359375,
   -0.994140625,
   0.992135807953),
  ('rank',
   5,
   0.014492753623,
   2,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('raw',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('reader',
   5,
   0.014492753623,
   2,
   124.80126953125,
   -1.6123046875,
   0.987245794627,
   124.68798828125,
   -1.7255859375,
   0.986349678441),
  ('seed_label',
   4,
   0.011594202899,
   3,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('seen',
   4,
   0.011594202899,
   1,
   128.267578125,
   1.85400390625,
   1.014666177408,
   126.30029296875,
   -0.11328125,
   0.999103883814),
  ('self_test',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('sorted',
   3,
   0.008695652174,
   3,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('stats',
   15,
   0.04347826087,
   3,
   126.41357421875,
   0.0,
   1.0,
   125.41357421875,
   -1.0,
   0.992089457116),
  ('str',
   12,
   0.034782608696,
   8,
   126.4140625,
   0.00048828125,
   1.00000386257,
   125.41357421875,
   -1.0,
   0.992089457116),
  ('summarize',
   3,
   0.008695652174,
   3,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('sys',
   3,
   0.008695652174,
   1,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('t',
   7,
   0.020289855072,
   3,
   125.63916015625,
   -0.7744140625,
   0.993873964348,
   125.13916015625,
   -1.2744140625,
   0.989918692906),
  ('thresholds',
   7,
   0.020289855072,
   3,
   125.63916015625,
   -0.7744140625,
   0.993873964348,
   125.13916015625,
   -1.2744140625,
   0.989918692906),
  ('values',
   18,
   0.052173913043,
   5,
   126.41357421875,
   0.0,
   1.0,
   125.41357421875,
   -1.0,
   0.992089457116),
  ('warn_mm',
   3,
   0.008695652174,
   2,
   124.4521484375,
   -1.96142578125,
   0.984484057243,
   124.4462890625,
   -1.96728515625,
   0.984437706406),
  ('worst',
   6,
   0.017391304348,
   3,
   127.63916015625,
   1.2255859375,
   1.009695050117,
   125.91357421875,
   -0.5,
   0.996044728558)])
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
    g = incidence_g(ids)
    m = len(blocks_of(ids))
    q = Counter(g.values())
    q1, q2 = q.get(1, 0), q.get(2, 0)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    if m > 0:
        factor = (m - 1) / m
        chao2 = (distinct + factor * q1 ** 2 / (2 * q2)
                 if q2 > 0 else
                 distinct + factor * q1 * (q1 - 1) / 2)
        chao2_bc = (distinct + factor * q1 * (q1 - 1)
                    / (2 * (q2 + 1)))
        jack1 = distinct + q1 * factor
        jack2 = (distinct + q1 * (2 * m - 3) / m
                 - q2 * (m - 2) ** 2 / (m * (m - 1))
                 if m >= 2 else 0.0)
        bootstrap = distinct + sum(
            (1 - v / m) ** m for v in g.values())
    else:
        chao2 = chao2_bc = jack1 = jack2 = 0.0
        bootstrap = 0.0
    rare = [f for f in freq.values() if f <= 10]
    s_rare, n_rare = len(rare), sum(rare)
    s_abund = distinct - s_rare
    c_ace = 1.0 - v1 / n_rare if n_rare else 0.0
    if c_ace > 0 and n_rare > 1:
        kk = sum(f * (f - 1) for f in rare)
        gamma2 = max(s_rare / c_ace * kk
                     / (n_rare * (n_rare - 1)) - 1.0, 0.0)
    else:
        gamma2 = 0.0
    ace = (s_abund + s_rare / c_ace
           + v1 / c_ace * gamma2 if c_ace > 0 else 0.0)
    chao1 = (distinct + v1 ** 2 / (2 * v2) if v2 > 0
             else distinct + v1 * (v1 - 1) / 2)
    chao1_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1))
    if not total:
        chao1 = chao1_bc = 0.0
    return [
        ("ice5", ice_raw(ids, 5)["s_ice"]
         if total else 0.0),
        ("jackknife1", jack1), ("jackknife2", jack2),
        ("bootstrap", bootstrap), ("ace10", ace),
        ("chao1", chao1), ("chao1_bc", chao1_bc),
        ("good_turing", ratio(total - v1, total)
         if total else 0.0),
        ("margalef", (distinct - 1) / math.log(total)
         if total > 1 else 0.0),
        ("menhinick", distinct / math.sqrt(total)
         if total else 0.0),
        ("ttr", ratio(distinct, total)),
    ]



def et_raw(ids, order=10):
    freq = frequencies(ids)
    distinct = len(freq)
    vk = Counter(freq.values())
    a = [vk.get(k, 0) for k in range(1, 200)]
    unseen = 0.0
    for n in range(order + 1):
        delta = sum(((-1) ** (n - j)) * math.comb(n, j)
                    * (a[j] if j < len(a) else 0)
                    for j in range(n + 1))
        unseen += ((-1) ** n) * delta / 2 ** (n + 1)
    alt = sum(((-1) ** (k + 1)) * c
              for k, c in vk.items())
    return {"distinct": distinct, "vk": vk,
            "unseen": unseen, "alt": float(alt),
            "total": distinct + unseen}


def et_profile(ids):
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
    cz = chao2_raw(ids, 10)
    et = et_raw(ids, 10)
    primary = et["total"]
    classic = primary
    vk = et["vk"]
    v1_et, v2_et = vk.get(1, 0), vk.get(2, 0)
    u5 = et_raw(ids, 5)["unseen"]
    u10 = et["unseen"]
    u20 = et_raw(ids, 20)["unseen"]
    sensitivity = tuple(
        (order, r12(u), r12(distinct + u))
        for order, u in ((5, u5), (10, u10), (20, u20)))
    partials, running_u = [], 0.0
    for k in range(1, 11):
        running_u += ((-1) ** (k + 1)) * vk.get(k, 0)
        partials.append(running_u)
    unseen_tuple = (
        tuple(vk.get(k, 0) for k in range(1, 11)),
        tuple(r12(u) for u in partials),
        tuple(r12(distinct + u) for u in partials),
        r12(et["alt"]), r12(u5), r12(u10), r12(u20))
    efron_thisted = (
        v1_et, v2_et, r12(et["alt"]), r12(u5), r12(u10),
        r12(u20), r12(primary), r12(u10),
        r12(ratio(distinct, primary)),
        r12(ratio(u10, primary)),
        r12(ratio(v1_et, distinct)),
        r12(ratio(v2_et, distinct)),
        r12(ratio(v1_et, v2_et)),
        r12(math.log(primary) if primary > 0 else 0.0),
        r12(math.log(u10) if u10 > 0 else 0.0),
        sensitivity)
    jack1_raw = distinct + cz["q1"] * cz["factor"] \
        if cz["m"] else 0.0
    named = [("et", primary),
             ("euler20", distinct + u20),
             ("alt", distinct + et["alt"]),
             ("v", float(distinct))]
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
        occ_est = et_raw(occ_seq, 10)["total"]
        type_est = et_raw(type_seq, 10)["total"]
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
            lambda d: d < -1,
            lambda d: -1 <= d < -0.1,
            lambda d: -0.1 <= d < 0,
            lambda d: 0 <= d < 0.1,
            lambda d: d >= 0.1]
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
        "incidence": incidence, "unseen": unseen_tuple,
        "efron_thisted": efron_thisted,
        "efron_thisted_pairwise": pairwise,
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
            r"closure_report identifier-efron-thisted",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-efron-thisted", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_efron_thisted_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_efron_thisted_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_efron_thisted_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_efron_thisted_incidence_exact():
    profile = et_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_closure_report_identifier_efron_thisted_exact():
    profile = et_profile(identifier_stream())
    assert profile["efron_thisted"] == (
        EXPECTED_EFRON_THISTED)
    et = EXPECTED_EFRON_THISTED
    assert et[6] >= EXPECTED_DISTINCT
    assert abs(et[7] - (et[6] - EXPECTED_DISTINCT)) < 1e-9
    assert abs(et[8] - EXPECTED_DISTINCT / et[6]) < 1e-9
    assert [row[0] for row in et[15]] == [5, 10, 20]
    assert et[15][1][1] == et[4]
    assert abs(et[15][1][2] - et[6]) < 1e-9


def test_closure_report_identifier_efron_thisted_unseen_exact():
    profile = et_profile(identifier_stream())
    assert profile["unseen"] == EXPECTED_UNSEEN
    vk, partials, totals = EXPECTED_UNSEEN[:3]
    assert len(vk) == len(partials) == len(totals) == 10
    assert vk[0] == EXPECTED_EFRON_THISTED[0]
    assert vk[1] == EXPECTED_EFRON_THISTED[1]
    assert abs(partials[0] - vk[0]) < 1e-12
    for partial, total in zip(partials, totals):
        assert abs(total - (EXPECTED_DISTINCT
                            + partial)) < 1e-9


def test_closure_report_identifier_efron_thisted_pairwise_exact():
    profile = et_profile(identifier_stream())
    assert profile["efron_thisted_pairwise"] == (
        EXPECTED_EFRON_THISTED_PAIRWISE)
    assert len(EXPECTED_EFRON_THISTED_PAIRWISE) == 6


def test_closure_report_identifier_efron_thisted_comparators_exact():
    profile = et_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 11
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_EFRON_THISTED[6]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_closure_report_identifier_efron_thisted_spectrum_exact():
    profile = et_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_closure_report_identifier_efron_thisted_eligible_exact():
    profile = et_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_efron_thisted_eligible_ids():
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
    primary = EXPECTED_EFRON_THISTED[6]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_closure_report_identifier_efron_thisted_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_efron_thisted_summary_exact():
    profile = et_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_efron_thisted_bands_exact():
    profile = et_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_efron_thisted_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_efron_thisted_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_efron_thisted_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_efron_thisted_distribution():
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


def test_closure_report_identifier_efron_thisted_probes():
    empty = et_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["efron_thisted"][6] == 0.0
    assert empty["comparators"] == (0.0,) * 11
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = et_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["efron_thisted"][0] == 1
    repeated = et_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert abs(repeated["efron_thisted"][6] - 1.0) < 0.01
    assert repeated["eligible"][0] == 1
    mixed = et_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert mixed["efron_thisted"][6] >= 3.0


def test_closure_report_identifier_efron_thisted_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
