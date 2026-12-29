"""Static parity contract (#5834): scripts/closure_report.py
identifier-chao-lee coverage/CV richness profile vs
documented identifier-chao-lee anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively. N total, V distinct, f_i frequency,
p_i=f_i/N, V_k=#{f_i=k}, mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std.

Chao-Lee coverage/CV estimator: sample coverage
C=1-V_1/N, kk=sum_i f_i(f_i-1), raw squared CV
gamma2_raw=(V/C)*kk/(N(N-1))-1, gamma2=max(gamma2_raw,0),
CV=sqrt(gamma2), primary S_cl=V/C+(V_1/C)*gamma2
(equivalently V/C+N(1-C)/C*gamma2). Variants pinned:
gamma0 total V/C and uncapped total using gamma2_raw
in place of gamma2. Zero/non-positive denominators
give 0.0 terms (empty stream primary 0.0).
Coverage tuple: V_1..V_10, C, 1-C, kk, gamma2_raw,
gamma2, CV (12dp). Chao-Lee tuple: V_1, V_2, C, 1-C,
kk, gamma2_raw, gamma2, CV, S_cl, unseen S_cl-V,
completeness V/S_cl, unseen share, V_1/V, V_2/V,
log S_cl, variant rows (label,total,unseen) for
cl/gamma0/uncapped (12dp). Pairwise rows
(a,b,a-b,a/b) for cl, gamma0, uncapped, V.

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
zero/non-positive denominator). Pairwise S_cl vs each
comparator (label, diff, ratio). Shares tuple: hapax
V_1/V, dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out S_cl (LAST occurrence
removed), its delta (recomputed-primary) and ratio,
leave-one-type-out S_cl (all occurrences excluded),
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
``identifier-chao-lee`` anchors in repo Markdown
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
 2250,
 1.152100525131,
 1.152100525131,
 1.073359457559)
EXPECTED_CHAO_LEE = (35,
 23,
 0.898550724638,
 0.101449275362,
 2250,
 1.152100525131,
 1.152100525131,
 1.073359457559,
 158.392302712775,
 56.392302712775,
 0.643970687041,
 0.356029312959,
 0.343137254902,
 0.225490196078,
 5.065074884215,
 (('cl', 158.392302712775, 56.392302712775),
  ('gamma0', 113.516129032258, 11.516129032258),
  ('uncapped', 158.392302712775, 56.392302712775)))
EXPECTED_CHAO_LEE_PAIRWISE = [('cl', 'gamma0', 44.876173680517, 1.395328611565),
 ('cl', 'uncapped', 0.0, 1.0),
 ('cl', 'v', 56.392302712775, 1.55286571287),
 ('gamma0', 'uncapped', -44.876173680517, 0.716677054933),
 ('gamma0', 'v', 11.516129032258, 1.112903225806),
 ('uncapped', 'v', 56.392302712775, 1.55286571287)]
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
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', 2.08436414992, 1.013334985856),
 ('jackknife1', 7.792302712775, 1.05174171788),
 ('jackknife2', -17.629919509447, 0.899842648917),
 ('bootstrap', 34.507940153075, 1.278549604164),
 ('ace10', 26.675069547667, 1.202517688131),
 ('chao1', 29.761867930166, 1.231375008414),
 ('chao1_bc', 31.600636046108, 1.249232752253),
 ('good_turing', 157.493751988137, 176.275304631959),
 ('margalef', 141.108272201151, 9.16408372493),
 ('menhinick', 152.900807311782, 28.843200466694),
 ('ttr', 158.096650538862, 535.738670940268)]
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
 (-0.460623621067, -0.104522183416, -13.913005902593, 0.54761996971),
 (0.997091881277, 0.999340105664, 0.912161098334, 1.003457364786),
 (0.193659789862, 0.306155726119, -1.306286026904, 0.418651662377),
 [(3, ['path', 'stats', 'values']),
  (22,
   ['ValueError',
    'abs',
    'add_argument',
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
    'match',
    'raw',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    'warn_mm']),
  (1, ['str']),
  (0, []),
  (18,
   ['COLUMN',
    'args',
    'basename',
    'digest',
    'fail_mm',
    'float',
    'list',
    'low',
    'ordered',
    'os',
    'parser',
    'paths',
    'print',
    'rank',
    'reader',
    't',
    'thresholds',
    'worst'])],
 [('path', 26, 7, -13.913005902593, 0.912161098334, -1.306286026904),
  ('values', 18, 5, -3.636909143383, 0.977038599218, -0.706307700197),
  ('stats', 15, 3, -1.444079226005, 0.990882895183, -0.481315827683),
  ('str', 12, 8, -0.075947634338, 0.999520509311, -0.256323955168),
  ('float', 11, 6, 0.205178494565, 1.001295381727, -0.181326664329),
  ('print', 10, 4, 0.401709263273, 1.002536166571, -0.106329373491),
  ('ordered', 8, 2, 0.54761996971, 1.003457364786, 0.043665208185),
  ('os', 8, 5, 0.54761996971, 1.003457364786, 0.043665208185),
  ('digest', 7, 3, 0.500235799236, 1.003158207758, 0.118662499024),
  ('fail_mm', 7, 4, 0.500235799236, 1.003158207758, 0.118662499024)],
 [('abs', 3, 1, -0.455278652624, 0.997125626405, 0.418651662377),
  ('count', 3, 1, -0.455278652624, 0.997125626405, 0.418651662377),
  ('dict', 3, 3, -0.455278652624, 0.997125626405, 0.418651662377),
  ('digests', 3, 2, -0.455278652624, 0.997125626405, 0.418651662377),
  ('fieldnames', 3, 2, -0.455278652624, 0.997125626405, 0.418651662377),
  ('header', 3, 1, -0.455278652624, 0.997125626405, 0.418651662377),
  ('high', 3, 2, -0.455278652624, 0.997125626405, 0.418651662377),
  ('line', 3, 2, -0.455278652624, 0.997125626405, 0.418651662377),
  ('match', 3, 1, -0.455278652624, 0.997125626405, 0.418651662377),
  ('raw', 3, 1, -0.455278652624, 0.997125626405, 0.418651662377)],
 [('COLUMN',
   6,
   0.017391304348,
   4,
   158.585962502637,
   0.193659789862,
   1.001222659097,
   158.767032195045,
   0.37472948227,
   1.002365831394),
  ('ValueError',
   4,
   0.011594202899,
   4,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('abs',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('add_argument',
   4,
   0.011594202899,
   1,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('args',
   5,
   0.014492753623,
   1,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('basename',
   5,
   0.014492753623,
   3,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('count',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('dict',
   3,
   0.008695652174,
   3,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('digest',
   7,
   0.020289855072,
   3,
   158.510965211799,
   0.118662499024,
   1.000749168343,
   158.892538512011,
   0.500235799236,
   1.003158207758),
  ('digests',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('fail_mm',
   7,
   0.020289855072,
   4,
   158.510965211799,
   0.118662499024,
   1.000749168343,
   158.892538512011,
   0.500235799236,
   1.003158207758),
  ('fieldnames',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('float',
   11,
   0.031884057971,
   6,
   158.210976048446,
   -0.181326664329,
   0.998855205327,
   158.59748120734,
   0.205178494565,
   1.001295381727),
  ('handle',
   4,
   0.011594202899,
   3,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('header',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('high',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('int',
   4,
   0.011594202899,
   4,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('len',
   4,
   0.011594202899,
   2,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('line',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('list',
   7,
   0.020289855072,
   6,
   158.510965211799,
   0.118662499024,
   1.000749168343,
   158.892538512011,
   0.500235799236,
   1.003158207758),
  ('low',
   5,
   0.014492753623,
   2,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('match',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('ordered',
   8,
   0.023188405797,
   2,
   158.43596792096,
   0.043665208185,
   1.000275677589,
   158.939922682485,
   0.54761996971,
   1.003457364786),
  ('os',
   8,
   0.023188405797,
   5,
   158.43596792096,
   0.043665208185,
   1.000275677589,
   158.939922682485,
   0.54761996971,
   1.003457364786),
  ('parser',
   6,
   0.017391304348,
   2,
   158.585962502637,
   0.193659789862,
   1.001222659097,
   158.767032195045,
   0.37472948227,
   1.002365831394),
  ('path',
   26,
   0.075362318841,
   7,
   157.086016685871,
   -1.306286026904,
   0.991752844017,
   144.479296810182,
   -13.913005902593,
   0.912161098334),
  ('paths',
   5,
   0.014492753623,
   3,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('print',
   10,
   0.028985507246,
   4,
   158.285973339284,
   -0.106329373491,
   0.999328696081,
   158.794011976048,
   0.401709263273,
   1.002536166571),
  ('rank',
   5,
   0.014492753623,
   2,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('raw',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('reader',
   5,
   0.014492753623,
   2,
   158.660959793475,
   0.2686570807,
   1.001696149851,
   158.564943131505,
   0.17264041873,
   1.001089954599),
  ('seed_label',
   4,
   0.011594202899,
   3,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('seen',
   4,
   0.011594202899,
   1,
   158.735957084314,
   0.343654371539,
   1.002169640605,
   158.287780529359,
   -0.104522183416,
   0.999340105664),
  ('self_test',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('sorted',
   3,
   0.008695652174,
   3,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('stats',
   15,
   0.04347826087,
   3,
   157.910986885092,
   -0.481315827683,
   0.996961242311,
   156.94822348677,
   -1.444079226005,
   0.990882895183),
  ('str',
   12,
   0.034782608696,
   8,
   158.135978757607,
   -0.256323955168,
   0.998381714573,
   158.316355078437,
   -0.075947634338,
   0.999520509311),
  ('summarize',
   3,
   0.008695652174,
   3,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('sys',
   3,
   0.008695652174,
   1,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('t',
   7,
   0.020289855072,
   3,
   158.510965211799,
   0.118662499024,
   1.000749168343,
   158.892538512011,
   0.500235799236,
   1.003158207758),
  ('thresholds',
   7,
   0.020289855072,
   3,
   158.510965211799,
   0.118662499024,
   1.000749168343,
   158.892538512011,
   0.500235799236,
   1.003158207758),
  ('values',
   18,
   0.052173913043,
   5,
   157.685995012578,
   -0.706307700197,
   0.995540770049,
   154.755393569392,
   -3.636909143383,
   0.977038599218),
  ('warn_mm',
   3,
   0.008695652174,
   2,
   158.810954375152,
   0.418651662377,
   1.002643131359,
   157.937024060151,
   -0.455278652624,
   0.997125626405),
  ('worst',
   6,
   0.017391304348,
   3,
   158.585962502637,
   0.193659789862,
   1.001222659097,
   158.767032195045,
   0.37472948227,
   1.002365831394)])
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



def cl_raw(ids):
    freq = frequencies(ids)
    total, distinct = len(ids), len(freq)
    vk = Counter(freq.values())
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    coverage = 1.0 - v1 / total if total else 0.0
    kk = sum(f * (f - 1) for f in freq.values())
    if coverage > 0 and total > 1:
        gamma2_raw = (distinct / coverage * kk
                      / (total * (total - 1)) - 1.0)
    else:
        gamma2_raw = 0.0
    gamma2 = max(gamma2_raw, 0.0)
    if coverage > 0 and total:
        gamma0 = distinct / coverage
        primary = gamma0 + v1 / coverage * gamma2
        uncapped = gamma0 + v1 / coverage * gamma2_raw
    else:
        gamma0 = primary = uncapped = 0.0
    return {"distinct": distinct, "vk": vk, "v1": v1,
            "v2": v2, "coverage": coverage, "kk": kk,
            "gamma2_raw": gamma2_raw, "gamma2": gamma2,
            "cv": math.sqrt(gamma2), "gamma0": gamma0,
            "uncapped": uncapped, "total": primary}


def cl_profile(ids):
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
    cl = cl_raw(ids)
    primary = cl["total"]
    classic = primary
    vk = cl["vk"]
    v1_cl, v2_cl = cl["v1"], cl["v2"]
    variants = tuple(
        (label, r12(val), r12(val - distinct))
        for label, val in (("cl", primary),
                           ("gamma0", cl["gamma0"]),
                           ("uncapped", cl["uncapped"])))
    coverage_tuple = (
        tuple(vk.get(k, 0) for k in range(1, 11)),
        r12(cl["coverage"]), r12(1.0 - cl["coverage"]
                                 if total else 0.0),
        cl["kk"], r12(cl["gamma2_raw"]),
        r12(cl["gamma2"]), r12(cl["cv"]))
    chao_lee = (
        v1_cl, v2_cl, r12(cl["coverage"]),
        r12(1.0 - cl["coverage"] if total else 0.0),
        cl["kk"], r12(cl["gamma2_raw"]),
        r12(cl["gamma2"]), r12(cl["cv"]),
        r12(primary), r12(primary - distinct),
        r12(ratio(distinct, primary)),
        r12(ratio(primary - distinct, primary)),
        r12(ratio(v1_cl, distinct)),
        r12(ratio(v2_cl, distinct)),
        r12(math.log(primary) if primary > 0 else 0.0),
        variants)
    named = [("cl", primary),
             ("gamma0", cl["gamma0"]),
             ("uncapped", cl["uncapped"]),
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
        occ_est = cl_raw(occ_seq)["total"]
        type_est = cl_raw(type_seq)["total"]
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
        "incidence": incidence, "coverage": coverage_tuple,
        "chao_lee": chao_lee,
        "chao_lee_pairwise": pairwise,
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
            r"closure_report identifier-chao-lee",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-lee", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_chao_lee_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_lee_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_chao_lee_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_chao_lee_incidence_exact():
    profile = cl_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_closure_report_identifier_chao_lee_exact():
    profile = cl_profile(identifier_stream())
    assert profile["chao_lee"] == (
        EXPECTED_CHAO_LEE)
    et = EXPECTED_CHAO_LEE
    assert et[8] >= EXPECTED_DISTINCT
    assert abs(et[9] - (et[8] - EXPECTED_DISTINCT)) < 1e-9
    assert abs(et[10] - EXPECTED_DISTINCT / et[8]) < 1e-9
    assert [row[0] for row in et[15]] == [
        "cl", "gamma0", "uncapped"]
    assert et[15][0][1] == et[8]
    assert abs(et[15][0][2] - et[9]) < 1e-9
    assert abs(et[2] - (1.0 - et[0]
                         / EXPECTED_TOTAL)) < 1e-9
    assert et[6] >= 0.0
    assert abs(et[7] ** 2 - et[6]) < 1e-9


def test_closure_report_identifier_chao_lee_coverage_exact():
    profile = cl_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    vk = EXPECTED_COVERAGE[0]
    assert len(vk) == 10
    assert vk[0] == EXPECTED_CHAO_LEE[0]
    assert vk[1] == EXPECTED_CHAO_LEE[1]
    assert EXPECTED_COVERAGE[1] == EXPECTED_CHAO_LEE[2]
    assert EXPECTED_COVERAGE[3] == EXPECTED_CHAO_LEE[4]
    assert abs(EXPECTED_COVERAGE[1]
               + EXPECTED_COVERAGE[2] - 1.0) < 1e-9


def test_closure_report_identifier_chao_lee_pairwise_exact():
    profile = cl_profile(identifier_stream())
    assert profile["chao_lee_pairwise"] == (
        EXPECTED_CHAO_LEE_PAIRWISE)
    assert len(EXPECTED_CHAO_LEE_PAIRWISE) == 6


def test_closure_report_identifier_chao_lee_comparators_exact():
    profile = cl_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 11
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_CHAO_LEE[8]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_closure_report_identifier_chao_lee_spectrum_exact():
    profile = cl_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_closure_report_identifier_chao_lee_eligible_exact():
    profile = cl_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_chao_lee_eligible_ids():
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
    primary = EXPECTED_CHAO_LEE[8]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_closure_report_identifier_chao_lee_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_chao_lee_summary_exact():
    profile = cl_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_chao_lee_bands_exact():
    profile = cl_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_chao_lee_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_chao_lee_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_chao_lee_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_chao_lee_distribution():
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


def test_closure_report_identifier_chao_lee_probes():
    empty = cl_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["chao_lee"][8] == 0.0
    assert empty["comparators"] == (0.0,) * 11
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = cl_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["chao_lee"][0] == 1
    repeated = cl_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert abs(repeated["chao_lee"][8] - 1.0) < 0.01
    assert repeated["eligible"][0] == 1
    mixed = cl_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert mixed["chao_lee"][8] >= 3.0


def test_closure_report_identifier_chao_lee_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
