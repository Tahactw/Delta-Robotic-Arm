"""Static parity contract (#5714): scripts/closure_report.py
identifier-zelterman truncated-Poisson richness profile
vs documented identifier-zelterman anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Zelterman tuple: V_1, V_2, lambda_z=2*V_2/V_1 (0.0
if V_1==0), q_z=1-exp(-lambda_z), S_z=V/q_z
(fallback V if q_z<=0), unseen S_z-V, completeness
V/S_z, unseen share (S_z-V)/S_z, unseen/observed
(S_z-V)/V, log S_z, log unseen (0.0 if unseen<=0),
V_2/V_1, V_1/V, V_2/V, 2*V_2/N, V_1/N, expected
singletons S_z*lambda_z*exp(-lambda_z), expected
doubletons S_z*(lambda_z^2/2)*exp(-lambda_z),
residuals V_1-exp1 and V_2-exp2, ratios V_1/exp1
and V_2/exp2, expected unseen S_z*exp(-lambda_z),
dS_z/dlambda=-V*exp(-lambda_z)/q_z^2 (0.0 if
q_z<=0), elasticity (lambda_z/S_z)*dS_z/dlambda,
finite differences at (V_1+1,V_2),
(max(V_1-1,0),V_2), (V_1,V_2+1), (V_1,max(V_2-1,0))
each (S_z recomputed, delta vs S_z, ratio vs S_z;
V unchanged, same fallback rules). 12dp, 0.0 on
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
S_z vs each comparator (label, diff, ratio).
Shares: hapax V_1/V, dis V_2/V, repeat (V-V_1)/V,
token V_1/N, 2*V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type, cumulative token
(gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i,
leave-one-occurrence-out S_z (f_i decreased by 1,
N-1, V unchanged), delta, ratio, leave-one-type-out
S_z (identifier excluded, N-f_i, V-1), delta, ratio.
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
ordered stream, documented ``identifier-zelterman``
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
EXPECTED_ZELTERMAN = (35,
 23,
 1.314285714286,
 0.731333840882,
 139.4711885299,
 37.4711885299,
 0.731333840882,
 0.268666159118,
 0.36736459343,
 4.937858046095,
 3.623572331809,
 0.657142857143,
 0.343137254902,
 0.225490196078,
 0.133333333333,
 0.101449275362,
 49.247847782154,
 32.362871399701,
 -14.247847782154,
 -9.362871399701,
 0.710690955569,
 0.710690955569,
 37.4711885299,
 -51.23677646954,
 -0.48282203708,
 ((141.402685163812, 1.931496633912, 1.013848714235),
  (137.55508953581, -1.91609899409, 0.986261685913),
  (136.682356371725, -2.788832158175, 0.980004241825),
  (142.550803466586, 3.079614936686, 1.022080653138)))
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
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 10.840753747291, 1.084278295145),
 ('chao1_bc', 12.679521863233, 1.100002801419),
 ('jackknife1', 2.572637805262, 1.018792293941),
 ('jackknife2', -9.424269845563, 0.936705457988),
 ('bootstrap', 20.606180686357, 1.173357837266),
 ('good_turing_coverage', 138.572637805262, 155.217935621985),
 ('coverage_implied', 25.955059497642, 1.228646446271),
 ('margalef', 122.187158018276, 8.069367178917),
 ('menhinick', 133.979693128907, 25.397670096323),
 ('ttr', 139.175536355987, 471.740784733485)]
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
 (-1.36736459343, -1.36736459343, -1.36736459343, -1.36736459343),
 (0.990196078431, 0.990196078431, 0.990196078431, 0.990196078431),
 (-0.950738235741, 0.0, -2.788832158175, 0.0),
 ((44,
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
    'path',
    'paths',
    'print',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'stats',
    'str',
    'summarize',
    'sys',
    't',
    'thresholds',
    'values',
    'warn_mm',
    'worst']),
  (0, []),
  (0, []),
  (0, []),
  (0, [])),
 [('path', 26, -1.36736459343, 0.990196078431, 0.0),
  ('values', 18, -1.36736459343, 0.990196078431, 0.0),
  ('stats', 15, -1.36736459343, 0.990196078431, 0.0),
  ('str', 12, -1.36736459343, 0.990196078431, 0.0),
  ('float', 11, -1.36736459343, 0.990196078431, 0.0),
  ('print', 10, -1.36736459343, 0.990196078431, 0.0),
  ('ordered', 8, -1.36736459343, 0.990196078431, 0.0),
  ('os', 8, -1.36736459343, 0.990196078431, 0.0),
  ('digest', 7, -1.36736459343, 0.990196078431, 0.0),
  ('fail_mm', 7, -1.36736459343, 0.990196078431, 0.0)],
 [('abs', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('count', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('dict', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('digests', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('fieldnames', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('header', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('high', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('line', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('match', 3, -1.36736459343, 0.990196078431, -2.788832158175),
  ('raw', 3, -1.36736459343, 0.990196078431, -2.788832158175)],
 [('COLUMN',
   6,
   0.017391304348,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('ValueError',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('abs',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('add_argument',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('args',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('basename',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('count',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('dict',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('digest',
   7,
   0.020289855072,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('digests',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('fail_mm',
   7,
   0.020289855072,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('fieldnames',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('float',
   11,
   0.031884057971,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('handle',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('header',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('high',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('int',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('len',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('line',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('list',
   7,
   0.020289855072,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('low',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('match',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('ordered',
   8,
   0.023188405797,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('os',
   8,
   0.023188405797,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('parser',
   6,
   0.017391304348,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('path',
   26,
   0.075362318841,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('paths',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('print',
   10,
   0.028985507246,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('rank',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('raw',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('reader',
   5,
   0.014492753623,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('seed_label',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('seen',
   4,
   0.011594202899,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('self_test',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('sorted',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('stats',
   15,
   0.04347826087,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('str',
   12,
   0.034782608696,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('summarize',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('sys',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('t',
   7,
   0.020289855072,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('thresholds',
   7,
   0.020289855072,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('values',
   18,
   0.052173913043,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('warn_mm',
   3,
   0.008695652174,
   136.682356371725,
   -2.788832158175,
   0.980004241825,
   138.10382393647,
   -1.36736459343,
   0.990196078431),
  ('worst',
   6,
   0.017391304348,
   139.4711885299,
   0.0,
   1.0,
   138.10382393647,
   -1.36736459343,
   0.990196078431)])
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


def zelterman_s(v, v1, v2):
    lam = 2 * v2 / v1 if v1 else 0.0
    q = 1 - math.exp(-lam)
    return v / q if q > 0 else float(v)


def zelterman_from_freqs(freq):
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    return zelterman_s(v, v1, v2)


def zelterman_profile(ids):
    freq = frequencies(ids)
    n = len(ids)
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    lam = 2 * v2 / v1 if v1 else 0.0
    q = 1 - math.exp(-lam)
    s_z = v / q if q > 0 else float(v)
    unseen = s_z - v
    exp_neg = math.exp(-lam)
    exp1 = s_z * lam * exp_neg
    exp2 = s_z * (lam ** 2 / 2) * exp_neg
    deriv = -v * exp_neg / q ** 2 if q > 0 else 0.0
    fd = []
    for a, b in ((v1 + 1, v2), (max(v1 - 1, 0), v2),
                 (v1, v2 + 1), (v1, max(v2 - 1, 0))):
        s_pert = zelterman_s(v, a, b)
        fd.append((r12(s_pert), r12(s_pert - s_z),
                   r12(ratio(s_pert, s_z))))
    zelterman = (
        v1, v2, r12(lam), r12(q), r12(s_z),
        r12(unseen), r12(ratio(v, s_z)),
        r12(ratio(unseen, s_z)),
        r12(ratio(unseen, v)),
        r12(math.log(s_z) if s_z > 0 else 0.0),
        r12(math.log(unseen) if unseen > 0 else 0.0),
        r12(ratio(v2, v1)), r12(ratio(v1, v)),
        r12(ratio(v2, v)), r12(ratio(2 * v2, n)),
        r12(ratio(v1, n)), r12(exp1), r12(exp2),
        r12(v1 - exp1), r12(v2 - exp2),
        r12(ratio(v1, exp1)), r12(ratio(v2, exp2)),
        r12(s_z * exp_neg), r12(deriv),
        r12(ratio(lam, s_z) * deriv), tuple(fd))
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
    pairwise = [(label, r12(s_z - x),
                 r12(ratio(s_z, x)))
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
        occ_s = zelterman_from_freqs(occ_freq)
        type_freq = {x: g for x, g in freq.items()
                     if x != ident}
        type_s = zelterman_from_freqs(type_freq)
        per.append((ident, f, r12(ratio(f, n)),
                    r12(occ_s), r12(occ_s - s_z),
                    r12(ratio(occ_s, s_z)), r12(type_s),
                    r12(type_s - s_z),
                    r12(ratio(type_s, s_z)),
                    occ_s - s_z, type_s - s_z,
                    ratio(type_s, s_z)))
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
    return {"zelterman": zelterman,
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
        out += re.findall(r"closure_report identifier-zelterman",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-zelterman", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_zelterman_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_zelterman_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_closure_report_identifier_zelterman_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_closure_report_identifier_zelterman_core_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][:16] == (
        EXPECTED_ZELTERMAN[:16])


def test_closure_report_identifier_zelterman_fit_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][16:23] == (
        EXPECTED_ZELTERMAN[16:23])


def test_closure_report_identifier_zelterman_sensitivity():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][23:] == (
        EXPECTED_ZELTERMAN[23:])


def test_closure_report_identifier_zelterman_comparators():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_closure_report_identifier_zelterman_pairwise():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_closure_report_identifier_zelterman_shares_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_closure_report_identifier_zelterman_spectrum_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_closure_report_identifier_zelterman_eligible_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_zelterman_eligible_ids():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_closure_report_identifier_zelterman_eligible_order():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_closure_report_identifier_zelterman_summary_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_closure_report_identifier_zelterman_bands_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_closure_report_identifier_zelterman_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_closure_report_identifier_zelterman_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_closure_report_identifier_zelterman_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_closure_report_identifier_zelterman_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_closure_report_identifier_zelterman_probes():
    empty = zelterman_profile([])
    assert empty["zelterman"][2:5] == (0.0, 0.0, 0.0)
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    probe = zelterman_profile(["a", "a", "b"])
    assert probe["zelterman"][:5] == (
        1, 1, 2.0, round(1 - math.exp(-2), 12),
        round(2 / (1 - math.exp(-2)), 12))
    singletons = zelterman_profile(["a", "b"])
    assert singletons["zelterman"][2:5] == (
        0.0, 0.0, 2.0)


def test_closure_report_identifier_zelterman_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
