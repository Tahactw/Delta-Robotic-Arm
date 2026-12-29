"""Static parity contract (#5654): scripts/closure_report.py
identifier-ace abundance-coverage richness profile vs documented
identifier-ace anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; N = total
occurrences, V = distinct identifiers, f_i = frequency of
distinct identifier i, p_i = f_i/N, V1 = number with
f_i == 1, mu = N/V (0.0 if
V == 0), median is type-7 Q(0.5), population std).

ACE profile (20 values, rare threshold f_i<=10):
S_rare, S_abund (f_i>10), n_rare, n_abund, V1,
sample coverage C_ace=1-V1/n_rare,
sum_{k=1..10} k(k-1)V_k over rare identifiers,
gamma2_raw=S_rare/C_ace*that/(n_rare(n_rare-1))-1,
gamma2=max(gamma2_raw,0) (estimated squared CV of
rare frequencies), ACE=S_abund+S_rare/C_ace
+(V1/C_ace)*gamma2, unseen ACE-V, ratio ACE/V,
S_rare/C_ace, (V1/C_ace)*gamma2, rare type share
S_rare/V, rare token share n_rare/N, abundant type
share, abundant token share, Good-Turing coverage
1-V1/N, unseen mass V1/N (each 0.0 on zero
denominator; ACE terms 0.0 if C_ace<=0), floats
rounded to 12dp from raw.

Spectrum: k=1..10 plus gt10 aggregate: observed V_k,
type share V_k/V, token share, lambda contribution
V_k*k**2/N**2 (gt10: sum f_i**2/N**2 over f_i>10),
contribution share of lambda, cumulative contribution
share in row order, and uniform-expected contribution
(V_k/V)*(1/V) for k rows ((gt count/V)*(1/V) for gt10)
(12dp, 0.0 on zero denominator). Total lambda summed
over spectrum contributions (12dp).

Coverage: C_ace, 1-C_ace, ACE, unseen ACE-V,
ACE/V, Good-Turing 1-V1/N, unseen mass V1/N,
gamma2 (12dp, 0.0 on zero denominator).

Eligible f_i>=3: per identifier f_i, p_i, p_i**2,
share of sum f_i**2 (= p_i**2/lambda),
leave-one-occurrence-out ACE (one occurrence of
that identifier removed, ACE recomputed from the
modified frequency multiset), delta ACE minus
leave-one-out ACE, -log10(share of
lambda) (12dp). Aggregate count, mean/median/min/max
of share and of -log10(share); bands by raw share
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 by raw share.

Also TTR, mu, median, pop std, mean bands, top shares,
top/bottom-10, frequency-of-frequencies, first/last,
SHA-256 of ordered stream, documented
``identifier-ace`` anchors in repo Markdown (exact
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
EXPECTED_ACE = (97.0,
 5.0,
 263.0,
 82.0,
 35.0,
 0.866920152091,
 842.0,
 0.367249229945,
 0.367249229945,
 131.717233165108,
 29.717233165108,
 1.291345423187,
 111.890350877193,
 14.826882287915,
 0.950980392157,
 0.76231884058,
 0.049019607843,
 0.23768115942,
 0.898550724638,
 0.101449275362)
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
EXPECTED_COVERAGE = (0.866920152091,
 0.133079847909,
 131.717233165108,
 29.717233165108,
 1.291345423187,
 0.898550724638,
 0.101449275362,
 0.367249229945)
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
   131.586007403189,
   0.131225761919,
   1.857834861417),
  ('ValueError',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('abs',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('add_argument',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('args',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('basename',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('count',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('dict',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('digest',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   131.453732076176,
   0.263501088932,
   1.723941282156),
  ('digests',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('fail_mm',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   131.453732076176,
   0.263501088932,
   1.723941282156),
  ('fieldnames',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('float',
   11,
   0.031884057971,
   0.001016593153,
   0.046628131021,
   132.908177284755,
   -1.190944119647,
   1.331351991868),
  ('handle',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('header',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('high',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('int',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('len',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('line',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('list',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   131.453732076176,
   0.263501088932,
   1.723941282156),
  ('low',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('match',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('ordered',
   8,
   0.023188405797,
   0.000537702163,
   0.024662813102,
   131.321456749162,
   0.395776415946,
   1.607957388201),
  ('os',
   8,
   0.023188405797,
   0.000537702163,
   0.024662813102,
   131.321456749162,
   0.395776415946,
   1.607957388201),
  ('parser',
   6,
   0.017391304348,
   0.000302457467,
   0.01387283237,
   131.586007403189,
   0.131225761919,
   1.857834861417),
  ('path',
   26,
   0.075362318841,
   0.005679479101,
   0.260500963391,
   131.717233165108,
   0.0,
   0.584190666243),
  ('paths',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('print',
   10,
   0.028985507246,
   0.00084015963,
   0.038535645472,
   131.056906095136,
   0.660327069972,
   1.414137362184),
  ('rank',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('raw',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('reader',
   5,
   0.014492753623,
   0.000210039908,
   0.009633911368,
   131.718282730202,
   -0.001049565094,
   2.016197353512),
  ('seed_label',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('seen',
   4,
   0.011594202899,
   0.000134425541,
   0.006165703276,
   131.850558057216,
   -0.133324892108,
   2.210017379529),
  ('self_test',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('sorted',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('stats',
   15,
   0.04347826087,
   0.001890359168,
   0.086705202312,
   131.717233165108,
   0.0,
   1.061954844073),
  ('str',
   12,
   0.034782608696,
   0.001209829868,
   0.05549132948,
   131.717233165108,
   0.0,
   1.255774870089),
  ('summarize',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('sys',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('t',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   131.453732076176,
   0.263501088932,
   1.723941282156),
  ('thresholds',
   7,
   0.020289855072,
   0.000411678219,
   0.018882466281,
   131.453732076176,
   0.263501088932,
   1.723941282156),
  ('values',
   18,
   0.052173913043,
   0.002722117202,
   0.124855491329,
   131.717233165108,
   0.0,
   0.903592351978),
  ('warn_mm',
   3,
   0.008695652174,
   7.5614367e-05,
   0.003468208092,
   131.982833384229,
   -0.265600219121,
   2.459894852745),
  ('worst',
   6,
   0.017391304348,
   0.000302457467,
   0.01387283237,
   131.586007403189,
   0.131225761919,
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


def ace_values(freq):
    total = sum(freq.values())
    distinct = len(freq)
    if not total or not distinct:
        return (0.0,) * 20
    rare = [f for f in freq.values() if f <= 10]
    abund = [f for f in freq.values() if f > 10]
    s_rare, s_abund = len(rare), len(abund)
    n_rare, n_abund = sum(rare), sum(abund)
    v1 = sum(1 for f in freq.values() if f == 1)
    c_ace = 1.0 - v1 / n_rare if n_rare else 0.0
    kk = sum(f * (f - 1) for f in rare)
    gamma2_raw = (s_rare / c_ace * kk
                  / (n_rare * (n_rare - 1)) - 1.0
                  if c_ace > 0 and n_rare > 1 else 0.0)
    gamma2 = max(gamma2_raw, 0.0)
    rare_term = s_rare / c_ace if c_ace > 0 else 0.0
    cv_term = v1 / c_ace * gamma2 if c_ace > 0 else 0.0
    ace = s_abund + rare_term + cv_term if c_ace > 0 else 0.0
    return tuple(rounded(float(x)) for x in [
        s_rare, s_abund, n_rare, n_abund, v1, c_ace, kk,
        gamma2_raw, gamma2, ace, ace - distinct,
        ace / distinct, rare_term, cv_term,
        s_rare / distinct, n_rare / total,
        s_abund / distinct, n_abund / total,
        1.0 - v1 / total, v1 / total])


def ace_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    sumsq = sum(f ** 2 for f in freq.values())
    lam = (sumsq / total ** 2
           if total and distinct else 0.0)
    ace = ace_values(freq)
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
    coverage = (
        ace[5],
        rounded(1.0 - ace[5]) if total else 0.0,
        ace[9], ace[10], ace[11], ace[18], ace[19],
        ace[8])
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
        mf = dict(freq)
        mf[ident] -= 1
        if mf[ident] == 0:
            del mf[ident]
        loo = ace_values(mf)[9]
        est_all = ace[9]
        neglog = (-math.log10(share)
                  if share > 0 else 0.0)
        raw_share[ident] = share
        raw_neglog[ident] = neglog
        per_id.append((
            ident, f, rounded(float(p_i)),
            rounded(float(p2)),
            rounded(float(share)),
            rounded(float(loo)),
            rounded(est_all - loo),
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
        "ace": ace,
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
            r"closure_report identifier-ace",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-ace", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_ace_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_ace_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_ace_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_ace_exact():
    profile = ace_profile(identifier_stream())
    assert profile["ace"] == EXPECTED_ACE
    assert len(EXPECTED_ACE) == 20

def test_closure_report_identifier_ace_relations():
    m = EXPECTED_ACE
    n, v = EXPECTED_TOTAL, EXPECTED_DISTINCT
    fof = EXPECTED_FREQUENCY_OF_FREQUENCIES
    s_rare = sum(c for k, c in fof.items() if k <= 10)
    s_abund = sum(c for k, c in fof.items() if k > 10)
    n_rare = sum(k * c for k, c in fof.items() if k <= 10)
    n_abund = n - n_rare
    v1 = fof.get(1, 0)
    assert m[0] == s_rare and m[1] == s_abund
    assert m[0] + m[1] == v
    assert m[2] == n_rare and m[3] == n_abund
    assert m[2] + m[3] == n and m[4] == v1
    c_ace = 1.0 - v1 / n_rare
    assert abs(m[5] - c_ace) < 1e-9
    kk = sum(k * (k - 1) * c for k, c in fof.items()
             if k <= 10)
    assert m[6] == kk
    gamma2_raw = (s_rare / c_ace * kk
                  / (n_rare * (n_rare - 1)) - 1.0)
    assert abs(m[7] - gamma2_raw) < 1e-9
    assert abs(m[8] - max(gamma2_raw, 0.0)) < 1e-9
    ace = s_abund + s_rare / c_ace + v1 / c_ace * m[8]
    assert abs(m[9] - ace) < 1e-9
    assert abs(m[10] - (ace - v)) < 1e-9
    assert abs(m[11] - ace / v) < 1e-9
    assert abs(m[12] - s_rare / c_ace) < 1e-9
    assert abs(m[13] - v1 / c_ace * m[8]) < 1e-9
    assert abs(m[9] - (m[1] + m[12] + m[13])) < 1e-9
    assert abs(m[14] - s_rare / v) < 1e-9
    assert abs(m[15] - n_rare / n) < 1e-9
    assert abs(m[16] - s_abund / v) < 1e-9
    assert abs(m[17] - n_abund / n) < 1e-9
    assert abs(m[14] + m[16] - 1.0) < 1e-9
    assert abs(m[15] + m[17] - 1.0) < 1e-9
    assert abs(m[18] - (1.0 - v1 / n)) < 1e-9
    assert abs(m[19] - v1 / n) < 1e-9
    assert m[9] >= v and m[8] >= 0.0
    assert 0.0 < m[5] <= 1.0


def test_closure_report_identifier_ace_spectrum_exact():
    profile = ace_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_closure_report_identifier_ace_spectrum_relations():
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

def test_closure_report_identifier_ace_total_lambda():
    profile = ace_profile(identifier_stream())
    assert profile["total_lambda"] == EXPECTED_TOTAL_LAMBDA
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9

def test_closure_report_identifier_ace_coverage_exact():
    profile = ace_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_closure_report_identifier_ace_coverage_relations():
    cov = EXPECTED_COVERAGE
    m = EXPECTED_ACE
    assert cov[0] == m[5]
    assert abs(cov[0] + cov[1] - 1.0) < 1e-9
    assert cov[2] == m[9] and cov[3] == m[10]
    assert cov[4] == m[11] and cov[5] == m[18]
    assert cov[6] == m[19] and cov[7] == m[8]
    assert abs(cov[5] + cov[6] - 1.0) < 1e-9
    assert cov[2] >= EXPECTED_DISTINCT


def test_closure_report_identifier_ace_eligible_exact():
    profile = ace_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_ace_eligible_ids():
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


def test_closure_report_identifier_ace_eligible_order():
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
        assert abs(entry[6] - (EXPECTED_ACE[9]
                               - entry[5])) < 1e-9


def test_closure_report_identifier_ace_summary_exact():
    profile = ace_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_ace_bands_exact():
    profile = ace_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_ace_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_ace_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_ace_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_ace_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_ace_probes():
    empty = ace_profile([])
    assert empty["ace"] == (0.0,) * 20
    assert empty["total_lambda"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = ace_profile(["a"])
    assert single["ace"] == (1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    assert single["coverage"] == (0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 1.0, 0.0)
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = ace_profile(["a", "b", "a"])
    assert trio["ace"] == (2.0, 0.0, 3.0, 0.0, 1.0, 0.666666666667, 2.0, 0.0, 0.0, 3.0, 1.0, 1.5, 3.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.666666666667, 0.333333333333)
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["eligible"][0] == 0
    repeated = ace_profile(["a"] * 10)
    assert repeated["ace"] == (1.0, 0.0, 10.0, 0.0, 0.0, 1.0, 90.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0)
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][4] == 1.0
    abund = ace_profile(["a"] * 11 + ["b", "b", "c"])
    assert abund["ace"] == (2.0, 1.0, 3.0, 11.0, 1.0, 0.666666666667, 2.0, 0.0, 0.0, 4.0, 1.0, 1.333333333333, 3.0, 0.0, 0.666666666667, 0.214285714286, 0.333333333333, 0.785714285714, 0.928571428571, 0.071428571429)
    assert abund["spectrum"][10][1] == 1
    assert abund["eligible"][0] == 1
    mixed = ace_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["ace"] == (3.0, 0.0, 6.0, 0.0, 1.0, 0.833333333333, 8.0, -0.04, 0.0, 3.6, 0.6, 1.2, 3.6, 0.0, 1.0, 1.0, 0.0, 0.0, 0.833333333333, 0.166666666667)
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    uniform = ace_profile(["a", "b", "c", "d"])
    assert uniform["ace"] == (4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, -4.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0)


def test_closure_report_identifier_ace_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
