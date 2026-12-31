"""Static parity contract (#5805): scripts/config_check.py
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'Exception',
 'I',
 'Match',
 'OSError',
 'ValueError',
 '__doc__',
 '__file__',
 '__name__',
 'abs',
 'argparse',
 'bool',
 'dataclass',
 'default_factory',
 'description',
 'encoding',
 'ensure_ascii',
 'exit',
 'field',
 'fromstring',
 'indent',
 'isfinite',
 'len',
 'math',
 'parse_args',
 'resolve',
 'search',
 'splitlines',
 'strict',
 'strip',
 'sys']
EXPECTED_INCIDENCE = (10,
 (55, 55, 54, 54, 54, 54, 54, 54, 54, 54),
 (79, 33, 11, 4, 3, 0, 2, 0, 0, 0),
 (0.598484848485,
  0.25,
  0.083333333333,
  0.030303030303,
  0.022727272727,
  0.0,
  0.015151515152,
  0.0,
  0.0,
  0.0),
 (0.598484848485,
  0.848484848485,
  0.931818181818,
  0.962121212121,
  0.984848484848,
  0.984848484848,
  1.0,
  1.0,
  1.0,
  1.0),
 1.689393939394,
 1.0,
 1.13573214777,
 0.598484848485,
 0.0)
EXPECTED_UNSEEN = ((31, 32, 19, 8, 13, 7, 6, 3, 6, 0),
 (31.0, -1.0, 18.0, 10.0, 23.0, 16.0, 22.0, 19.0, 25.0, 25.0),
 (163.0, 131.0, 150.0, 142.0, 155.0, 148.0, 154.0, 151.0, 157.0, 157.0),
 28.0,
 13.046875,
 17.89306640625,
 24.358471870422)
EXPECTED_EFRON_THISTED = (31,
 32,
 28.0,
 13.046875,
 17.89306640625,
 24.358471870422,
 149.89306640625,
 17.89306640625,
 0.880627791297,
 0.119372208703,
 0.234848484848,
 0.242424242424,
 0.96875,
 5.009922149244,
 2.884413286201,
 ((5, 13.046875, 145.046875),
  (10, 17.89306640625, 149.89306640625),
  (20, 24.358471870422, 156.358471870422)))
EXPECTED_EFRON_THISTED_PAIRWISE = [('et', 'euler20', -6.465405464172, 0.958650110948),
 ('et', 'alt', -10.10693359375, 0.936831665039),
 ('et', 'v', 17.89306640625, 1.135553533381),
 ('euler20', 'alt', -3.641528129578, 0.97724044919),
 ('euler20', 'v', 24.358471870422, 1.184533877806),
 ('alt', 'v', 28.0, 1.212121212121)]
EXPECTED_COMPARATORS = (230.539644970414,
 203.1,
 242.833333333333,
 163.4267955287,
 151.601829268293,
 147.015625,
 146.090909090909,
 0.942804428044,
 20.809287482061,
 5.669885490556,
 0.243542435424)
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', -80.646578564164, 0.65018347029),
 ('jackknife1', -53.20693359375, 0.738025930114),
 ('jackknife2', -92.940266927083, 0.617267260424),
 ('bootstrap', -13.53372912245, 0.917187820524),
 ('ace10', -1.708762862043, 0.988728613169),
 ('chao1', 2.87744140625, 1.019572350941),
 ('chao1_bc', 3.802157315341, 1.026025967933),
 ('good_turing', 148.950261978206, 158.986383546355),
 ('margalef', 129.083778924189, 7.203181105334),
 ('menhinick', 144.223180915694, 26.436700821546),
 ('ttr', 149.649523970826, 615.47001509233)]
EXPECTED_SHARES = (0.234848484848,
 0.242424242424,
 0.765151515152,
 0.057195571956,
 0.118081180812)
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  0.234848484848,
  0.057195571956),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  0.477272727273,
  0.175276752768),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  0.621212121212,
  0.280442804428),
 (4, 8, 0.060606060606, 0.059040590406, 0.681818181818, 0.339483394834),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  0.780303030303,
  0.459409594096),
 (6, 7, 0.05303030303, 0.077490774908, 0.833333333333, 0.536900369004),
 (7, 6, 0.045454545455, 0.077490774908, 0.878787878788, 0.614391143911),
 (8, 3, 0.022727272727, 0.044280442804, 0.901515151515, 0.658671586716),
 (9, 6, 0.045454545455, 0.09963099631, 0.94696969697, 0.758302583026),
 (10, 0, 0.0, 0.0, 0.94696969697, 0.758302583026),
 ('gt10', 7, 0.05303030303, 0.241697416974, 1.0, 1.0)]
EXPECTED_ELIGIBLE = (69,
 (-1.271314538043, -1.2744140625, -1.96728515625, -0.11328125),
 (0.991518523381, 0.991497845144, 0.986875409227, 0.999244252902),
 (-0.56784986413, -0.7744140625, -1.96142578125, 1.85400390625),
 [(45,
   ['ParseError',
    'Path',
    'Report',
    'add_argument',
    'all',
    'args',
    'book',
    'book_seeds',
    'caps',
    'close',
    'default',
    'defaults',
    'dict',
    'doc',
    'doc_seeds',
    'efforts',
    'elem',
    'exc',
    'get',
    'group',
    'help',
    'high',
    'low',
    'match',
    'object',
    'overrides',
    'parser',
    'path',
    'print',
    're',
    'readme',
    'root',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'sorted',
    'suction',
    'tag',
    'track_bounds',
    'type',
    'value',
    'values',
    'world']),
  (24,
   ['TOL',
    'add',
    'belt_default',
    'bounds',
    'c',
    'check',
    'checks',
    'failed',
    'failures',
    'float',
    'floats',
    'int',
    'json',
    'list',
    'plugin',
    'read_text',
    'report',
    'seed_default',
    'seeds_match',
    'self',
    'str',
    'text',
    'torque',
    'warnings']),
  (0, []),
  (0, []),
  (0, [])],
 [('report', 27, 5, -1.0, 0.993328577339, 0.0),
  ('float', 22, 7, -1.0, 0.993328577339, 0.0),
  ('str', 21, 7, -1.0, 0.993328577339, 0.0),
  ('text', 19, 3, -1.0, 0.993328577339, 0.0),
  ('add', 17, 4, -1.0, 0.993328577339, 0.0),
  ('int', 14, 5, -1.0, 0.993328577339, 0.0),
  ('group', 11, 2, -1.00048828125, 0.993325319808, -0.00634765625),
  ('ParseError', 9, 4, -1.03271484375, 0.993110322789, -0.14599609375),
  ('Path', 9, 3, -1.03271484375, 0.993110322789, -0.14599609375),
  ('args', 9, 2, -1.03271484375, 0.993110322789, -0.14599609375)],
 [('Report', 3, 2, -1.96728515625, 0.986875409227, -1.96142578125),
  ('all', 3, 2, -1.96728515625, 0.986875409227, -1.96142578125),
  ('book_seeds', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('defaults', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('help', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('high', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('low', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('match', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125),
  ('object', 3, 2, -1.96728515625, 0.986875409227, -1.96142578125),
  ('path', 3, 1, -1.96728515625, 0.986875409227, -1.96142578125)],
 [('ParseError',
   9,
   0.016605166052,
   4,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('Path',
   9,
   0.016605166052,
   3,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('Report',
   3,
   0.005535055351,
   2,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('TOL',
   4,
   0.007380073801,
   3,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('add',
   17,
   0.031365313653,
   4,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('add_argument',
   7,
   0.012915129151,
   1,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('all',
   3,
   0.005535055351,
   2,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('args',
   9,
   0.016605166052,
   2,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('belt_default',
   8,
   0.014760147601,
   1,
   150.28076171875,
   0.3876953125,
   1.002586479294,
   149.00634765625,
   -0.88671875,
   0.994084324437),
  ('book',
   7,
   0.012915129151,
   2,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('book_seeds',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('bounds',
   6,
   0.011070110701,
   1,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('c',
   6,
   0.011070110701,
   2,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('caps',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('check',
   4,
   0.007380073801,
   1,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('checks',
   6,
   0.011070110701,
   2,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('close',
   5,
   0.009225092251,
   3,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('default',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('defaults',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('dict',
   5,
   0.009225092251,
   4,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('doc',
   7,
   0.012915129151,
   2,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('doc_seeds',
   5,
   0.009225092251,
   2,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('efforts',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('elem',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('exc',
   7,
   0.012915129151,
   3,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('failed',
   4,
   0.007380073801,
   1,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('failures',
   4,
   0.007380073801,
   2,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('float',
   22,
   0.040590405904,
   7,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('floats',
   4,
   0.007380073801,
   2,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('get',
   5,
   0.009225092251,
   2,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('group',
   11,
   0.020295202952,
   2,
   149.88671875,
   -0.00634765625,
   0.999957652102,
   148.892578125,
   -1.00048828125,
   0.993325319808),
  ('help',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('high',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('int',
   14,
   0.025830258303,
   5,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('json',
   4,
   0.007380073801,
   1,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('list',
   8,
   0.014760147601,
   4,
   150.28076171875,
   0.3876953125,
   1.002586479294,
   149.00634765625,
   -0.88671875,
   0.994084324437),
  ('low',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('match',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('object',
   3,
   0.005535055351,
   2,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('overrides',
   7,
   0.012915129151,
   3,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('parser',
   9,
   0.016605166052,
   2,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('path',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('plugin',
   4,
   0.007380073801,
   2,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('print',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('re',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('read_text',
   6,
   0.011070110701,
   2,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('readme',
   3,
   0.005535055351,
   3,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('report',
   27,
   0.049815498155,
   5,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('root',
   9,
   0.016605166052,
   5,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('run_sh',
   3,
   0.005535055351,
   3,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('runbook',
   3,
   0.005535055351,
   3,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('sdf',
   5,
   0.009225092251,
   3,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('sdf_seeds',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('search_one',
   9,
   0.016605166052,
   2,
   149.7470703125,
   -0.14599609375,
   0.999025998352,
   148.8603515625,
   -1.03271484375,
   0.993110322789),
  ('seed_default',
   8,
   0.014760147601,
   2,
   150.28076171875,
   0.3876953125,
   1.002586479294,
   149.00634765625,
   -0.88671875,
   0.994084324437),
  ('seeds_match',
   6,
   0.011070110701,
   1,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('self',
   6,
   0.011070110701,
   1,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('sorted',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('str',
   21,
   0.038745387454,
   7,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('suction',
   7,
   0.012915129151,
   2,
   149.11865234375,
   -0.7744140625,
   0.994833556474,
   148.61865234375,
   -1.2744140625,
   0.991497845144),
  ('tag',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('text',
   19,
   0.035055350554,
   3,
   149.89306640625,
   0.0,
   1.0,
   148.89306640625,
   -1.0,
   0.993328577339),
  ('torque',
   6,
   0.011070110701,
   2,
   151.11865234375,
   1.2255859375,
   1.008176401797,
   149.39306640625,
   -0.5,
   0.996664288669),
  ('track_bounds',
   3,
   0.005535055351,
   2,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('type',
   5,
   0.009225092251,
   1,
   148.28076171875,
   -1.6123046875,
   0.989243633971,
   148.16748046875,
   -1.7255859375,
   0.988487886872),
  ('value',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('values',
   3,
   0.005535055351,
   1,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227),
  ('warnings',
   4,
   0.007380073801,
   2,
   151.7470703125,
   1.85400390625,
   1.012368843674,
   149.77978515625,
   -0.11328125,
   0.999244252902),
  ('world',
   3,
   0.005535055351,
   3,
   147.931640625,
   -1.96142578125,
   0.986914499594,
   147.92578125,
   -1.96728515625,
   0.986875409227)])
EXPECTED_SUMMARY = [0.243542435424, 4.106060606061, 3.0, 4.26624804248]
EXPECTED_BANDS = {'above_mean': ['ParseError',
                'Path',
                'add',
                'add_argument',
                'args',
                'belt_default',
                'book',
                'bounds',
                'c',
                'caps',
                'checks',
                'close',
                'default',
                'dict',
                'doc',
                'doc_seeds',
                'efforts',
                'elem',
                'exc',
                'float',
                'get',
                'group',
                'int',
                'list',
                'overrides',
                'parser',
                'print',
                'read_text',
                'report',
                'root',
                'sdf',
                'sdf_seeds',
                'search_one',
                'seed_default',
                'seeds_match',
                'self',
                'str',
                'suction',
                'tag',
                'text',
                'torque',
                'type'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'ET',
                'Exception',
                'I',
                'Match',
                'OSError',
                'Report',
                'TOL',
                'ValueError',
                '__doc__',
                '__file__',
                '__name__',
                'a',
                'abs',
                'action',
                'all',
                'append',
                'argparse',
                'argv',
                'b',
                'belt',
                'belt_mm',
                'book_seeds',
                'bool',
                'check',
                'dataclass',
                'default_factory',
                'defaults',
                'description',
                'detail',
                'dumps',
                'e',
                'encoding',
                'ensure_ascii',
                'exit',
                'failed',
                'failures',
                'field',
                'findtext',
                'flags',
                'floats',
                'fromstring',
                'help',
                'high',
                'indent',
                'isfinite',
                'iter',
                'json',
                'len',
                'low',
                'main',
                'match',
                'math',
                'name',
                'object',
                'parent',
                'parse_args',
                'parse_readme',
                'parse_run_sh',
                'parse_runbook',
                'parse_world',
                'path',
                'pattern',
                'plugin',
                'property',
                're',
                'readme',
                'resolve',
                'run_checks',
                'run_sh',
                'runbook',
                's',
                'search',
                'seed',
                'seed_values',
                'set',
                'sorted',
                'splitlines',
                'status',
                'strict',
                'strip',
                'sum',
                'sys',
                'track_bounds',
                'tuple',
                'value',
                'values',
                'warnings',
                'what',
                'world']}
EXPECTED_BAND_COUNTS = {'above_mean': 42, 'at_mean': 0, 'below_mean': 90}
EXPECTED_TOP_SHARES = [0.049815498155, 0.19557195572, 0.291512915129]
EXPECTED_TOP10 = [(1, 'report', 27),
 (2, 'float', 22),
 (3, 'str', 21),
 (4, 'text', 19),
 (5, 'add', 17),
 (6, 'int', 14),
 (7, 'group', 11),
 (8, 'ParseError', 9),
 (9, 'Path', 9),
 (10, 'args', 9)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'Exception', 1),
 (3, 'I', 1),
 (4, 'Match', 1),
 (5, 'OSError', 1),
 (6, 'ValueError', 1),
 (7, '__doc__', 1),
 (8, '__file__', 1),
 (9, '__name__', 1),
 (10, 'abs', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 31,
 2: 32,
 3: 19,
 4: 8,
 5: 13,
 6: 7,
 7: 6,
 8: 3,
 9: 6,
 11: 1,
 14: 1,
 17: 1,
 19: 1,
 21: 1,
 22: 1,
 27: 1}
EXPECTED_INCIDENCE_OF_INCIDENCES = {1: 79, 2: 33, 3: 11, 4: 4, 5: 3, 7: 2}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614")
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
            r"config_check identifier-efron-thisted",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-efron-thisted", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_efron_thisted_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_efron_thisted_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_efron_thisted_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_efron_thisted_incidence_exact():
    profile = et_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_config_check_identifier_efron_thisted_exact():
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


def test_config_check_identifier_efron_thisted_unseen_exact():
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


def test_config_check_identifier_efron_thisted_pairwise_exact():
    profile = et_profile(identifier_stream())
    assert profile["efron_thisted_pairwise"] == (
        EXPECTED_EFRON_THISTED_PAIRWISE)
    assert len(EXPECTED_EFRON_THISTED_PAIRWISE) == 6


def test_config_check_identifier_efron_thisted_comparators_exact():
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


def test_config_check_identifier_efron_thisted_spectrum_exact():
    profile = et_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_config_check_identifier_efron_thisted_eligible_exact():
    profile = et_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_efron_thisted_eligible_ids():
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


def test_config_check_identifier_efron_thisted_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_efron_thisted_summary_exact():
    profile = et_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_efron_thisted_bands_exact():
    profile = et_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_efron_thisted_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_efron_thisted_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_efron_thisted_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_efron_thisted_distribution():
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


def test_config_check_identifier_efron_thisted_probes():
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


def test_config_check_identifier_efron_thisted_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
