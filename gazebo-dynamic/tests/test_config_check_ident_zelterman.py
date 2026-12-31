"""Static parity contract (#5715): scripts/config_check.py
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
EXPECTED_ZELTERMAN = (31,
 32,
 2.064516129032,
 0.873120330895,
 151.181910819505,
 19.181910819505,
 0.873120330895,
 0.126879669105,
 0.145317506208,
 5.018483819151,
 2.953967690119,
 1.032258064516,
 0.234848484848,
 0.242424242424,
 0.118081180812,
 0.057195571956,
 39.601364272527,
 40.878827636157,
 -8.601364272527,
 -8.878827636157,
 0.782801314285,
 0.782801314285,
 19.181910819505,
 -21.969378264107,
 -0.300010335398,
 ((152.660328842956, 1.478418023451, 1.009779066923),
  (149.734872121181, -1.447038698325, 0.990428493128),
  (149.821636209941, -1.360274609564, 0.991002398354),
  (152.660328842956, 1.478418023451, 1.009779066923)))
EXPECTED_COMPARATORS = (147.015625,
 146.090909090909,
 162.942804428044,
 162.005425923021,
 148.900186709126,
 0.942804428044,
 140.00782778865,
 20.809287482061,
 5.669885490556,
 0.243542435424)
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 4.166285819505, 1.028339068174),
 ('chao1_bc', 5.091001728596, 1.034848176114),
 ('jackknife1', -11.760893608539, 0.927821951698),
 ('jackknife2', -10.823515103516, 0.93319041605),
 ('bootstrap', 2.28172411038, 1.015323849894),
 ('good_turing_coverage', 150.239106391461, 160.353416172548),
 ('coverage_implied', 11.174083030855, 1.07981041637),
 ('margalef', 130.372623337445, 7.265117123776),
 ('menhinick', 145.512025328949, 26.664014832632),
 ('ttr', 150.938368384081, 620.762088364938)]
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
 (-1.145317506208, -1.145317506208, -1.145317506208, -1.145317506208),
 (0.992424242424, 0.992424242424, 0.992424242424, 0.992424242424),
 (-0.37456837075, 0.0, -1.360274609564, 0.0),
 ((69,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
    'add',
    'add_argument',
    'all',
    'args',
    'belt_default',
    'book',
    'book_seeds',
    'bounds',
    'c',
    'caps',
    'check',
    'checks',
    'close',
    'default',
    'defaults',
    'dict',
    'doc',
    'doc_seeds',
    'efforts',
    'elem',
    'exc',
    'failed',
    'failures',
    'float',
    'floats',
    'get',
    'group',
    'help',
    'high',
    'int',
    'json',
    'list',
    'low',
    'match',
    'object',
    'overrides',
    'parser',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'report',
    'root',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'seed_default',
    'seeds_match',
    'self',
    'sorted',
    'str',
    'suction',
    'tag',
    'text',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (0, []),
  (0, []),
  (0, []),
  (0, [])),
 [('report', 27, -1.145317506208, 0.992424242424, 0.0),
  ('float', 22, -1.145317506208, 0.992424242424, 0.0),
  ('str', 21, -1.145317506208, 0.992424242424, 0.0),
  ('text', 19, -1.145317506208, 0.992424242424, 0.0),
  ('add', 17, -1.145317506208, 0.992424242424, 0.0),
  ('int', 14, -1.145317506208, 0.992424242424, 0.0),
  ('group', 11, -1.145317506208, 0.992424242424, 0.0),
  ('ParseError', 9, -1.145317506208, 0.992424242424, 0.0),
  ('Path', 9, -1.145317506208, 0.992424242424, 0.0),
  ('args', 9, -1.145317506208, 0.992424242424, 0.0)],
 [('Report', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('all', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('book_seeds', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('defaults', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('help', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('high', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('low', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('match', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('object', 3, -1.145317506208, 0.992424242424, -1.360274609564),
  ('path', 3, -1.145317506208, 0.992424242424, -1.360274609564)],
 [('ParseError',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('Path',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('Report',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('TOL',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('add',
   17,
   0.031365313653,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('add_argument',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('all',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('args',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('belt_default',
   8,
   0.014760147601,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('book',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('book_seeds',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('bounds',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('c',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('caps',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('check',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('checks',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('close',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('default',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('defaults',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('dict',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('doc',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('doc_seeds',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('efforts',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('elem',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('exc',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('failed',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('failures',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('float',
   22,
   0.040590405904,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('floats',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('get',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('group',
   11,
   0.020295202952,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('help',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('high',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('int',
   14,
   0.025830258303,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('json',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('list',
   8,
   0.014760147601,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('low',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('match',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('object',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('overrides',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('parser',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('path',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('plugin',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('print',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('re',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('read_text',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('readme',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('report',
   27,
   0.049815498155,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('root',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('run_sh',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('runbook',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('sdf',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('sdf_seeds',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('search_one',
   9,
   0.016605166052,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('seed_default',
   8,
   0.014760147601,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('seeds_match',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('self',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('sorted',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('str',
   21,
   0.038745387454,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('suction',
   7,
   0.012915129151,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('tag',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('text',
   19,
   0.035055350554,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('torque',
   6,
   0.011070110701,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('track_bounds',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('type',
   5,
   0.009225092251,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('value',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('values',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('warnings',
   4,
   0.007380073801,
   151.181910819505,
   0.0,
   1.0,
   150.036593313297,
   -1.145317506208,
   0.992424242424),
  ('world',
   3,
   0.005535055351,
   149.821636209941,
   -1.360274609564,
   0.991002398354,
   150.036593313297,
   -1.145317506208,
   0.992424242424)])
EXPECTED_SUMMARY = [0.243542435424, 4.106060606061, 3.0, 4.26624804248]
EXPECTED_BANDS = {'above': ['ParseError',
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
 'equal': [],
 'below': ['ArgumentParser',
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
EXPECTED_BAND_COUNTS = {'above': 42, 'equal': 0, 'below': 90}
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
EXPECTED_FOF = {1: 31,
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
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_SHA256 = "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614"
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
        out += re.findall(r"config_check identifier-zelterman",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-zelterman", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_zelterman_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_zelterman_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_config_check_identifier_zelterman_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_config_check_identifier_zelterman_core_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][:16] == (
        EXPECTED_ZELTERMAN[:16])


def test_config_check_identifier_zelterman_fit_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][16:23] == (
        EXPECTED_ZELTERMAN[16:23])


def test_config_check_identifier_zelterman_sensitivity():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][23:] == (
        EXPECTED_ZELTERMAN[23:])


def test_config_check_identifier_zelterman_comparators():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_config_check_identifier_zelterman_pairwise():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_config_check_identifier_zelterman_shares_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_config_check_identifier_zelterman_spectrum_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_config_check_identifier_zelterman_eligible_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_zelterman_eligible_ids():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_config_check_identifier_zelterman_eligible_order():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_config_check_identifier_zelterman_summary_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_config_check_identifier_zelterman_bands_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_config_check_identifier_zelterman_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_config_check_identifier_zelterman_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_config_check_identifier_zelterman_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_config_check_identifier_zelterman_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_config_check_identifier_zelterman_probes():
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


def test_config_check_identifier_zelterman_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
