"""Static parity contract (#5745): scripts/config_check.py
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
EXPECTED_CHAO_BUNGE = (31,
 32,
 125,
 7,
 94,
 411,
 2007,
 0.631679897704,
 155.809547908232,
 23.809547908232,
 0.847188133026,
 0.152811866974,
 0.180375362941,
 5.048634414667,
 3.170086672844,
 0.51162157378,
 197.411534571778,
 65.411534571778,
 1.267005374331,
 ((3, 0.557219529086, 141.525866086686, 9.525866086686),
  (5, 0.608506314414, 147.322519083969, 15.322519083969),
  (10, 0.631679897704, 155.809547908232, 23.809547908232),
  (20, 0.586173154266, 170.186093881614, 38.186093881614)))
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
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 8.793922908232, 1.059816246798),
 ('chao1_bc', 9.718638817323, 1.066524596758),
 ('jackknife1', -7.133256519812, 0.956222328781),
 ('jackknife2', -6.195878014789, 0.961755120364),
 ('bootstrap', 6.909361199107, 1.046402636234),
 ('good_turing_coverage', 154.866743480188, 165.26179054063),
 ('coverage_implied', 15.801720119582, 1.112863118935),
 ('margalef', 135.000260426171, 7.48750037898),
 ('menhinick', 150.139662417676, 27.480193059941),
 ('ttr', 155.566005472808, 639.763446714105)]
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
 (-0.74740464721, -0.701402566403, -1.317232062975, -0.544194019225),
 (0.995203088275, 0.995498333858, 0.991545883544, 0.996507312764),
 (0.031220572324, 0.032787390651, -0.31410575054, 0.630884885449),
 ((6, ['ParseError', 'Path', 'args', 'parser', 'root', 'search_one']),
  (63,
   ['Report',
    'TOL',
    'add',
    'add_argument',
    'all',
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
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'report',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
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
  (0, [])),
 [('report', 27, -1.0, 0.993581908083, 0.0),
  ('float', 22, -1.0, 0.993581908083, 0.0),
  ('str', 21, -1.0, 0.993581908083, 0.0),
  ('text', 19, -1.0, 0.993581908083, 0.0),
  ('add', 17, -1.0, 0.993581908083, 0.0),
  ('int', 14, -1.0, 0.993581908083, 0.0),
  ('group', 11, -1.0, 0.993581908083, 0.630884885449),
  ('ParseError', 9, -1.317232062975, 0.991545883544, -0.31410575054),
  ('Path', 9, -1.317232062975, 0.991545883544, -0.31410575054),
  ('args', 9, -1.317232062975, 0.991545883544, -0.31410575054)],
 [('Report', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('all', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('book_seeds', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('defaults', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('help', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('high', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('low', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('match', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('object', 3, -0.701402566403, 0.995498333858, 0.206842442397),
  ('path', 3, -0.701402566403, 0.995498333858, 0.206842442397)],
 [('ParseError',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('Path',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('Report',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('TOL',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('add',
   17,
   0.031365313653,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('add_argument',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('all',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('args',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('belt_default',
   8,
   0.014760147601,
   155.582013766126,
   -0.227534142106,
   0.998539664962,
   154.823725728155,
   -0.985822180077,
   0.993672902635),
  ('book',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('book_seeds',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('bounds',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('c',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('caps',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('check',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('checks',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('close',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('default',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('defaults',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('dict',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('doc',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('doc_seeds',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('efforts',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('elem',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('exc',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('failed',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('failures',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('float',
   22,
   0.040590405904,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('floats',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('get',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('group',
   11,
   0.020295202952,
   156.440432793681,
   0.630884885449,
   1.004049077184,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('help',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('high',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('int',
   14,
   0.025830258303,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('json',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('list',
   8,
   0.014760147601,
   155.582013766126,
   -0.227534142106,
   0.998539664962,
   154.823725728155,
   -0.985822180077,
   0.993672902635),
  ('low',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('match',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('object',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('overrides',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('parser',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('path',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('plugin',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('print',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('re',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('read_text',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('readme',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('report',
   27,
   0.049815498155,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('root',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('run_sh',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('runbook',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('sdf',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('sdf_seeds',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('search_one',
   9,
   0.016605166052,
   155.495442157692,
   -0.31410575054,
   0.997984040421,
   154.492315845257,
   -1.317232062975,
   0.991545883544),
  ('seed_default',
   8,
   0.014760147601,
   155.582013766126,
   -0.227534142106,
   0.998539664962,
   154.823725728155,
   -0.985822180077,
   0.993672902635),
  ('seeds_match',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('self',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('sorted',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('str',
   21,
   0.038745387454,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('suction',
   7,
   0.012915129151,
   155.668686374499,
   -0.140861533733,
   0.999095937729,
   155.062662166644,
   -0.746885741588,
   0.995206418659),
  ('tag',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('text',
   19,
   0.035055350554,
   155.809547908232,
   0.0,
   1.0,
   154.809547908232,
   -1.0,
   0.993581908083),
  ('torque',
   6,
   0.011070110701,
   155.755460159663,
   -0.05408774857,
   0.999652859858,
   155.209601259182,
   -0.599946649051,
   0.996149487261),
  ('track_bounds',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('type',
   5,
   0.009225092251,
   155.842335298883,
   0.032787390651,
   1.000210432487,
   155.265353889007,
   -0.544194019225,
   0.996507312764),
  ('value',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('values',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858),
  ('warnings',
   4,
   0.007380073801,
   155.92931196984,
   0.119764061608,
   1.000768656756,
   155.231054191363,
   -0.578493716869,
   0.996287174152),
  ('world',
   3,
   0.005535055351,
   156.016390350629,
   0.206842442397,
   1.001327533808,
   155.108145341829,
   -0.701402566403,
   0.995498333858)])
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
        out += re.findall(r"config_check identifier-chao-bunge",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-bunge", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_chao_bunge_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_chao_bunge_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_config_check_identifier_chao_bunge_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_config_check_identifier_chao_bunge_core_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][:15] == (
        EXPECTED_CHAO_BUNGE[:15])


def test_config_check_identifier_chao_bunge_fit_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][15:19] == (
        EXPECTED_CHAO_BUNGE[15:19])


def test_config_check_identifier_chao_bunge_sensitivity():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][19:] == (
        EXPECTED_CHAO_BUNGE[19:])


def test_config_check_identifier_chao_bunge_comparators():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_config_check_identifier_chao_bunge_pairwise():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_config_check_identifier_chao_bunge_shares_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_config_check_identifier_chao_bunge_spectrum_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_config_check_identifier_chao_bunge_eligible_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_chao_bunge_eligible_ids():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_config_check_identifier_chao_bunge_eligible_order():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_config_check_identifier_chao_bunge_summary_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_config_check_identifier_chao_bunge_bands_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_config_check_identifier_chao_bunge_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_config_check_identifier_chao_bunge_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_config_check_identifier_chao_bunge_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_config_check_identifier_chao_bunge_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_config_check_identifier_chao_bunge_probes():
    empty = chao_bunge_profile([])
    assert empty["chao_bunge"][7:9] == (0.0, 0.0)
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    probe = chao_bunge_profile(["a", "a", "b"])
    assert probe["chao_bunge"][:9] == (
        1, 1, 2, 0, 1, 3, 5,
        round(1 - 5 / 9, 12), 2.25)
    singletons = chao_bunge_profile(["a", "b"])
    assert singletons["chao_bunge"][7:9] == (0.0, 2.0)


def test_config_check_identifier_chao_bunge_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
