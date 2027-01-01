"""Static parity contract (#5625): scripts/config_check.py
identifier-chao1 richness-estimation profile vs documented
identifier-chao1 anchors.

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

Chao1 profile (20 values): V1, V2, r=V1/V2,
Chao1=V+V1**2/(2*V2) (0.0 if V2==0),
bias-corrected Chao1_bc=V+V1*(V1-1)/(2*(V2+1)),
unseen Chao1-V and Chao1_bc-V, ratios Chao1/V and
Chao1_bc/V, Good-Turing coverage 1-V1/N, unseen mass
V1/N, Chao (1987) variance
V2*(r**2/2+r**3+r**4/4) and its sqrt, log-normal
95% CI factor exp(1.96*sqrt(ln(1+var/unseen**2)))
with lower/upper V+unseen/factor, V+unseen*factor,
bias-corrected variance (Chao 2005)
V1(V1-1)/(2(V2+1))+V1(2V1-1)**2/(4(V2+1)**2)
+V1**2*V2*(V1-1)**2/(4(V2+1)**4) and its sqrt, and
bias-corrected log-normal lower/upper (each 0.0 /
V on zero denominator or non-positive unseen/var as
pinned in code), floats rounded to 12dp from raw.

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
share of sum f_i**2 (= p_i**2/lambda),
leave-one-occurrence-out Chao1 (one occurrence of
that identifier removed; f_i==3 raises V2 by one),
delta Chao1 minus leave-one-out Chao1, -log10(share of
lambda) (12dp). Aggregate count, mean/median/min/max
of share and of -log10(share); bands by raw share
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 by raw share.

Also TTR, mu, median, pop std, mean bands, top shares,
top/bottom-10, frequency-of-frequencies, first/last,
SHA-256 of ordered stream, documented
``identifier-chao1`` anchors in repo Markdown (exact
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
EXPECTED_CHAO1 = (31.0,
 32.0,
 0.96875,
 147.015625,
 146.090909090909,
 15.015625,
 14.090909090909,
 1.113754734848,
 1.106749311295,
 0.942804428044,
 0.057195571956,
 51.154304504395,
 7.152223745409,
 2.42610841992,
 138.189181355916,
 168.429534242863,
 46.40630762926,
 6.812217526567,
 137.738910642097,
 166.597806341814)
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  0.000105526886,
  0.006698357822,
  0.006698357822,
  0.001779155188),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  0.000435723914,
  0.027657735523,
  0.034356093345,
  0.001836547291),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  0.000582099917,
  0.03694900605,
  0.071305099395,
  0.001090449954),
 (4,
  8,
  0.060606060606,
  0.059040590406,
  0.000435723914,
  0.027657735523,
  0.098962834918,
  0.000459136823),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  0.001106330251,
  0.070224719101,
  0.169187554019,
  0.000746097337),
 (6,
  7,
  0.05303030303,
  0.077490774908,
  0.000857831457,
  0.054451166811,
  0.22363872083,
  0.00040174472),
 (7,
  6,
  0.045454545455,
  0.077490774908,
  0.001000803366,
  0.063526361279,
  0.287165082109,
  0.000344352617),
 (8,
  3,
  0.022727272727,
  0.044280442804,
  0.000653585872,
  0.041486603284,
  0.328651685393,
  0.000172176309),
 (9,
  6,
  0.045454545455,
  0.09963099631,
  0.001654389238,
  0.105012964564,
  0.433664649957,
  0.000344352617),
 (10, 0, 0.0, 0.0, 0.0, 0.0, 0.433664649957, 0.0),
 ('gt10',
  7,
  0.05303030303,
  0.241697416974,
  0.008922127967,
  0.566335350043,
  1.0,
  0.00040174472)]
EXPECTED_TOTAL_LAMBDA = 0.015754142781
EXPECTED_COVERAGE = (0.942804428044,
 0.057195571956,
 147.015625,
 146.090909090909,
 15.015625,
 14.090909090909,
 1.113754734848,
 1.106749311295)
EXPECTED_ELIGIBLE = (69,
 (0.013994839227, 0.005401901469, 0.001944684529, 0.157519446845),
 (2.195436978688, 2.267453341608, 0.802665821962, 2.71115084084),
 [(0, []),
  (47,
   ['Report',
    'TOL',
    'all',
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
    'doc_seeds',
    'efforts',
    'elem',
    'failed',
    'failures',
    'floats',
    'get',
    'help',
    'high',
    'json',
    'low',
    'match',
    'object',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'seeds_match',
    'self',
    'sorted',
    'tag',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (17,
   ['ParseError',
    'Path',
    'add_argument',
    'args',
    'belt_default',
    'book',
    'doc',
    'exc',
    'group',
    'int',
    'list',
    'overrides',
    'parser',
    'root',
    'search_one',
    'seed_default',
    'suction']),
  (5, ['add', 'float', 'report', 'str', 'text'])],
 [('report', 27, 0.157519446845, 0.802665821962),
  ('float', 22, 0.104580812446, 0.980547988635),
  ('str', 21, 0.095289541919, 1.020954760812),
  ('text', 19, 0.078003457217, 1.107886148374),
  ('add', 17, 0.062445980985, 1.204495507523),
  ('int', 14, 0.042350907519, 1.373137278923),
  ('group', 11, 0.026145203111, 1.582607979963),
  ('ParseError', 9, 0.017502160761, 1.756908331401),
  ('Path', 9, 0.017502160761, 1.756908331401),
  ('args', 9, 0.017502160761, 1.756908331401)],
 [('Report', 3, 0.001944684529, 2.71115084084),
  ('all', 3, 0.001944684529, 2.71115084084),
  ('book_seeds', 3, 0.001944684529, 2.71115084084),
  ('defaults', 3, 0.001944684529, 2.71115084084),
  ('help', 3, 0.001944684529, 2.71115084084),
  ('high', 3, 0.001944684529, 2.71115084084),
  ('low', 3, 0.001944684529, 2.71115084084),
  ('match', 3, 0.001944684529, 2.71115084084),
  ('object', 3, 0.001944684529, 2.71115084084),
  ('path', 3, 0.001944684529, 2.71115084084)],
 [('ParseError',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('Path',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('Report',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('TOL',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('add',
   17,
   0.031365313653,
   0.000983782901,
   0.062445980985,
   147.015625,
   0.0,
   1.204495507523),
  ('add_argument',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('all',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('args',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('belt_default',
   8,
   0.014760147601,
   0.000217861957,
   0.013828867761,
   147.015625,
   0.0,
   1.859213376296),
  ('book',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('book_seeds',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('bounds',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('c',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('caps',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('check',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('checks',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('close',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('default',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('defaults',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('dict',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('doc',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('doc_seeds',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('efforts',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('elem',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('exc',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('failed',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('failures',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('float',
   22,
   0.040590405904,
   0.001647581051,
   0.104580812446,
   147.015625,
   0.0,
   0.980547988635),
  ('floats',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('get',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('group',
   11,
   0.020295202952,
   0.000411895263,
   0.026145203111,
   147.015625,
   0.0,
   1.582607979963),
  ('help',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('high',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('int',
   14,
   0.025830258303,
   0.000667202244,
   0.042350907519,
   147.015625,
   0.0,
   1.373137278923),
  ('json',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('list',
   8,
   0.014760147601,
   0.000217861957,
   0.013828867761,
   147.015625,
   0.0,
   1.859213376296),
  ('low',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('match',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('object',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('overrides',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('parser',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('path',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('plugin',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('print',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('re',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('read_text',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('readme',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('report',
   27,
   0.049815498155,
   0.002481583856,
   0.157519446845,
   147.015625,
   0.0,
   0.802665821962),
  ('root',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('run_sh',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('runbook',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('sdf',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('sdf_seeds',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('search_one',
   9,
   0.016605166052,
   0.00027573154,
   0.017502160761,
   147.015625,
   0.0,
   1.756908331401),
  ('seed_default',
   8,
   0.014760147601,
   0.000217861957,
   0.013828867761,
   147.015625,
   0.0,
   1.859213376296),
  ('seeds_match',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('self',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('sorted',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('str',
   21,
   0.038745387454,
   0.001501205049,
   0.095289541919,
   147.015625,
   0.0,
   1.020954760812),
  ('suction',
   7,
   0.012915129151,
   0.000166800561,
   0.01058772688,
   147.015625,
   0.0,
   1.975197270251),
  ('tag',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('text',
   19,
   0.035055350554,
   0.001228877602,
   0.078003457217,
   147.015625,
   0.0,
   1.107886148374),
  ('torque',
   6,
   0.011070110701,
   0.000122547351,
   0.007778738116,
   147.015625,
   0.0,
   2.109090849512),
  ('track_bounds',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('type',
   5,
   0.009225092251,
   8.5102327e-05,
   0.005401901469,
   147.015625,
   0.0,
   2.267453341608),
  ('value',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('values',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084),
  ('warnings',
   4,
   0.007380073801,
   5.4465489e-05,
   0.00345721694,
   147.015625,
   0.0,
   2.461273367624),
  ('world',
   3,
   0.005535055351,
   3.0636838e-05,
   0.001944684529,
   146.560606060606,
   0.455018939394,
   2.71115084084)])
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


def chao1_values(total, distinct, v1, v2):
    if not total or not distinct:
        return (0.0,) * 20
    r = v1 / v2 if v2 else 0.0
    est = distinct + v1 ** 2 / (2 * v2) if v2 else 0.0
    est_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1))
    unseen = est - distinct if v2 else 0.0
    unseen_bc = est_bc - distinct
    var = (v2 * (0.5 * r ** 2 + r ** 3 + 0.25 * r ** 4)
           if v2 else 0.0)
    var_bc = (v1 * (v1 - 1) / (2 * (v2 + 1))
              + v1 * (2 * v1 - 1) ** 2 / (4 * (v2 + 1) ** 2)
              + v1 ** 2 * v2 * (v1 - 1) ** 2
              / (4 * (v2 + 1) ** 4))
    def ci(unseen_x, var_x):
        if unseen_x <= 0 or var_x <= 0:
            return 0.0, float(distinct), float(distinct)
        factor = math.exp(1.96 * math.sqrt(
            math.log(1.0 + var_x / unseen_x ** 2)))
        return (factor, distinct + unseen_x / factor,
                distinct + unseen_x * factor)
    factor, lower, upper = ci(unseen, var)
    _, lower_bc, upper_bc = ci(unseen_bc, var_bc)
    return tuple(rounded(float(x)) for x in [
        v1, v2, r, est, est_bc, unseen, unseen_bc,
        est / distinct if v2 else 0.0, est_bc / distinct,
        1.0 - v1 / total, v1 / total, var, math.sqrt(var),
        factor, lower, upper, var_bc, math.sqrt(var_bc),
        lower_bc, upper_bc])


def chao1_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    sumsq = sum(f ** 2 for f in freq.values())
    lam = (sumsq / total ** 2
           if total and distinct else 0.0)
    chao1 = chao1_values(total, distinct, v1, v2)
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
    est = (distinct + v1 ** 2 / (2 * v2)) if v2 else 0.0
    est_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1)) if distinct else 0.0
    coverage = (
        rounded(1.0 - v1 / total if total else 0.0),
        rounded(v1 / total if total else 0.0),
        rounded(float(est)),
        rounded(float(est_bc)),
        rounded(est - distinct),
        rounded(est_bc - distinct),
        rounded(est / distinct if distinct else 0.0),
        rounded(est_bc / distinct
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
        loo_v2 = v2 + (1 if f == 3 else 0)
        loo = chao1_values(total - 1, distinct, v1,
                           loo_v2)[3]
        est_all = chao1[3]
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
        "chao1": chao1,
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
            r"config_check identifier-chao1",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao1", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_chao1_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_chao1_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_chao1_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_chao1_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["chao1"] == EXPECTED_CHAO1
    assert len(EXPECTED_CHAO1) == 20

def test_config_check_identifier_chao1_relations():
    m = EXPECTED_CHAO1
    n, v = EXPECTED_TOTAL, EXPECTED_DISTINCT
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert m[0] == v1 and m[1] == v2
    assert abs(m[2] - v1 / v2) < 1e-9
    assert abs(m[3] - (v + v1 ** 2 / (2 * v2))) < 1e-9
    assert abs(m[4] - (v + v1 * (v1 - 1)
                       / (2 * (v2 + 1)))) < 1e-9
    assert abs(m[5] - (m[3] - v)) < 1e-9
    assert abs(m[6] - (m[4] - v)) < 1e-9
    assert abs(m[7] - m[3] / v) < 1e-9
    assert abs(m[8] - m[4] / v) < 1e-9
    assert abs(m[9] - (1.0 - v1 / n)) < 1e-9
    assert abs(m[10] - v1 / n) < 1e-9
    r = v1 / v2
    var = v2 * (0.5 * r ** 2 + r ** 3 + 0.25 * r ** 4)
    assert abs(m[11] - var) < 1e-6
    assert abs(m[12] ** 2 - m[11]) < 1e-6
    factor = math.exp(1.96 * math.sqrt(
        math.log(1.0 + var / m[5] ** 2)))
    assert abs(m[13] - factor) < 1e-9
    assert abs(m[14] - (v + m[5] / factor)) < 1e-6
    assert abs(m[15] - (v + m[5] * factor)) < 1e-6
    var_bc = (v1 * (v1 - 1) / (2 * (v2 + 1))
              + v1 * (2 * v1 - 1) ** 2
              / (4 * (v2 + 1) ** 2)
              + v1 ** 2 * v2 * (v1 - 1) ** 2
              / (4 * (v2 + 1) ** 4))
    assert abs(m[16] - var_bc) < 1e-6
    assert abs(m[17] ** 2 - m[16]) < 1e-6
    assert v <= m[14] <= m[3] <= m[15]
    assert v <= m[18] <= m[4] <= m[19]
    assert m[3] >= v and m[4] >= v


def test_config_check_identifier_chao1_spectrum_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_config_check_identifier_chao1_spectrum_relations():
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

def test_config_check_identifier_chao1_total_lambda():
    profile = chao1_profile(identifier_stream())
    assert profile["total_lambda"] == EXPECTED_TOTAL_LAMBDA
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9

def test_config_check_identifier_chao1_coverage_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_config_check_identifier_chao1_coverage_relations():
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


def test_config_check_identifier_chao1_eligible_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_chao1_eligible_ids():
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


def test_config_check_identifier_chao1_eligible_order():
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
        assert abs(entry[6] - (EXPECTED_CHAO1[3]
                               - entry[5])) < 1e-9


def test_config_check_identifier_chao1_summary_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_chao1_bands_exact():
    profile = chao1_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_chao1_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_chao1_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_chao1_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_chao1_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_chao1_probes():
    empty = chao1_profile([])
    assert empty["chao1"] == (0.0,) * 20
    assert empty["total_lambda"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = chao1_profile(["a"])
    assert single["chao1"] == (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.25, 0.5, 1.0, 1.0)
    assert single["coverage"][0] == 0.0
    assert single["coverage"][1] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = chao1_profile(["a", "b", "a"])
    assert trio["chao1"] == (1.0, 1.0, 1.0, 2.5, 2.0, 0.5, 0.0, 1.25, 1.0, 0.666666666667, 0.333333333333, 1.75, 1.322875655532, 16.88410585993, 2.029613649911, 10.442052929965, 0.0625, 0.25, 2.0, 2.0)
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["coverage"][0] == 0.666666666667
    assert trio["eligible"][0] == 0
    repeated = chao1_profile(["a"] * 10)
    assert repeated["chao1"] == (0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0)
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][4] == 1.0
    mixed = chao1_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["chao1"] == (1.0, 1.0, 1.0, 3.5, 3.0, 0.5, 0.0, 1.166666666667, 1.0, 0.833333333333, 0.166666666667, 1.75, 1.322875655532, 16.88410585993, 3.029613649911, 11.442052929965, 0.0625, 0.25, 3.0, 3.0)
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["coverage"][2] == 3.5
    uniform = chao1_profile(["a", "b", "c", "d"])
    assert uniform["chao1"] == (4.0, 0.0, 0.0, 0.0, 10.0, 0.0, 6.0, 0.0, 2.5, 0.0, 1.0, 0.0, 0.0, 0.0, 4.0, 4.0, 55.0, 7.416198487096, 4.908744232579, 43.615106989803)

def test_config_check_identifier_chao1_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
