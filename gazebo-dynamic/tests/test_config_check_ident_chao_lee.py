"""Static parity contract (#5835): scripts/config_check.py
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
EXPECTED_COVERAGE = ((31, 32, 19, 8, 13, 7, 6, 3, 6, 0),
 0.942804428044,
 0.057195571956,
 4086,
 0.950985889,
 0.950985889,
 0.975185053721)
EXPECTED_CHAO_LEE = (31,
 32,
 0.942804428044,
 0.057195571956,
 4086,
 0.950985889,
 0.950985889,
 0.975185053721,
 171.276839348301,
 39.276839348301,
 0.770682133686,
 0.229317866314,
 0.234848484848,
 0.242424242424,
 5.143281190984,
 (('cl', 171.276839348301, 39.276839348301),
  ('gamma0', 140.00782778865, 8.00782778865),
  ('uncapped', 171.276839348301, 39.276839348301)))
EXPECTED_CHAO_LEE_PAIRWISE = [('cl', 'gamma0', 31.269011559651, 1.223337595144),
 ('cl', 'uncapped', 0.0, 1.0),
 ('cl', 'v', 39.276839348301, 1.297551813245),
 ('gamma0', 'uncapped', -31.269011559651, 0.81743584434),
 ('gamma0', 'v', 8.00782778865, 1.060665362035),
 ('uncapped', 'v', 39.276839348301, 1.297551813245)]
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
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', -59.262805622113, 0.742938766),
 ('jackknife1', -31.823160651699, 0.843312847604),
 ('jackknife2', -71.556493985033, 0.705326723466),
 ('bootstrap', 7.850043819601, 1.048034006873),
 ('ace10', 19.675010080008, 1.129780822401),
 ('chao1', 24.261214348301, 1.165024733584),
 ('chao1_bc', 25.185930257392, 1.172399024786),
 ('good_turing', 170.334034920257, 181.667410815615),
 ('margalef', 150.46755186624, 8.230788271629),
 ('menhinick', 165.606953857745, 30.208165514735),
 ('ttr', 171.033296912876, 703.273082778629)]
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
 (-0.770615502382, -0.539005533303, -6.093619992284, -0.295050555236),
 (0.995500760609, 0.996853015648, 0.964422393504, 0.998277347034),
 (0.091356295515, 0.137955645078, -0.555552321943, 0.201001823898),
 [(5, ['add', 'float', 'report', 'str', 'text']),
  (64,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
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
    'suction',
    'tag',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (0, []),
  (0, []),
  (0, [])],
 [('report', 27, 5, -6.093619992284, 0.964422393504, -0.555552321943),
  ('float', 22, 7, -3.272270205337, 0.980894847092, -0.397936874893),
  ('str', 21, 7, -2.825127353299, 0.983505491087, -0.366413785483),
  ('text', 19, 3, -2.044276173216, 0.988064491492, -0.303367606663),
  ('add', 17, 4, -1.411686256134, 0.991757868364, -0.240321427843),
  ('int', 14, 5, -0.733143512498, 0.99571954086, -0.145752159613),
  ('group', 11, 2, -0.368834699244, 0.997846558235, -0.051182891383),
  ('ParseError', 9, 4, -0.295050555236, 0.998277347034, 0.011863287438),
  ('Path', 9, 3, -0.295050555236, 0.998277347034, 0.011863287438),
  ('args', 9, 2, -0.295050555236, 0.998277347034, 0.011863287438)],
 [('Report', 3, 2, -0.850599443776, 0.995033774286, 0.201001823898),
  ('all', 3, 2, -0.850599443776, 0.995033774286, 0.201001823898),
  ('book_seeds', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('defaults', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('help', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('high', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('low', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('match', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898),
  ('object', 3, 2, -0.850599443776, 0.995033774286, 0.201001823898),
  ('path', 3, 1, -0.850599443776, 0.995033774286, 0.201001823898)],
 [('ParseError',
   9,
   0.016605166052,
   4,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('Path',
   9,
   0.016605166052,
   3,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('Report',
   3,
   0.005535055351,
   2,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('TOL',
   4,
   0.007380073801,
   3,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('add',
   17,
   0.031365313653,
   4,
   171.036517920458,
   -0.240321427843,
   0.9985968831,
   169.865153092167,
   -1.411686256134,
   0.991757868364),
  ('add_argument',
   7,
   0.012915129151,
   1,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('all',
   3,
   0.005535055351,
   2,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('args',
   9,
   0.016605166052,
   2,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('belt_default',
   8,
   0.014760147601,
   1,
   171.320225725148,
   0.043386376848,
   1.000253311405,
   170.969155729445,
   -0.307683618856,
   0.99820358888),
  ('book',
   7,
   0.012915129151,
   2,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('book_seeds',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('bounds',
   6,
   0.011070110701,
   1,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('c',
   6,
   0.011070110701,
   2,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('caps',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('check',
   4,
   0.007380073801,
   1,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('checks',
   6,
   0.011070110701,
   2,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('close',
   5,
   0.009225092251,
   3,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('default',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('defaults',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('dict',
   5,
   0.009225092251,
   4,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('doc',
   7,
   0.012915129151,
   2,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('doc_seeds',
   5,
   0.009225092251,
   2,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('efforts',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('elem',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('exc',
   7,
   0.012915129151,
   3,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('failed',
   4,
   0.007380073801,
   1,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('failures',
   4,
   0.007380073801,
   2,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('float',
   22,
   0.040590405904,
   7,
   170.878902473408,
   -0.397936874893,
   0.997676645153,
   168.004569142964,
   -3.272270205337,
   0.980894847092),
  ('floats',
   4,
   0.007380073801,
   2,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('get',
   5,
   0.009225092251,
   2,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('group',
   11,
   0.020295202952,
   2,
   171.225656456918,
   -0.051182891383,
   0.999701168637,
   170.908004649057,
   -0.368834699244,
   0.997846558235),
  ('help',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('high',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('int',
   14,
   0.025830258303,
   5,
   171.131087188688,
   -0.145752159613,
   0.999149025868,
   170.543695835803,
   -0.733143512498,
   0.99571954086),
  ('json',
   4,
   0.007380073801,
   1,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('list',
   8,
   0.014760147601,
   4,
   171.320225725148,
   0.043386376848,
   1.000253311405,
   170.969155729445,
   -0.307683618856,
   0.99820358888),
  ('low',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('match',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('object',
   3,
   0.005535055351,
   2,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('overrides',
   7,
   0.012915129151,
   3,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('parser',
   9,
   0.016605166052,
   2,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('path',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('plugin',
   4,
   0.007380073801,
   2,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('print',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('re',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('read_text',
   6,
   0.011070110701,
   2,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('readme',
   3,
   0.005535055351,
   3,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('report',
   27,
   0.049815498155,
   5,
   170.721287026357,
   -0.555552321943,
   0.996756407206,
   165.183219356017,
   -6.093619992284,
   0.964422393504),
  ('root',
   9,
   0.016605166052,
   5,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('run_sh',
   3,
   0.005535055351,
   3,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('runbook',
   3,
   0.005535055351,
   3,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('sdf',
   5,
   0.009225092251,
   3,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('sdf_seeds',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('search_one',
   9,
   0.016605166052,
   2,
   171.288702635738,
   0.011863287438,
   1.000069263816,
   170.981788793065,
   -0.295050555236,
   0.998277347034),
  ('seed_default',
   8,
   0.014760147601,
   2,
   171.320225725148,
   0.043386376848,
   1.000253311405,
   170.969155729445,
   -0.307683618856,
   0.99820358888),
  ('seeds_match',
   6,
   0.011070110701,
   1,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('self',
   6,
   0.011070110701,
   1,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('sorted',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('str',
   21,
   0.038745387454,
   7,
   170.910425562818,
   -0.366413785483,
   0.997860692742,
   168.451711995002,
   -2.825127353299,
   0.983505491087),
  ('suction',
   7,
   0.012915129151,
   2,
   171.351748814558,
   0.074909466258,
   1.000437358995,
   170.924028761525,
   -0.352810586775,
   0.997940115032),
  ('tag',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('text',
   19,
   0.035055350554,
   3,
   170.973471741638,
   -0.303367606663,
   0.998228787921,
   169.232563175085,
   -2.044276173216,
   0.988064491492),
  ('torque',
   6,
   0.011070110701,
   2,
   171.383271903969,
   0.106432555668,
   1.000621406584,
   170.846794210207,
   -0.430045138094,
   0.997489181026),
  ('track_bounds',
   3,
   0.005535055351,
   2,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('type',
   5,
   0.009225092251,
   1,
   171.414794993379,
   0.137955645078,
   1.000805454174,
   170.737833814998,
   -0.539005533303,
   0.996853015648),
  ('value',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('values',
   3,
   0.005535055351,
   1,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286),
  ('warnings',
   4,
   0.007380073801,
   2,
   171.446318082789,
   0.169478734488,
   1.000989501763,
   170.597524794253,
   -0.679314554048,
   0.996033821288),
  ('world',
   3,
   0.005535055351,
   3,
   171.477841172199,
   0.201001823898,
   1.001173549352,
   170.426239904524,
   -0.850599443776,
   0.995033774286)])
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
            r"config_check identifier-chao-lee",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-lee", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_chao_lee_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_chao_lee_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_chao_lee_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_chao_lee_incidence_exact():
    profile = cl_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_config_check_identifier_chao_lee_exact():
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


def test_config_check_identifier_chao_lee_coverage_exact():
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


def test_config_check_identifier_chao_lee_pairwise_exact():
    profile = cl_profile(identifier_stream())
    assert profile["chao_lee_pairwise"] == (
        EXPECTED_CHAO_LEE_PAIRWISE)
    assert len(EXPECTED_CHAO_LEE_PAIRWISE) == 6


def test_config_check_identifier_chao_lee_comparators_exact():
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


def test_config_check_identifier_chao_lee_spectrum_exact():
    profile = cl_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_config_check_identifier_chao_lee_eligible_exact():
    profile = cl_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_chao_lee_eligible_ids():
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


def test_config_check_identifier_chao_lee_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_chao_lee_summary_exact():
    profile = cl_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_chao_lee_bands_exact():
    profile = cl_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_chao_lee_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_chao_lee_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_chao_lee_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_chao_lee_distribution():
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


def test_config_check_identifier_chao_lee_probes():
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


def test_config_check_identifier_chao_lee_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
