"""Static parity contract (#5865): scripts/config_check.py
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
 0.942804428044,
 4.50586716263,
 4.679708153448,
 107.73862483653)
EXPECTED_CHAO_SHEN = (31,
 32,
 0.942804428044,
 0.057195571956,
 0.942804428044,
 4.50586716263,
 4.626715871117,
 6.751391745788,
 4.679708153448,
 0.173840990819,
 1.038581028811,
 107.73862483653,
 0.234848484848,
 0.242424242424,
 0.958406305978,
 (('cs', 4.679708153448, 0.173840990819),
  ('plugin', 4.50586716263, 0.0),
  ('mm', 4.626715871117, 0.120848708487),
  ('bits', 6.751391745788, 2.245524583158)))
EXPECTED_CHAO_SHEN_PAIRWISE = [('cs', 'plugin', 0.173840990819, 1.038581028811),
 ('cs', 'mm', 0.052992282332, 1.01145354152),
 ('cs', 'bits', -2.071683592339, 0.69314718056),
 ('plugin', 'mm', -0.120848708487, 0.973880239925),
 ('plugin', 'bits', -2.245524583158, 0.667398268726),
 ('mm', 'bits', -2.124675874671, 0.685298090428)]
EXPECTED_COMPARATORS = (4.50586716263,
 4.626715871117,
 4.667123473497,
 4.697006524822,
 4.150651914566,
 2.999429135435,
 4.882801922586,
 4.152097950722,
 0.922803593934,
 90.54682884061,
 0.942804428044)
EXPECTED_COMPARATOR_PAIRWISE = [('plugin', 0.173840990819, 1.038581028811),
 ('miller_madow', 0.052992282332, 1.01145354152),
 ('jackknife', 0.012584679951, 1.002696453184),
 ('renyi05', -0.017298371374, 0.99631714981),
 ('renyi2', 0.529056238883, 1.127463408104),
 ('min_entropy', 1.680279018013, 1.560199605372),
 ('hartley', -0.203093769138, 0.958406305978),
 ('brillouin', 0.527610202727, 1.127070750495),
 ('pielou', 3.756904559515, 5.071185444239),
 ('effective', -85.867120687162, 0.051682739345),
 ('coverage', 3.736903725404, 4.963604342796)]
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
 (-0.007075949203, -0.00943398212, -0.009827534088, 0.033199329668),
 (0.99848795075, 0.99798406614, 0.997899968595, 1.007094316265),
 (0.000596931449, 0.000519008126, 0.000187225459, 0.002841624862),
 [(0, []),
  (0, []),
  (63,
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
  (2, ['add', 'int']),
  (4, ['float', 'report', 'str', 'text'])],
 [('report', 27, 5, 0.033199329668, 1.007094316265, 0.002841624862),
  ('float', 22, 7, 0.018471396105, 1.003947125654, 0.00247722644),
  ('str', 21, 7, 0.015800801054, 1.003376450098, 0.002394218517),
  ('text', 19, 3, 0.010759971334, 1.002299282558, 0.002215304904),
  ('add', 17, 4, 0.006146807321, 1.001313502278, 0.002015900537),
  ('int', 14, 5, 0.000119065568, 1.000025442947, 0.001666296178),
  ('group', 11, 2, -0.004667751491, 0.999002555002, 0.001230984827),
  ('ParseError', 9, 4, -0.007037562489, 0.998496153551, 0.000876739167),
  ('Path', 9, 3, -0.007037562489, 0.998496153551, 0.000876739167),
  ('args', 9, 2, -0.007037562489, 0.998496153551, 0.000876739167)],
 [('Report', 3, 2, -0.009827534088, 0.997899968595, 0.000519008126),
  ('all', 3, 2, -0.009827534088, 0.997899968595, 0.000519008126),
  ('book_seeds', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('defaults', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('help', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('high', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('low', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('match', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126),
  ('object', 3, 2, -0.009827534088, 0.997899968595, 0.000519008126),
  ('path', 3, 1, -0.009827534088, 0.997899968595, 0.000519008126)],
 [('ParseError',
   9,
   0.016605166052,
   4,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('Path',
   9,
   0.016605166052,
   3,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('Report',
   3,
   0.005535055351,
   2,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('TOL',
   4,
   0.007380073801,
   3,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('add',
   17,
   0.031365313653,
   4,
   4.681724053986,
   0.002015900537,
   1.000430774841,
   4.685854960769,
   0.006146807321,
   1.001313502278),
  ('add_argument',
   7,
   0.012915129151,
   1,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('all',
   3,
   0.005535055351,
   2,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('args',
   9,
   0.016605166052,
   2,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('belt_default',
   8,
   0.014760147601,
   1,
   4.680389514475,
   0.000681361027,
   1.000145599043,
   4.671769286614,
   -0.007938866835,
   0.998303555142),
  ('book',
   7,
   0.012915129151,
   2,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('book_seeds',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('bounds',
   6,
   0.011070110701,
   1,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('c',
   6,
   0.011070110701,
   2,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('caps',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('check',
   4,
   0.007380073801,
   1,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('checks',
   6,
   0.011070110701,
   2,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('close',
   5,
   0.009225092251,
   3,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('default',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('defaults',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('dict',
   5,
   0.009225092251,
   4,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('doc',
   7,
   0.012915129151,
   2,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('doc_seeds',
   5,
   0.009225092251,
   2,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('efforts',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('elem',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('exc',
   7,
   0.012915129151,
   3,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('failed',
   4,
   0.007380073801,
   1,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('failures',
   4,
   0.007380073801,
   2,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('float',
   22,
   0.040590405904,
   7,
   4.682185379888,
   0.00247722644,
   1.0005293549,
   4.698179549553,
   0.018471396105,
   1.003947125654),
  ('floats',
   4,
   0.007380073801,
   2,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('get',
   5,
   0.009225092251,
   2,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('group',
   11,
   0.020295202952,
   2,
   4.680939138276,
   0.001230984827,
   1.00026304735,
   4.675040401957,
   -0.004667751491,
   0.999002555002),
  ('help',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('high',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('int',
   14,
   0.025830258303,
   5,
   4.681374449626,
   0.001666296178,
   1.000356068396,
   4.679827219016,
   0.000119065568,
   1.000025442947),
  ('json',
   4,
   0.007380073801,
   1,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('list',
   8,
   0.014760147601,
   4,
   4.680389514475,
   0.000681361027,
   1.000145599043,
   4.671769286614,
   -0.007938866835,
   0.998303555142),
  ('low',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('match',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('object',
   3,
   0.005535055351,
   2,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('overrides',
   7,
   0.012915129151,
   3,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('parser',
   9,
   0.016605166052,
   2,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('path',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('plugin',
   4,
   0.007380073801,
   2,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('print',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('re',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('read_text',
   6,
   0.011070110701,
   2,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('readme',
   3,
   0.005535055351,
   3,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('report',
   27,
   0.049815498155,
   5,
   4.68254977831,
   0.002841624862,
   1.000607222666,
   4.712907483116,
   0.033199329668,
   1.007094316265),
  ('root',
   9,
   0.016605166052,
   5,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('run_sh',
   3,
   0.005535055351,
   3,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('runbook',
   3,
   0.005535055351,
   3,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('sdf',
   5,
   0.009225092251,
   3,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('sdf_seeds',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('search_one',
   9,
   0.016605166052,
   2,
   4.680584892616,
   0.000876739167,
   1.000187349112,
   4.67267059096,
   -0.007037562489,
   0.998496153551),
  ('seed_default',
   8,
   0.014760147601,
   2,
   4.680389514475,
   0.000681361027,
   1.000145599043,
   4.671769286614,
   -0.007938866835,
   0.998303555142),
  ('seeds_match',
   6,
   0.011070110701,
   1,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('self',
   6,
   0.011070110701,
   1,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('sorted',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('str',
   21,
   0.038745387454,
   7,
   4.682102371965,
   0.002394218517,
   1.000511617058,
   4.695508954502,
   0.015800801054,
   1.003376450098),
  ('suction',
   7,
   0.012915129151,
   2,
   4.680191301978,
   0.00048314853,
   1.000103243304,
   4.671071846742,
   -0.008636306707,
   0.998154520234),
  ('tag',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('text',
   19,
   0.035055350554,
   3,
   4.681923458352,
   0.002215304904,
   1.000473385269,
   4.690468124783,
   0.010759971334,
   1.002299282558),
  ('torque',
   6,
   0.011070110701,
   2,
   4.680011661351,
   0.000303507903,
   1.00006485616,
   4.670580061204,
   -0.009128092244,
   0.998049431301),
  ('track_bounds',
   3,
   0.005535055351,
   2,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('type',
   5,
   0.009225092251,
   1,
   4.679895378908,
   0.000187225459,
   1.000040007935,
   4.670274171329,
   -0.00943398212,
   0.99798406614),
  ('value',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('values',
   3,
   0.005535055351,
   1,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595),
  ('warnings',
   4,
   0.007380073801,
   2,
   4.67992361142,
   0.000215457972,
   1.000046040899,
   4.670089561207,
   -0.009618592242,
   0.997944617073),
  ('world',
   3,
   0.005535055351,
   3,
   4.680227161574,
   0.000519008126,
   1.000110906088,
   4.669880619361,
   -0.009827534088,
   0.997899968595)])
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
            r"config_check identifier-chao-shen",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-shen", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_chao_shen_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_chao_shen_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_chao_shen_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_chao_shen_incidence_exact():
    profile = cs_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_config_check_identifier_chao_shen_exact():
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


def test_config_check_identifier_chao_shen_coverage_exact():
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


def test_config_check_identifier_chao_shen_pairwise_exact():
    profile = cs_profile(identifier_stream())
    assert profile["chao_shen_pairwise"] == (
        EXPECTED_CHAO_SHEN_PAIRWISE)
    assert len(EXPECTED_CHAO_SHEN_PAIRWISE) == 6


def test_config_check_identifier_chao_shen_comparators_exact():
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


def test_config_check_identifier_chao_shen_spectrum_exact():
    profile = cs_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_config_check_identifier_chao_shen_eligible_exact():
    profile = cs_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_chao_shen_eligible_ids():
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


def test_config_check_identifier_chao_shen_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_chao_shen_summary_exact():
    profile = cs_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_chao_shen_bands_exact():
    profile = cs_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_chao_shen_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_chao_shen_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_chao_shen_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_chao_shen_distribution():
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


def test_config_check_identifier_chao_shen_probes():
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


def test_config_check_identifier_chao_shen_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
