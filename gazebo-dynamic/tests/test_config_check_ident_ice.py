"""Static parity contract (#5685): scripts/config_check.py
identifier-ice incidence-coverage richness profile vs
documented identifier-ice anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively. N total, V distinct, f_i frequency,
p_i=f_i/N, V_k=#{f_i=k}, mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std.

Incidence: ordered sequence split into m=10 contiguous
blocks as equal as possible (first N%10 one extra;
N<10: m=N size-1 blocks; N=0: m=0). g_i=#blocks
containing i, Q_k=#{g_i=k}. Incidence tuple: m, block
sizes, Q_1..Q_10, type shares Q_k/V, cumulative type
shares, mean/median/pop-std of g_i, Q_1/V, Q_m/V
(12dp, 0.0 zero denominator).

ICE rows t in 3,5,10: t, S_infreq=#{g_i<=t},
S_freq=#{g_i>t}, n_infreq=sum g_i over g_i<=t,
C_ice=1-Q_1/n_infreq, gamma2=max(S_infreq/C_ice*
(sum_{k<=t} k(k-1)Q_k)/(n_infreq(n_infreq-1))-1,0)
(0.0 if C_ice<=0 or n_infreq<2), S_ice=S_freq+
S_infreq/C_ice+(Q_1/C_ice)gamma2 (V if C_ice<=0),
unseen, completeness V/S_ice, unseen share,
infrequent type/incidence shares, frequent
type/incidence shares (12dp, 0.0 zero/non-positive
denominator unless fallback stated). Pairwise rows
(a,b,a-b,a/b) for a,b in S_ice(3),S_ice(5),S_ice(10),V
in that pair order. Primary S_ice(5).

Comparators in order: Chao2 classic, Chao2
bias-corrected, incidence jackknife-1/2, incidence
bootstrap, abundance ACE(10) (rare f_i<=10,
C_ace=1-V_1/n_rare, gamma2 as ACE ticket, ACE=
S_abund+S_rare/C_ace+(V_1/C_ace)gamma2, 0.0 if
C_ace<=0), Chao1 classic, Chao1 bias-corrected,
Good-Turing 1-V_1/N, Margalef (V-1)/ln(N), Menhinick
V/sqrt(N), TTR V/N (12dp, 0.0 zero/non-positive
denominator). Pairwise S_ice(5) vs each comparator
(label, diff, ratio). Shares tuple: hapax V_1/V,
dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out S_ice(5) (LAST occurrence
removed, blocks rebuilt), its delta (recomputed-
primary) and ratio, leave-one-type-out S_ice(5)
(all occurrences excluded, blocks rebuilt), delta,
ratio (12dp). Aggregates: count, mean/median/min/max
of type delta, type ratio, occurrence delta; bands
by type delta (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),
[0.1,inf) counts+sorted lists; top/bottom-10 eligible
by f_i desc/asc, ident asc tie-break, with f_i,g_i,
type delta/ratio, occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands,
top-1/5/10 shares, top/bottom-10, frequency-of-
frequencies, incidence-of-incidences (g->count),
first/last, SHA-256 of ordered stream, documented
``identifier-ice`` anchors in repo Markdown (exact;
none invented). Stdlib only; target parsed as text,
never imported/executed.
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
EXPECTED_ICE = [(3,
  123,
  9,
  178,
  0.556179775281,
  0.0,
  230.151515151515,
  98.151515151515,
  0.57353522054,
  0.42646477946,
  0.931818181818,
  0.798206278027,
  0.068181818182,
  0.201793721973),
 (5,
  130,
  2,
  209,
  0.622009569378,
  0.153846153846,
  230.539644970414,
  98.539644970414,
  0.572569633379,
  0.427430366621,
  0.984848484848,
  0.937219730942,
  0.015151515152,
  0.062780269058),
 (10,
  132,
  0,
  223,
  0.645739910314,
  0.337837837838,
  245.747841591592,
  113.747841591592,
  0.537135948561,
  0.462864051439,
  1.0,
  1.0,
  0.0,
  0.0)]
EXPECTED_ICE_PAIRWISE = [('s_ice3', 's_ice5', -0.388129818899, 0.998316429181),
 ('s_ice3', 's_ice10', -15.596326440076, 0.936535245481),
 ('s_ice3', 'v', 98.151515151515, 1.743572084481),
 ('s_ice5', 's_ice10', -15.208196621177, 0.938114627894),
 ('s_ice5', 'v', 98.539644970414, 1.746512461897),
 ('s_ice10', 'v', 113.747841591592, 1.861726072664)]
EXPECTED_COMPARATORS = (217.104545454545,
 213.555882352941,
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
EXPECTED_COMPARATOR_PAIRWISE = [('chao2', 13.435099515869, 1.061883087191),
 ('chao2_bc', 16.983762617473, 1.079528423335),
 ('jackknife1', 27.439644970414, 1.13510411113),
 ('jackknife2', -12.293688362919, 0.949373966934),
 ('bootstrap', 67.112849441714, 1.410660009729),
 ('ace10', 78.937815702122, 1.520691709877),
 ('chao1', 83.524019970414, 1.568130224052),
 ('chao1_bc', 84.448735879505, 1.578056063892),
 ('good_turing', 229.59684054237, 244.525415996017),
 ('margalef', 209.730357488354, 11.078689992109),
 ('menhinick', 224.869759479858, 40.66037054089),
 ('ttr', 230.29610253499, 946.609754348216)]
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
 (-18.595639766549,
  -20.744815311656,
  -29.740938787174,
  -1.272781848453),
 (0.91933864664, 0.910016278049, 0.870994254411, 0.994479119422),
 (-5.904848377294, -7.347865021253, -9.555259426366, 1.139169432668),
 [(69,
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
  (0, [])],
 [('report', 27, 5, -14.984701597289, 0.935001628031, -7.419558832463),
  ('float', 22, 7, -26.749821019131, 0.883968672622, -7.419558832463),
  ('str', 21, 7, -26.507708723329, 0.885018870716, -7.419558832463),
  ('text', 19, 3, -20.233386107615, 0.912234678291, -4.305195209649),
  ('add', 17, 4, -26.634079571496, 0.884470718366, -7.419558832463),
  ('int', 14, 5, -28.867282510867, 0.874783868455, -7.419558832463),
  ('group', 11, 2, -13.796075218713, 0.940157471742, -4.305195209649),
  ('ParseError',
   9,
   4,
   -22.661633396926,
   0.901701794501,
   -8.451562223809),
  ('Path', 9, 3, -1.978627925952, 0.991417407075, -7.419558832463),
  ('args', 9, 2, -6.592462969969, 0.97140421132, -7.419558832463)],
 [('Report', 3, 2, -15.782871571399, 0.931539447051, -4.305195209649),
  ('all', 3, 2, -18.27749497347, 0.920718647, -3.288679735754),
  ('book_seeds',
   3,
   1,
   -24.042234753873,
   0.895713230768,
   -7.419558832463),
  ('defaults', 3, 1, -29.740938787174, 0.870994254411, -4.305195209649),
  ('help', 3, 1, -24.042234753873, 0.895713230768, -7.419558832463),
  ('high', 3, 1, -20.822884213035, 0.909677642578, -4.305195209649),
  ('low', 3, 1, -20.822884213035, 0.909677642578, -4.305195209649),
  ('match', 3, 1, -29.740938787174, 0.870994254411, 0.0),
  ('object', 3, 2, -26.491095874134, 0.885090931421, -4.305195209649),
  ('path', 3, 1, -26.491095874134, 0.885090931421, 1.139169432668)],
 [('ParseError',
   9,
   0.016605166052,
   4,
   222.088082746605,
   -8.451562223809,
   0.963340091788,
   207.878011573489,
   -22.661633396926,
   0.901701794501),
  ('Path',
   9,
   0.016605166052,
   3,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   228.561017044462,
   -1.978627925952,
   0.991417407075),
  ('Report',
   3,
   0.005535055351,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   214.756773399015,
   -15.782871571399,
   0.931539447051),
  ('TOL',
   4,
   0.007380073801,
   3,
   227.336133028597,
   -3.203511941817,
   0.986104290469,
   223.704116166853,
   -6.835528803561,
   0.970349877114),
  ('add',
   17,
   0.031365313653,
   4,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   203.905565398918,
   -26.634079571496,
   0.884470718366),
  ('add_argument',
   7,
   0.012915129151,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   220.090226715686,
   -10.449418254728,
   0.954674094097),
  ('all',
   3,
   0.005535055351,
   2,
   227.25096523466,
   -3.288679735754,
   0.985734862495,
   212.262149996944,
   -18.27749497347,
   0.920718647),
  ('args',
   9,
   0.016605166052,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   223.947182000446,
   -6.592462969969,
   0.97140421132),
  ('belt_default',
   8,
   0.014760147601,
   1,
   227.336133028597,
   -3.203511941817,
   0.986104290469,
   214.510697113847,
   -16.028947856567,
   0.930472054563),
  ('book',
   7,
   0.012915129151,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   216.048636076028,
   -14.491008894387,
   0.937143093561),
  ('book_seeds',
   3,
   0.005535055351,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('bounds',
   6,
   0.011070110701,
   1,
   227.336133028597,
   -3.203511941817,
   0.986104290469,
   214.557831180294,
   -15.98181379012,
   0.930676505587),
  ('c',
   6,
   0.011070110701,
   2,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   209.794829658758,
   -20.744815311656,
   0.910016278049),
  ('caps',
   5,
   0.009225092251,
   1,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   208.649703864011,
   -21.889941106403,
   0.905049124591),
  ('check',
   4,
   0.007380073801,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   208.372636677746,
   -22.167008292668,
   0.90384730446),
  ('checks',
   6,
   0.011070110701,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   207.869506663238,
   -22.670138307176,
   0.901664903188),
  ('close',
   5,
   0.009225092251,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   219.925742574257,
   -10.613902396157,
   0.953960619669),
  ('default',
   5,
   0.009225092251,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('defaults',
   3,
   0.005535055351,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   200.798706183241,
   -29.740938787174,
   0.870994254411),
  ('dict',
   5,
   0.009225092251,
   4,
   225.078666744362,
   -5.460978226052,
   0.976312194691,
   208.418567636833,
   -22.121077333581,
   0.904046536827),
  ('doc',
   7,
   0.012915129151,
   2,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   216.048636076028,
   -14.491008894387,
   0.937143093561),
  ('doc_seeds',
   5,
   0.009225092251,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   212.343276097248,
   -18.196368873166,
   0.921070543526),
  ('efforts',
   5,
   0.009225092251,
   1,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   208.649703864011,
   -21.889941106403,
   0.905049124591),
  ('elem',
   5,
   0.009225092251,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   201.800060177524,
   -28.739584792891,
   0.875337776301),
  ('exc',
   7,
   0.012915129151,
   3,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   207.878011573489,
   -22.661633396926,
   0.901701794501),
  ('failed',
   4,
   0.007380073801,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   208.372636677746,
   -22.167008292668,
   0.90384730446),
  ('failures',
   4,
   0.007380073801,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   223.947182000446,
   -6.592462969969,
   0.97140421132),
  ('float',
   22,
   0.040590405904,
   7,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   203.789823951283,
   -26.749821019131,
   0.883968672622),
  ('floats',
   4,
   0.007380073801,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   215.950123152709,
   -14.589521817705,
   0.936715779104),
  ('get',
   5,
   0.009225092251,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   212.15993734772,
   -18.379707622694,
   0.920275284431),
  ('group',
   11,
   0.020295202952,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   216.743569751701,
   -13.796075218713,
   0.940157471742),
  ('help',
   3,
   0.005535055351,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('high',
   3,
   0.005535055351,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   209.716760757379,
   -20.822884213035,
   0.909677642578),
  ('int',
   14,
   0.025830258303,
   5,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   201.672362459547,
   -28.867282510867,
   0.874783868455),
  ('json',
   4,
   0.007380073801,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   208.372636677746,
   -22.167008292668,
   0.90384730446),
  ('list',
   8,
   0.014760147601,
   4,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   214.616193450209,
   -15.923451520205,
   0.930929660613),
  ('low',
   3,
   0.005535055351,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   209.716760757379,
   -20.822884213035,
   0.909677642578),
  ('match',
   3,
   0.005535055351,
   1,
   230.539644970414,
   0.0,
   1.0,
   200.798706183241,
   -29.740938787174,
   0.870994254411),
  ('object',
   3,
   0.005535055351,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   204.048549096281,
   -26.491095874134,
   0.885090931421),
  ('overrides',
   7,
   0.012915129151,
   3,
   222.088082746605,
   -8.451562223809,
   0.963340091788,
   213.996068380828,
   -16.543576589586,
   0.928239775889),
  ('parser',
   9,
   0.016605166052,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   218.458670964815,
   -12.080974005599,
   0.947596978354),
  ('path',
   3,
   0.005535055351,
   1,
   231.678814403082,
   1.139169432668,
   1.004941316852,
   204.048549096281,
   -26.491095874134,
   0.885090931421),
  ('plugin',
   4,
   0.007380073801,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   215.950123152709,
   -14.589521817705,
   0.936715779104),
  ('print',
   5,
   0.009225092251,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   208.372636677746,
   -22.167008292668,
   0.90384730446),
  ('re',
   3,
   0.005535055351,
   1,
   230.539644970414,
   0.0,
   1.0,
   200.798706183241,
   -29.740938787174,
   0.870994254411),
  ('read_text',
   6,
   0.011070110701,
   2,
   227.336133028597,
   -3.203511941817,
   0.986104290469,
   229.266863121962,
   -1.272781848453,
   0.994479119422),
  ('readme',
   3,
   0.005535055351,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   224.098187522326,
   -6.441457448088,
   0.972059220231),
  ('report',
   27,
   0.049815498155,
   5,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   215.554943373125,
   -14.984701597289,
   0.935001628031),
  ('root',
   9,
   0.016605166052,
   5,
   220.984385544049,
   -9.555259426366,
   0.958552641011,
   213.996068380828,
   -16.543576589586,
   0.928239775889),
  ('run_sh',
   3,
   0.005535055351,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   224.098187522326,
   -6.441457448088,
   0.972059220231),
  ('runbook',
   3,
   0.005535055351,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   224.098187522326,
   -6.441457448088,
   0.972059220231),
  ('sdf',
   5,
   0.009225092251,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   219.925742574257,
   -10.613902396157,
   0.953960619669),
  ('sdf_seeds',
   5,
   0.009225092251,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('search_one',
   9,
   0.016605166052,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   212.964363172795,
   -17.575281797619,
   0.923764601096),
  ('seed_default',
   8,
   0.014760147601,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   217.430204131524,
   -13.10944083889,
   0.943135850493),
  ('seeds_match',
   6,
   0.011070110701,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   201.650450923226,
   -28.889194047188,
   0.874688823908),
  ('self',
   6,
   0.011070110701,
   1,
   231.678814403082,
   1.139169432668,
   1.004941316852,
   201.707547169811,
   -28.832097800603,
   0.874936487369),
  ('sorted',
   3,
   0.005535055351,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('str',
   21,
   0.038745387454,
   7,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   204.031936247085,
   -26.507708723329,
   0.885018870716),
  ('suction',
   7,
   0.012915129151,
   2,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   217.223527762166,
   -13.316117208249,
   0.942239361),
  ('tag',
   5,
   0.009225092251,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   201.800060177524,
   -28.739584792891,
   0.875337776301),
  ('text',
   19,
   0.035055350554,
   3,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   210.3062588628,
   -20.233386107615,
   0.912234678291),
  ('torque',
   6,
   0.011070110701,
   2,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   221.247782426599,
   -9.291862543815,
   0.959695164166),
  ('track_bounds',
   3,
   0.005535055351,
   2,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   209.716760757379,
   -20.822884213035,
   0.909677642578),
  ('type',
   5,
   0.009225092251,
   1,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   206.497410216541,
   -24.042234753873,
   0.895713230768),
  ('value',
   3,
   0.005535055351,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   202.843936082642,
   -27.695708887772,
   0.879865743303),
  ('values',
   3,
   0.005535055351,
   1,
   226.234449760766,
   -4.305195209649,
   0.981325575433,
   202.843936082642,
   -27.695708887772,
   0.879865743303),
  ('warnings',
   4,
   0.007380073801,
   2,
   223.120086137951,
   -7.419558832463,
   0.967816559996,
   223.947182000446,
   -6.592462969969,
   0.97140421132),
  ('world',
   3,
   0.005535055351,
   3,
   223.191779949161,
   -7.347865021253,
   0.968127542566,
   224.098187522326,
   -6.441457448088,
   0.972059220231)])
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


def blocks_of(ids):
    n = len(ids)
    if n == 0:
        return []
    m = 10 if n >= 10 else n
    base, extra = divmod(n, m)
    sizes = [base + 1 if i < extra else base
             for i in range(m)]
    blocks, pos = [], 0
    for size in sizes:
        blocks.append(ids[pos:pos + size])
        pos += size
    return blocks


def incidence_g(ids):
    g = {}
    for block in blocks_of(ids):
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
        ("chao2", chao2), ("chao2_bc", chao2_bc),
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


def ice_profile(ids):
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
    ice = [ice_row(ids, t) for t in (3, 5, 10)]
    raw = {t: ice_raw(ids, t)["s_ice"]
           for t in (3, 5, 10)}
    named = [("s_ice3", raw[3]), ("s_ice5", raw[5]),
             ("s_ice10", raw[10]),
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
        (label, r12(raw[5] - v), r12(ratio(raw[5], v)))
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
    primary = raw[5]
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id, raw_td, raw_tr, raw_od = [], {}, {}, {}
    for ident in eligible_ids:
        last = max(i for i, x in enumerate(ids)
                   if x == ident)
        occ_seq = ids[:last] + ids[last + 1:]
        type_seq = [x for x in ids if x != ident]
        occ_est = ice_raw(occ_seq, 5)["s_ice"]
        type_est = ice_raw(type_seq, 5)["s_ice"]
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
        "incidence": incidence, "ice": ice,
        "ice_pairwise": pairwise,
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
            r"config_check identifier-ice",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-ice", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_ice_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_ice_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_ice_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_ice_incidence_exact():
    profile = ice_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_config_check_identifier_ice_exact():
    profile = ice_profile(identifier_stream())
    assert profile["ice"] == EXPECTED_ICE
    assert [row[0] for row in EXPECTED_ICE] == [3, 5, 10]
    for row in EXPECTED_ICE:
        assert row[1] + row[2] == EXPECTED_DISTINCT
        assert 0.0 < row[4] <= 1.0
        assert row[5] >= 0.0
        assert row[6] >= EXPECTED_DISTINCT
        assert abs(row[7] - (row[6]
                             - EXPECTED_DISTINCT)) < 1e-9
        assert abs(row[8] - EXPECTED_DISTINCT
                   / row[6]) < 1e-9
        assert abs(row[10] + row[12] - 1.0) < 1e-9
        assert abs(row[11] + row[13] - 1.0) < 1e-9


def test_config_check_identifier_ice_pairwise_exact():
    profile = ice_profile(identifier_stream())
    assert profile["ice_pairwise"] == (
        EXPECTED_ICE_PAIRWISE)
    assert len(EXPECTED_ICE_PAIRWISE) == 6


def test_config_check_identifier_ice_comparators_exact():
    profile = ice_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 12
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_ICE[1][6]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_config_check_identifier_ice_spectrum_exact():
    profile = ice_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_config_check_identifier_ice_eligible_exact():
    profile = ice_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_ice_eligible_ids():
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
    primary = EXPECTED_ICE[1][6]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_config_check_identifier_ice_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_ice_summary_exact():
    profile = ice_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_ice_bands_exact():
    profile = ice_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_ice_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_ice_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_ice_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_ice_distribution():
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


def test_config_check_identifier_ice_probes():
    empty = ice_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["ice"][1][6] == 0.0
    assert empty["comparators"] == (0.0,) * 12
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = ice_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["ice"][1][1] == 1
    assert single["ice"][1][6] == 1.0
    repeated = ice_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert repeated["ice"][1][6] == 1.0
    assert repeated["eligible"][0] == 1
    mixed = ice_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert mixed["ice"][0][1] + mixed["ice"][0][2] == 3


def test_config_check_identifier_ice_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
