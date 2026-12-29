"""Static parity contract (#5833): scripts/analyze_results.py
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
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['Iterable',
 'JSONDecodeError',
 'SystemExit',
 'ValueError',
 '__file__',
 'absolute',
 'all',
 'asdict',
 'colno',
 'dataclass',
 'description',
 'dumps',
 'encoding',
 'expanduser',
 'extend',
 'file',
 'glob_module',
 'hashlib',
 'hexdigest',
 'indent',
 'isfinite',
 'lineno',
 'ljust',
 'loads',
 'lower',
 'math',
 'max',
 'msg',
 'nargs',
 'parse_args',
 'property',
 'range',
 'read_bytes',
 'read_text',
 'rstrip',
 'search',
 'setattr',
 'setdefault',
 'sha256',
 'stderr',
 'strict_warnings',
 'sys',
 'values']
EXPECTED_INCIDENCE = (10,
 (117, 117, 117, 117, 117, 117, 116, 116, 116, 116),
 (104, 30, 19, 11, 5, 6, 5, 2, 3, 0),
 (0.562162162162,
  0.162162162162,
  0.102702702703,
  0.059459459459,
  0.027027027027,
  0.032432432432,
  0.027027027027,
  0.010810810811,
  0.016216216216,
  0.0),
 (0.562162162162,
  0.724324324324,
  0.827027027027,
  0.886486486486,
  0.913513513514,
  0.945945945946,
  0.972972972973,
  0.983783783784,
  1.0,
  1.0),
 2.183783783784,
 1.0,
 1.868300790864,
 0.562162162162,
 0.0)
EXPECTED_COVERAGE = ((43, 37, 25, 17, 11, 9, 5, 3, 2, 2),
 0.963121783877,
 0.036878216123,
 25610,
 2.621392728704,
 2.621392728704,
 1.619071563799)
EXPECTED_CHAO_LEE = (43,
 37,
 0.963121783877,
 0.036878216123,
 25610,
 2.621392728704,
 2.621392728704,
 1.619071563799,
 309.119669307007,
 124.119669307007,
 0.598473725126,
 0.401526274874,
 0.232432432432,
 0.2,
 5.733728481235,
 (('cl', 309.119669307007, 124.119669307007),
  ('gamma0', 192.083704363313, 7.083704363313),
  ('uncapped', 309.119669307007, 124.119669307007)))
EXPECTED_CHAO_LEE_PAIRWISE = [('cl', 'gamma0', 117.035964943694, 1.609296688293),
 ('cl', 'uncapped', 0.0, 1.0),
 ('cl', 'v', 124.119669307007, 1.670917131389),
 ('gamma0', 'uncapped', -117.035964943694, 0.621389459926),
 ('gamma0', 'v', 7.083704363313, 1.038290293856),
 ('uncapped', 'v', 124.119669307007, 1.670917131389)]
EXPECTED_COMPARATORS = (324.320255036784,
 278.6,
 340.466666666667,
 225.0925406968,
 213.367353495232,
 209.986486486486,
 208.763157894737,
 0.963121783877,
 26.057397998632,
 5.417793567081,
 0.158662092624)
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', -15.200585729778, 0.953130939268),
 ('jackknife1', 30.519669307007, 1.109546551712),
 ('jackknife2', -31.34699735966, 0.907929320463),
 ('bootstrap', 84.027128610207, 1.373300369484),
 ('ace10', 95.752315811775, 1.448767415648),
 ('chao1', 99.13318282052, 1.472093154561),
 ('chao1_bc', 100.35651141227, 1.480719454641),
 ('good_turing', 308.15654752313, 320.955952281363),
 ('margalef', 283.062271308375, 11.863029045465),
 ('menhinick', 303.701875739926, 57.056376452812),
 ('ttr', 308.961007214383, 1948.289375199839)]
EXPECTED_SHARES = (0.232432432432, 0.2, 0.767567567568, 0.036878216123, 0.06346483705)
EXPECTED_SPECTRUM = [(1,
  43,
  0.232432432432,
  0.036878216123,
  0.232432432432,
  0.036878216123),
 (2, 37, 0.2, 0.06346483705, 0.432432432432, 0.100343053173),
 (3,
  25,
  0.135135135135,
  0.064322469983,
  0.567567567568,
  0.164665523156),
 (4,
  17,
  0.091891891892,
  0.058319039451,
  0.659459459459,
  0.222984562607),
 (5,
  11,
  0.059459459459,
  0.047169811321,
  0.718918918919,
  0.270154373928),
 (6, 9, 0.048648648649, 0.046312178388, 0.767567567568, 0.316466552316),
 (7, 5, 0.027027027027, 0.030017152659, 0.794594594595, 0.346483704974),
 (8, 3, 0.016216216216, 0.020583190395, 0.810810810811, 0.367066895369),
 (9, 2, 0.010810810811, 0.015437392796, 0.821621621622, 0.382504288165),
 (10,
  2,
  0.010810810811,
  0.017152658662,
  0.832432432432,
  0.399656946827),
 ('gt10', 31, 0.167567567568, 0.600343053173, 1.0, 1.0)]
EXPECTED_ELIGIBLE = (105,
 (-0.602299784821, -0.572638088888, -48.544426098623, 1.687002954214),
 (0.998051564347, 0.998147519729, 0.842959116101, 1.005457442931),
 (0.179576935622, 0.242701646032, -1.009552866777, 0.267999716998),
 [(27,
   ['OSError',
    'REQUIRED_FIELDS',
    'add_argument',
    'aggregate',
    'argv',
    'by_seed',
    'default_factory',
    'deficient',
    'directory',
    'error',
    'field',
    'glob',
    'help',
    'item',
    'items',
    'key',
    'key_color',
    'paths',
    'print',
    'report',
    'seen_cubes',
    'seen_final',
    'status',
    'total_counted',
    'verified_percent',
    'warn',
    'widths']),
  (42,
   ['FileReport',
    'Sequence',
    '__name__',
    'args',
    'bool',
    'correct',
    'digest',
    'duplicate_of',
    'errors',
    'event_colors',
    'exc',
    'expected_color',
    'filename_seed',
    'final',
    'final_entries',
    'found',
    'group',
    'headers',
    'i',
    'in_box',
    'inputs',
    'is_file',
    'is_number',
    'join',
    'json',
    'line',
    'matches',
    'message',
    'object',
    'parser',
    'pos',
    're',
    'resolved',
    'row',
    'rows',
    'seen',
    'set',
    'sum',
    'type',
    'unique',
    'valid',
    'warnings']),
  (0, []),
  (3, ['add', 'entry', 'lines']),
  (33,
   ['EXPECTED_COLORS',
    'Optional',
    'Path',
    'append',
    'color',
    'counts',
    'cube',
    'cube_index',
    'cubes',
    'data',
    'dict',
    'event',
    'events',
    'float',
    'fmt',
    'get',
    'int',
    'is_int',
    'isinstance',
    'label',
    'len',
    'list',
    'match',
    'name',
    'path',
    'r',
    'reports',
    'seed',
    'sorted',
    'str',
    'summary',
    'value',
    'verified'])],
 [('report', 104, 9, -48.544426098623, 0.842959116101, -1.009552866777),
  ('error', 44, 6, -1.172968183135, 0.996205456011, -0.250610737802),
  ('name', 36, 9, 0.654498862462, 1.00211729931, -0.149418453939),
  ('r', 32, 2, 1.222076184225, 1.003953408034, -0.098822312007),
  ('cubes', 30, 8, 1.421509472053, 1.004598573346, -0.073524241041),
  ('path', 30, 7, 1.421509472053, 1.004598573346, -0.073524241041),
  ('value', 30, 4, 1.421509472053, 1.004598573346, -0.073524241041),
  ('data', 26, 3, 1.654708521698, 1.005352970665, -0.022928099109),
  ('color', 23, 3, 1.687002954214, 1.005457442931, 0.015019007339),
  ('get', 23, 6, 1.687002954214, 1.005457442931, 0.015019007339)],
 [('OSError', 3, 2, -1.07267922569, 0.996529890097, 0.267999716998),
  ('REQUIRED_FIELDS',
   3,
   2,
   -1.07267922569,
   0.996529890097,
   0.267999716998),
  ('add_argument',
   3,
   1,
   -1.07267922569,
   0.996529890097,
   0.267999716998),
  ('aggregate', 3, 2, -1.07267922569, 0.996529890097, 0.267999716998),
  ('argv', 3, 1, -1.07267922569, 0.996529890097, 0.267999716998),
  ('by_seed', 3, 2, -1.07267922569, 0.996529890097, 0.267999716998),
  ('default_factory',
   3,
   1,
   -1.07267922569,
   0.996529890097,
   0.267999716998),
  ('deficient', 3, 1, -1.07267922569, 0.996529890097, 0.267999716998),
  ('directory', 3, 1, -1.07267922569, 0.996529890097, 0.267999716998),
  ('field', 3, 1, -1.07267922569, 0.996529890097, 0.267999716998)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   6,
   309.311774811107,
   0.1921055041,
   1.000621459982,
   309.401531910506,
   0.281862603499,
   1.00091182358),
  ('FileReport',
   7,
   0.006003430532,
   4,
   309.337072882073,
   0.217403575066,
   1.000703299067,
   308.998722224807,
   -0.1209470822,
   0.999608737023),
  ('OSError',
   3,
   0.002572898799,
   2,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('Optional',
   15,
   0.012864493997,
   3,
   309.23588059821,
   0.116211291203,
   1.000375942726,
   310.311274094541,
   1.191604787534,
   1.003854833276),
  ('Path',
   17,
   0.014579759863,
   6,
   309.210582527244,
   0.090913220237,
   1.000294103641,
   310.51313004429,
   1.393460737283,
   1.004507835882),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   2,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('Sequence',
   4,
   0.003430531732,
   3,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('__name__',
   7,
   0.006003430532,
   5,
   309.337072882073,
   0.217403575066,
   1.000703299067,
   308.998722224807,
   -0.1209470822,
   0.999608737023),
  ('add',
   8,
   0.006861063465,
   3,
   309.32442384659,
   0.204754539583,
   1.000662379525,
   309.206270656969,
   0.086601349963,
   1.00028015477),
  ('add_argument',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('aggregate',
   3,
   0.002572898799,
   2,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('append',
   11,
   0.009433962264,
   4,
   309.286476740141,
   0.166807433134,
   1.000539620897,
   309.75492330971,
   0.635254002703,
   1.002055042321),
  ('args',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('argv',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('bool',
   6,
   0.005145797599,
   2,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('by_seed',
   3,
   0.002572898799,
   2,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('color',
   23,
   0.019725557461,
   3,
   309.134688314346,
   0.015019007339,
   1.000048586385,
   310.806672261221,
   1.687002954214,
   1.005457442931),
  ('correct',
   5,
   0.004288164666,
   2,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('counts',
   16,
   0.01372212693,
   5,
   309.223231562727,
   0.10356225572,
   1.000335023184,
   310.418620041209,
   1.298950734202,
   1.004202096674),
  ('cube',
   14,
   0.012006861063,
   1,
   309.248529633693,
   0.128860326686,
   1.000416862269,
   310.1911621095,
   1.071492802493,
   1.003466271832),
  ('cube_index',
   12,
   0.010291595197,
   2,
   309.273827704658,
   0.154158397651,
   1.000498701354,
   309.912917754031,
   0.793248447024,
   1.00256615326),
  ('cubes',
   30,
   0.025728987993,
   8,
   309.046145065966,
   -0.073524241041,
   0.999762149587,
   310.54117877906,
   1.421509472053,
   1.004598573346),
  ('data',
   26,
   0.022298456261,
   3,
   309.096741207898,
   -0.022928099109,
   0.999925827757,
   310.774377828705,
   1.654708521698,
   1.005352970665),
  ('default_factory',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('deficient',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('dict',
   11,
   0.009433962264,
   7,
   309.286476740141,
   0.166807433134,
   1.000539620897,
   309.75492330971,
   0.635254002703,
   1.002055042321),
  ('digest',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('directory',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('duplicate_of',
   7,
   0.006003430532,
   4,
   309.337072882073,
   0.217403575066,
   1.000703299067,
   308.998722224807,
   -0.1209470822,
   0.999608737023),
  ('entry',
   8,
   0.006861063465,
   2,
   309.32442384659,
   0.204754539583,
   1.000662379525,
   309.206270656969,
   0.086601349963,
   1.00028015477),
  ('error',
   44,
   0.037735849057,
   6,
   308.869058569205,
   -0.250610737802,
   0.99918927599,
   307.946701123872,
   -1.172968183135,
   0.996205456011),
  ('errors',
   5,
   0.004288164666,
   4,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('event',
   17,
   0.014579759863,
   2,
   309.210582527244,
   0.090913220237,
   1.000294103641,
   310.51313004429,
   1.393460737283,
   1.004507835882),
  ('event_colors',
   6,
   0.005145797599,
   3,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('events',
   10,
   0.008576329331,
   5,
   309.299125775624,
   0.179456468617,
   1.000580540439,
   309.584438683733,
   0.464769376726,
   1.001503525731),
  ('exc',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('expected_color',
   5,
   0.004288164666,
   3,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('field',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('filename_seed',
   5,
   0.004288164666,
   3,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('final',
   5,
   0.004288164666,
   1,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('final_entries',
   5,
   0.004288164666,
   4,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('float',
   10,
   0.008576329331,
   5,
   309.299125775624,
   0.179456468617,
   1.000580540439,
   309.584438683733,
   0.464769376726,
   1.001503525731),
  ('fmt',
   12,
   0.010291595197,
   3,
   309.273827704658,
   0.154158397651,
   1.000498701354,
   309.912917754031,
   0.793248447024,
   1.00256615326),
  ('found',
   5,
   0.004288164666,
   1,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('get',
   23,
   0.019725557461,
   6,
   309.134688314346,
   0.015019007339,
   1.000048586385,
   310.806672261221,
   1.687002954214,
   1.005457442931),
  ('glob',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('group',
   7,
   0.006003430532,
   3,
   309.337072882073,
   0.217403575066,
   1.000703299067,
   308.998722224807,
   -0.1209470822,
   0.999608737023),
  ('headers',
   5,
   0.004288164666,
   2,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('help',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('i',
   6,
   0.005145797599,
   1,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('in_box',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('inputs',
   4,
   0.003430531732,
   2,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('int',
   21,
   0.018010291595,
   7,
   309.159986385312,
   0.040317078305,
   1.00013042547,
   310.761399133934,
   1.641729826927,
   1.005310984677),
  ('is_file',
   4,
   0.003430531732,
   3,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('is_int',
   11,
   0.009433962264,
   4,
   309.286476740141,
   0.166807433134,
   1.000539620897,
   309.75492330971,
   0.635254002703,
   1.002055042321),
  ('is_number',
   6,
   0.005145797599,
   4,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('isinstance',
   14,
   0.012006861063,
   7,
   309.248529633693,
   0.128860326686,
   1.000416862269,
   310.1911621095,
   1.071492802493,
   1.003466271832),
  ('item',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('items',
   3,
   0.002572898799,
   3,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('join',
   4,
   0.003430531732,
   3,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('json',
   4,
   0.003430531732,
   2,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('key',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('key_color',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('label',
   18,
   0.015437392796,
   3,
   309.197933491761,
   0.078264184754,
   1.000253184098,
   310.594733817599,
   1.475064510592,
   1.004771823527),
  ('len',
   13,
   0.01114922813,
   7,
   309.261178669176,
   0.141509362169,
   1.000457781811,
   310.058353612622,
   0.938684305615,
   1.00303663726),
  ('line',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('lines',
   8,
   0.006861063465,
   2,
   309.32442384659,
   0.204754539583,
   1.000662379525,
   309.206270656969,
   0.086601349963,
   1.00028015477),
  ('list',
   13,
   0.01114922813,
   6,
   309.261178669176,
   0.141509362169,
   1.000457781811,
   310.058353612622,
   0.938684305615,
   1.00303663726),
  ('match',
   15,
   0.012864493997,
   3,
   309.23588059821,
   0.116211291203,
   1.000375942726,
   310.311274094541,
   1.191604787534,
   1.003854833276),
  ('matches',
   7,
   0.006003430532,
   1,
   309.337072882073,
   0.217403575066,
   1.000703299067,
   308.998722224807,
   -0.1209470822,
   0.999608737023),
  ('message',
   4,
   0.003430531732,
   2,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('name',
   36,
   0.030874785592,
   9,
   308.970250853068,
   -0.149418453939,
   0.999516632331,
   309.774168169469,
   0.654498862462,
   1.00211729931),
  ('object',
   4,
   0.003430531732,
   2,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('parser',
   5,
   0.004288164666,
   1,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('path',
   30,
   0.025728987993,
   7,
   309.046145065966,
   -0.073524241041,
   0.999762149587,
   310.54117877906,
   1.421509472053,
   1.004598573346),
  ('paths',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('pos',
   5,
   0.004288164666,
   1,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('print',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('r',
   32,
   0.027444253859,
   2,
   309.020846995,
   -0.098822312007,
   0.999680310502,
   310.341745491232,
   1.222076184225,
   1.003953408034),
  ('re',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('report',
   104,
   0.089193825043,
   9,
   308.11011644023,
   -1.009552866777,
   0.996734103433,
   260.575243208384,
   -48.544426098623,
   0.842959116101),
  ('reports',
   19,
   0.016295025729,
   4,
   309.185284456278,
   0.065615149271,
   1.000212264556,
   310.663360691673,
   1.543691384666,
   1.004993830991),
  ('resolved',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('row',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('rows',
   5,
   0.004288164666,
   2,
   309.362370953039,
   0.242701646032,
   1.000785138152,
   308.547031218119,
   -0.572638088888,
   0.998147519729),
  ('seed',
   12,
   0.010291595197,
   5,
   309.273827704658,
   0.154158397651,
   1.000498701354,
   309.912917754031,
   0.793248447024,
   1.00256615326),
  ('seen',
   4,
   0.003430531732,
   1,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('seen_cubes',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('seen_final',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('set',
   6,
   0.005145797599,
   3,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('sorted',
   21,
   0.018010291595,
   8,
   309.159986385312,
   0.040317078305,
   1.00013042547,
   310.761399133934,
   1.641729826927,
   1.005310984677),
  ('status',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('str',
   22,
   0.018867924528,
   9,
   309.147337349829,
   0.027668042822,
   1.000089505928,
   310.790667425839,
   1.670998118832,
   1.005405667399),
  ('sum',
   6,
   0.005145797599,
   2,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('summary',
   9,
   0.007718696398,
   1,
   309.311774811107,
   0.1921055041,
   1.000621459982,
   309.401531910506,
   0.281862603499,
   1.00091182358),
  ('total_counted',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('type',
   6,
   0.005145797599,
   4,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('unique',
   6,
   0.005145797599,
   1,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('valid',
   6,
   0.005145797599,
   4,
   309.349721917556,
   0.230052610549,
   1.00074421861,
   308.778953552624,
   -0.340715754383,
   0.998897786883),
  ('value',
   30,
   0.025728987993,
   4,
   309.046145065966,
   -0.073524241041,
   0.999762149587,
   310.54117877906,
   1.421509472053,
   1.004598573346),
  ('verified',
   18,
   0.015437392796,
   6,
   309.197933491761,
   0.078264184754,
   1.000253184098,
   310.594733817599,
   1.475064510592,
   1.004771823527),
  ('verified_percent',
   3,
   0.002572898799,
   3,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('warn',
   3,
   0.002572898799,
   3,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097),
  ('warnings',
   4,
   0.003430531732,
   3,
   309.375019988522,
   0.255350681515,
   1.000826057695,
   308.303021440238,
   -0.816647866769,
   0.997358149779),
  ('widths',
   3,
   0.002572898799,
   1,
   309.387669024005,
   0.267999716998,
   1.000866977238,
   308.046990081316,
   -1.07267922569,
   0.996529890097)])
EXPECTED_SUMMARY = [0.158662092624, 6.302702702703, 3.0, 10.247491096677]
EXPECTED_BANDS = {'above_mean': ['EXPECTED_COLORS',
                'FileReport',
                'Optional',
                'Path',
                '__name__',
                'add',
                'append',
                'color',
                'counts',
                'cube',
                'cube_index',
                'cubes',
                'data',
                'dict',
                'duplicate_of',
                'entry',
                'error',
                'event',
                'events',
                'float',
                'fmt',
                'get',
                'group',
                'int',
                'is_int',
                'isinstance',
                'label',
                'len',
                'lines',
                'list',
                'match',
                'matches',
                'name',
                'path',
                'r',
                'report',
                'reports',
                'seed',
                'sorted',
                'str',
                'summary',
                'value',
                'verified'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'EVENT_FIELDS',
                'FINAL_FIELDS',
                'FINAL_KEY_RE',
                'IGNORECASE',
                'Iterable',
                'JSONDecodeError',
                'OSError',
                'REQUIRED_FIELDS',
                'SEED_RE',
                'Sequence',
                'SystemExit',
                'ValueError',
                '__file__',
                'absolute',
                'action',
                'add_argument',
                'aggregate',
                'all',
                'analyze_file',
                'any',
                'argparse',
                'args',
                'argv',
                'asdict',
                'belt',
                'bool',
                'build_parser',
                'by_seed',
                'c',
                'candidates',
                'cell',
                'cells',
                'colno',
                'compile',
                'correct',
                'cwd',
                'dataclass',
                'default_factory',
                'deficient',
                'description',
                'digest',
                'directory',
                'discover_inputs',
                'dumps',
                'encoding',
                'enumerate',
                'errors',
                'event_colors',
                'exc',
                'expanduser',
                'expected_color',
                'extend',
                'field',
                'file',
                'filename_seed',
                'final',
                'final_entries',
                'final_in_correct_box',
                'found',
                'glob',
                'glob_module',
                'hashlib',
                'headers',
                'help',
                'hexdigest',
                'i',
                'in_box',
                'indent',
                'index',
                'inputs',
                'is_dir',
                'is_file',
                'is_number',
                'isfinite',
                'item',
                'items',
                'join',
                'json',
                'key',
                'key_color',
                'line',
                'lineno',
                'ljust',
                'loads',
                'lower',
                'main',
                'mark_duplicates',
                'math',
                'max',
                'message',
                'msg',
                'names',
                'nargs',
                'object',
                'p',
                'parent',
                'parse_args',
                'parse_filename_seed',
                'parser',
                'paths',
                'payload',
                'pos',
                'print',
                'property',
                'range',
                're',
                'read_bytes',
                'read_text',
                'render_text',
                'resolve',
                'resolved',
                'row',
                'rows',
                'rstrip',
                'script_dir',
                'search',
                'seen',
                'seen_cubes',
                'seen_final',
                'self',
                'set',
                'setattr',
                'setdefault',
                'sha256',
                'sim_time',
                'status',
                'stderr',
                'strict_warnings',
                'sum',
                'sys',
                'total_counted',
                'type',
                'unique',
                'v',
                'valid',
                'values',
                'verified_percent',
                'w',
                'warn',
                'warnings',
                'widths']}
EXPECTED_BAND_COUNTS = {'above_mean': 43, 'at_mean': 0, 'below_mean': 142}
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104),
 (2, 'error', 44),
 (3, 'name', 36),
 (4, 'r', 32),
 (5, 'cubes', 30),
 (6, 'path', 30),
 (7, 'value', 30),
 (8, 'data', 26),
 (9, 'color', 23),
 (10, 'get', 23)]
EXPECTED_BOTTOM10 = [(1, 'Iterable', 1),
 (2, 'JSONDecodeError', 1),
 (3, 'SystemExit', 1),
 (4, 'ValueError', 1),
 (5, '__file__', 1),
 (6, 'absolute', 1),
 (7, 'all', 1),
 (8, 'asdict', 1),
 (9, 'colno', 1),
 (10, 'dataclass', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 43,
 2: 37,
 3: 25,
 4: 17,
 5: 11,
 6: 9,
 7: 5,
 8: 3,
 9: 2,
 10: 2,
 11: 3,
 12: 3,
 13: 2,
 14: 2,
 15: 2,
 16: 1,
 17: 2,
 18: 2,
 19: 1,
 21: 2,
 22: 1,
 23: 2,
 26: 1,
 30: 3,
 32: 1,
 36: 1,
 44: 1,
 104: 1}
EXPECTED_INCIDENCE_OF_INCIDENCES = {1: 104, 2: 30, 3: 19, 4: 11, 5: 5, 6: 6, 7: 5, 8: 2, 9: 3}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "9148777b5557006514eae1be868e415d2bb23a4d603b8449944e8c6534db0015")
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
            r"analyze_results identifier-chao-lee",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-lee", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_chao_lee_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao_lee_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_chao_lee_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_chao_lee_incidence_exact():
    profile = cl_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_analyze_results_identifier_chao_lee_exact():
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


def test_analyze_results_identifier_chao_lee_coverage_exact():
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


def test_analyze_results_identifier_chao_lee_pairwise_exact():
    profile = cl_profile(identifier_stream())
    assert profile["chao_lee_pairwise"] == (
        EXPECTED_CHAO_LEE_PAIRWISE)
    assert len(EXPECTED_CHAO_LEE_PAIRWISE) == 6


def test_analyze_results_identifier_chao_lee_comparators_exact():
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


def test_analyze_results_identifier_chao_lee_spectrum_exact():
    profile = cl_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_analyze_results_identifier_chao_lee_eligible_exact():
    profile = cl_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_chao_lee_eligible_ids():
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


def test_analyze_results_identifier_chao_lee_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_analyze_results_identifier_chao_lee_summary_exact():
    profile = cl_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_chao_lee_bands_exact():
    profile = cl_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao_lee_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_chao_lee_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_chao_lee_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_chao_lee_distribution():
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


def test_analyze_results_identifier_chao_lee_probes():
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


def test_analyze_results_identifier_chao_lee_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
