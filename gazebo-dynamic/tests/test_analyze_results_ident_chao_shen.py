"""Static parity contract (#5863): scripts/analyze_results.py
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
 0.963121783877,
 4.549927325437,
 4.67222882206,
 106.935817929948)
EXPECTED_CHAO_SHEN = (43,
 37,
 0.963121783877,
 0.036878216123,
 0.963121783877,
 4.549927325437,
 4.628829555282,
 6.740601351485,
 4.67222882206,
 0.122301496623,
 1.026879879144,
 106.935817929948,
 0.232432432432,
 0.2,
 0.895001984274,
 (('cs', 4.67222882206, 0.122301496623),
  ('plugin', 4.549927325437, 0.0),
  ('mm', 4.628829555282, 0.078902229846),
  ('bits', 6.740601351485, 2.190674026048)))
EXPECTED_CHAO_SHEN_PAIRWISE = [('cs', 'plugin', 0.122301496623, 1.026879879144),
 ('cs', 'mm', 0.043399266778, 1.009375861924),
 ('cs', 'bits', -2.068372529424, 0.69314718056),
 ('plugin', 'mm', -0.078902229846, 0.982954172561),
 ('plugin', 'bits', -2.190674026048, 0.675003176747),
 ('mm', 'bits', -2.111771796202, 0.686708694657)]
EXPECTED_COMPARATORS = (4.549927325437,
 4.628829555282,
 4.654089725614,
 4.894648742148,
 3.92740749093,
 2.416943467769,
 5.220355825078,
 4.304690428209,
 0.871574175764,
 94.625531195862,
 0.963121783877)
EXPECTED_COMPARATOR_PAIRWISE = [('plugin', 0.122301496623, 1.026879879144),
 ('miller_madow', 0.043399266778, 1.009375861924),
 ('jackknife', 0.018139096446, 1.003897453104),
 ('renyi05', -0.222419920087, 0.954558553268),
 ('renyi2', 0.74482133113, 1.189647071981),
 ('min_entropy', 2.255285354291, 1.933114648467),
 ('hartley', -0.548127003018, 0.895001984274),
 ('brillouin', 0.367538393851, 1.085380911817),
 ('pielou', 3.800654646296, 5.360678358747),
 ('effective', -89.953302373802, 0.049375985139),
 ('coverage', 3.709107038184, 4.851129836618)]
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
 (-0.005685724337, -0.007121841856, -0.009268801723, 0.119940731512),
 (0.998783080934, 0.99847570782, 0.998016192683, 1.025670988318),
 (-0.000157713221, -0.000312972012, -0.000529492951, 0.001840768385),
 [(0, []),
  (0, []),
  (98,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
    'Optional',
    'Path',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
    'add',
    'add_argument',
    'aggregate',
    'append',
    'args',
    'argv',
    'bool',
    'by_seed',
    'color',
    'correct',
    'counts',
    'cube',
    'cube_index',
    'data',
    'default_factory',
    'deficient',
    'dict',
    'digest',
    'directory',
    'duplicate_of',
    'entry',
    'errors',
    'event',
    'event_colors',
    'events',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
    'float',
    'fmt',
    'found',
    'get',
    'glob',
    'group',
    'headers',
    'help',
    'i',
    'in_box',
    'inputs',
    'int',
    'is_file',
    'is_int',
    'is_number',
    'isinstance',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'label',
    'len',
    'line',
    'lines',
    'list',
    'match',
    'matches',
    'message',
    'object',
    'parser',
    'paths',
    'pos',
    'print',
    're',
    'reports',
    'resolved',
    'row',
    'rows',
    'seed',
    'seen',
    'seen_cubes',
    'seen_final',
    'set',
    'sorted',
    'status',
    'str',
    'sum',
    'summary',
    'total_counted',
    'type',
    'unique',
    'valid',
    'verified',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (5, ['cubes', 'name', 'path', 'r', 'value']),
  (2, ['error', 'report'])],
 [('report', 104, 9, 0.119940731512, 1.025670988318, 0.001840768385),
  ('error', 44, 6, 0.014698015484, 1.003145825268, 0.001124172449),
  ('name', 36, 9, 0.005687929246, 1.001217390985, 0.000956157213),
  ('r', 32, 2, 0.001794289702, 1.000384032925, 0.000857323431),
  ('cubes', 30, 8, 1.7561828e-05, 1.000003758769, 0.000803090156),
  ('path', 30, 7, 1.7561828e-05, 1.000003758769, 0.000803090156),
  ('value', 30, 4, 1.7561828e-05, 1.000003758769, 0.000803090156),
  ('data', 26, 3, -0.003163179796, 0.999322982688, 0.000682618731),
  ('color', 23, 3, -0.005190323059, 0.998889111973, 0.000579132962),
  ('get', 23, 6, -0.005190323059, 0.998889111973, 0.000579132962)],
 [('OSError', 3, 2, -0.006621235943, 0.998582852811, -0.000312972012),
  ('REQUIRED_FIELDS',
   3,
   2,
   -0.006621235943,
   0.998582852811,
   -0.000312972012),
  ('add_argument',
   3,
   1,
   -0.006621235943,
   0.998582852811,
   -0.000312972012),
  ('aggregate', 3, 2, -0.006621235943, 0.998582852811, -0.000312972012),
  ('argv', 3, 1, -0.006621235943, 0.998582852811, -0.000312972012),
  ('by_seed', 3, 2, -0.006621235943, 0.998582852811, -0.000312972012),
  ('default_factory',
   3,
   1,
   -0.006621235943,
   0.998582852811,
   -0.000312972012),
  ('deficient', 3, 1, -0.006621235943, 0.998582852811, -0.000312972012),
  ('directory', 3, 1, -0.006621235943, 0.998582852811, -0.000312972012),
  ('field', 3, 1, -0.006621235943, 0.998582852811, -0.000312972012)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   6,
   4.672011321632,
   -0.000217500428,
   0.99995344825,
   4.66314325767,
   -0.00908556439,
   0.998055411082),
  ('FileReport',
   7,
   0.006003430532,
   4,
   4.671826635274,
   -0.000402186786,
   0.999913919715,
   4.663677515108,
   -0.008551306952,
   0.998169758529),
  ('OSError',
   3,
   0.002572898799,
   2,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('Optional',
   15,
   0.012864493997,
   3,
   4.672444680578,
   0.000215858518,
   1.000046200331,
   4.663461080704,
   -0.008767741356,
   0.998123434941),
  ('Path',
   17,
   0.014579759863,
   6,
   4.672551501855,
   0.000322679795,
   1.000069063354,
   4.664070158177,
   -0.008158663883,
   0.998253796166),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   2,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('Sequence',
   4,
   0.003430531732,
   3,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('__name__',
   7,
   0.006003430532,
   5,
   4.671826635274,
   -0.000402186786,
   0.999913919715,
   4.663677515108,
   -0.008551306952,
   0.998169758529),
  ('add',
   8,
   0.006861063465,
   3,
   4.671919174362,
   -0.000309647698,
   0.999933725913,
   4.663363912525,
   -0.008864909535,
   0.998102637976),
  ('add_argument',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('aggregate',
   3,
   0.002572898799,
   2,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('append',
   11,
   0.009433962264,
   4,
   4.672179139904,
   -4.9682156e-05,
   0.999989366498,
   4.662960020337,
   -0.009268801723,
   0.998016192683),
  ('args',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('argv',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('bool',
   6,
   0.005145797599,
   2,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('by_seed',
   3,
   0.002572898799,
   2,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('color',
   23,
   0.019725557461,
   3,
   4.672807955022,
   0.000579132962,
   1.000123952183,
   4.667038499001,
   -0.005190323059,
   0.998889111973),
  ('correct',
   5,
   0.004288164666,
   2,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('counts',
   16,
   0.01372212693,
   5,
   4.672499809872,
   0.000270987812,
   1.000057999688,
   4.663738835797,
   -0.008489986263,
   0.998182883034),
  ('cube',
   14,
   0.012006861063,
   1,
   4.672385640933,
   0.000156818873,
   1.00003356404,
   4.663240232756,
   -0.008988589305,
   0.998076166719),
  ('cube_index',
   12,
   0.010291595197,
   2,
   4.672253523873,
   2.4701813e-05,
   1.000005286944,
   4.662985033427,
   -0.009243788633,
   0.99802154625),
  ('cubes',
   30,
   0.025728987993,
   8,
   4.673031912216,
   0.000803090156,
   1.000171885879,
   4.672246383888,
   1.7561828e-05,
   1.000003758769),
  ('data',
   26,
   0.022298456261,
   3,
   4.672911440791,
   0.000682618731,
   1.000146101306,
   4.669065642264,
   -0.003163179796,
   0.999322982688),
  ('default_factory',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('deficient',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('dict',
   11,
   0.009433962264,
   7,
   4.672179139904,
   -4.9682156e-05,
   0.999989366498,
   4.662960020337,
   -0.009268801723,
   0.998016192683),
  ('digest',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('directory',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('duplicate_of',
   7,
   0.006003430532,
   4,
   4.671826635274,
   -0.000402186786,
   0.999913919715,
   4.663677515108,
   -0.008551306952,
   0.998169758529),
  ('entry',
   8,
   0.006861063465,
   2,
   4.671919174362,
   -0.000309647698,
   0.999933725913,
   4.663363912525,
   -0.008864909535,
   0.998102637976),
  ('error',
   44,
   0.037735849057,
   6,
   4.673352994509,
   0.001124172449,
   1.000240607319,
   4.686926837544,
   0.014698015484,
   1.003145825268),
  ('errors',
   5,
   0.004288164666,
   4,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('event',
   17,
   0.014579759863,
   2,
   4.672551501855,
   0.000322679795,
   1.000069063354,
   4.664070158177,
   -0.008158663883,
   0.998253796166),
  ('event_colors',
   6,
   0.005145797599,
   3,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('events',
   10,
   0.008576329331,
   5,
   4.6720984249,
   -0.00013039716,
   0.999972091016,
   4.66301070055,
   -0.00921812151,
   0.9980270398),
  ('exc',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('expected_color',
   5,
   0.004288164666,
   3,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('field',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('filename_seed',
   5,
   0.004288164666,
   3,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('final',
   5,
   0.004288164666,
   1,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('final_entries',
   5,
   0.004288164666,
   4,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('float',
   10,
   0.008576329331,
   5,
   4.6720984249,
   -0.00013039716,
   0.999972091016,
   4.66301070055,
   -0.00921812151,
   0.9980270398),
  ('fmt',
   12,
   0.010291595197,
   3,
   4.672253523873,
   2.4701813e-05,
   1.000005286944,
   4.662985033427,
   -0.009243788633,
   0.99802154625),
  ('found',
   5,
   0.004288164666,
   1,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('get',
   23,
   0.019725557461,
   6,
   4.672807955022,
   0.000579132962,
   1.000123952183,
   4.667038499001,
   -0.005190323059,
   0.998889111973),
  ('glob',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('group',
   7,
   0.006003430532,
   3,
   4.671826635274,
   -0.000402186786,
   0.999913919715,
   4.663677515108,
   -0.008551306952,
   0.998169758529),
  ('headers',
   5,
   0.004288164666,
   2,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('help',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('i',
   6,
   0.005145797599,
   1,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('in_box',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('inputs',
   4,
   0.003430531732,
   2,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('int',
   21,
   0.018010291595,
   7,
   4.672730984599,
   0.000502162538,
   1.000107478156,
   4.665876839271,
   -0.006351982789,
   0.998640481228),
  ('is_file',
   4,
   0.003430531732,
   3,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('is_int',
   11,
   0.009433962264,
   4,
   4.672179139904,
   -4.9682156e-05,
   0.999989366498,
   4.662960020337,
   -0.009268801723,
   0.998016192683),
  ('is_number',
   6,
   0.005145797599,
   4,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('isinstance',
   14,
   0.012006861063,
   7,
   4.672385640933,
   0.000156818873,
   1.00003356404,
   4.663240232756,
   -0.008988589305,
   0.998076166719),
  ('item',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('items',
   3,
   0.002572898799,
   3,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('join',
   4,
   0.003430531732,
   3,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('json',
   4,
   0.003430531732,
   2,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('key',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('key_color',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('label',
   18,
   0.015437392796,
   3,
   4.672600154737,
   0.000371332676,
   1.00007947656,
   4.664452100669,
   -0.007776721391,
   0.998335543552),
  ('len',
   13,
   0.01114922813,
   7,
   4.672322134065,
   9.3312005e-05,
   1.000019971626,
   4.663080098421,
   -0.009148723639,
   0.998041893069),
  ('line',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('lines',
   8,
   0.006861063465,
   2,
   4.671919174362,
   -0.000309647698,
   0.999933725913,
   4.663363912525,
   -0.008864909535,
   0.998102637976),
  ('list',
   13,
   0.01114922813,
   6,
   4.672322134065,
   9.3312005e-05,
   1.000019971626,
   4.663080098421,
   -0.009148723639,
   0.998041893069),
  ('match',
   15,
   0.012864493997,
   3,
   4.672444680578,
   0.000215858518,
   1.000046200331,
   4.663461080704,
   -0.008767741356,
   0.998123434941),
  ('matches',
   7,
   0.006003430532,
   1,
   4.671826635274,
   -0.000402186786,
   0.999913919715,
   4.663677515108,
   -0.008551306952,
   0.998169758529),
  ('message',
   4,
   0.003430531732,
   2,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('name',
   36,
   0.030874785592,
   9,
   4.673184979273,
   0.000956157213,
   1.000204646915,
   4.677916751307,
   0.005687929246,
   1.001217390985),
  ('object',
   4,
   0.003430531732,
   2,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('parser',
   5,
   0.004288164666,
   1,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('path',
   30,
   0.025728987993,
   7,
   4.673031912216,
   0.000803090156,
   1.000171885879,
   4.672246383888,
   1.7561828e-05,
   1.000003758769),
  ('paths',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('pos',
   5,
   0.004288164666,
   1,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('print',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('r',
   32,
   0.027444253859,
   2,
   4.673086145491,
   0.000857323431,
   1.00018349346,
   4.674023111762,
   0.001794289702,
   1.000384032925),
  ('re',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('report',
   104,
   0.089193825043,
   9,
   4.674069590445,
   0.001840768385,
   1.000393980786,
   4.792169553572,
   0.119940731512,
   1.025670988318),
  ('reports',
   19,
   0.016295025729,
   4,
   4.672646103914,
   0.000417281854,
   1.000089311091,
   4.664882046668,
   -0.007346775392,
   0.998427565158),
  ('resolved',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('row',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('rows',
   5,
   0.004288164666,
   2,
   4.671699329109,
   -0.000529492951,
   0.999886672299,
   4.664572622302,
   -0.007656199758,
   0.998361338871),
  ('seed',
   12,
   0.010291595197,
   5,
   4.672253523873,
   2.4701813e-05,
   1.000005286944,
   4.662985033427,
   -0.009243788633,
   0.99802154625),
  ('seen',
   4,
   0.003430531732,
   1,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('seen_cubes',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('seen_final',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('set',
   6,
   0.005145797599,
   3,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('sorted',
   21,
   0.018010291595,
   8,
   4.672730984599,
   0.000502162538,
   1.000107478156,
   4.665876839271,
   -0.006351982789,
   0.998640481228),
  ('status',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('str',
   22,
   0.018867924528,
   9,
   4.672770365435,
   0.000541543375,
   1.000115906861,
   4.666437692091,
   -0.005791129969,
   0.998760520901),
  ('sum',
   6,
   0.005145797599,
   2,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('summary',
   9,
   0.007718696398,
   1,
   4.672011321632,
   -0.000217500428,
   0.99995344825,
   4.66314325767,
   -0.00908556439,
   0.998055411082),
  ('total_counted',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('type',
   6,
   0.005145797599,
   4,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('unique',
   6,
   0.005145797599,
   1,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('valid',
   6,
   0.005145797599,
   4,
   4.671745267246,
   -0.000483554814,
   0.999896504467,
   4.664084229746,
   -0.008144592314,
   0.998256807912),
  ('value',
   30,
   0.025728987993,
   4,
   4.673031912216,
   0.000803090156,
   1.000171885879,
   4.672246383888,
   1.7561828e-05,
   1.000003758769),
  ('verified',
   18,
   0.015437392796,
   6,
   4.672600154737,
   0.000371332676,
   1.00007947656,
   4.664452100669,
   -0.007776721391,
   0.998335543552),
  ('verified_percent',
   3,
   0.002572898799,
   3,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('warn',
   3,
   0.002572898799,
   3,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811),
  ('warnings',
   4,
   0.003430531732,
   3,
   4.671732864567,
   -0.000495957493,
   0.999893849914,
   4.665106980204,
   -0.007121841856,
   0.99847570782),
  ('widths',
   3,
   0.002572898799,
   1,
   4.671915850048,
   -0.000312972012,
   0.999933014408,
   4.665607586117,
   -0.006621235943,
   0.998582852811)])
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
            r"analyze_results identifier-chao-shen",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-shen", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_chao_shen_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao_shen_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_chao_shen_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_chao_shen_incidence_exact():
    profile = cs_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_analyze_results_identifier_chao_shen_exact():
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


def test_analyze_results_identifier_chao_shen_coverage_exact():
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


def test_analyze_results_identifier_chao_shen_pairwise_exact():
    profile = cs_profile(identifier_stream())
    assert profile["chao_shen_pairwise"] == (
        EXPECTED_CHAO_SHEN_PAIRWISE)
    assert len(EXPECTED_CHAO_SHEN_PAIRWISE) == 6


def test_analyze_results_identifier_chao_shen_comparators_exact():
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


def test_analyze_results_identifier_chao_shen_spectrum_exact():
    profile = cs_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_analyze_results_identifier_chao_shen_eligible_exact():
    profile = cs_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_chao_shen_eligible_ids():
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


def test_analyze_results_identifier_chao_shen_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_analyze_results_identifier_chao_shen_summary_exact():
    profile = cs_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_chao_shen_bands_exact():
    profile = cs_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao_shen_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_chao_shen_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_chao_shen_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_chao_shen_distribution():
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


def test_analyze_results_identifier_chao_shen_probes():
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


def test_analyze_results_identifier_chao_shen_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
