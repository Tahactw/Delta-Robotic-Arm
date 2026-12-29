"""Static parity contract (#5653): scripts/analyze_results.py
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
EXPECTED_ACE = (154.0,
 31.0,
 466.0,
 700.0,
 43.0,
 0.907725321888,
 1620.0,
 0.268359643102,
 0.268359643102,
 213.367353495232,
 28.367353495232,
 1.15333704592,
 169.654846335697,
 12.712507159535,
 0.832432432432,
 0.399656946827,
 0.167567567568,
 0.600343053173,
 0.963121783877,
 0.036878216123)
EXPECTED_SPECTRUM = [(1,
  43,
  0.232432432432,
  0.036878216123,
  3.1627973e-05,
  0.001605915745,
  0.001605915745,
  0.001256391527),
 (2,
  37,
  0.2,
  0.06346483705,
  0.000108859069,
  0.005527337915,
  0.00713325366,
  0.001081081081),
 (3,
  25,
  0.135135135135,
  0.064322469983,
  0.000165495206,
  0.008403047505,
  0.015536301165,
  0.00073046019),
 (4,
  17,
  0.091891891892,
  0.058319039451,
  0.000200065315,
  0.010158350762,
  0.025694651927,
  0.000496712929),
 (5,
  11,
  0.059459459459,
  0.047169811321,
  0.000202271918,
  0.010270391395,
  0.035965043322,
  0.000321402484),
 (6,
  9,
  0.048648648649,
  0.046312178388,
  0.000238313096,
  0.012100388408,
  0.04806543173,
  0.000262965668),
 (7,
  5,
  0.027027027027,
  0.030017152659,
  0.000180205891,
  0.009149985061,
  0.057215416791,
  0.000146092038),
 (8,
  3,
  0.016216216216,
  0.020583190395,
  0.000141222576,
  0.007170600538,
  0.064386017329,
  8.7655223e-05),
 (9,
  2,
  0.010810810811,
  0.015437392796,
  0.000119156548,
  0.006050194204,
  0.070436211533,
  5.8436815e-05),
 (10,
  2,
  0.010810810811,
  0.017152658662,
  0.00014710685,
  0.00746937556,
  0.077905587093,
  5.8436815e-05),
 ('gt10',
  31,
  0.167567567568,
  0.600343053173,
  0.018160340582,
  0.922094412907,
  1.0,
  0.000905770636)]
EXPECTED_TOTAL_LAMBDA = 0.019694665023
EXPECTED_COVERAGE = (0.907725321888,
 0.092274678112,
 213.367353495232,
 28.367353495232,
 1.15333704592,
 0.963121783877,
 0.036878216123,
 0.268359643102)
EXPECTED_ELIGIBLE = (105,
 (0.009455873775, 0.000933671945, 0.0003361219, 0.403943830296),
 (2.757930770298, 3.029805690678, 0.393679020752, 3.47350318991),
 [(53,
   ['OSError',
    'REQUIRED_FIELDS',
    'Sequence',
    'add_argument',
    'aggregate',
    'args',
    'argv',
    'by_seed',
    'correct',
    'default_factory',
    'deficient',
    'digest',
    'directory',
    'errors',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
    'found',
    'glob',
    'headers',
    'help',
    'in_box',
    'inputs',
    'is_file',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'line',
    'message',
    'object',
    'parser',
    'paths',
    'pos',
    'print',
    're',
    'resolved',
    'row',
    'rows',
    'seen',
    'seen_cubes',
    'seen_final',
    'status',
    'total_counted',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (34,
   ['EXPECTED_COLORS',
    'FileReport',
    'Optional',
    '__name__',
    'add',
    'append',
    'bool',
    'counts',
    'cube',
    'cube_index',
    'dict',
    'duplicate_of',
    'entry',
    'event_colors',
    'events',
    'float',
    'fmt',
    'group',
    'i',
    'is_int',
    'is_number',
    'isinstance',
    'len',
    'lines',
    'list',
    'match',
    'matches',
    'seed',
    'set',
    'sum',
    'summary',
    'type',
    'unique',
    'valid']),
  (16,
   ['Path',
    'color',
    'cubes',
    'data',
    'event',
    'get',
    'int',
    'label',
    'name',
    'path',
    'r',
    'reports',
    'sorted',
    'str',
    'value',
    'verified']),
  (2, ['error', 'report'])],
 [('report', 104, 0.403943830296, 0.393679020752),
  ('error', 44, 0.072303555423, 1.140840346377),
  ('name', 36, 0.04840155363, 1.315140697815),
  ('r', 32, 0.038243202868, 1.41744574271),
  ('cubes', 30, 0.033612190021, 1.47350318991),
  ('path', 30, 0.033612190021, 1.47350318991),
  ('value', 30, 0.033612190021, 1.47350318991),
  ('data', 26, 0.025246489393, 1.597799003408),
  ('color', 23, 0.019756498357, 1.704290027315),
  ('get', 23, 0.019756498357, 1.704290027315)],
 [('OSError', 3, 0.0003361219, 3.47350318991),
  ('REQUIRED_FIELDS', 3, 0.0003361219, 3.47350318991),
  ('add_argument', 3, 0.0003361219, 3.47350318991),
  ('aggregate', 3, 0.0003361219, 3.47350318991),
  ('argv', 3, 0.0003361219, 3.47350318991),
  ('by_seed', 3, 0.0003361219, 3.47350318991),
  ('default_factory', 3, 0.0003361219, 3.47350318991),
  ('deficient', 3, 0.0003361219, 3.47350318991),
  ('directory', 3, 0.0003361219, 3.47350318991),
  ('field', 3, 0.0003361219, 3.47350318991)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   5.9578274e-05,
   0.003025097102,
   213.083227965261,
   0.284125529971,
   2.519260680471),
  ('FileReport',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   213.232287320435,
   0.135066174797,
   2.737549619321),
  ('OSError',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('Optional',
   15,
   0.012864493997,
   0.000165495206,
   0.008403047505,
   213.367353495232,
   0.0,
   2.075563181238),
  ('Path',
   17,
   0.014579759863,
   0.000212569398,
   0.010793247684,
   213.367353495232,
   0.0,
   1.966847856593),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('Sequence',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('__name__',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   213.232287320435,
   0.135066174797,
   2.737549619321),
  ('add',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   213.157757642848,
   0.209595852384,
   2.621565725366),
  ('add_argument',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('aggregate',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('append',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   214.038743606292,
   -0.67139011106,
   2.344960329033),
  ('args',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('argv',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('bool',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('by_seed',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('color',
   23,
   0.019725557461,
   0.000389097617,
   0.019756498357,
   213.367353495232,
   0.0,
   1.704290027315),
  ('correct',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('counts',
   16,
   0.01372212693,
   0.000188296767,
   0.009560800717,
   213.367353495232,
   0.0,
   2.019505734038),
  ('cube',
   14,
   0.012006861063,
   0.000144164713,
   0.007319988049,
   213.367353495232,
   0.0,
   2.135489627993),
  ('cube_index',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   213.367353495232,
   0.0,
   2.269383207254),
  ('cubes',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   213.367353495232,
   0.0,
   1.47350318991),
  ('data',
   26,
   0.022298456261,
   0.000497221152,
   0.025246489393,
   213.367353495232,
   0.0,
   1.597799003408),
  ('default_factory',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('deficient',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('dict',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   214.038743606292,
   -0.67139011106,
   2.344960329033),
  ('digest',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('directory',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('duplicate_of',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   213.232287320435,
   0.135066174797,
   2.737549619321),
  ('entry',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   213.157757642848,
   0.209595852384,
   2.621565725366),
  ('error',
   44,
   0.037735849057,
   0.001423994304,
   0.072303555423,
   213.367353495232,
   0.0,
   1.140840346377),
  ('errors',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('event',
   17,
   0.014579759863,
   0.000212569398,
   0.010793247684,
   213.367353495232,
   0.0,
   1.966847856593),
  ('event_colors',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('events',
   10,
   0.008576329331,
   7.3553425e-05,
   0.00373468778,
   213.008698287674,
   0.358655207558,
   2.42774569935),
  ('exc',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('expected_color',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('field',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('filename_seed',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('final',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('final_entries',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('float',
   10,
   0.008576329331,
   7.3553425e-05,
   0.00373468778,
   213.008698287674,
   0.358655207558,
   2.42774569935),
  ('fmt',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   213.367353495232,
   0.0,
   2.269383207254),
  ('found',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('get',
   23,
   0.019725557461,
   0.000389097617,
   0.019756498357,
   213.367353495232,
   0.0,
   1.704290027315),
  ('glob',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('group',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   213.232287320435,
   0.135066174797,
   2.737549619321),
  ('headers',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('help',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('i',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('in_box',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('inputs',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('int',
   21,
   0.018010291595,
   0.000324370603,
   0.01646997311,
   213.367353495232,
   0.0,
   1.783307109882),
  ('is_file',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('is_int',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   214.038743606292,
   -0.67139011106,
   2.344960329033),
  ('is_number',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('isinstance',
   14,
   0.012006861063,
   0.000144164713,
   0.007319988049,
   213.367353495232,
   0.0,
   2.135489627993),
  ('item',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('items',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('join',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('json',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('key',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('key_color',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('label',
   18,
   0.015437392796,
   0.000238313096,
   0.012100388408,
   213.367353495232,
   0.0,
   1.917200689143),
  ('len',
   13,
   0.01114922813,
   0.000124305288,
   0.006311622348,
   213.367353495232,
   0.0,
   2.199858994736),
  ('line',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('lines',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   213.157757642848,
   0.209595852384,
   2.621565725366),
  ('list',
   13,
   0.01114922813,
   0.000124305288,
   0.006311622348,
   213.367353495232,
   0.0,
   2.199858994736),
  ('match',
   15,
   0.012864493997,
   0.000165495206,
   0.008403047505,
   213.367353495232,
   0.0,
   2.075563181238),
  ('matches',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   213.232287320435,
   0.135066174797,
   2.737549619321),
  ('message',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('name',
   36,
   0.030874785592,
   0.000953252385,
   0.04840155363,
   213.367353495232,
   0.0,
   1.315140697815),
  ('object',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('parser',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('path',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   213.367353495232,
   0.0,
   1.47350318991),
  ('paths',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('pos',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('print',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('r',
   32,
   0.027444253859,
   0.00075318707,
   0.038243202868,
   213.367353495232,
   0.0,
   1.41744574271),
  ('re',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('report',
   104,
   0.089193825043,
   0.007955538426,
   0.403943830296,
   213.367353495232,
   0.0,
   0.393679020752),
  ('reports',
   19,
   0.016295025729,
   0.000265527864,
   0.013482222886,
   213.367353495232,
   0.0,
   1.870238497444),
  ('resolved',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('row',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('rows',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   213.38134667561,
   -0.013993180378,
   3.029805690678),
  ('seed',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   213.367353495232,
   0.0,
   2.269383207254),
  ('seen',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('seen_cubes',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('seen_final',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('set',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('sorted',
   21,
   0.018010291595,
   0.000324370603,
   0.01646997311,
   213.367353495232,
   0.0,
   1.783307109882),
  ('status',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('str',
   22,
   0.018867924528,
   0.000355998576,
   0.018075888856,
   213.367353495232,
   0.0,
   1.742900337705),
  ('sum',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('summary',
   9,
   0.007718696398,
   5.9578274e-05,
   0.003025097102,
   213.083227965261,
   0.284125529971,
   2.519260680471),
  ('total_counted',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('type',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('unique',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('valid',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   213.306816998023,
   0.060536497209,
   2.871443198582),
  ('value',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   213.367353495232,
   0.0,
   1.47350318991),
  ('verified',
   18,
   0.015437392796,
   0.000238313096,
   0.012100388408,
   213.367353495232,
   0.0,
   1.917200689143),
  ('verified_percent',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('warn',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991),
  ('warnings',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   213.455876353197,
   -0.088522857965,
   3.223625716694),
  ('widths',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   213.530406030784,
   -0.163052535552,
   3.47350318991)])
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
            r"analyze_results identifier-ace",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-ace", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_ace_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_ace_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_ace_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_ace_exact():
    profile = ace_profile(identifier_stream())
    assert profile["ace"] == EXPECTED_ACE
    assert len(EXPECTED_ACE) == 20

def test_analyze_results_identifier_ace_relations():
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


def test_analyze_results_identifier_ace_spectrum_exact():
    profile = ace_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_analyze_results_identifier_ace_spectrum_relations():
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

def test_analyze_results_identifier_ace_total_lambda():
    profile = ace_profile(identifier_stream())
    assert profile["total_lambda"] == EXPECTED_TOTAL_LAMBDA
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9

def test_analyze_results_identifier_ace_coverage_exact():
    profile = ace_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_analyze_results_identifier_ace_coverage_relations():
    cov = EXPECTED_COVERAGE
    m = EXPECTED_ACE
    assert cov[0] == m[5]
    assert abs(cov[0] + cov[1] - 1.0) < 1e-9
    assert cov[2] == m[9] and cov[3] == m[10]
    assert cov[4] == m[11] and cov[5] == m[18]
    assert cov[6] == m[19] and cov[7] == m[8]
    assert abs(cov[5] + cov[6] - 1.0) < 1e-9
    assert cov[2] >= EXPECTED_DISTINCT


def test_analyze_results_identifier_ace_eligible_exact():
    profile = ace_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_ace_eligible_ids():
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


def test_analyze_results_identifier_ace_eligible_order():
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


def test_analyze_results_identifier_ace_summary_exact():
    profile = ace_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_ace_bands_exact():
    profile = ace_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_ace_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_ace_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_ace_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_ace_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_ace_probes():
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


def test_analyze_results_identifier_ace_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
