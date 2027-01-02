"""Static parity contract (#5593): scripts/analyze_results.py
identifier-mcintosh diversity profile vs documented
identifier-mcintosh anchors.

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

McIntosh profile: U = sqrt(sum f_i**2); diversity
D = (N-U)/(N-sqrt(N)) (0.0 if N<=1); evenness
E = (N-U)/(N-N/sqrt(V)) (0.0 if V<=1); then U/N,
RMS frequency U/sqrt(V), lambda = U**2/N**2,
1-lambda, 1/lambda, uniform minimum U_min = N/sqrt(V),
U-U_min, N-U, (U-U_min)/(N-U_min), sqrt(N), ln U,
D-E (each 0.0 on zero denominator / empty), floats
rounded to 12dp from raw values.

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
leave-one-occurrence-out U (one occurrence of that
identifier removed), delta U minus leave-one-out U, -log10(share of
lambda) (12dp). Aggregate count, mean/median/min/max
of share and of -log10(share); bands by raw share
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 by raw share.

Also TTR, mu, median, pop std, mean bands, top shares,
top/bottom-10, frequency-of-frequencies, first/last,
SHA-256 of ordered stream, documented
``identifier-mcintosh`` anchors in repo Markdown (exact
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
EXPECTED_MCINTOSH = (163.633737352662,
 0.885597364943,
 0.927881524303,
 0.140337682121,
 12.030591636953,
 0.019694665023,
 0.980305334977,
 50.775171795638,
 85.726024936138,
 77.907712416524,
 1002.366262647338,
 0.072118475697,
 34.146742157928,
 5.097630621446,
 -0.04228415936)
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
EXPECTED_COVERAGE = (0.963121783877,
 0.036878216123,
 209.986486486486,
 208.763157894737,
 24.986486486486,
 23.763157894737,
 1.135062089116,
 1.128449502134)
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
   163.581783826929,
   0.051953525733,
   2.519260680471),
  ('FileReport',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   163.594009670281,
   0.039727682381,
   2.737549619321),
  ('OSError',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('Optional',
   15,
   0.012864493997,
   0.000165495206,
   0.008403047505,
   163.545100813201,
   0.088636539461,
   2.075563181238),
  ('Path',
   17,
   0.014579759863,
   0.000212569398,
   0.010793247684,
   163.532871313385,
   0.100866039277,
   1.966847856593),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('Sequence',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('__name__',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   163.594009670281,
   0.039727682381,
   2.737549619321),
  ('add',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   163.587896862818,
   0.045840489844,
   2.621565725366),
  ('add_argument',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('aggregate',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('append',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   163.569557069768,
   0.064180282894,
   2.344960329033),
  ('args',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('argv',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('bool',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('by_seed',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('color',
   23,
   0.019725557461,
   0.000389097617,
   0.019756498357,
   163.496177325343,
   0.137560027319,
   1.704290027315),
  ('correct',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('counts',
   16,
   0.01372212693,
   0.000188296767,
   0.009560800717,
   163.538986177608,
   0.094751175054,
   2.019505734038),
  ('cube',
   14,
   0.012006861063,
   0.000144164713,
   0.007319988049,
   163.551215220187,
   0.082522132475,
   2.135489627993),
  ('cube_index',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   163.563443348445,
   0.070294004217,
   2.269383207254),
  ('cubes',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   163.45335726133,
   0.180380091332,
   1.47350318991),
  ('data',
   26,
   0.022298456261,
   0.000497221152,
   0.025246489393,
   163.477827242718,
   0.155910109944,
   1.597799003408),
  ('default_factory',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('deficient',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('dict',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   163.569557069768,
   0.064180282894,
   2.344960329033),
  ('digest',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('directory',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('duplicate_of',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   163.594009670281,
   0.039727682381,
   2.737549619321),
  ('entry',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   163.587896862818,
   0.045840489844,
   2.621565725366),
  ('error',
   44,
   0.037735849057,
   0.001423994304,
   0.072303555423,
   163.367683462795,
   0.266053889867,
   1.140840346377),
  ('errors',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('event',
   17,
   0.014579759863,
   0.000212569398,
   0.010793247684,
   163.532871313385,
   0.100866039277,
   1.966847856593),
  ('event_colors',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('events',
   10,
   0.008576329331,
   7.3553425e-05,
   0.00373468778,
   163.575670562587,
   0.058066790075,
   2.42774569935),
  ('exc',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('expected_color',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('field',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('filename_seed',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('final',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('final_entries',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('float',
   10,
   0.008576329331,
   7.3553425e-05,
   0.00373468778,
   163.575670562587,
   0.058066790075,
   2.42774569935),
  ('fmt',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   163.563443348445,
   0.070294004217,
   2.269383207254),
  ('found',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('get',
   23,
   0.019725557461,
   0.000389097617,
   0.019756498357,
   163.496177325343,
   0.137560027319,
   1.704290027315),
  ('glob',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('group',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   163.594009670281,
   0.039727682381,
   2.737549619321),
  ('headers',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('help',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('i',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('in_box',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('inputs',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('int',
   21,
   0.018010291595,
   0.000324370603,
   0.01646997311,
   163.508409569661,
   0.125327783001,
   1.783307109882),
  ('is_file',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('is_int',
   11,
   0.009433962264,
   8.8999644e-05,
   0.004518972214,
   163.569557069768,
   0.064180282894,
   2.344960329033),
  ('is_number',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('isinstance',
   14,
   0.012006861063,
   0.000144164713,
   0.007319988049,
   163.551215220187,
   0.082522132475,
   2.135489627993),
  ('item',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('items',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('join',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('json',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('key',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('key_color',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('label',
   18,
   0.015437392796,
   0.000238313096,
   0.012100388408,
   163.526756220504,
   0.106981132159,
   1.917200689143),
  ('len',
   13,
   0.01114922813,
   0.000124305288,
   0.006311622348,
   163.557329398593,
   0.076407954069,
   2.199858994736),
  ('line',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('lines',
   8,
   0.006861063465,
   4.7074192e-05,
   0.002390200179,
   163.587896862818,
   0.045840489844,
   2.621565725366),
  ('list',
   13,
   0.01114922813,
   0.000124305288,
   0.006311622348,
   163.557329398593,
   0.076407954069,
   2.199858994736),
  ('match',
   15,
   0.012864493997,
   0.000165495206,
   0.008403047505,
   163.545100813201,
   0.088636539461,
   2.075563181238),
  ('matches',
   7,
   0.006003430532,
   3.6041178e-05,
   0.001829997012,
   163.594009670281,
   0.039727682381,
   2.737549619321),
  ('message',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('name',
   36,
   0.030874785592,
   0.000953252385,
   0.04840155363,
   163.416645419003,
   0.21709193366,
   1.315140697815),
  ('object',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('parser',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('path',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   163.45335726133,
   0.180380091332,
   1.47350318991),
  ('paths',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('pos',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('print',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('r',
   32,
   0.027444253859,
   0.00075318707,
   0.038243202868,
   163.441120896793,
   0.192616455869,
   1.41744574271),
  ('re',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('report',
   104,
   0.089193825043,
   0.007955538426,
   0.403943830296,
   163.0,
   0.633737352662,
   0.393679020752),
  ('reports',
   19,
   0.016295025729,
   0.000265527864,
   0.013482222886,
   163.52064089894,
   0.113096453722,
   1.870238497444),
  ('resolved',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('row',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('rows',
   5,
   0.004288164666,
   1.8388356e-05,
   0.000933671945,
   163.60623460003,
   0.027502752632,
   3.029805690678),
  ('seed',
   12,
   0.010291595197,
   0.000105916932,
   0.005377950403,
   163.563443348445,
   0.070294004217,
   2.269383207254),
  ('seen',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('seen_cubes',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('seen_final',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('set',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('sorted',
   21,
   0.018010291595,
   0.000324370603,
   0.01646997311,
   163.508409569661,
   0.125327783001,
   1.783307109882),
  ('status',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('str',
   22,
   0.018867924528,
   0.000355998576,
   0.018075888856,
   163.502293561895,
   0.131443790767,
   1.742900337705),
  ('sum',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('summary',
   9,
   0.007718696398,
   5.9578274e-05,
   0.003025097102,
   163.581783826929,
   0.051953525733,
   2.519260680471),
  ('total_counted',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('type',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('unique',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('valid',
   6,
   0.005145797599,
   2.6479233e-05,
   0.001344487601,
   163.600122249343,
   0.033615103319,
   2.871443198582),
  ('value',
   30,
   0.025728987993,
   0.000661980823,
   0.033612190021,
   163.45335726133,
   0.180380091332,
   1.47350318991),
  ('verified',
   18,
   0.015437392796,
   0.000238313096,
   0.012100388408,
   163.526756220504,
   0.106981132159,
   1.917200689143),
  ('verified_percent',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('warn',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
   3.47350318991),
  ('warnings',
   4,
   0.003430531732,
   1.1768548e-05,
   0.000597550045,
   163.612346722367,
   0.021390630295,
   3.223625716694),
  ('widths',
   3,
   0.002572898799,
   6.619808e-06,
   0.0003361219,
   163.61845861638,
   0.015278736282,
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


def mcintosh_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    sumsq = sum(f ** 2 for f in freq.values())
    lam = (sumsq / total ** 2
           if total and distinct else 0.0)
    if total and distinct:
        u = math.sqrt(sumsq)
        d = ((total - u) / (total - math.sqrt(total))
             if total > 1 else 0.0)
        u_min = total / math.sqrt(distinct)
        e = ((total - u) / (total - u_min)
             if distinct > 1 else 0.0)
        mcintosh = tuple(
            rounded(float(x)) for x in [
                u, d, e, u / total,
                u / math.sqrt(distinct), lam, 1.0 - lam,
                1.0 / lam if lam else 0.0, u_min,
                u - u_min, total - u,
                (u - u_min) / (total - u_min)
                if distinct > 1 else 0.0,
                math.sqrt(total), math.log(u), d - e])
    else:
        mcintosh = (0.0,) * 15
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
    chao1 = (distinct + v1 ** 2 / (2 * v2)) if v2 else 0.0
    chao1_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1)) if distinct else 0.0
    coverage = (
        rounded(1.0 - v1 / total if total else 0.0),
        rounded(v1 / total if total else 0.0),
        rounded(float(chao1)),
        rounded(float(chao1_bc)),
        rounded(chao1 - distinct),
        rounded(chao1_bc - distinct),
        rounded(chao1 / distinct if distinct else 0.0),
        rounded(chao1_bc / distinct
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
        loo = math.sqrt(
            sum(g ** 2 for g in freq.values())
            - f ** 2 + (f - 1) ** 2) if total else 0.0
        u_all = math.sqrt(
            sum(g ** 2 for g in freq.values()))
        neglog = (-math.log10(share)
                  if share > 0 else 0.0)
        raw_share[ident] = share
        raw_neglog[ident] = neglog
        per_id.append((
            ident, f, rounded(float(p_i)),
            rounded(float(p2)),
            rounded(float(share)),
            rounded(float(loo)),
            rounded(u_all - loo),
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
        "mcintosh": mcintosh,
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
            r"analyze_results identifier-mcintosh",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mcintosh", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_mcintosh_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_mcintosh_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_mcintosh_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_mcintosh_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["mcintosh"] == EXPECTED_MCINTOSH
    assert len(EXPECTED_MCINTOSH) == 15

def test_analyze_results_identifier_mcintosh_relations():
    m = EXPECTED_MCINTOSH
    n, v = EXPECTED_TOTAL, EXPECTED_DISTINCT
    u = m[0]
    assert abs(u ** 2 / n ** 2
               - EXPECTED_TOTAL_LAMBDA) < 1e-9
    assert abs(m[1] - (n - u)
               / (n - math.sqrt(n))) < 1e-9
    assert abs(m[8] - n / math.sqrt(v)) < 1e-9
    assert abs(m[2] - (n - u) / (n - m[8])) < 1e-9
    assert abs(m[3] - u / n) < 1e-9
    assert abs(m[4] - u / math.sqrt(v)) < 1e-9
    assert abs(m[5] - EXPECTED_TOTAL_LAMBDA) < 1e-12
    assert abs(m[6] - (1.0 - m[5])) < 1e-12
    assert abs(m[7] - 1.0 / m[5]) < 1e-6
    assert abs(m[9] - (u - m[8])) < 1e-9
    assert abs(m[10] - (n - u)) < 1e-9
    assert abs(m[11] - m[9] / (n - m[8])) < 1e-9
    assert abs(m[11] - (1.0 - m[2])) < 1e-9
    assert abs(m[12] - math.sqrt(n)) < 1e-9
    assert abs(m[13] - math.log(u)) < 1e-9
    assert abs(m[14] - (m[1] - m[2])) < 1e-9
    assert m[8] <= u <= n
    assert 0.0 <= m[1] <= 1.0
    assert 0.0 <= m[2] <= 1.0


def test_analyze_results_identifier_mcintosh_spectrum_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_analyze_results_identifier_mcintosh_spectrum_relations():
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

def test_analyze_results_identifier_mcintosh_total_lambda():
    profile = mcintosh_profile(identifier_stream())
    assert profile["total_lambda"] == EXPECTED_TOTAL_LAMBDA
    assert abs(EXPECTED_TOTAL_LAMBDA - sum(
        row[4] for row in EXPECTED_SPECTRUM)) < 1e-9
    assert abs(EXPECTED_TOTAL_LAMBDA
               - EXPECTED_MCINTOSH[0] ** 2
               / EXPECTED_TOTAL ** 2) < 1e-9

def test_analyze_results_identifier_mcintosh_coverage_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_analyze_results_identifier_mcintosh_coverage_relations():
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


def test_analyze_results_identifier_mcintosh_eligible_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_mcintosh_eligible_ids():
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


def test_analyze_results_identifier_mcintosh_eligible_order():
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
        assert abs(entry[6] - (EXPECTED_MCINTOSH[0]
                               - entry[5])) < 1e-9


def test_analyze_results_identifier_mcintosh_summary_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_mcintosh_bands_exact():
    profile = mcintosh_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_mcintosh_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_mcintosh_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_mcintosh_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_mcintosh_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_mcintosh_probes():
    empty = mcintosh_profile([])
    assert empty["mcintosh"] == (0.0,) * 15
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["total_lambda"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = mcintosh_profile(["a"])
    assert single["mcintosh"] == (1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    assert single["coverage"][0] == 0.0
    assert single["coverage"][1] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = mcintosh_profile(["a", "b", "a"])
    assert trio["mcintosh"] == (2.2360679775, 0.602494190667, 0.869409023984, 0.7453559925, 1.581138830084, 0.555555555556, 0.444444444444, 1.8, 2.12132034356, 0.11474763394, 0.7639320225, 0.130590976016, 1.732050807569, 0.804718956217, -0.266914833317)
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["coverage"][0] == 0.666666666667
    assert trio["eligible"][0] == 0
    repeated = mcintosh_profile(["a"] * 10)
    assert repeated["mcintosh"] == (10.0, 0.0, 0.0, 1.0, 10.0, 1.0, 0.0, 1.0, 10.0, 0.0, 0.0, 0.0, 3.162277660168, 2.302585092994, 0.0)
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][4] == 1.0
    mixed = mcintosh_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["mcintosh"] == (3.741657386774, 0.636061424871, 0.890549332224, 0.623609564462, 2.160246899469, 0.388888888889, 0.611111111111, 2.571428571429, 3.464101615138, 0.277555771636, 2.258342613226, 0.109450667776, 2.449489742783, 1.319528664808, -0.254487907352)
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["coverage"][2] == 3.5
    uniform = mcintosh_profile(["a", "b", "c", "d"])
    assert uniform["mcintosh"] == (2.0, 1.0, 1.0, 0.5, 1.0, 0.25, 0.75, 4.0, 2.0, 0.0, 2.0, 0.0, 2.0, 0.69314718056, 0.0)

def test_analyze_results_identifier_mcintosh_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
