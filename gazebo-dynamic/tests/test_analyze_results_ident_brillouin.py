"""Static parity contract (#5503): scripts/analyze_results.py
identifier-brillouin diversity profile vs documented
identifier-brillouin anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; N = total
occurrences, V = distinct identifiers, f_i = frequency of
distinct identifier i, V1 = number with f_i == 1,
V2 = number with f_i == 2, mu = N/V (0.0 if V == 0),
median is type-7 Q(0.5), population std as usual).

Brillouin diversity (12dp, 0.0 on zero/non-positive
denominator): H_B = (ln(N!) - sum_i ln(f_i!))/N computed
exactly via math.lgamma as
(lgamma(N+1) - sum_i lgamma(f_i+1))/N; log-base variants
H_B_bits = H_B/ln(2) and H_B_log10 = H_B/ln(10);
gamma-uniform reference
H_B_uniform = (lgamma(N+1) - V*lgamma(mu+1))/N;
Brillouin evenness E_B = H_B/H_B_uniform; Shannon
H = -sum_i (f_i/N)*ln(f_i/N) in nats and bits H/ln(2);
differences and ratios H-H_B, H/H_B, H_B_uniform-H_B;
Miller-Madow correction (V-1)/(2N), H_MM = H+(V-1)/(2N),
difference H_MM-H_B and ratio H_MM/H_B; effective numbers
exp(H_B), exp(H), 2**H_B_bits and their pairwise ratios
in order exp(H_B)/exp(H), exp(H_B)/(2**H_B_bits),
exp(H)/(2**H_B_bits); hapax share V1/V, dis share V2/V,
repeat share (V-V1)/V, token shares V1/N and 2*V2/N.

Frequency spectrum: for each k in 1..10 pinned observed
V_k = number of distinct identifiers with f_i == k, type
share V_k/V, token share k*V_k/N, cumulative type share
sum_{j<=k} V_j/V, cumulative token share
sum_{j<=k} j*V_j/N (12dp, 0.0 on zero denominator). The
same five values aggregated for f_i > 10, labelled
"gt10", where cumulative values equal the full totals.

Eligible identifiers f_i >= 3 only (all zero/empty if
none): pinned per eligible identifier (sorted by
identifier) f_i, token share f_i/N, leave-one-occurrence
Brillouin H_occ = (lgamma(N) - [sum_j lgamma(f_j+1)
- lgamma(f_i+1) + lgamma(f_i)])/(N-1) with delta
H_occ-H_B and ratio H_occ/H_B, and leave-one-type
Brillouin H_type = (lgamma(N-f_i+1)
- [sum_j lgamma(f_j+1) - lgamma(f_i+1)])/(N-f_i) with
delta H_type-H_B and ratio H_type/H_B (12dp, 0.0 on
zero/non-positive denominator). Aggregate over eligible:
count, mean/median/minimum/maximum of H_type delta and
of H_type ratio (12dp, from raw values); counts and
sorted identifier lists by raw H_type delta in bands
(-inf, -0.01), [-0.01, -0.001), [-0.001, 0), [0, inf);
top-10 eligible ranked by raw H_type delta descending,
identifier ascending tie-break, including f_i, H_type
delta, H_type ratio; bottom-10 eligible ranked by raw
H_type delta ascending, identifier ascending tie-break,
including f_i, H_type delta, H_type ratio.

Also overall TTR V/N, mu, median, population std
(12dp); counts and sorted lists with f_i > mu,
f_i == mu, f_i < mu; total and distinct identifiers,
maximum/minimum frequency with sorted lists at each,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at V; 0.0 if N == 0) rounded
to 12dp, top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-brillouin`` anchors
in repo Markdown docs (exact set; no anchors invented).
Integer counts stay exact. Stdlib only; target script
is parsed as text, never imported/executed.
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
EXPECTED_DIVERSITY = (4.304690428209,
 6.210355533339,
 1.869503299273,
 4.930228493056,
 0.873121891667,
 4.549927325437,
 6.564157588813,
 0.245236897228,
 1.056969694178,
 0.625538064847,
 0.078902229846,
 4.628829555282,
 0.324139127073,
 1.075299056338,
 74.046289261992,
 94.625531195862,
 74.046289261992,
 0.782519139668,
 1.0,
 1.277924014005,
 0.232432432432,
 0.2,
 0.767567567568,
 0.036878216123,
 0.06346483705)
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
 (-0.006954566192, -0.007740861815, -0.011607263787, 0.094447634858),
 (0.998384421294, 0.998201761092, 0.997303577579, 1.021940633463),
 [(27,
   ['EXPECTED_COLORS',
    'Optional',
    'Path',
    'append',
    'color',
    'counts',
    'cube',
    'cube_index',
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
    'reports',
    'seed',
    'sorted',
    'str',
    'summary',
    'verified']),
  (76,
   ['FileReport',
    'OSError',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
    'add',
    'add_argument',
    'aggregate',
    'args',
    'argv',
    'bool',
    'by_seed',
    'correct',
    'cubes',
    'data',
    'default_factory',
    'deficient',
    'digest',
    'directory',
    'duplicate_of',
    'entry',
    'errors',
    'event_colors',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
    'found',
    'glob',
    'group',
    'headers',
    'help',
    'i',
    'in_box',
    'inputs',
    'is_file',
    'is_number',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'line',
    'lines',
    'matches',
    'message',
    'name',
    'object',
    'parser',
    'path',
    'paths',
    'pos',
    'print',
    'r',
    're',
    'resolved',
    'row',
    'rows',
    'seen',
    'seen_cubes',
    'seen_final',
    'set',
    'status',
    'sum',
    'total_counted',
    'type',
    'unique',
    'valid',
    'value',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (0, []),
  (2, ['error', 'report'])],
 [('report', 104, 0.094447634858, 1.021940633463),
  ('error', 44, 0.004319554742, 1.00100345305),
  ('name', 36, -0.002631513347, 0.99938868697),
  ('r', 32, -0.005489750795, 0.998724704857),
  ('OSError', 3, -0.0055680117, 0.998706524478),
  ('REQUIRED_FIELDS', 3, -0.0055680117, 0.998706524478),
  ('add_argument', 3, -0.0055680117, 0.998706524478),
  ('aggregate', 3, -0.0055680117, 0.998706524478),
  ('argv', 3, -0.0055680117, 0.998706524478),
  ('by_seed', 3, -0.0055680117, 0.998706524478)],
 [('Optional', 15, -0.011607263787, 0.997303577579),
  ('match', 15, -0.011607263787, 0.997303577579),
  ('counts', 16, -0.011592232937, 0.997307069316),
  ('cube', 14, -0.011565491673, 0.997313281439),
  ('isinstance', 14, -0.011565491673, 0.997313281439),
  ('Path', 17, -0.011523656507, 0.997322999946),
  ('event', 17, -0.011523656507, 0.997322999946),
  ('len', 13, -0.011463201774, 0.997337043868),
  ('list', 13, -0.011463201774, 0.997337043868),
  ('label', 18, -0.011404413257, 0.997350700719)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   4.304210239916,
   -0.000480188293,
   0.999888449982,
   4.294338640928,
   -0.010351787281,
   0.997595230725),
  ('FileReport',
   7,
   0.006003430532,
   4.303994519377,
   -0.000695908832,
   0.999838337078,
   4.295412341618,
   -0.009278086591,
   0.997844656487),
  ('OSError',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('Optional',
   15,
   0.012864493997,
   4.304648716846,
   -4.1711363e-05,
   0.999990310253,
   4.293083164421,
   -0.011607263787,
   0.997303577579),
  ('Path',
   17,
   0.014579759863,
   4.30475615302,
   6.5724811e-05,
   1.000015268185,
   4.293166771702,
   -0.011523656507,
   0.997322999946),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('Sequence',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('__name__',
   7,
   0.006003430532,
   4.303994519377,
   -0.000695908832,
   0.999838337078,
   4.295412341618,
   -0.009278086591,
   0.997844656487),
  ('add',
   8,
   0.006861063465,
   4.304109138598,
   -0.000581289611,
   0.999864963667,
   4.294824725936,
   -0.009865702273,
   0.997708150577),
  ('add_argument',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('aggregate',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('append',
   11,
   0.009433962264,
   4.30438248944,
   -0.000307938769,
   0.999928464364,
   4.293631152504,
   -0.011059275704,
   0.997430877809),
  ('args',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('argv',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('bool',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('by_seed',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('color',
   23,
   0.019725557461,
   4.30501562158,
   0.000325193371,
   1.000075543962,
   4.294561167844,
   -0.010129260365,
   0.997646924783),
  ('correct',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('counts',
   16,
   0.01372212693,
   4.304704114718,
   1.3686509e-05,
   1.000003179441,
   4.293098195272,
   -0.011592232937,
   0.997307069316),
  ('cube',
   14,
   0.012006861063,
   4.304589495497,
   -0.000100932712,
   0.999976552852,
   4.293124936536,
   -0.011565491673,
   0.997313281439),
  ('cube_index',
   12,
   0.010291595197,
   4.304457177317,
   -0.000233250892,
   0.999945814712,
   4.293394308639,
   -0.01129611957,
   0.997375857856),
  ('cubes',
   30,
   0.025728987993,
   4.305243692967,
   0.000553264758,
   1.000128526027,
   4.297943223248,
   -0.006747204961,
   0.998432592291),
  ('data',
   26,
   0.022298456261,
   4.305120859625,
   0.000430431416,
   1.000099991259,
   4.295804239154,
   -0.008886189055,
   0.997935696143),
  ('default_factory',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('deficient',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('dict',
   11,
   0.009433962264,
   4.30438248944,
   -0.000307938769,
   0.999928464364,
   4.293631152504,
   -0.011059275704,
   0.997430877809),
  ('digest',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('directory',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('duplicate_of',
   7,
   0.006003430532,
   4.303994519377,
   -0.000695908832,
   0.999838337078,
   4.295412341618,
   -0.009278086591,
   0.997844656487),
  ('entry',
   8,
   0.006861063465,
   4.304109138598,
   -0.000581289611,
   0.999864963667,
   4.294824725936,
   -0.009865702273,
   0.997708150577),
  ('error',
   44,
   0.037735849057,
   4.305572441681,
   0.000882013472,
   1.000204895912,
   4.30900998295,
   0.004319554742,
   1.00100345305),
  ('errors',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('event',
   17,
   0.014579759863,
   4.30475615302,
   6.5724811e-05,
   1.000015268185,
   4.293166771702,
   -0.011523656507,
   0.997322999946),
  ('event_colors',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('events',
   10,
   0.008576329331,
   4.304300678127,
   -0.000389750082,
   0.999909459208,
   4.293943604601,
   -0.010746823608,
   0.997503461913),
  ('exc',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('expected_color',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('field',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('filename_seed',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('final',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('final_entries',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('float',
   10,
   0.008576329331,
   4.304300678127,
   -0.000389750082,
   0.999909459208,
   4.293943604601,
   -0.010746823608,
   0.997503461913),
  ('fmt',
   12,
   0.010291595197,
   4.304457177317,
   -0.000233250892,
   0.999945814712,
   4.293394308639,
   -0.01129611957,
   0.997375857856),
  ('found',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('get',
   23,
   0.019725557461,
   4.30501562158,
   0.000325193371,
   1.000075543962,
   4.294561167844,
   -0.010129260365,
   0.997646924783),
  ('glob',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('group',
   7,
   0.006003430532,
   4.303994519377,
   -0.000695908832,
   0.999838337078,
   4.295412341618,
   -0.009278086591,
   0.997844656487),
  ('headers',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('help',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('i',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('in_box',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('inputs',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('int',
   21,
   0.018010291595,
   4.304937534217,
   0.000247106008,
   1.000057403897,
   4.293923427305,
   -0.010767000904,
   0.997498774631),
  ('is_file',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('is_int',
   11,
   0.009433962264,
   4.30438248944,
   -0.000307938769,
   0.999928464364,
   4.293631152504,
   -0.011059275704,
   0.997430877809),
  ('is_number',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('isinstance',
   14,
   0.012006861063,
   4.304589495497,
   -0.000100932712,
   0.999976552852,
   4.293124936536,
   -0.011565491673,
   0.997313281439),
  ('item',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('items',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('join',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('json',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('key',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('key_color',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('label',
   18,
   0.015437392796,
   4.304805216037,
   0.000114787828,
   1.000026665757,
   4.293286014952,
   -0.011404413257,
   0.997350700719),
  ('len',
   13,
   0.01114922813,
   4.304525883504,
   -0.000164544705,
   0.999961775485,
   4.293227226435,
   -0.011463201774,
   0.997337043868),
  ('line',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('lines',
   8,
   0.006861063465,
   4.304109138598,
   -0.000581289611,
   0.999864963667,
   4.294824725936,
   -0.009865702273,
   0.997708150577),
  ('list',
   13,
   0.01114922813,
   4.304525883504,
   -0.000164544705,
   0.999961775485,
   4.293227226435,
   -0.011463201774,
   0.997337043868),
  ('match',
   15,
   0.012864493997,
   4.304648716846,
   -4.1711363e-05,
   0.999990310253,
   4.293083164421,
   -0.011607263787,
   0.997303577579),
  ('matches',
   7,
   0.006003430532,
   4.303994519377,
   -0.000695908832,
   0.999838337078,
   4.295412341618,
   -0.009278086591,
   0.997844656487),
  ('message',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('name',
   36,
   0.030874785592,
   4.305400192157,
   0.000709763948,
   1.000164881531,
   4.302058914862,
   -0.002631513347,
   0.99938868697),
  ('object',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('parser',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('path',
   30,
   0.025728987993,
   4.305243692967,
   0.000553264758,
   1.000128526027,
   4.297943223248,
   -0.006747204961,
   0.998432592291),
  ('paths',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('pos',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('print',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('r',
   32,
   0.027444253859,
   4.305299090839,
   0.00060866263,
   1.000141395215,
   4.299200677414,
   -0.005489750795,
   0.998724704857),
  ('re',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('report',
   104,
   0.089193825043,
   4.306310811866,
   0.001620383657,
   1.000376422808,
   4.399138063067,
   0.094447634858,
   1.021940633463),
  ('reports',
   19,
   0.016295025729,
   4.304851625669,
   0.00016119746,
   1.000037446934,
   4.29345336318,
   -0.011237065029,
   0.997389576506),
  ('resolved',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('row',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('rows',
   5,
   0.004288164666,
   4.303705702006,
   -0.000984726203,
   0.999771243433,
   4.296949566394,
   -0.007740861815,
   0.998201761092),
  ('seed',
   12,
   0.010291595197,
   4.304457177317,
   -0.000233250892,
   0.999945814712,
   4.293394308639,
   -0.01129611957,
   0.997375857856),
  ('seen',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('seen_cubes',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('seen_final',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('set',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('sorted',
   21,
   0.018010291595,
   4.304937534217,
   0.000247106008,
   1.000057403897,
   4.293923427305,
   -0.010767000904,
   0.997498774631),
  ('status',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('str',
   22,
   0.018867924528,
   4.304977465561,
   0.000287037352,
   1.000066680138,
   4.294222208743,
   -0.010468219466,
   0.997568182976),
  ('sum',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('summary',
   9,
   0.007718696398,
   4.304210239916,
   -0.000480188293,
   0.999888449982,
   4.294338640928,
   -0.010351787281,
   0.997595230725),
  ('total_counted',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('type',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('unique',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('valid',
   6,
   0.005145797599,
   4.303862201197,
   -0.000828227012,
   0.999807598937,
   4.296114800923,
   -0.008575627286,
   0.998007841115),
  ('value',
   30,
   0.025728987993,
   4.305243692967,
   0.000553264758,
   1.000128526027,
   4.297943223248,
   -0.006747204961,
   0.998432592291),
  ('verified',
   18,
   0.015437392796,
   4.304805216037,
   0.000114787828,
   1.000026665757,
   4.293286014952,
   -0.011404413257,
   0.997350700719),
  ('verified_percent',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('warn',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478),
  ('warnings',
   4,
   0.003430531732,
   4.303514162477,
   -0.001176265732,
   0.999726747892,
   4.29794053925,
   -0.006749888959,
   0.998431968786),
  ('widths',
   3,
   0.002572898799,
   4.303267225076,
   -0.001423203133,
   0.999669383163,
   4.299122416509,
   -0.0055680117,
   0.998706524478)])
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


def safe_div(num, den):
    return num / den if den > 0 else 0.0


def brillouin_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    mu = total / distinct if distinct else 0.0
    lg_sum = sum(math.lgamma(f + 1)
                 for f in freq.values())
    lg_total = math.lgamma(total + 1) if total else 0.0
    h_b = safe_div(lg_total - lg_sum, total)
    h_b_bits = h_b / math.log(2)
    h_b_log10 = h_b / math.log(10)
    h_uniform = safe_div(
        lg_total - distinct * math.lgamma(mu + 1),
        total) if distinct else 0.0
    evenness = safe_div(h_b, h_uniform)
    shannon = -sum((f / total) * math.log(f / total)
                   for f in freq.values()) if total \
        else 0.0
    shannon_bits = shannon / math.log(2)
    mm_corr = safe_div(distinct - 1, 2 * total)
    h_mm = shannon + mm_corr
    eff_b = math.exp(h_b)
    eff_h = math.exp(shannon)
    eff_bits = 2 ** h_b_bits
    diversity = tuple(rounded(float(x)) for x in (
        h_b, h_b_bits, h_b_log10, h_uniform, evenness,
        shannon, shannon_bits,
        shannon - h_b, safe_div(shannon, h_b),
        h_uniform - h_b,
        mm_corr, h_mm, h_mm - h_b,
        safe_div(h_mm, h_b),
        eff_b, eff_h, eff_bits,
        safe_div(eff_b, eff_h),
        safe_div(eff_b, eff_bits),
        safe_div(eff_h, eff_bits),
        safe_div(v1, distinct),
        safe_div(v2, distinct),
        safe_div(distinct - v1, distinct),
        safe_div(v1, total),
        safe_div(2 * v2, total)))
    spectrum = []
    cum_types = 0
    cum_tokens = 0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        cum_types += vk
        cum_tokens += k * vk
        spectrum.append((
            k, vk,
            rounded(safe_div(vk, distinct)),
            rounded(safe_div(k * vk, total)),
            rounded(safe_div(cum_types, distinct)),
            rounded(safe_div(cum_tokens, total))))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append((
        "gt10", len(gt),
        rounded(safe_div(len(gt), distinct)),
        rounded(safe_div(sum(gt), total)),
        rounded(safe_div(distinct, distinct)),
        rounded(safe_div(total, total))))
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id = []
    raw_delta = {}
    raw_ratio = {}
    for ident in eligible_ids:
        f = freq[ident]
        h_occ = safe_div(
            math.lgamma(total)
            - (lg_sum - math.lgamma(f + 1)
               + math.lgamma(f)),
            total - 1) if total > 1 else 0.0
        rest = total - f
        h_type = safe_div(
            math.lgamma(rest + 1)
            - (lg_sum - math.lgamma(f + 1)),
            rest) if rest > 0 else 0.0
        delta_type = h_type - h_b
        ratio_type = safe_div(h_type, h_b)
        raw_delta[ident] = delta_type
        raw_ratio[ident] = ratio_type
        per_id.append((
            ident, f,
            rounded(safe_div(f, total)),
            rounded(float(h_occ)),
            rounded(h_occ - h_b),
            rounded(safe_div(h_occ, h_b)),
            rounded(float(h_type)),
            rounded(float(delta_type)),
            rounded(float(ratio_type))))
    if eligible_ids:
        deltas = [raw_delta[x] for x in eligible_ids]
        ratios = [raw_ratio[x] for x in eligible_ids]
        bands_e = [
            sorted(x for x in eligible_ids
                   if raw_delta[x] < -0.01),
            sorted(x for x in eligible_ids
                   if -0.01 <= raw_delta[x] < -0.001),
            sorted(x for x in eligible_ids
                   if -0.001 <= raw_delta[x] < 0),
            sorted(x for x in eligible_ids
                   if raw_delta[x] >= 0)]
        top = sorted(eligible_ids,
                     key=lambda x: (-raw_delta[x], x))[:10]
        bottom = sorted(
            eligible_ids,
            key=lambda x: (raw_delta[x], x))[:10]
        eligible = (
            len(eligible_ids),
            stats4(deltas), stats4(ratios),
            [(len(band), band) for band in bands_e],
            [(x, freq[x],
              rounded(float(raw_delta[x])),
              rounded(float(raw_ratio[x]))) for x in top],
            [(x, freq[x],
              rounded(float(raw_delta[x])),
              rounded(float(raw_ratio[x])))
             for x in bottom],
            per_id)
    else:
        eligible = (
            0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, [])],
            [], [], [])
    if total and distinct:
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
        "diversity": diversity,
        "spectrum": spectrum,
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
            r"analyze_results identifier-brillouin",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brillouin", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_brillouin_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_brillouin_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_brillouin_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_brillouin_diversity_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["diversity"] == EXPECTED_DIVERSITY
    assert len(EXPECTED_DIVERSITY) == 25


def test_analyze_results_identifier_brillouin_diversity_rel():
    d = EXPECTED_DIVERSITY
    assert abs(d[1] - d[0] / math.log(2)) < 1e-9
    assert abs(d[2] - d[0] / math.log(10)) < 1e-9
    assert abs(d[4] - d[0] / d[3]) < 1e-9
    assert abs(d[6] - d[5] / math.log(2)) < 1e-9
    assert abs(d[7] - (d[5] - d[0])) < 1e-9
    assert abs(d[8] - d[5] / d[0]) < 1e-9
    assert abs(d[9] - (d[3] - d[0])) < 1e-9
    assert abs(d[10] - (EXPECTED_DISTINCT - 1)
               / (2 * EXPECTED_TOTAL)) < 1e-9
    assert abs(d[11] - (d[5] + d[10])) < 1e-9
    assert abs(d[12] - (d[11] - d[0])) < 1e-9
    assert abs(d[13] - d[11] / d[0]) < 1e-9
    assert abs(d[14] - math.exp(d[0])) < 1e-6
    assert abs(d[15] - math.exp(d[5])) < 1e-6
    assert abs(d[16] - 2 ** d[1]) < 1e-6
    assert abs(d[17] - d[14] / d[15]) < 1e-9
    assert abs(d[18] - d[14] / d[16]) < 1e-9
    assert abs(d[19] - d[15] / d[16]) < 1e-9
    assert d[5] >= d[0]
    assert 0.0 < d[4] <= 1.0


def test_analyze_results_identifier_brillouin_share_relations():
    d = EXPECTED_DIVERSITY
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert abs(d[20] - v1 / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[21] - v2 / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[22] - (EXPECTED_DISTINCT - v1)
               / EXPECTED_DISTINCT) < 1e-9
    assert abs(d[20] + d[22] - 1.0) < 1e-9
    assert abs(d[23] - v1 / EXPECTED_TOTAL) < 1e-9
    assert abs(d[24] - 2 * v2 / EXPECTED_TOTAL) < 1e-9


def test_analyze_results_identifier_brillouin_spectrum_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_analyze_results_identifier_brillouin_spectrum_rel():
    cum_types = 0
    cum_tokens = 0
    for row in EXPECTED_SPECTRUM[:10]:
        k, vk = row[0], row[1]
        cum_types += vk
        cum_tokens += k * vk
        assert abs(row[2] - vk / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[3] - k * vk / EXPECTED_TOTAL) < 1e-9
        assert abs(row[4]
                   - cum_types / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[5]
                   - cum_tokens / EXPECTED_TOTAL) < 1e-9
    gt = EXPECTED_SPECTRUM[10]
    assert gt[4] == 1.0
    assert gt[5] == 1.0
    assert abs(gt[2] + EXPECTED_SPECTRUM[9][4]
               - 1.0) < 1e-9
    assert abs(gt[3] + EXPECTED_SPECTRUM[9][5]
               - 1.0) < 1e-9


def test_analyze_results_identifier_brillouin_eligible_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_brillouin_eligible_ids():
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


def test_analyze_results_identifier_brillouin_eligible_order():
    top_delta = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_delta = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_delta == sorted(top_delta, reverse=True)
    assert bottom_delta == sorted(bottom_delta)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    h_b = EXPECTED_DIVERSITY[0]
    for entry in EXPECTED_ELIGIBLE[6]:
        assert abs(entry[2]
                   - entry[1] / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[4] - (entry[3] - h_b)) < 1e-9
        assert abs(entry[5] - entry[3] / h_b) < 1e-9
        assert abs(entry[7] - (entry[6] - h_b)) < 1e-9
        assert abs(entry[8] - entry[6] / h_b) < 1e-9


def test_analyze_results_identifier_brillouin_summary_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_brillouin_bands_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_brillouin_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_brillouin_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_brillouin_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_brillouin_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_brillouin_probes():
    empty = brillouin_profile([])
    assert empty["diversity"][:14] == (0.0,) * 14
    assert empty["diversity"][14:17] == (1.0, 1.0, 1.0)
    assert empty["diversity"][17:20] == (1.0, 1.0, 1.0)
    assert empty["diversity"][20:] == (0.0,) * 5
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = brillouin_profile(["a"])
    assert single["diversity"][0] == 0.0
    assert single["diversity"][5] == 0.0
    assert single["diversity"][14] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = brillouin_profile(["a", "b", "a"])
    assert trio["diversity"][0] == 0.366204096223
    assert trio["diversity"][1] == 0.528320833574
    assert trio["diversity"][3] == 0.407464576094
    assert trio["diversity"][4] == 0.898738486013
    assert trio["diversity"][5] == 0.636514168295
    assert trio["diversity"][10] == 0.166666666667
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["eligible"][0] == 0
    repeated = brillouin_profile(["a"] * 10)
    assert repeated["diversity"][0] == 0.0
    assert repeated["diversity"][5] == 0.0
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = brillouin_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["diversity"][0] == 0.68239076037
    assert mixed["diversity"][5] == 1.011404264707
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    uniform = brillouin_profile(["a", "b", "c", "d"])
    assert uniform["diversity"][0] == 0.794513457587
    assert uniform["diversity"][4] == 1.0
    assert uniform["diversity"][6] == 2.0


def test_analyze_results_identifier_brillouin_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
