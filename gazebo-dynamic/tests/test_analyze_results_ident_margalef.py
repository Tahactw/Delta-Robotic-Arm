"""Static parity contract (#5473): scripts/analyze_results.py
identifier-margalef richness profile vs documented
identifier-margalef anchors.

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

Richness indices (12dp, 0.0 on zero/non-positive
denominator): Margalef D_Mg = (V-1)/ln(N), log-base
variants (V-1)/log10(N) and (V-1)/log2(N), Gleason-style
V/ln(N), Menhinick D_Mn = V/sqrt(N), TTR = V/N, ln(N),
log10(N), log2(N), sqrt(N); pairwise differences then
pairwise ratios among D_Mg, D_Mn, V/ln(N) and TTR in pair
order (D_Mg, D_Mn), (D_Mg, V/ln(N)), (D_Mg, TTR),
(D_Mn, V/ln(N)), (D_Mn, TTR), (V/ln(N), TTR), each
difference first-listed minus second-listed and each ratio
first-listed over second-listed; hapax share V1/V, dis
share V2/V, repeat share (V-V1)/V, token shares V1/N and
2*V2/N.

Margalef sensitivity (12dp, 0.0 where undefined):
dD_Mg/dV = 1/ln(N); dD_Mg/dN = -(V-1)/(N*(ln(N))**2);
elasticity wrt V = V/(V-1) (0.0 if V <= 1); elasticity
wrt N = -1/ln(N); one-token finite difference
D_Mg(N+1, V)-D_Mg(N, V); one-type finite difference
D_Mg(N, V+1)-D_Mg(N, V); ratio and difference of those
two finite differences (token over type, token minus
type). D_Mg(n, v) itself is 0.0 when ln(n) is not
positive.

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
Margalef D_occ = (V-1)/ln(N-1) with delta D_occ-D_Mg and
ratio D_occ/D_Mg, and leave-one-type Margalef
D_type = (V-2)/ln(N-f_i) with delta D_type-D_Mg and
ratio D_type/D_Mg (12dp, 0.0 on zero/non-positive
denominator). Aggregate over eligible: count,
mean/median/minimum/maximum of D_type delta and of
D_type ratio (12dp, from raw values); counts and sorted
identifier lists by raw D_type delta in bands
(-inf, -0.1), [-0.1, -0.01), [-0.01, 0), [0, inf);
top-10 eligible ranked by raw D_type delta descending,
identifier ascending tie-break, including f_i, D_type
delta, D_type ratio; bottom-10 eligible ranked by raw
D_type delta ascending, identifier ascending tie-break,
including f_i, D_type delta, D_type ratio.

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
stream, and documented ``identifier-margalef`` anchors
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
EXPECTED_RICHNESS = (26.057397998632,
 59.999376193862,
 18.06161195548,
 26.199014292102,
 5.417793567081,
 0.158662092624,
 7.06133436691,
 3.066698550423,
 10.1873520732,
 34.146742157928,
 20.63960443155,
 -0.141616293471,
 25.898735906007,
 -20.781220725021,
 5.259131474457,
 26.040352199478,
 4.809595950085,
 0.994594594595,
 164.232032791375,
 0.206793794098,
 34.146742157928,
 165.12459818698,
 0.232432432432,
 0.2,
 0.767567567568,
 0.036878216123,
 0.06346483705)
EXPECTED_SENSITIVITY = (0.141616293471,
 -0.003164795988,
 1.005434782609,
 -0.141616293471,
 -0.003163055643,
 0.141616293471,
 -0.022335393518,
 -0.144779349114)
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
 (-0.109714195818, -0.125834868864, -0.132157886148, 0.205860419357),
 (0.995789518362, 0.995170858239, 0.99492820096, 1.007900267685),
 [(82,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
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
    'correct',
    'cube_index',
    'default_factory',
    'deficient',
    'dict',
    'digest',
    'directory',
    'duplicate_of',
    'entry',
    'errors',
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
    'glob',
    'group',
    'headers',
    'help',
    'i',
    'in_box',
    'inputs',
    'is_file',
    'is_int',
    'is_number',
    'item',
    'items',
    'join',
    'json',
    'key',
    'key_color',
    'len',
    'line',
    'lines',
    'list',
    'matches',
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
    'seed',
    'seen',
    'seen_cubes',
    'seen_final',
    'set',
    'status',
    'sum',
    'summary',
    'total_counted',
    'type',
    'unique',
    'valid',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (21,
   ['Optional',
    'Path',
    'color',
    'counts',
    'cube',
    'cubes',
    'data',
    'event',
    'get',
    'int',
    'isinstance',
    'label',
    'match',
    'name',
    'path',
    'r',
    'reports',
    'sorted',
    'str',
    'value',
    'verified']),
  (0, []),
  (2, ['error', 'report'])],
 [('report', 104, 0.205860419357, 1.007900267685),
  ('error', 44, 0.000331942595, 1.0000127389),
  ('name', 36, -0.026003241012, 0.999002078373),
  ('r', 32, -0.039081187691, 0.998500188404),
  ('cubes', 30, -0.045597963207, 0.998250095301),
  ('path', 30, -0.045597963207, 0.998250095301),
  ('value', 30, -0.045597963207, 0.998250095301),
  ('data', 26, -0.05858741951, 0.997751601311),
  ('color', 23, -0.068291163572, 0.997379202498),
  ('get', 23, -0.068291163572, 0.997379202498)],
 [('OSError', 3, -0.132157886148, 0.99492820096),
  ('REQUIRED_FIELDS', 3, -0.132157886148, 0.99492820096),
  ('add_argument', 3, -0.132157886148, 0.99492820096),
  ('aggregate', 3, -0.132157886148, 0.99492820096),
  ('argv', 3, -0.132157886148, 0.99492820096),
  ('by_seed', 3, -0.132157886148, 0.99492820096),
  ('default_factory', 3, -0.132157886148, 0.99492820096),
  ('deficient', 3, -0.132157886148, 0.99492820096),
  ('directory', 3, -0.132157886148, 0.99492820096),
  ('field', 3, -0.132157886148, 0.99492820096)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.944251204672,
   -0.11314679396,
   0.99565778617),
  ('FileReport',
   7,
   0.006003430532,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.937900141842,
   -0.11949785679,
   0.995414052593),
  ('OSError',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('Optional',
   15,
   0.012864493997,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.963389262193,
   -0.094008736438,
   0.996392243905),
  ('Path',
   17,
   0.014579759863,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.969797094182,
   -0.08760090445,
   0.996638156102),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('Sequence',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('__name__',
   7,
   0.006003430532,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.937900141842,
   -0.11949785679,
   0.995414052593),
  ('add',
   8,
   0.006861063465,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.941073913402,
   -0.11632408523,
   0.995535851844),
  ('add_argument',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('aggregate',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('append',
   11,
   0.009433962264,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.950616374544,
   -0.106781624087,
   0.995902061131),
  ('args',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('argv',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('bool',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('by_seed',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('color',
   23,
   0.019725557461,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.98910683506,
   -0.068291163572,
   0.997379202498),
  ('correct',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('counts',
   16,
   0.01372212693,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.966591389862,
   -0.09080660877,
   0.996515131374),
  ('cube',
   14,
   0.012006861063,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.960190703986,
   -0.097207294645,
   0.996269493422),
  ('cube_index',
   12,
   0.010291595197,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.9538042673,
   -0.103593731332,
   0.996024402308),
  ('cubes',
   30,
   0.025728987993,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.011800035424,
   -0.045597963207,
   0.998250095301),
  ('data',
   26,
   0.022298456261,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.998810579122,
   -0.05858741951,
   0.997751601311),
  ('default_factory',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('deficient',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('dict',
   11,
   0.009433962264,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.950616374544,
   -0.106781624087,
   0.995902061131),
  ('digest',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('directory',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('duplicate_of',
   7,
   0.006003430532,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.937900141842,
   -0.11949785679,
   0.995414052593),
  ('entry',
   8,
   0.006861063465,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.941073913402,
   -0.11632408523,
   0.995535851844),
  ('error',
   44,
   0.037735849057,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.057729941227,
   0.000331942595,
   1.0000127389),
  ('errors',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('event',
   17,
   0.014579759863,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.969797094182,
   -0.08760090445,
   0.996638156102),
  ('event_colors',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('events',
   10,
   0.008576329331,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.947432022697,
   -0.109965975935,
   0.995779855842),
  ('exc',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('expected_color',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('field',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('filename_seed',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('final',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('final_entries',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('float',
   10,
   0.008576329331,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.947432022697,
   -0.109965975935,
   0.995779855842),
  ('fmt',
   12,
   0.010291595197,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.9538042673,
   -0.103593731332,
   0.996024402308),
  ('found',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('get',
   23,
   0.019725557461,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.98910683506,
   -0.068291163572,
   0.997379202498),
  ('glob',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('group',
   7,
   0.006003430532,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.937900141842,
   -0.11949785679,
   0.995414052593),
  ('headers',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('help',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('i',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('in_box',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('inputs',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('int',
   21,
   0.018010291595,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.982655822507,
   -0.074742176125,
   0.997131633169),
  ('is_file',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('is_int',
   11,
   0.009433962264,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.950616374544,
   -0.106781624087,
   0.995902061131),
  ('is_number',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('isinstance',
   14,
   0.012006861063,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.960190703986,
   -0.097207294645,
   0.996269493422),
  ('item',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('items',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('join',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('json',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('key',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('key_color',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('label',
   18,
   0.015437392796,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.973006382364,
   -0.084391616268,
   0.996761318368),
  ('len',
   13,
   0.01114922813,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.956995708071,
   -0.10040229056,
   0.996146879648),
  ('line',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('lines',
   8,
   0.006861063465,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.941073913402,
   -0.11632408523,
   0.995535851844),
  ('list',
   13,
   0.01114922813,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.956995708071,
   -0.10040229056,
   0.996146879648),
  ('match',
   15,
   0.012864493997,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.963389262193,
   -0.094008736438,
   0.996392243905),
  ('matches',
   7,
   0.006003430532,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.937900141842,
   -0.11949785679,
   0.995414052593),
  ('message',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('name',
   36,
   0.030874785592,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.031394757619,
   -0.026003241012,
   0.999002078373),
  ('object',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('parser',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('path',
   30,
   0.025728987993,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.011800035424,
   -0.045597963207,
   0.998250095301),
  ('paths',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('pos',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('print',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('r',
   32,
   0.027444253859,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.01831681094,
   -0.039081187691,
   0.998500188404),
  ('re',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('report',
   104,
   0.089193825043,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.263258417988,
   0.205860419357,
   1.007900267685),
  ('reports',
   19,
   0.016295025729,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.97621926164,
   -0.081178736992,
   0.996884618449),
  ('resolved',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('row',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('rows',
   5,
   0.004288164666,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.931563129767,
   -0.125834868864,
   0.995170858239),
  ('seed',
   12,
   0.010291595197,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.9538042673,
   -0.103593731332,
   0.996024402308),
  ('seen',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('seen_cubes',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('seen_final',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('set',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('sorted',
   21,
   0.018010291595,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.982655822507,
   -0.074742176125,
   0.997131633169),
  ('status',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('str',
   22,
   0.018867924528,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.985879518667,
   -0.071518479965,
   0.997255348367),
  ('sum',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('summary',
   9,
   0.007718696398,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.944251204672,
   -0.11314679396,
   0.99565778617),
  ('total_counted',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('type',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('unique',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('valid',
   6,
   0.005145797599,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.934729882965,
   -0.122668115666,
   0.995292388147),
  ('value',
   30,
   0.025728987993,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   26.011800035424,
   -0.045597963207,
   0.998250095301),
  ('verified',
   18,
   0.015437392796,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.973006382364,
   -0.084391616268,
   0.996761318368),
  ('verified_percent',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('warn',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096),
  ('warnings',
   4,
   0.003430531732,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.928399875262,
   -0.12899812337,
   0.995049462599),
  ('widths',
   3,
   0.002572898799,
   26.060564537269,
   0.003166538637,
   1.000121521674,
   25.925240112484,
   -0.132157886148,
   0.99492820096)])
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


def margalef(total, distinct):
    if total <= 1:
        return 0.0
    return (distinct - 1) / math.log(total)


def margalef_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    ln_n = math.log(total) if total > 0 else 0.0
    log10_n = math.log10(total) if total > 0 else 0.0
    log2_n = math.log2(total) if total > 0 else 0.0
    sqrt_n = math.sqrt(total) if total > 0 else 0.0
    d_mg = safe_div(distinct - 1, ln_n)
    d_mn = safe_div(distinct, sqrt_n)
    gleason = safe_div(distinct, ln_n)
    ttr = safe_div(distinct, total)
    core = [d_mg, d_mn, gleason, ttr]
    pairs = [(0, 1), (0, 2), (0, 3),
             (1, 2), (1, 3), (2, 3)]
    richness = tuple(rounded(float(x)) for x in (
        [d_mg,
         safe_div(distinct - 1, log10_n),
         safe_div(distinct - 1, log2_n),
         gleason, d_mn, ttr,
         ln_n, log10_n, log2_n, sqrt_n]
        + [core[a] - core[b] for a, b in pairs]
        + [safe_div(core[a], core[b]) for a, b in pairs]
        + [safe_div(v1, distinct),
           safe_div(v2, distinct),
           safe_div(distinct - v1, distinct),
           safe_div(v1, total),
           safe_div(2 * v2, total)]))
    fd_token = (margalef(total + 1, distinct)
                - margalef(total, distinct))
    fd_type = (margalef(total, distinct + 1)
               - margalef(total, distinct))
    sensitivity = tuple(rounded(float(x)) for x in (
        safe_div(1.0, ln_n),
        safe_div(-(distinct - 1),
                 total * ln_n ** 2) if total else 0.0,
        distinct / (distinct - 1) if distinct > 1 else 0.0,
        safe_div(-1.0, ln_n) if ln_n > 0 else 0.0,
        fd_token,
        fd_type,
        safe_div(fd_token, fd_type),
        fd_token - fd_type))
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
    d_occ = safe_div(distinct - 1,
                     math.log(total - 1)
                     if total - 1 > 0 else 0.0)
    for ident in eligible_ids:
        f = freq[ident]
        rest = total - f
        d_type = safe_div(
            distinct - 2,
            math.log(rest) if rest > 0 else 0.0)
        delta_type = d_type - d_mg
        ratio_type = safe_div(d_type, d_mg)
        raw_delta[ident] = delta_type
        raw_ratio[ident] = ratio_type
        per_id.append((
            ident, f,
            rounded(safe_div(f, total)),
            rounded(float(d_occ)),
            rounded(d_occ - d_mg),
            rounded(safe_div(d_occ, d_mg)),
            rounded(float(d_type)),
            rounded(float(delta_type)),
            rounded(float(ratio_type))))
    if eligible_ids:
        deltas = [raw_delta[x] for x in eligible_ids]
        ratios = [raw_ratio[x] for x in eligible_ids]
        bands_e = [
            sorted(x for x in eligible_ids
                   if raw_delta[x] < -0.1),
            sorted(x for x in eligible_ids
                   if -0.1 <= raw_delta[x] < -0.01),
            sorted(x for x in eligible_ids
                   if -0.01 <= raw_delta[x] < 0),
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
        "richness": richness,
        "sensitivity": sensitivity,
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
            r"analyze_results identifier-margalef",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-margalef", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_margalef_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_margalef_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_margalef_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_margalef_richness_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["richness"] == EXPECTED_RICHNESS
    assert len(EXPECTED_RICHNESS) == 27


def test_analyze_results_identifier_margalef_richness_relations():
    r = EXPECTED_RICHNESS
    total, distinct = EXPECTED_TOTAL, EXPECTED_DISTINCT
    assert abs(r[0] - (distinct - 1)
               / math.log(total)) < 1e-9
    assert abs(r[1] - (distinct - 1)
               / math.log10(total)) < 1e-9
    assert abs(r[2] - (distinct - 1)
               / math.log2(total)) < 1e-9
    assert abs(r[3] - distinct / math.log(total)) < 1e-9
    assert abs(r[4] - distinct / math.sqrt(total)) < 1e-9
    assert abs(r[5] - distinct / total) < 1e-9
    assert abs(r[6] - math.log(total)) < 1e-9
    assert abs(r[7] - math.log10(total)) < 1e-9
    assert abs(r[8] - math.log2(total)) < 1e-9
    assert abs(r[9] - math.sqrt(total)) < 1e-9
    core = [r[0], r[4], r[3], r[5]]
    pairs = [(0, 1), (0, 2), (0, 3),
             (1, 2), (1, 3), (2, 3)]
    for i, (a, b) in enumerate(pairs):
        assert abs(r[10 + i] - (core[a] - core[b])) < 1e-9
        assert abs(r[16 + i] - core[a] / core[b]) < 1e-9


def test_analyze_results_identifier_margalef_share_relations():
    r = EXPECTED_RICHNESS
    v1 = EXPECTED_FREQUENCY_OF_FREQUENCIES[1]
    v2 = EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0)
    assert abs(r[22] - v1 / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[23] - v2 / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[24] - (EXPECTED_DISTINCT - v1)
               / EXPECTED_DISTINCT) < 1e-9
    assert abs(r[22] + r[24] - 1.0) < 1e-9
    assert abs(r[25] - v1 / EXPECTED_TOTAL) < 1e-9
    assert abs(r[26] - 2 * v2 / EXPECTED_TOTAL) < 1e-9


def test_analyze_results_identifier_margalef_sensitivity_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["sensitivity"] == EXPECTED_SENSITIVITY
    assert len(EXPECTED_SENSITIVITY) == 8


def test_analyze_results_identifier_margalef_sensitivity_rel():
    s = EXPECTED_SENSITIVITY
    total, distinct = EXPECTED_TOTAL, EXPECTED_DISTINCT
    ln_n = math.log(total)
    assert abs(s[0] - 1.0 / ln_n) < 1e-9
    assert abs(s[1] - (-(distinct - 1)
                       / (total * ln_n ** 2))) < 1e-9
    assert abs(s[2] - distinct / (distinct - 1)) < 1e-9
    assert abs(s[3] - (-1.0 / ln_n)) < 1e-9
    d_mg = (distinct - 1) / ln_n
    fd_token = (distinct - 1) / math.log(total + 1) - d_mg
    fd_type = distinct / ln_n - d_mg
    assert abs(s[4] - fd_token) < 1e-9
    assert abs(s[5] - fd_type) < 1e-9
    assert abs(s[5] - s[0]) < 1e-9
    assert abs(s[6] - fd_token / fd_type) < 1e-9
    assert abs(s[7] - (fd_token - fd_type)) < 1e-9


def test_analyze_results_identifier_margalef_spectrum_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_analyze_results_identifier_margalef_spectrum_relations():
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


def test_analyze_results_identifier_margalef_eligible_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_margalef_eligible_ids():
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


def test_analyze_results_identifier_margalef_eligible_order():
    top_delta = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_delta = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_delta == sorted(top_delta, reverse=True)
    assert bottom_delta == sorted(bottom_delta)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    d_mg = EXPECTED_RICHNESS[0]
    for entry in EXPECTED_ELIGIBLE[6]:
        assert abs(entry[2]
                   - entry[1] / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[4] - (entry[3] - d_mg)) < 1e-9
        assert abs(entry[5] - entry[3] / d_mg) < 1e-9
        assert abs(entry[7] - (entry[6] - d_mg)) < 1e-9
        assert abs(entry[8] - entry[6] / d_mg) < 1e-9


def test_analyze_results_identifier_margalef_summary_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_margalef_bands_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_margalef_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_margalef_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_margalef_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_margalef_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_margalef_probes():
    empty = margalef_profile([])
    assert empty["richness"] == (0.0,) * 27
    assert empty["sensitivity"] == (0.0,) * 8
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = margalef_profile(["a"])
    assert single["richness"][0] == 0.0
    assert single["richness"][4] == 1.0
    assert single["richness"][5] == 1.0
    assert single["sensitivity"][2] == 0.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = margalef_profile(["a", "b", "a"])
    assert trio["richness"][0] == 0.910239226627
    assert trio["richness"][3] == 1.820478453254
    assert trio["richness"][4] == 1.154700538379
    assert trio["sensitivity"][0] == 0.910239226627
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["eligible"][0] == 0
    repeated = margalef_profile(["a"] * 10)
    assert repeated["richness"][0] == 0.0
    assert repeated["richness"][3] == 0.434294481903
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = margalef_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["richness"][0] == 1.116221253102
    assert mixed["sensitivity"][4] == -0.088424568363
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["eligible"][6][0][6] == 0.910239226627


def test_analyze_results_identifier_margalef_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
