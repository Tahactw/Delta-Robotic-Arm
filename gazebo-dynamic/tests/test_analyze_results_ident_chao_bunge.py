"""Static parity contract (#5743): scripts/analyze_results.py
identifier-chao-bunge gamma-Poisson richness profile
vs documented identifier-chao-bunge anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Chao-Bunge tuple: V_1, V_2, S_rare=#{f_i<=10},
S_abund=#{f_i>10}, D2_rare=#{2<=f_i<=10},
n_rare=sum_{k=1}^{10} k*V_k,
Q_rare=sum_{k=1}^{10} k^2*V_k,
theta_10=1-V_1*Q_rare/n_rare^2 (0.0 if n_rare==0;
duplication fraction P(X>=2) estimator under the
gamma-Poisson model, cutoff delta=10),
S_cb=S_abund+D2_rare/theta_10 (fallback V if
theta_10<=0), unseen S_cb-V, completeness V/S_cb,
unseen share (S_cb-V)/S_cb, unseen/observed
(S_cb-V)/V, log S_cb, log unseen (0.0 if
unseen<=0), full-sample theta_full=
1-V_1*sum_i f_i^2/N^2 (0.0 if N==0),
S_full=(V-V_1)/theta_full (fallback V if
theta_full<=0), unseen_full S_full-V, ratio
S_full/S_cb, cutoff sensitivity for delta in
(3,5,10,20) each (delta, theta_delta, S_delta,
unseen_delta) with the same definitions at that
cutoff (S_abund/D2/n/Q restricted to f_i<=delta,
fallback V if theta_delta<=0). 12dp, 0.0 on
zero/non-positive denominator unless fallback stated.

Comparators in order: Chao1 classic
V+V_1^2/(2*V_2) if V_2>0 else V+V_1*(V_1-1)/2,
Chao1 bias-corrected V+V_1*(V_1-1)/(2*(V_2+1)),
abundance jackknife-1 V+V_1*(N-1)/N, abundance
jackknife-2 V+V_1*(2*N-3)/N-V_2*(N-2)^2/(N*(N-1))
(0.0 if N<2), abundance bootstrap
V+sum_i (1-p_i)^N, Good-Turing coverage 1-V_1/N,
coverage-implied V/(1-V_1/N) (fallback V if
denominator<=0), Margalef (V-1)/ln(N) (0.0 if
N<=1), Menhinick V/sqrt(N), TTR V/N. Pairwise
S_cb vs each comparator (label, diff, ratio).
Shares: hapax V_1/V, dis V_2/V, repeat (V-V_1)/V,
token V_1/N, 2*V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type, cumulative token
(gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i,
leave-one-occurrence-out S_cb (f_i decreased by 1,
N-1, V unchanged), delta, ratio, leave-one-type-out
S_cb (identifier excluded, N-f_i, V-1), delta, ratio.
Aggregates: count, mean/median/min/max of type
delta, type ratio, occurrence delta; bands by type
delta (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf)
counts+sorted lists; top/bottom-10 eligible by f_i
desc/asc, ident asc tie-break, with f_i, type
delta/ratio, occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands
(f_i>mu, f_i==mu, f_i<mu counts+sorted lists),
top-1/5/10 shares, top/bottom-10,
frequency-of-frequencies, first/last, SHA-256 of
ordered stream, documented ``identifier-chao-bunge``
anchors in repo Markdown (exact; none invented).
Stdlib only; target parsed as text, never
imported/executed.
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
EXPECTED_CHAO_BUNGE = (43,
 37,
 154,
 31,
 111,
 466,
 2086,
 0.586942106136,
 220.115755778374,
 35.115755778374,
 0.840466868652,
 0.159533131348,
 0.189814896099,
 5.394153570606,
 3.558649912329,
 0.153129404011,
 927.32026821911,
 742.32026821911,
 4.212875470636,
 ((3, 0.514756944444, 200.445193929174, 15.445193929174),
  (5, 0.582675736961, 206.459838107098, 21.459838107098),
  (10, 0.586942106136, 220.115755778374, 35.115755778374),
  (20, 0.515674124721, 263.157985083462, 78.157985083462)))
EXPECTED_COMPARATORS = (209.986486486486,
 208.763157894737,
 227.963121783876,
 233.984535369077,
 207.461080910633,
 0.963121783877,
 192.083704363313,
 26.057397998632,
 5.417793567081,
 0.158662092624)
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 10.129269291888, 1.048237719776),
 ('chao1_bc', 11.352597883637, 1.054380274748),
 ('jackknife1', -7.847366005502, 0.965576160108),
 ('jackknife2', -13.868779590703, 0.940727793959),
 ('bootstrap', 12.654674867741, 1.060997825771),
 ('good_turing_coverage', 219.152633994498, 228.544052749407),
 ('coverage_implied', 28.032051415062, 1.145936645214),
 ('margalef', 194.058357779743, 8.447342124871),
 ('menhinick', 214.697962211293, 40.628302472765),
 ('ttr', 219.95709368575, 1387.324168851806)]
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
 (-0.748493156977, -0.558526332837, -2.455617698758, -0.43066970865),
 (0.996599547568, 0.997462579038, 0.988843971255, 0.998043439884),
 (0.060200479378, 0.0, -0.642211677356, 1.292411489197),
 ((7,
   ['EXPECTED_COLORS',
    'add',
    'entry',
    'events',
    'float',
    'lines',
    'summary']),
  (98,
   ['FileReport',
    'OSError',
    'Optional',
    'Path',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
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
    'cubes',
    'data',
    'default_factory',
    'deficient',
    'dict',
    'digest',
    'directory',
    'duplicate_of',
    'error',
    'errors',
    'event',
    'event_colors',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'final',
    'final_entries',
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
    'list',
    'match',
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
    'report',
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
    'total_counted',
    'type',
    'unique',
    'valid',
    'value',
    'verified',
    'verified_percent',
    'warn',
    'warnings',
    'widths']),
  (0, []),
  (0, []),
  (0, [])),
 [('report', 104, -1.0, 0.995456935845, 0.0),
  ('error', 44, -1.0, 0.995456935845, 0.0),
  ('name', 36, -1.0, 0.995456935845, 0.0),
  ('r', 32, -1.0, 0.995456935845, 0.0),
  ('cubes', 30, -1.0, 0.995456935845, 0.0),
  ('path', 30, -1.0, 0.995456935845, 0.0),
  ('value', 30, -1.0, 0.995456935845, 0.0),
  ('data', 26, -1.0, 0.995456935845, 0.0),
  ('color', 23, -1.0, 0.995456935845, 0.0),
  ('get', 23, -1.0, 0.995456935845, 0.0)],
 [('OSError', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('REQUIRED_FIELDS',
   3,
   -0.558526332837,
   0.997462579038,
   0.25300122404),
  ('add_argument', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('aggregate', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('argv', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('by_seed', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('default_factory',
   3,
   -0.558526332837,
   0.997462579038,
   0.25300122404),
  ('deficient', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('directory', 3, -0.558526332837, 0.997462579038, 0.25300122404),
  ('field', 3, -0.558526332837, 0.997462579038, 0.25300122404)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   219.600913105659,
   -0.514842672715,
   0.997661036708,
   218.332958233443,
   -1.782797544931,
   0.991900636378),
  ('FileReport',
   7,
   0.006003430532,
   219.85616826401,
   -0.259587514364,
   0.998820677268,
   219.276139410188,
   -0.839616368186,
   0.996185568974),
  ('OSError',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('Optional',
   15,
   0.012864493997,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('Path',
   17,
   0.014579759863,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('Sequence',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('__name__',
   7,
   0.006003430532,
   219.85616826401,
   -0.259587514364,
   0.998820677268,
   219.276139410188,
   -0.839616368186,
   0.996185568974),
  ('add',
   8,
   0.006861063465,
   219.72845437675,
   -0.387301401625,
   0.998240464885,
   218.871810320963,
   -1.243945457411,
   0.994348675982),
  ('add_argument',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('aggregate',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('append',
   11,
   0.009433962264,
   221.408167267571,
   1.292411489197,
   1.00587150831,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('args',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('argv',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('bool',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('by_seed',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('color',
   23,
   0.019725557461,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('correct',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('counts',
   16,
   0.01372212693,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('cube',
   14,
   0.012006861063,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('cube_index',
   12,
   0.010291595197,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('cubes',
   30,
   0.025728987993,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('data',
   26,
   0.022298456261,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('default_factory',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('deficient',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('dict',
   11,
   0.009433962264,
   221.408167267571,
   1.292411489197,
   1.00587150831,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('digest',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('directory',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('duplicate_of',
   7,
   0.006003430532,
   219.85616826401,
   -0.259587514364,
   0.998820677268,
   219.276139410188,
   -0.839616368186,
   0.996185568974),
  ('entry',
   8,
   0.006861063465,
   219.72845437675,
   -0.387301401625,
   0.998240464885,
   218.871810320963,
   -1.243945457411,
   0.994348675982),
  ('error',
   44,
   0.037735849057,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('errors',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('event',
   17,
   0.014579759863,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('event_colors',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('events',
   10,
   0.008576329331,
   219.473544101018,
   -0.642211677356,
   0.997082391149,
   217.660138079616,
   -2.455617698758,
   0.988843971255),
  ('exc',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('expected_color',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('field',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('filename_seed',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('final',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('final_entries',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('float',
   10,
   0.008576329331,
   219.473544101018,
   -0.642211677356,
   0.997082391149,
   217.660138079616,
   -2.455617698758,
   0.988843971255),
  ('fmt',
   12,
   0.010291595197,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('found',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('get',
   23,
   0.019725557461,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('glob',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('group',
   7,
   0.006003430532,
   219.85616826401,
   -0.259587514364,
   0.998820677268,
   219.276139410188,
   -0.839616368186,
   0.996185568974),
  ('headers',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('help',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('i',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('in_box',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('inputs',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('int',
   21,
   0.018010291595,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('is_file',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('is_int',
   11,
   0.009433962264,
   221.408167267571,
   1.292411489197,
   1.00587150831,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('is_number',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('isinstance',
   14,
   0.012006861063,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('item',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('items',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('join',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('json',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('key',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('key_color',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('label',
   18,
   0.015437392796,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('len',
   13,
   0.01114922813,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('line',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('lines',
   8,
   0.006861063465,
   219.72845437675,
   -0.387301401625,
   0.998240464885,
   218.871810320963,
   -1.243945457411,
   0.994348675982),
  ('list',
   13,
   0.01114922813,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('match',
   15,
   0.012864493997,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('matches',
   7,
   0.006003430532,
   219.85616826401,
   -0.259587514364,
   0.998820677268,
   219.276139410188,
   -0.839616368186,
   0.996185568974),
  ('message',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('name',
   36,
   0.030874785592,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('object',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('parser',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('path',
   30,
   0.025728987993,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('paths',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('pos',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('print',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('r',
   32,
   0.027444253859,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('re',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('report',
   104,
   0.089193825043,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('reports',
   19,
   0.016295025729,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('resolved',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('row',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('rows',
   5,
   0.004288164666,
   220.112115290669,
   -0.003640487705,
   0.999983461031,
   219.681899627113,
   -0.433856151261,
   0.998028963671),
  ('seed',
   12,
   0.010291595197,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('seen',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('seen_cubes',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('seen_final',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('set',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('sorted',
   21,
   0.018010291595,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('status',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('str',
   22,
   0.018867924528,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('sum',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('summary',
   9,
   0.007718696398,
   219.600913105659,
   -0.514842672715,
   0.997661036708,
   218.332958233443,
   -1.782797544931,
   0.991900636378),
  ('total_counted',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('type',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('unique',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('valid',
   6,
   0.005145797599,
   219.98405511811,
   -0.131700660264,
   0.999401675451,
   219.545970028352,
   -0.569785750023,
   0.997411426783),
  ('value',
   30,
   0.025728987993,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('verified',
   18,
   0.015437392796,
   220.115755778374,
   0.0,
   1.0,
   219.115755778374,
   -1.0,
   0.995456935845),
  ('verified_percent',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('warn',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038),
  ('warnings',
   4,
   0.003430531732,
   220.240349134261,
   0.124593355886,
   1.000566035609,
   219.685086069724,
   -0.43066970865,
   0.998043439884),
  ('widths',
   3,
   0.002572898799,
   220.368757002414,
   0.25300122404,
   1.001149400792,
   219.557229445537,
   -0.558526332837,
   0.997462579038)])
EXPECTED_SUMMARY = [0.158662092624, 6.302702702703, 3.0, 10.247491096677]
EXPECTED_BANDS = {'above': ['EXPECTED_COLORS',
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
 'equal': [],
 'below': ['ArgumentParser',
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
EXPECTED_BAND_COUNTS = {'above': 43, 'equal': 0, 'below': 142}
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
EXPECTED_FOF = {1: 43,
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
EXPECTED_SHA256 = "9148777b5557006514eae1be868e415d2bb23a4d603b8449944e8c6534db0015"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def r12(x):
    return round(float(x), 12)


def ratio(a, b):
    return a / b if b > 0 else 0.0


def median7(values):
    vals = sorted(values)
    if not vals:
        return 0.0
    pos = 0.5 * (len(vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return float(vals[lo])
    return vals[lo] + (vals[hi] - vals[lo]) * (pos - lo)


def stats(values):
    if not values:
        return (0.0, 0.0, 0.0, 0.0)
    return (r12(sum(values) / len(values)),
            r12(median7(values)), r12(min(values)),
            r12(max(values)))


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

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
        elif isinstance(node, ast.keyword):
            if node.arg is not None:
                ident = node.arg
        if ident is not None:
            out.append((node.lineno, node.col_offset,
                        len(out), ident))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    out.sort(key=lambda x: x[:3])
    return [x[3] for x in out]


def frequencies(ids):
    return Counter(ids)


def chao_bunge_at_cutoff(freq, delta):
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    s_abund = sum(1 for f in freq.values() if f > delta)
    d2 = sum(1 for f in freq.values()
             if 2 <= f <= delta)
    n_rare = sum(f for f in freq.values() if f <= delta)
    q_rare = sum(f * f for f in freq.values()
                 if f <= delta)
    theta = (1 - v1 * q_rare / n_rare ** 2
             if n_rare else 0.0)
    s_cb = (s_abund + d2 / theta
            if theta > 0 else float(v))
    return theta, s_cb


def chao_bunge_from_freqs(freq):
    return chao_bunge_at_cutoff(freq, 10)[1]


def chao_bunge_profile(ids):
    freq = frequencies(ids)
    n = len(ids)
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    s_rare = sum(1 for f in freq.values() if f <= 10)
    s_abund = v - s_rare
    d2_rare = sum(1 for f in freq.values()
                  if 2 <= f <= 10)
    n_rare = sum(f for f in freq.values() if f <= 10)
    q_rare = sum(f * f for f in freq.values()
                 if f <= 10)
    theta, s_cb = chao_bunge_at_cutoff(freq, 10)
    unseen = s_cb - v
    theta_full = (1 - v1 * sum(f * f
                               for f in freq.values())
                  / n ** 2 if n else 0.0)
    s_full = ((v - v1) / theta_full
              if theta_full > 0 else float(v))
    sensitivity = []
    for delta in (3, 5, 10, 20):
        th_d, s_d = chao_bunge_at_cutoff(freq, delta)
        sensitivity.append((delta, r12(th_d), r12(s_d),
                            r12(s_d - v)))
    chao_bunge = (
        v1, v2, s_rare, s_abund, d2_rare, n_rare,
        q_rare, r12(theta), r12(s_cb), r12(unseen),
        r12(ratio(v, s_cb)), r12(ratio(unseen, s_cb)),
        r12(ratio(unseen, v)),
        r12(math.log(s_cb) if s_cb > 0 else 0.0),
        r12(math.log(unseen) if unseen > 0 else 0.0),
        r12(theta_full), r12(s_full),
        r12(s_full - v), r12(ratio(s_full, s_cb)),
        tuple(sensitivity))
    chao1 = (v + v1 ** 2 / (2 * v2) if v2 > 0
             else v + v1 * (v1 - 1) / 2)
    chao1_bc = v + v1 * (v1 - 1) / (2 * (v2 + 1))
    jack1 = v + v1 * (n - 1) / n if n else 0.0
    jack2 = (v + v1 * (2 * n - 3) / n
             - v2 * (n - 2) ** 2 / (n * (n - 1))
             if n >= 2 else 0.0)
    bootstrap = v + sum((1 - f / n) ** n
                        for f in freq.values()) if n else 0.0
    gt_cov = 1 - v1 / n if n else 0.0
    gt_impl = v / gt_cov if gt_cov > 0 else float(v)
    margalef = (v - 1) / math.log(n) if n > 1 else 0.0
    menhinick = v / math.sqrt(n) if n else 0.0
    ttr = ratio(v, n)
    comp_raw = [chao1, chao1_bc, jack1, jack2,
                bootstrap, gt_cov, gt_impl, margalef,
                menhinick, ttr]
    labels = ["chao1", "chao1_bc", "jackknife1",
              "jackknife2", "bootstrap",
              "good_turing_coverage",
              "coverage_implied", "margalef",
              "menhinick", "ttr"]
    comparators = tuple(r12(x) for x in comp_raw)
    pairwise = [(label, r12(s_cb - x),
                 r12(ratio(s_cb, x)))
                for label, x in zip(labels, comp_raw)]
    shares = (r12(ratio(v1, v)), r12(ratio(v2, v)),
              r12(ratio(v - v1, v)), r12(ratio(v1, n)),
              r12(ratio(2 * v2, n)))
    spectrum = []
    cum_type = 0
    cum_token = 0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        cum_type += vk
        cum_token += k * vk
        spectrum.append((k, vk, r12(ratio(vk, v)),
                         r12(ratio(k * vk, n)),
                         r12(ratio(cum_type, v)),
                         r12(ratio(cum_token, n))))
    gt = [f for f in freq.values() if f > 10]
    spectrum.append(("gt10", len(gt),
                     r12(ratio(len(gt), v)),
                     r12(ratio(sum(gt), n)),
                     r12(ratio(cum_type + len(gt), v)),
                     r12(ratio(cum_token + sum(gt), n))))
    eligible_ids = sorted(x for x, f in freq.items()
                          if f >= 3)
    per = []
    for ident in eligible_ids:
        f = freq[ident]
        occ_freq = dict(freq)
        occ_freq[ident] = f - 1
        occ_s = chao_bunge_from_freqs(occ_freq)
        type_freq = {x: g for x, g in freq.items()
                     if x != ident}
        type_s = chao_bunge_from_freqs(type_freq)
        per.append((ident, f, r12(ratio(f, n)),
                    r12(occ_s), r12(occ_s - s_cb),
                    r12(ratio(occ_s, s_cb)), r12(type_s),
                    r12(type_s - s_cb),
                    r12(ratio(type_s, s_cb)),
                    occ_s - s_cb, type_s - s_cb,
                    ratio(type_s, s_cb)))
    type_deltas = [p[10] for p in per]
    type_ratios = [p[11] for p in per]
    occ_deltas = [p[9] for p in per]
    band_defs = [lambda d: d < -1,
                 lambda d: -1 <= d < -0.1,
                 lambda d: -0.1 <= d < 0,
                 lambda d: 0 <= d < 0.1,
                 lambda d: d >= 0.1]
    bands = tuple(
        (sum(1 for p in per if pred(p[10])),
         sorted(p[0] for p in per if pred(p[10])))
        for pred in band_defs)
    top = sorted(per, key=lambda p: (-p[1], p[0]))[:10]
    bottom = sorted(per, key=lambda p: (p[1], p[0]))[:10]
    eligible = (
        len(per), stats(type_deltas),
        stats(type_ratios), stats(occ_deltas), bands,
        [(p[0], p[1], p[7], p[8], p[4]) for p in top],
        [(p[0], p[1], p[7], p[8], p[4])
         for p in bottom],
        [p[:9] for p in per])
    mu = ratio(n, v)
    vals = list(freq.values())
    pop_std = (math.sqrt(sum((f - mu) ** 2
                             for f in vals) / v)
               if v else 0.0)
    summary = [r12(ttr), r12(mu),
               r12(median7(vals)), r12(pop_std)]
    mean_bands = {
        "above": sorted(x for x, f in freq.items()
                        if f > mu),
        "equal": sorted(x for x, f in freq.items()
                        if f == mu),
        "below": sorted(x for x, f in freq.items()
                        if f < mu)}
    return {"chao_bunge": chao_bunge,
            "comparators": comparators,
            "comparator_pairwise": pairwise,
            "shares": shares, "spectrum": spectrum,
            "eligible": eligible, "summary": summary,
            "bands": mean_bands}


def top_shares(ids):
    freq = frequencies(ids)
    ranked = sorted(freq.values(), reverse=True)
    n = len(ids)
    return [r12(ratio(sum(ranked[:k]), n))
            for k in (1, 5, 10)]


def at_frequency(ids, target):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == target)


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-chao-bunge",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao-bunge", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_chao_bunge_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao_bunge_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_chao_bunge_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_chao_bunge_core_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][:15] == (
        EXPECTED_CHAO_BUNGE[:15])


def test_analyze_results_identifier_chao_bunge_fit_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][15:19] == (
        EXPECTED_CHAO_BUNGE[15:19])


def test_analyze_results_identifier_chao_bunge_sensitivity():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["chao_bunge"][19:] == (
        EXPECTED_CHAO_BUNGE[19:])


def test_analyze_results_identifier_chao_bunge_comparators():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_analyze_results_identifier_chao_bunge_pairwise():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_analyze_results_identifier_chao_bunge_shares_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_analyze_results_identifier_chao_bunge_spectrum_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_analyze_results_identifier_chao_bunge_eligible_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_chao_bunge_eligible_ids():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_analyze_results_identifier_chao_bunge_eligible_order():
    profile = chao_bunge_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_analyze_results_identifier_chao_bunge_summary_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_analyze_results_identifier_chao_bunge_bands_exact():
    profile = chao_bunge_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_analyze_results_identifier_chao_bunge_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_analyze_results_identifier_chao_bunge_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_analyze_results_identifier_chao_bunge_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_analyze_results_identifier_chao_bunge_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_analyze_results_identifier_chao_bunge_probes():
    empty = chao_bunge_profile([])
    assert empty["chao_bunge"][7:9] == (0.0, 0.0)
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    probe = chao_bunge_profile(["a", "a", "b"])
    assert probe["chao_bunge"][:9] == (
        1, 1, 2, 0, 1, 3, 5,
        round(1 - 5 / 9, 12), 2.25)
    singletons = chao_bunge_profile(["a", "b"])
    assert singletons["chao_bunge"][7:9] == (0.0, 2.0)


def test_analyze_results_identifier_chao_bunge_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
