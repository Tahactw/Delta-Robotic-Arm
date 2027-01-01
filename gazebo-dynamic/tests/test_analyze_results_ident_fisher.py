"""Static parity contract (#5443): scripts/analyze_results.py
identifier-fisher log-series diversity profile vs documented
identifier-fisher anchors.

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

Fisher alpha: if 0 < V < N, solve V = alpha*ln(1+N/alpha)
for alpha > 0 by deterministic bisection, exactly 200
iterations on interval [1e-12, 1e12] (move lo up when
alpha*ln(1+N/alpha) < V, else move hi down; alpha is the
final midpoint). If not 0 < V < N, alpha = 0.0. Pinned
alpha, alpha/N, alpha/V, predicted
V_hat = alpha*ln(1+N/alpha), residual V-V_hat, and
x = N/(N+alpha), 1-x, -ln(1-x), V/alpha (each 0.0 on zero
denominator / alpha == 0), floats rounded to 12 decimal
places, from raw values.

Fisher log-series spectrum: for each k in 1..10 pinned
observed V_k = number of distinct identifiers with
f_i == k, type share V_k/V, token share k*V_k/N,
expected E_k = alpha*x**k/k, difference V_k-E_k, ratio
V_k/E_k, and chi contribution (V_k-E_k)**2/E_k (12dp,
0.0 on zero denominator). The same seven values
aggregated for f_i > 10 (token share = sum of those f_i
over N), labelled "gt10", where expected is V_hat minus
sum of E_k for k = 1..10. Also total chi contribution
summed over k = 1..10 plus the >10 cell (12dp).

Coverage and unseen richness: pinned Good-Turing
coverage C = 1-V1/N, unseen mass V1/N,
Chao1 = V + V1**2/(2*V2) (0.0 if V2 == 0),
bias-corrected Chao1_bc = V + V1*(V1-1)/(2*(V2+1)),
unseen estimates Chao1-V and Chao1_bc-V, and ratios
Chao1/V and Chao1_bc/V (12dp, 0.0 on zero denominator).

Eligible identifiers f_i >= 3 only (all zero/empty if
none): pinned per eligible identifier (sorted by
identifier) f_i, its spectrum-cell expected
E_{f_i} = alpha*x**f_i/f_i, observed cell V_{f_i},
ratio V_{f_i}/E_{f_i}, log-series tail expected
T_i = sum_{k=f_i}^{10000} alpha*x**k/k stopping early
before adding a term < 1e-15, tail share T_i/V, and
-log10(tail share) (12dp, 0.0 on zero denominator /
non-positive tail share). Aggregate over eligible:
count, mean/median/minimum/maximum of tail share and of
-log10(tail share) (12dp, from raw values); counts and
sorted identifier lists by raw tail share in bands
[0, 0.001), [0.001, 0.01), [0.01, 0.05), [0.05, inf);
top-10 eligible ranked by raw tail share descending,
identifier ascending tie-break, including f_i, tail
share, -log10(tail share); bottom-10 eligible ranked
by raw tail share ascending, identifier ascending
tie-break, including f_i, tail share, -log10(tail
share).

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
stream, and documented ``identifier-fisher`` anchors in
repo Markdown docs (exact set; no anchors invented).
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
EXPECTED_FISHER = (61.934962759515,
 0.053117463773,
 0.334783582484,
 185.0,
 0.0,
 0.949561691264,
 0.050438308736,
 2.98700429866,
 2.98700429866)
EXPECTED_SPECTRUM = [(1,
  43,
  0.232432432432,
  0.036878216123,
  58.811067986291,
  -15.811067986291,
  0.731154890947,
  4.250728297017),
 (2,
  37,
  0.2,
  0.06346483705,
  27.92236859105,
  9.07763140895,
  1.325102484746,
  2.95116052666),
 (3,
  25,
  0.135135135135,
  0.064322469983,
  17.676007695607,
  7.323992304393,
  1.414346521597,
  3.034670735527),
 (4,
  17,
  0.091891891892,
  0.058319039451,
  12.588344821676,
  4.411655178324,
  1.350455539693,
  1.54608899646),
 (5,
  11,
  0.059459459459,
  0.047169811321,
  9.562727999267,
  1.437272000733,
  1.150299370728,
  0.216021077275),
 (6,
  9,
  0.048648648649,
  0.046312178388,
  7.567000143401,
  1.432999856599,
  1.189374894865,
  0.271374197185),
 (7,
  5,
  0.027027027027,
  0.030017152659,
  6.158857246253,
  -1.158857246253,
  0.811838917527,
  0.218051833887),
 (8,
  3,
  0.016216216216,
  0.020583190395,
  5.117188040129,
  -2.117188040129,
  0.586259480104,
  0.875966480441),
 (9,
  2,
  0.010810810811,
  0.015437392796,
  4.319187315467,
  -2.319187315467,
  0.4630500726,
  1.245287460667),
 (10,
  2,
  0.010810810811,
  0.017152658662,
  3.691201330944,
  -1.691201330944,
  0.541829020063,
  0.77485937107),
 ('gt10',
  31,
  0.167567567568,
  0.600343053173,
  31.586048829914,
  -0.586048829914,
  0.981445959478,
  0.010873573738)]
EXPECTED_TOTAL_CHI = 15.395082549927
EXPECTED_COVERAGE = (0.963121783877,
 0.036878216123,
 209.986486486486,
 208.763157894737,
 24.986486486486,
 23.763157894737,
 1.135062089116,
 1.128449502134)
EXPECTED_ELIGIBLE = (105,
 (0.31675094986, 0.367579518407, 0.000253404636, 0.531170613095),
 (0.636439755299, 0.434648695573, 0.274765960228, 3.596185443585),
 [(1, ['report']),
  (0, []),
  (7, ['cubes', 'data', 'error', 'name', 'path', 'r', 'value']),
  (97,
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
    'widths'])],
 [('OSError', 3, 0.531170613095, 0.274765960228),
  ('REQUIRED_FIELDS', 3, 0.531170613095, 0.274765960228),
  ('add_argument', 3, 0.531170613095, 0.274765960228),
  ('aggregate', 3, 0.531170613095, 0.274765960228),
  ('argv', 3, 0.531170613095, 0.274765960228),
  ('by_seed', 3, 0.531170613095, 0.274765960228),
  ('default_factory', 3, 0.531170613095, 0.274765960228),
  ('deficient', 3, 0.531170613095, 0.274765960228),
  ('directory', 3, 0.531170613095, 0.274765960228),
  ('field', 3, 0.531170613095, 0.274765960228)],
 [('report', 104, 0.000253404636, 3.596185443585),
  ('error', 44, 0.011614366352, 1.935004479125),
  ('name', 36, 0.020545851334, 1.687275858687),
  ('r', 32, 0.027639268885, 1.558473449117),
  ('cubes', 30, 0.032172394363, 1.492516616445),
  ('path', 30, 0.032172394363, 1.492516616445),
  ('value', 30, 0.032172394363, 1.492516616445),
  ('data', 26, 0.043971431479, 1.356829395797),
  ('color', 23, 0.056098218196, 1.251050932679),
  ('get', 23, 0.056098218196, 1.251050932679)],
 [('EXPECTED_COLORS',
   9,
   4.319187315467,
   2,
   0.4630500726,
   39.596437476326,
   0.214034797169,
   0.669515614548),
  ('FileReport',
   7,
   6.158857246253,
   5,
   0.811838917527,
   50.872482762708,
   0.274986393312,
   0.5606887951),
  ('OSError',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('Optional',
   15,
   1.899732275366,
   2,
   1.052779923747,
   21.05153956125,
   0.113792105736,
   0.943887865832),
  ('Path',
   17,
   1.511405886974,
   2,
   1.323271278243,
   17.460638855561,
   0.094381831652,
   1.025111598634),
  ('REQUIRED_FIELDS',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('Sequence',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('__name__',
   7,
   6.158857246253,
   5,
   0.811838917527,
   50.872482762708,
   0.274986393312,
   0.5606887951),
  ('add',
   8,
   5.117188040129,
   3,
   0.586259480104,
   44.713625516455,
   0.241695273062,
   0.616731843193),
  ('add_argument',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('aggregate',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('append',
   11,
   3.186384889643,
   3,
   0.941505845622,
   31.586048829914,
   0.170735399081,
   0.767676425976),
  ('args',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('argv',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('bool',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('by_seed',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('color',
   23,
   0.818919677294,
   2,
   2.442241962738,
   10.378170366329,
   0.056098218196,
   1.251050932679),
  ('correct',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('counts',
   16,
   1.691168430324,
   1,
   0.591307159044,
   19.151807285884,
   0.103523282626,
   0.984961965385),
  ('cube',
   14,
   2.143544181087,
   2,
   0.933034185927,
   23.195083742338,
   0.12537883104,
   0.901775783591),
  ('cube_index',
   12,
   2.773529939425,
   3,
   1.081654089021,
   28.399663940271,
   0.153511696974,
   0.813858527432),
  ('cubes',
   30,
   0.437028928081,
   3,
   6.864534146916,
   5.951892957077,
   0.032172394363,
   1.492516616445),
  ('data',
   26,
   0.620247968587,
   1,
   1.612258404133,
   8.134714823703,
   0.043971431479,
   1.356829395797),
  ('default_factory',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('deficient',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('dict',
   11,
   3.186384889643,
   3,
   0.941505845622,
   31.586048829914,
   0.170735399081,
   0.767676425976),
  ('digest',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('directory',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('duplicate_of',
   7,
   6.158857246253,
   5,
   0.811838917527,
   50.872482762708,
   0.274986393312,
   0.5606887951),
  ('entry',
   8,
   5.117188040129,
   3,
   0.586259480104,
   44.713625516455,
   0.241695273062,
   0.616731843193),
  ('error',
   44,
   0.144378776574,
   1,
   6.926225749577,
   2.148657775164,
   0.011614366352,
   1.935004479125),
  ('errors',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('event',
   17,
   1.511405886974,
   2,
   1.323271278243,
   17.460638855561,
   0.094381831652,
   1.025111598634),
  ('event_colors',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('events',
   10,
   3.691201330944,
   2,
   0.541829020063,
   35.277250160859,
   0.190687838707,
   0.719677003602),
  ('exc',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('expected_color',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('field',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('filename_seed',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('final',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('final_entries',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('float',
   10,
   3.691201330944,
   2,
   0.541829020063,
   35.277250160859,
   0.190687838707,
   0.719677003602),
  ('fmt',
   12,
   2.773529939425,
   3,
   1.081654089021,
   28.399663940271,
   0.153511696974,
   0.813858527432),
  ('found',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('get',
   23,
   0.818919677294,
   2,
   2.442241962738,
   10.378170366329,
   0.056098218196,
   1.251050932679),
  ('glob',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('group',
   7,
   6.158857246253,
   5,
   0.811838917527,
   50.872482762708,
   0.274986393312,
   0.5606887951),
  ('headers',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('help',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('i',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('in_box',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('inputs',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('int',
   21,
   0.994726017627,
   2,
   2.010603889472,
   12.274515843615,
   0.06634873429,
   1.178167357595),
  ('is_file',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('is_int',
   11,
   3.186384889643,
   3,
   0.941505845622,
   31.586048829914,
   0.170735399081,
   0.767676425976),
  ('is_number',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('isinstance',
   14,
   2.143544181087,
   2,
   0.933034185927,
   23.195083742338,
   0.12537883104,
   0.901775783591),
  ('item',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('items',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('join',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('json',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('key',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('key_color',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('label',
   18,
   1.355441289654,
   2,
   1.475534215511,
   15.949232968586,
   0.0862120701,
   1.064431926622),
  ('len',
   13,
   2.431050258509,
   2,
   0.822689696768,
   25.626134000847,
   0.138519643248,
   0.85848863563),
  ('line',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('lines',
   8,
   5.117188040129,
   3,
   0.586259480104,
   44.713625516455,
   0.241695273062,
   0.616731843193),
  ('list',
   13,
   2.431050258509,
   2,
   0.822689696768,
   25.626134000847,
   0.138519643248,
   0.85848863563),
  ('match',
   15,
   1.899732275366,
   2,
   1.052779923747,
   21.05153956125,
   0.113792105736,
   0.943887865832),
  ('matches',
   7,
   6.158857246253,
   5,
   0.811838917527,
   50.872482762708,
   0.274986393312,
   0.5606887951),
  ('message',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('name',
   36,
   0.266973435852,
   1,
   3.745691015318,
   3.80098249678,
   0.020545851334,
   1.687275858687),
  ('object',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('parser',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('path',
   30,
   0.437028928081,
   3,
   6.864534146916,
   5.951892957077,
   0.032172394363,
   1.492516616445),
  ('paths',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('pos',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('print',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('r',
   32,
   0.369426318486,
   1,
   2.706899725227,
   5.113264743758,
   0.027639268885,
   1.558473449117),
  ('re',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('report',
   104,
   0.002737245891,
   1,
   365.33071560384,
   0.046879857708,
   0.000253404636,
   3.596185443585),
  ('reports',
   19,
   1.219334327443,
   1,
   0.820119615673,
   14.593791678932,
   0.078885360427,
   1.103003585838),
  ('resolved',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('row',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('rows',
   5,
   9.562727999267,
   11,
   1.150299370728,
   68.002210905375,
   0.367579518407,
   0.434648695573),
  ('seed',
   12,
   2.773529939425,
   3,
   1.081654089021,
   28.399663940271,
   0.153511696974,
   0.813858527432),
  ('seen',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('seen_cubes',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('seen_final',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('set',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('sorted',
   21,
   0.994726017627,
   2,
   2.010603889472,
   12.274515843615,
   0.06634873429,
   1.178167357595),
  ('status',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('str',
   22,
   0.901619459658,
   1,
   1.109115369337,
   11.279789825988,
   0.060971836897,
   1.2148707208),
  ('sum',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('summary',
   9,
   4.319187315467,
   2,
   0.4630500726,
   39.596437476326,
   0.214034797169,
   0.669515614548),
  ('total_counted',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('type',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('unique',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('valid',
   6,
   7.567000143401,
   9,
   1.189374894865,
   58.439482906108,
   0.31588909679,
   0.50046536392),
  ('value',
   30,
   0.437028928081,
   3,
   6.864534146916,
   5.951892957077,
   0.032172394363,
   1.492516616445),
  ('verified',
   18,
   1.355441289654,
   2,
   1.475534215511,
   15.949232968586,
   0.0862120701,
   1.064431926622),
  ('verified_percent',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('warn',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228),
  ('warnings',
   4,
   12.588344821676,
   17,
   1.350455539693,
   80.590555727051,
   0.435624625552,
   0.360887577863),
  ('widths',
   3,
   17.676007695607,
   25,
   1.414346521597,
   98.266563422659,
   0.531170613095,
   0.274765960228)])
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


def fisher_alpha(total, distinct):
    if not 0 < distinct < total:
        return 0.0
    lo, hi = 1e-12, 1e12
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if mid * math.log(1.0 + total / mid) < distinct:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def tail_expected(alpha, x, start):
    total = 0.0
    if not alpha:
        return 0.0
    for k in range(start, 10001):
        term = alpha * x ** k / k
        if term < 1e-15:
            break
        total += term
    return total


def fisher_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    alpha = fisher_alpha(total, distinct)
    if alpha:
        v_hat = alpha * math.log(1.0 + total / alpha)
        x = total / (total + alpha)
        fisher = (
            rounded(float(alpha)),
            rounded(alpha / total if total else 0.0),
            rounded(alpha / distinct if distinct else 0.0),
            rounded(float(v_hat)),
            rounded(distinct - v_hat),
            rounded(float(x)),
            rounded(1.0 - x),
            rounded(-math.log(1.0 - x)),
            rounded(distinct / alpha))
    else:
        v_hat = 0.0
        x = 0.0
        fisher = (
            0.0, 0.0, 0.0, 0.0, rounded(float(distinct)),
            0.0, 0.0, 0.0, 0.0)
    spectrum = []
    expected_sum = 0.0
    chi_sum = 0.0
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        ek = alpha * x ** k / k if alpha else 0.0
        expected_sum += ek
        chi = (vk - ek) ** 2 / ek if ek else 0.0
        chi_sum += chi
        spectrum.append((
            k, vk,
            rounded(vk / distinct if distinct else 0.0),
            rounded(k * vk / total if total else 0.0),
            rounded(float(ek)),
            rounded(vk - ek),
            rounded(vk / ek if ek else 0.0),
            rounded(float(chi))))
    gt = [f for f in freq.values() if f > 10]
    e_gt = v_hat - expected_sum
    chi_gt = (len(gt) - e_gt) ** 2 / e_gt if e_gt else 0.0
    chi_sum += chi_gt
    spectrum.append((
        "gt10", len(gt),
        rounded(len(gt) / distinct if distinct else 0.0),
        rounded(sum(gt) / total if total else 0.0),
        rounded(float(e_gt)),
        rounded(len(gt) - e_gt),
        rounded(len(gt) / e_gt if e_gt else 0.0),
        rounded(float(chi_gt))))
    total_chi = rounded(float(chi_sum))
    chao1 = (distinct + v1 ** 2 / (2 * v2)) if v2 else 0.0
    chao1_bc = distinct + v1 * (v1 - 1) / (2 * (v2 + 1))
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
        e_f = alpha * x ** f / f if alpha else 0.0
        v_f = sum(1 for g in freq.values() if g == f)
        tail = tail_expected(alpha, x, f)
        share = tail / distinct if distinct else 0.0
        neglog = (-math.log10(share)
                  if share > 0 else 0.0)
        raw_share[ident] = share
        raw_neglog[ident] = neglog
        per_id.append((
            ident, f, rounded(float(e_f)), v_f,
            rounded(v_f / e_f if e_f else 0.0),
            rounded(float(tail)),
            rounded(float(share)),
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
        "fisher": fisher,
        "spectrum": spectrum,
        "total_chi": total_chi,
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
            r"analyze_results identifier-fisher",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-fisher", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_fisher_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_fisher_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_fisher_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_fisher_alpha_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["fisher"] == EXPECTED_FISHER
    assert len(EXPECTED_FISHER) == 9


def test_analyze_results_identifier_fisher_alpha_relations():
    fisher = EXPECTED_FISHER
    alpha = fisher[0]
    assert alpha > 0.0
    assert abs(fisher[1]
               - alpha / EXPECTED_TOTAL) < 1e-9
    assert abs(fisher[2]
               - alpha / EXPECTED_DISTINCT) < 1e-9
    assert abs(fisher[3] - EXPECTED_DISTINCT) < 1e-6
    assert abs(fisher[4]
               - (EXPECTED_DISTINCT - fisher[3])) < 1e-9
    assert abs(fisher[5] - EXPECTED_TOTAL
               / (EXPECTED_TOTAL + alpha)) < 1e-9
    assert abs(fisher[6] - (1.0 - fisher[5])) < 1e-9
    assert abs(fisher[7]
               - (-math.log(1.0 - fisher[5]))) < 1e-9
    assert abs(fisher[8]
               - EXPECTED_DISTINCT / alpha) < 1e-9


def test_analyze_results_identifier_fisher_spectrum_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_analyze_results_identifier_fisher_spectrum_relations():
    alpha, x = EXPECTED_FISHER[0], EXPECTED_FISHER[5]
    for row in EXPECTED_SPECTRUM[:10]:
        k, vk = row[0], row[1]
        assert abs(row[2]
                   - vk / EXPECTED_DISTINCT) < 1e-9
        assert abs(row[3]
                   - k * vk / EXPECTED_TOTAL) < 1e-9
        assert abs(row[4] - alpha * x ** k / k) < 1e-9
        assert abs(row[5] - (vk - row[4])) < 1e-9
        if row[4]:
            assert abs(row[6] - vk / row[4]) < 1e-9
            assert abs(row[7]
                       - row[5] ** 2 / row[4]) < 1e-6
    gt = EXPECTED_SPECTRUM[10]
    assert abs(gt[4] - (EXPECTED_FISHER[3] - sum(
        row[4] for row in EXPECTED_SPECTRUM[:10]))) < 1e-9


def test_analyze_results_identifier_fisher_total_chi():
    profile = fisher_profile(identifier_stream())
    assert profile["total_chi"] == EXPECTED_TOTAL_CHI
    assert abs(EXPECTED_TOTAL_CHI - sum(
        row[7] for row in EXPECTED_SPECTRUM)) < 1e-6


def test_analyze_results_identifier_fisher_coverage_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_analyze_results_identifier_fisher_coverage_relations():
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


def test_analyze_results_identifier_fisher_eligible_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_fisher_eligible_ids():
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


def test_analyze_results_identifier_fisher_eligible_order():
    top_share = [e[2] for e in EXPECTED_ELIGIBLE[4]]
    bottom_share = [e[2] for e in EXPECTED_ELIGIBLE[5]]
    assert top_share == sorted(top_share, reverse=True)
    assert bottom_share == sorted(bottom_share)
    for stats in (EXPECTED_ELIGIBLE[1],
                  EXPECTED_ELIGIBLE[2]):
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]
    for entry in EXPECTED_ELIGIBLE[6]:
        if entry[6] > 0:
            assert abs(entry[7]
                       - (-math.log10(entry[6]))) < 1e-9
            assert abs(entry[6] - entry[5]
                       / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_fisher_summary_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_fisher_bands_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_fisher_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_fisher_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_fisher_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_fisher_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_analyze_results_identifier_fisher_probes():
    empty = fisher_profile([])
    assert empty["fisher"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["spectrum"][-1] == (
        "gt10", 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["total_chi"] == 0.0
    assert empty["coverage"] == (
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert empty["eligible"] == (
        0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = fisher_profile(["a"])
    assert single["fisher"] == (
        0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
    assert single["coverage"][0] == 0.0
    assert single["coverage"][1] == 1.0
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = fisher_profile(["a", "b", "a"])
    assert trio["fisher"][0] == 2.622302342873
    assert trio["fisher"][1] == 0.874100780958
    assert trio["fisher"][2] == 1.311151171436
    assert abs(trio["fisher"][3] - 2.0) < 1e-9
    assert trio["spectrum"][0][1] == 1
    assert trio["spectrum"][1][1] == 1
    assert trio["coverage"][0] == 0.666666666667
    assert trio["eligible"][0] == 0
    repeated = fisher_profile(["a"] * 10)
    assert repeated["fisher"][0] == 0.276628966336
    assert abs(repeated["fisher"][3] - 1.0) < 1e-9
    assert repeated["spectrum"][9][1] == 1
    assert repeated["eligible"][0] == 1
    assert repeated["eligible"][6][0][0] == "a"
    assert repeated["eligible"][6][0][1] == 10
    mixed = fisher_profile(
        ["a", "a", "a", "b", "b", "c"])
    assert mixed["fisher"][0] == 2.387715283895
    assert abs(mixed["fisher"][3] - 3.0) < 1e-9
    assert mixed["eligible"][0] == 1
    assert mixed["eligible"][4][0][0] == "a"
    assert mixed["coverage"][2] == 3.5


def test_analyze_results_identifier_fisher_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
