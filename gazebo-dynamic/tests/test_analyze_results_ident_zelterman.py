"""Static parity contract (#5713): scripts/analyze_results.py
identifier-zelterman truncated-Poisson richness profile
vs documented identifier-zelterman anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Zelterman tuple: V_1, V_2, lambda_z=2*V_2/V_1 (0.0
if V_1==0), q_z=1-exp(-lambda_z), S_z=V/q_z
(fallback V if q_z<=0), unseen S_z-V, completeness
V/S_z, unseen share (S_z-V)/S_z, unseen/observed
(S_z-V)/V, log S_z, log unseen (0.0 if unseen<=0),
V_2/V_1, V_1/V, V_2/V, 2*V_2/N, V_1/N, expected
singletons S_z*lambda_z*exp(-lambda_z), expected
doubletons S_z*(lambda_z^2/2)*exp(-lambda_z),
residuals V_1-exp1 and V_2-exp2, ratios V_1/exp1
and V_2/exp2, expected unseen S_z*exp(-lambda_z),
dS_z/dlambda=-V*exp(-lambda_z)/q_z^2 (0.0 if
q_z<=0), elasticity (lambda_z/S_z)*dS_z/dlambda,
finite differences at (V_1+1,V_2),
(max(V_1-1,0),V_2), (V_1,V_2+1), (V_1,max(V_2-1,0))
each (S_z recomputed, delta vs S_z, ratio vs S_z;
V unchanged, same fallback rules). 12dp, 0.0 on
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
S_z vs each comparator (label, diff, ratio).
Shares: hapax V_1/V, dis V_2/V, repeat (V-V_1)/V,
token V_1/N, 2*V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type, cumulative token
(gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i,
leave-one-occurrence-out S_z (f_i decreased by 1,
N-1, V unchanged), delta, ratio, leave-one-type-out
S_z (identifier excluded, N-f_i, V-1), delta, ratio.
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
ordered stream, documented ``identifier-zelterman``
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
EXPECTED_ZELTERMAN = (43,
 37,
 1.720930232558,
 0.821100347797,
 225.307418875468,
 40.307418875468,
 0.821100347797,
 0.178899652203,
 0.217877939867,
 5.417465775771,
 3.696535543213,
 0.860465116279,
 0.232432432432,
 0.2,
 0.06346483705,
 0.036878216123,
 69.366255739177,
 59.687243310455,
 -26.366255739177,
 -22.687243310455,
 0.619897953865,
 0.619897953865,
 40.307418875468,
 -49.089516261427,
 -0.374952733725,
 ((227.282617733928, 1.97519885846, 1.00876668362),
  (223.353739300691, -1.953679574777, 0.991328827144),
  (223.098344075546, -2.209074799922, 0.990195286019),
  (227.66908159297, 2.361662717502, 1.010481957182)))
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
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 15.320932388981, 1.072961515978),
 ('chao1_bc', 16.544260980731, 1.079248949611),
 ('jackknife1', -2.655702908409, 0.988350295927),
 ('jackknife2', -8.677116493609, 0.96291585476),
 ('bootstrap', 17.846337964834, 1.08602258258),
 ('good_turing_coverage', 224.344297091591, 233.934506152089),
 ('coverage_implied', 33.223714512155, 1.172964773989),
 ('margalef', 199.250020876836, 8.646581630572),
 ('menhinick', 219.889625308387, 41.58656399248),
 ('ttr', 225.148756782843, 1420.045677885381)]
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
 (-1.217877939867, -1.217877939867, -1.217877939867, -1.217877939867),
 (0.994594594595, 0.994594594595, 0.994594594595, 0.994594594595),
 (-0.525970190458, 0.0, -2.209074799922, 0.0),
 ((105,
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
    'cubes',
    'data',
    'default_factory',
    'deficient',
    'dict',
    'digest',
    'directory',
    'duplicate_of',
    'entry',
    'error',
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
    'summary',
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
  (0, []),
  (0, [])),
 [('report', 104, -1.217877939867, 0.994594594595, 0.0),
  ('error', 44, -1.217877939867, 0.994594594595, 0.0),
  ('name', 36, -1.217877939867, 0.994594594595, 0.0),
  ('r', 32, -1.217877939867, 0.994594594595, 0.0),
  ('cubes', 30, -1.217877939867, 0.994594594595, 0.0),
  ('path', 30, -1.217877939867, 0.994594594595, 0.0),
  ('value', 30, -1.217877939867, 0.994594594595, 0.0),
  ('data', 26, -1.217877939867, 0.994594594595, 0.0),
  ('color', 23, -1.217877939867, 0.994594594595, 0.0),
  ('get', 23, -1.217877939867, 0.994594594595, 0.0)],
 [('OSError', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('REQUIRED_FIELDS',
   3,
   -1.217877939867,
   0.994594594595,
   -2.209074799922),
  ('add_argument', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('aggregate', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('argv', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('by_seed', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('default_factory',
   3,
   -1.217877939867,
   0.994594594595,
   -2.209074799922),
  ('deficient', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('directory', 3, -1.217877939867, 0.994594594595, -2.209074799922),
  ('field', 3, -1.217877939867, 0.994594594595, -2.209074799922)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('FileReport',
   7,
   0.006003430532,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('OSError',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('Optional',
   15,
   0.012864493997,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('Path',
   17,
   0.014579759863,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('Sequence',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('__name__',
   7,
   0.006003430532,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('add',
   8,
   0.006861063465,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('add_argument',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('aggregate',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('append',
   11,
   0.009433962264,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('args',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('argv',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('bool',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('by_seed',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('color',
   23,
   0.019725557461,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('correct',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('counts',
   16,
   0.01372212693,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('cube',
   14,
   0.012006861063,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('cube_index',
   12,
   0.010291595197,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('cubes',
   30,
   0.025728987993,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('data',
   26,
   0.022298456261,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('default_factory',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('deficient',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('dict',
   11,
   0.009433962264,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('digest',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('directory',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('duplicate_of',
   7,
   0.006003430532,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('entry',
   8,
   0.006861063465,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('error',
   44,
   0.037735849057,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('errors',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('event',
   17,
   0.014579759863,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('event_colors',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('events',
   10,
   0.008576329331,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('exc',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('expected_color',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('field',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('filename_seed',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('final',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('final_entries',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('float',
   10,
   0.008576329331,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('fmt',
   12,
   0.010291595197,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('found',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('get',
   23,
   0.019725557461,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('glob',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('group',
   7,
   0.006003430532,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('headers',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('help',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('i',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('in_box',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('inputs',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('int',
   21,
   0.018010291595,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('is_file',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('is_int',
   11,
   0.009433962264,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('is_number',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('isinstance',
   14,
   0.012006861063,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('item',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('items',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('join',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('json',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('key',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('key_color',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('label',
   18,
   0.015437392796,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('len',
   13,
   0.01114922813,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('line',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('lines',
   8,
   0.006861063465,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('list',
   13,
   0.01114922813,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('match',
   15,
   0.012864493997,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('matches',
   7,
   0.006003430532,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('message',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('name',
   36,
   0.030874785592,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('object',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('parser',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('path',
   30,
   0.025728987993,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('paths',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('pos',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('print',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('r',
   32,
   0.027444253859,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('re',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('report',
   104,
   0.089193825043,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('reports',
   19,
   0.016295025729,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('resolved',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('row',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('rows',
   5,
   0.004288164666,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('seed',
   12,
   0.010291595197,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('seen',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('seen_cubes',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('seen_final',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('set',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('sorted',
   21,
   0.018010291595,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('status',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('str',
   22,
   0.018867924528,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('sum',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('summary',
   9,
   0.007718696398,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('total_counted',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('type',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('unique',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('valid',
   6,
   0.005145797599,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('value',
   30,
   0.025728987993,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('verified',
   18,
   0.015437392796,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('verified_percent',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('warn',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('warnings',
   4,
   0.003430531732,
   225.307418875468,
   0.0,
   1.0,
   224.0895409356,
   -1.217877939867,
   0.994594594595),
  ('widths',
   3,
   0.002572898799,
   223.098344075546,
   -2.209074799922,
   0.990195286019,
   224.0895409356,
   -1.217877939867,
   0.994594594595)])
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


def zelterman_s(v, v1, v2):
    lam = 2 * v2 / v1 if v1 else 0.0
    q = 1 - math.exp(-lam)
    return v / q if q > 0 else float(v)


def zelterman_from_freqs(freq):
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    return zelterman_s(v, v1, v2)


def zelterman_profile(ids):
    freq = frequencies(ids)
    n = len(ids)
    v = len(freq)
    v1 = sum(1 for f in freq.values() if f == 1)
    v2 = sum(1 for f in freq.values() if f == 2)
    lam = 2 * v2 / v1 if v1 else 0.0
    q = 1 - math.exp(-lam)
    s_z = v / q if q > 0 else float(v)
    unseen = s_z - v
    exp_neg = math.exp(-lam)
    exp1 = s_z * lam * exp_neg
    exp2 = s_z * (lam ** 2 / 2) * exp_neg
    deriv = -v * exp_neg / q ** 2 if q > 0 else 0.0
    fd = []
    for a, b in ((v1 + 1, v2), (max(v1 - 1, 0), v2),
                 (v1, v2 + 1), (v1, max(v2 - 1, 0))):
        s_pert = zelterman_s(v, a, b)
        fd.append((r12(s_pert), r12(s_pert - s_z),
                   r12(ratio(s_pert, s_z))))
    zelterman = (
        v1, v2, r12(lam), r12(q), r12(s_z),
        r12(unseen), r12(ratio(v, s_z)),
        r12(ratio(unseen, s_z)),
        r12(ratio(unseen, v)),
        r12(math.log(s_z) if s_z > 0 else 0.0),
        r12(math.log(unseen) if unseen > 0 else 0.0),
        r12(ratio(v2, v1)), r12(ratio(v1, v)),
        r12(ratio(v2, v)), r12(ratio(2 * v2, n)),
        r12(ratio(v1, n)), r12(exp1), r12(exp2),
        r12(v1 - exp1), r12(v2 - exp2),
        r12(ratio(v1, exp1)), r12(ratio(v2, exp2)),
        r12(s_z * exp_neg), r12(deriv),
        r12(ratio(lam, s_z) * deriv), tuple(fd))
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
    pairwise = [(label, r12(s_z - x),
                 r12(ratio(s_z, x)))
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
        occ_s = zelterman_from_freqs(occ_freq)
        type_freq = {x: g for x, g in freq.items()
                     if x != ident}
        type_s = zelterman_from_freqs(type_freq)
        per.append((ident, f, r12(ratio(f, n)),
                    r12(occ_s), r12(occ_s - s_z),
                    r12(ratio(occ_s, s_z)), r12(type_s),
                    r12(type_s - s_z),
                    r12(ratio(type_s, s_z)),
                    occ_s - s_z, type_s - s_z,
                    ratio(type_s, s_z)))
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
    return {"zelterman": zelterman,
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
        out += re.findall(r"analyze_results identifier-zelterman",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-zelterman", t,
                              flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_zelterman_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_zelterman_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) == (
        EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_zelterman_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) == (
        EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_zelterman_core_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][:16] == (
        EXPECTED_ZELTERMAN[:16])


def test_analyze_results_identifier_zelterman_fit_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][16:23] == (
        EXPECTED_ZELTERMAN[16:23])


def test_analyze_results_identifier_zelterman_sensitivity():
    profile = zelterman_profile(identifier_stream())
    assert profile["zelterman"][23:] == (
        EXPECTED_ZELTERMAN[23:])


def test_analyze_results_identifier_zelterman_comparators():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS


def test_analyze_results_identifier_zelterman_pairwise():
    profile = zelterman_profile(identifier_stream())
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)


def test_analyze_results_identifier_zelterman_shares_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["shares"] == EXPECTED_SHARES


def test_analyze_results_identifier_zelterman_spectrum_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM


def test_analyze_results_identifier_zelterman_eligible_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_zelterman_eligible_ids():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[0] == EXPECTED_ELIGIBLE[0]
    assert [row[0] for row in eligible[7]] == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]
    assert sorted(x for _, band in eligible[4]
                  for x in band) == [
        row[0] for row in EXPECTED_ELIGIBLE[7]]


def test_analyze_results_identifier_zelterman_eligible_order():
    profile = zelterman_profile(identifier_stream())
    eligible = profile["eligible"]
    assert eligible[5] == EXPECTED_ELIGIBLE[5]
    assert eligible[6] == EXPECTED_ELIGIBLE[6]
    assert eligible[1:4] == EXPECTED_ELIGIBLE[1:4]


def test_analyze_results_identifier_zelterman_summary_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_analyze_results_identifier_zelterman_bands_exact():
    profile = zelterman_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            profile["bands"].items()} == (
        EXPECTED_BAND_COUNTS)


def test_analyze_results_identifier_zelterman_top_shares():
    assert top_shares(identifier_stream()) == (
        EXPECTED_TOP_SHARES)


def test_analyze_results_identifier_zelterman_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_TOP10


def test_analyze_results_identifier_zelterman_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f) in
            enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_analyze_results_identifier_zelterman_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(
        freq.values()).items())) == EXPECTED_FOF


def test_analyze_results_identifier_zelterman_probes():
    empty = zelterman_profile([])
    assert empty["zelterman"][2:5] == (0.0, 0.0, 0.0)
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    probe = zelterman_profile(["a", "a", "b"])
    assert probe["zelterman"][:5] == (
        1, 1, 2.0, round(1 - math.exp(-2), 12),
        round(2 / (1 - math.exp(-2)), 12))
    singletons = zelterman_profile(["a", "b"])
    assert singletons["zelterman"][2:5] == (
        0.0, 0.0, 2.0)


def test_analyze_results_identifier_zelterman_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
