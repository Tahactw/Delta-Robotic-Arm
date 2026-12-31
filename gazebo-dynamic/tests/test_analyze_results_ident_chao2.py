"""Static parity contract (#5773): scripts/analyze_results.py
identifier-chao2 incidence-based richness profile vs
documented identifier-chao2 anchors.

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

Chao2 tuple: m, Q_1, Q_2, factor (m-1)/m,
classic S_chao2=V+factor*Q_1^2/(2*Q_2) (Q_2>0;
else V+factor*Q_1*(Q_1-1)/2), bias-corrected
S_bc=V+factor*Q_1*(Q_1-1)/(2*(Q_2+1)), unseen
classic/bc, completeness V/classic and V/bc,
unseen share (classic-V)/classic, Q_1/V, Q_2/V,
Q_1/Q_2, log classic, log unseen (0.0 if
unseen<=0), block-count sensitivity rows for
target blocks 5/10/20 (m,Q_1,Q_2,classic,bc,
unseen; m=min(target,N), m=0 if N=0) (12dp, 0.0
zero/non-positive denominator). Primary classic
at m=10. Pairwise rows (a,b,a-b,a/b) for a,b in
classic,bc,jackknife1,V in that pair order.

Comparators in order: ICE(5) (t=5 infrequent
g_i<=5, C_ice=1-Q_1/n_infreq, gamma2, S_ice;
V if C_ice<=0), incidence jackknife-1/2,
incidence bootstrap, abundance ACE(10), Chao1
classic, Chao1 bias-corrected, Good-Turing
1-V_1/N, Margalef (V-1)/ln(N), Menhinick
V/sqrt(N), TTR V/N (12dp, 0.0 zero/non-positive
denominator). Pairwise classic Chao2 vs each
comparator
(label, diff, ratio). Shares tuple: hapax V_1/V,
dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out classic Chao2 (LAST occurrence
removed, blocks rebuilt), its delta (recomputed-
primary) and ratio, leave-one-type-out classic Chao2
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
``identifier-chao2`` anchors in repo Markdown (exact;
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
EXPECTED_CHAO2 = (10,
 104,
 30,
 0.9,
 347.24,
 340.496774193548,
 162.24,
 155.496774193548,
 0.532772722037,
 0.543323796351,
 0.467227277963,
 0.562162162162,
 0.162162162162,
 3.466666666667,
 5.850016183524,
 5.089076720403,
 ((5, 109, 40, 303.81, 299.848780487805, 118.81),
  (10, 104, 30, 347.24, 340.496774193548, 162.24),
  (20, 85, 42, 266.71130952381, 263.872093023256, 81.71130952381)))
EXPECTED_CHAO2_PAIRWISE = [('classic', 'bc', 6.743225806452, 1.019804081323),
 ('classic', 'jackknife1', 68.64, 1.246374730797),
 ('classic', 'v', 162.24, 1.876972972973),
 ('bc', 'jackknife1', 61.896774193548, 1.222170761642),
 ('bc', 'v', 155.496774193548, 1.840523103749),
 ('jackknife1', 'v', 93.6, 1.505945945946)]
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
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', 22.919744963216, 1.070670100332),
 ('jackknife1', 68.64, 1.246374730797),
 ('jackknife2', 6.773333333333, 1.019894262777),
 ('bootstrap', 122.1474593032, 1.542654407494),
 ('ace10', 133.872646504768, 1.62742797486),
 ('chao1', 137.253513513514, 1.653630220735),
 ('chao1_bc', 138.476842105263, 1.663320307576),
 ('good_turing', 346.276878216124, 360.535921638468),
 ('margalef', 321.182602001368, 13.325966008511),
 ('menhinick', 341.822206432919, 64.092512145507),
 ('ttr', 347.081337907376, 2188.550486486487)]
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
 (0.669441556636, -1.0, -18.571818181818, 13.9475),
 (1.001927892975, 0.997120147448, 0.946515902022, 1.040166743463),
 (1.404945926313, 0.0, -5.233548387097, 18.338571428571),
 [(33,
   ['__name__',
    'color',
    'counts',
    'cube',
    'cube_index',
    'cubes',
    'data',
    'digest',
    'error',
    'event',
    'event_colors',
    'final',
    'get',
    'i',
    'in_box',
    'int',
    'key',
    'key_color',
    'label',
    'lines',
    'match',
    'name',
    'parser',
    'pos',
    'report',
    'reports',
    'seen',
    'seen_final',
    'set',
    'type',
    'unique',
    'value',
    'verified']),
  (20,
   ['append',
    'directory',
    'entry',
    'expected_color',
    'final_entries',
    'found',
    'glob',
    'inputs',
    'is_file',
    'is_int',
    'is_number',
    'item',
    'items',
    'list',
    'matches',
    'resolved',
    'sum',
    'summary',
    'valid',
    'verified_percent']),
  (0, []),
  (0, []),
  (52,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
    'Optional',
    'Path',
    'REQUIRED_FIELDS',
    'Sequence',
    'add',
    'add_argument',
    'aggregate',
    'args',
    'argv',
    'bool',
    'by_seed',
    'correct',
    'default_factory',
    'deficient',
    'dict',
    'duplicate_of',
    'errors',
    'events',
    'exc',
    'field',
    'filename_seed',
    'float',
    'fmt',
    'group',
    'headers',
    'help',
    'isinstance',
    'join',
    'json',
    'len',
    'line',
    'message',
    'object',
    'path',
    'paths',
    'print',
    'r',
    're',
    'row',
    'rows',
    'seed',
    'seen_cubes',
    'sorted',
    'status',
    'str',
    'total_counted',
    'warn',
    'warnings',
    'widths'])],
 [('report', 104, 9, -18.571818181818, 0.946515902022, 0.0),
  ('error', 44, 6, -6.233548387097, 0.982048299772, 0.0),
  ('name', 36, 9, -6.233548387097, 0.982048299772, 0.0),
  ('r', 32, 2, 7.837586206897, 1.022571092636, 0.0),
  ('cubes', 30, 8, -6.233548387097, 0.982048299772, 0.0),
  ('path', 30, 7, 7.837586206897, 1.022571092636, 0.0),
  ('value', 30, 4, -12.214193548387, 0.964824923545, 0.0),
  ('data', 26, 3, -14.0509375, 0.959535371789, 0.0),
  ('color', 23, 3, -6.233548387097, 0.982048299772, 0.0),
  ('get', 23, 6, -6.233548387097, 0.982048299772, 0.0)],
 [('OSError', 3, 2, 13.9475, 1.040166743463, 18.338571428571),
  ('REQUIRED_FIELDS', 3, 2, 13.9475, 1.040166743463, 8.837586206897),
  ('add_argument', 3, 1, 4.594482758621, 1.013231432895, 0.0),
  ('aggregate', 3, 2, 13.9475, 1.040166743463, 0.0),
  ('argv', 3, 1, 4.594482758621, 1.013231432895, 0.0),
  ('by_seed', 3, 2, 4.594482758621, 1.013231432895, 0.0),
  ('default_factory',
   3,
   1,
   4.594482758621,
   1.013231432895,
   8.837586206897),
  ('deficient', 3, 1, 4.594482758621, 1.013231432895, 0.0),
  ('directory', 3, 1, -1.0, 0.997120147448, 8.837586206897),
  ('field', 3, 1, 4.594482758621, 1.013231432895, 8.837586206897)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   6,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('FileReport',
   7,
   0.006003430532,
   4,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('OSError',
   3,
   0.002572898799,
   2,
   365.578571428571,
   18.338571428571,
   1.05281238172,
   361.1875,
   13.9475,
   1.040166743463),
  ('Optional',
   15,
   0.012864493997,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('Path',
   17,
   0.014579759863,
   6,
   347.24,
   0.0,
   1.0,
   349.375,
   2.135,
   1.006148485198),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   2,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   361.1875,
   13.9475,
   1.040166743463),
  ('Sequence',
   4,
   0.003430531732,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('__name__',
   7,
   0.006003430532,
   5,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('add',
   8,
   0.006861063465,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   349.375,
   2.135,
   1.006148485198),
  ('add_argument',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('aggregate',
   3,
   0.002572898799,
   2,
   347.24,
   0.0,
   1.0,
   361.1875,
   13.9475,
   1.040166743463),
  ('append',
   11,
   0.009433962264,
   4,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('args',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('argv',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('bool',
   6,
   0.005145797599,
   2,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('by_seed',
   3,
   0.002572898799,
   2,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('color',
   23,
   0.019725557461,
   3,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('correct',
   5,
   0.004288164666,
   2,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('counts',
   16,
   0.01372212693,
   5,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('cube',
   14,
   0.012006861063,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   338.001612903226,
   -9.238387096774,
   0.973394807347),
  ('cube_index',
   12,
   0.010291595197,
   2,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('cubes',
   30,
   0.025728987993,
   8,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('data',
   26,
   0.022298456261,
   3,
   347.24,
   0.0,
   1.0,
   333.1890625,
   -14.0509375,
   0.959535371789),
  ('default_factory',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('deficient',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('dict',
   11,
   0.009433962264,
   7,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('digest',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('directory',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('duplicate_of',
   7,
   0.006003430532,
   4,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('entry',
   8,
   0.006861063465,
   2,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('error',
   44,
   0.037735849057,
   6,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('errors',
   5,
   0.004288164666,
   4,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('event',
   17,
   0.014579759863,
   2,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   333.1890625,
   -14.0509375,
   0.959535371789),
  ('event_colors',
   6,
   0.005145797599,
   3,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('events',
   10,
   0.008576329331,
   5,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('exc',
   4,
   0.003430531732,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('expected_color',
   5,
   0.004288164666,
   3,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('field',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('filename_seed',
   5,
   0.004288164666,
   3,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('final',
   5,
   0.004288164666,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('final_entries',
   5,
   0.004288164666,
   4,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('float',
   10,
   0.008576329331,
   5,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('fmt',
   12,
   0.010291595197,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   349.375,
   2.135,
   1.006148485198),
  ('found',
   5,
   0.004288164666,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('get',
   23,
   0.019725557461,
   6,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('glob',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('group',
   7,
   0.006003430532,
   3,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('headers',
   5,
   0.004288164666,
   2,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('help',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('i',
   6,
   0.005145797599,
   1,
   347.24,
   0.0,
   1.0,
   330.30625,
   -16.93375,
   0.951233296855),
  ('in_box',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('inputs',
   4,
   0.003430531732,
   2,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('int',
   21,
   0.018010291595,
   7,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('is_file',
   4,
   0.003430531732,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   346.24,
   -1.0,
   0.997120147448),
  ('is_int',
   11,
   0.009433962264,
   4,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('is_number',
   6,
   0.005145797599,
   4,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('isinstance',
   14,
   0.012006861063,
   7,
   347.24,
   0.0,
   1.0,
   361.1875,
   13.9475,
   1.040166743463),
  ('item',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('items',
   3,
   0.002572898799,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   346.24,
   -1.0,
   0.997120147448),
  ('join',
   4,
   0.003430531732,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('json',
   4,
   0.003430531732,
   2,
   347.24,
   0.0,
   1.0,
   361.1875,
   13.9475,
   1.040166743463),
  ('key',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('key_color',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('label',
   18,
   0.015437392796,
   3,
   347.24,
   0.0,
   1.0,
   328.668181818182,
   -18.571818181818,
   0.946515902022),
  ('len',
   13,
   0.01114922813,
   7,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('line',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('lines',
   8,
   0.006861063465,
   2,
   347.24,
   0.0,
   1.0,
   338.001612903226,
   -9.238387096774,
   0.973394807347),
  ('list',
   13,
   0.01114922813,
   6,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('match',
   15,
   0.012864493997,
   3,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('matches',
   7,
   0.006003430532,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('message',
   4,
   0.003430531732,
   2,
   347.24,
   0.0,
   1.0,
   361.1875,
   13.9475,
   1.040166743463),
  ('name',
   36,
   0.030874785592,
   9,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('object',
   4,
   0.003430531732,
   2,
   347.24,
   0.0,
   1.0,
   361.1875,
   13.9475,
   1.040166743463),
  ('parser',
   5,
   0.004288164666,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('path',
   30,
   0.025728987993,
   7,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('paths',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('pos',
   5,
   0.004288164666,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('print',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('r',
   32,
   0.027444253859,
   2,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('re',
   4,
   0.003430531732,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('report',
   104,
   0.089193825043,
   9,
   347.24,
   0.0,
   1.0,
   328.668181818182,
   -18.571818181818,
   0.946515902022),
  ('reports',
   19,
   0.016295025729,
   4,
   347.24,
   0.0,
   1.0,
   328.668181818182,
   -18.571818181818,
   0.946515902022),
  ('resolved',
   4,
   0.003430531732,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   346.24,
   -1.0,
   0.997120147448),
  ('row',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('rows',
   5,
   0.004288164666,
   2,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('seed',
   12,
   0.010291595197,
   5,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('seen',
   4,
   0.003430531732,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('seen_cubes',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('seen_final',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   343.135,
   -4.105,
   0.988178205276),
  ('set',
   6,
   0.005145797599,
   3,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('sorted',
   21,
   0.018010291595,
   8,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('status',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('str',
   22,
   0.018867924528,
   9,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('sum',
   6,
   0.005145797599,
   2,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('summary',
   9,
   0.007718696398,
   1,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('total_counted',
   3,
   0.002572898799,
   1,
   356.077586206897,
   8.837586206897,
   1.025450945187,
   351.834482758621,
   4.594482758621,
   1.013231432895),
  ('type',
   6,
   0.005145797599,
   4,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('unique',
   6,
   0.005145797599,
   1,
   347.24,
   0.0,
   1.0,
   330.30625,
   -16.93375,
   0.951233296855),
  ('valid',
   6,
   0.005145797599,
   4,
   347.24,
   0.0,
   1.0,
   346.24,
   -1.0,
   0.997120147448),
  ('value',
   30,
   0.025728987993,
   4,
   347.24,
   0.0,
   1.0,
   335.025806451613,
   -12.214193548387,
   0.964824923545),
  ('verified',
   18,
   0.015437392796,
   6,
   347.24,
   0.0,
   1.0,
   341.006451612903,
   -6.233548387097,
   0.982048299772),
  ('verified_percent',
   3,
   0.002572898799,
   3,
   342.006451612903,
   -5.233548387097,
   0.984928152324,
   346.24,
   -1.0,
   0.997120147448),
  ('warn',
   3,
   0.002572898799,
   3,
   350.375,
   3.135,
   1.009028337749,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('warnings',
   4,
   0.003430531732,
   3,
   347.24,
   0.0,
   1.0,
   355.077586206897,
   7.837586206897,
   1.022571092636),
  ('widths',
   3,
   0.002572898799,
   1,
   347.24,
   0.0,
   1.0,
   351.834482758621,
   4.594482758621,
   1.013231432895)])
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


def chao2_profile(ids):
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
    classic, bc = cz["classic"], cz["bc"]
    sensitivity = []
    for target in (5, 10, 20):
        row = chao2_raw(ids, target)
        sensitivity.append((
            row["m"], row["q1"], row["q2"],
            r12(row["classic"]), r12(row["bc"]),
            r12(row["classic"] - distinct)))
    chao2 = (
        cz["m"], cz["q1"], cz["q2"], r12(cz["factor"]),
        r12(classic), r12(bc), r12(classic - distinct),
        r12(bc - distinct), r12(ratio(distinct, classic)),
        r12(ratio(distinct, bc)),
        r12(ratio(classic - distinct, classic)),
        r12(ratio(cz["q1"], distinct)),
        r12(ratio(cz["q2"], distinct)),
        r12(ratio(cz["q1"], cz["q2"])),
        r12(math.log(classic) if classic > 0 else 0.0),
        r12(math.log(classic - distinct)
            if classic > distinct else 0.0),
        tuple(sensitivity))
    jack1_raw = distinct + cz["q1"] * cz["factor"] \
        if cz["m"] else 0.0
    named = [("classic", classic), ("bc", bc),
             ("jackknife1", jack1_raw),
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
    primary = classic
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id, raw_td, raw_tr, raw_od = [], {}, {}, {}
    for ident in eligible_ids:
        last = max(i for i, x in enumerate(ids)
                   if x == ident)
        occ_seq = ids[:last] + ids[last + 1:]
        type_seq = [x for x in ids if x != ident]
        occ_est = chao2_raw(occ_seq, 10)["classic"]
        type_est = chao2_raw(type_seq, 10)["classic"]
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
        "incidence": incidence, "chao2": chao2,
        "chao2_pairwise": pairwise,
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
            r"analyze_results identifier-chao2",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao2", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_chao2_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao2_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_chao2_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_chao2_incidence_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_analyze_results_identifier_chao2_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["chao2"] == EXPECTED_CHAO2
    cz = EXPECTED_CHAO2
    assert cz[0] == 10
    assert abs(cz[3] - 0.9) < 1e-12
    assert cz[4] >= EXPECTED_DISTINCT
    assert cz[5] >= EXPECTED_DISTINCT
    assert abs(cz[6] - (cz[4] - EXPECTED_DISTINCT)) < 1e-9
    assert abs(cz[8] - EXPECTED_DISTINCT / cz[4]) < 1e-9
    assert [row[0] for row in cz[16]] == [5, 10, 20]
    assert cz[16][1][3] == cz[4]
    assert cz[16][1][1] == cz[1]
    assert cz[16][1][2] == cz[2]


def test_analyze_results_identifier_chao2_pairwise_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["chao2_pairwise"] == (
        EXPECTED_CHAO2_PAIRWISE)
    assert len(EXPECTED_CHAO2_PAIRWISE) == 6


def test_analyze_results_identifier_chao2_comparators_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 11
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_CHAO2[4]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_analyze_results_identifier_chao2_spectrum_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_analyze_results_identifier_chao2_eligible_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_chao2_eligible_ids():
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
    primary = EXPECTED_CHAO2[4]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_analyze_results_identifier_chao2_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_analyze_results_identifier_chao2_summary_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_chao2_bands_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_chao2_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_chao2_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_chao2_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_chao2_distribution():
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


def test_analyze_results_identifier_chao2_probes():
    empty = chao2_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["chao2"][4] == 0.0
    assert empty["comparators"] == (0.0,) * 11
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = chao2_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["chao2"][1] == 1
    assert single["chao2"][4] == 1.0
    repeated = chao2_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert repeated["chao2"][4] == 1.0
    assert repeated["eligible"][0] == 1
    mixed = chao2_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert mixed["chao2"][0] == 6
    assert mixed["chao2"][4] >= 3.0


def test_analyze_results_identifier_chao2_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
