"""Static parity contract (#5683): scripts/analyze_results.py
identifier-ice incidence-coverage richness profile vs
documented identifier-ice anchors.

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

ICE rows t in 3,5,10: t, S_infreq=#{g_i<=t},
S_freq=#{g_i>t}, n_infreq=sum g_i over g_i<=t,
C_ice=1-Q_1/n_infreq, gamma2=max(S_infreq/C_ice*
(sum_{k<=t} k(k-1)Q_k)/(n_infreq(n_infreq-1))-1,0)
(0.0 if C_ice<=0 or n_infreq<2), S_ice=S_freq+
S_infreq/C_ice+(Q_1/C_ice)gamma2 (V if C_ice<=0),
unseen, completeness V/S_ice, unseen share,
infrequent type/incidence shares, frequent
type/incidence shares (12dp, 0.0 zero/non-positive
denominator unless fallback stated). Pairwise rows
(a,b,a-b,a/b) for a,b in S_ice(3),S_ice(5),S_ice(10),V
in that pair order. Primary S_ice(5).

Comparators in order: Chao2 classic, Chao2
bias-corrected, incidence jackknife-1/2, incidence
bootstrap, abundance ACE(10) (rare f_i<=10,
C_ace=1-V_1/n_rare, gamma2 as ACE ticket, ACE=
S_abund+S_rare/C_ace+(V_1/C_ace)gamma2, 0.0 if
C_ace<=0), Chao1 classic, Chao1 bias-corrected,
Good-Turing 1-V_1/N, Margalef (V-1)/ln(N), Menhinick
V/sqrt(N), TTR V/N (12dp, 0.0 zero/non-positive
denominator). Pairwise S_ice(5) vs each comparator
(label, diff, ratio). Shares tuple: hapax V_1/V,
dis V_2/V, repeat (V-V_1)/V, V_1/N, 2V_2/N.

Spectrum k=1..10 plus gt10: k, V_k, type share,
token share, cumulative type share, cumulative
token share (gt10 cumulative = full totals).

Eligible f_i>=3 per identifier: ident, f_i, p_i, g_i,
leave-one-occurrence-out S_ice(5) (LAST occurrence
removed, blocks rebuilt), its delta (recomputed-
primary) and ratio, leave-one-type-out S_ice(5)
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
``identifier-ice`` anchors in repo Markdown (exact;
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
EXPECTED_ICE = [(3,
  153,
  32,
  221,
  0.529411764706,
  0.034265734266,
  327.731313131313,
  142.731313131313,
  0.564486799361,
  0.435513200639,
  0.827027027027,
  0.54702970297,
  0.172972972973,
  0.45297029703),
 (5,
  169,
  16,
  290,
  0.641379310345,
  0.276444543662,
  324.320255036784,
  139.320255036784,
  0.570423823757,
  0.429576176243,
  0.913513513514,
  0.717821782178,
  0.086486486486,
  0.282178217822),
 (10,
  185,
  0,
  404,
  0.742574257426,
  0.719933829611,
  349.962465949821,
  164.962465949821,
  0.528628118727,
  0.471371881273,
  1.0,
  1.0,
  0.0,
  0.0)]
EXPECTED_ICE_PAIRWISE = [('s_ice3', 's_ice5', 3.411058094529, 1.010517561088),
 ('s_ice3', 's_ice10', -22.231152818508, 0.936475608154),
 ('s_ice3', 'v', 142.731313131313, 1.771520611521),
 ('s_ice5', 's_ice10', -25.642210913036, 0.926728682622),
 ('s_ice5', 'v', 139.320255036784, 1.753082459658),
 ('s_ice10', 'v', 164.962465949821, 1.891689005134)]
EXPECTED_COMPARATORS = (347.24,
 340.496774193548,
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
EXPECTED_COMPARATOR_PAIRWISE = [('chao2', -22.919744963216, 0.933994513987),
 ('chao2_bc', -16.176519156764, 0.952491417297),
 ('jackknife1', 45.720255036784, 1.164107160936),
 ('jackknife2', -16.146411629882, 0.95257564628),
 ('bootstrap', 99.227714339984, 1.440830753577),
 ('ace10', 110.952901541552, 1.520008800428),
 ('chao1', 114.333768550298, 1.544481554329),
 ('chao1_bc', 115.557097142048, 1.553532042279),
 ('good_turing', 323.357133252908, 336.738572905513),
 ('margalef', 298.262857038153, 12.446379145524),
 ('menhinick', 318.902461469703, 59.862054731538),
 ('ttr', 324.16159294416, 2044.094147961571)]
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
 (1.255252299377, 1.071602586896, -11.285763526417, 9.518171139527),
 (1.003870409818, 1.003304149433, 0.965201792515, 1.029348062576),
 (0.109942942814, 0.0, -3.411117422589, 9.537735653461),
 [(17,
   ['cube_index',
    'data',
    'digest',
    'event',
    'final',
    'i',
    'in_box',
    'int',
    'key',
    'key_color',
    'label',
    'parser',
    'pos',
    'seen',
    'seen_final',
    'unique',
    'value']),
  (21,
   ['add_argument',
    'append',
    'args',
    'argv',
    'counts',
    'cube',
    'deficient',
    'final_entries',
    'help',
    'inputs',
    'line',
    'lines',
    'list',
    'matches',
    'name',
    'paths',
    'print',
    'row',
    'status',
    'verified_percent',
    'widths']),
  (0, []),
  (1, ['cubes']),
  (66,
   ['EXPECTED_COLORS',
    'FileReport',
    'OSError',
    'Optional',
    'Path',
    'REQUIRED_FIELDS',
    'Sequence',
    '__name__',
    'add',
    'aggregate',
    'bool',
    'by_seed',
    'color',
    'correct',
    'default_factory',
    'dict',
    'directory',
    'duplicate_of',
    'entry',
    'error',
    'errors',
    'event_colors',
    'events',
    'exc',
    'expected_color',
    'field',
    'filename_seed',
    'float',
    'fmt',
    'found',
    'get',
    'glob',
    'group',
    'headers',
    'is_file',
    'is_int',
    'is_number',
    'isinstance',
    'item',
    'items',
    'join',
    'json',
    'len',
    'match',
    'message',
    'object',
    'path',
    'r',
    're',
    'report',
    'reports',
    'resolved',
    'rows',
    'seed',
    'seen_cubes',
    'set',
    'sorted',
    'str',
    'sum',
    'summary',
    'total_counted',
    'type',
    'valid',
    'verified',
    'warn',
    'warnings'])],
 [('report', 104, 9, 1.085257834242, 1.003346253641, -1.680019666279),
  ('error', 44, 6, 1.106682964934, 1.003412315289, 0.0),
  ('name', 36, 9, -0.253419388296, 0.999218613749, -1.680019666279),
  ('r', 32, 2, 5.948888097164, 1.018342635111, -1.680019666279),
  ('cubes', 30, 8, 0.019587039484, 1.00006039413, -1.680019666279),
  ('path', 30, 7, 3.276144224162, 1.010101571435, -1.680019666279),
  ('value', 30, 4, -11.285763526417, 0.965201792515, 0.0),
  ('data', 26, 3, -3.173559389258, 0.990214735774, 0.0),
  ('color', 23, 3, 1.885967404313, 1.005815139126, 0.0),
  ('get', 23, 6, 1.039174078968, 1.003204160279, -1.779461072351)],
 [('OSError', 3, 2, 5.857280445485, 1.018060174641, 9.537735653461),
  ('REQUIRED_FIELDS',
   3,
   2,
   5.857280445485,
   1.018060174641,
   4.68589724543),
  ('add_argument',
   3,
   1,
   -0.623757679443,
   0.998076723024,
   -1.680019666279),
  ('aggregate', 3, 2, 4.118453376139, 1.012698723907, -1.680019666279),
  ('argv', 3, 1, -0.623757679443, 0.998076723024, -1.680019666279),
  ('by_seed', 3, 2, 1.071602586896, 1.003304149433, 0.0),
  ('default_factory',
   3,
   1,
   1.071602586896,
   1.003304149433,
   4.68589724543),
  ('deficient', 3, 1, -0.623757679443, 0.998076723024, -1.680019666279),
  ('directory', 3, 1, 1.470433357505, 1.004533893072, 4.68589724543),
  ('field', 3, 1, 1.071602586896, 1.003304149433, 4.68589724543)],
 [('EXPECTED_COLORS',
   9,
   0.007718696398,
   6,
   322.540793964433,
   -1.779461072351,
   0.994513259518,
   328.006152282215,
   3.68589724543,
   1.011364992436),
  ('FileReport',
   7,
   0.006003430532,
   4,
   324.320255036784,
   0.0,
   1.0,
   329.923708920188,
   5.603453883403,
   1.017277532921),
  ('OSError',
   3,
   0.002572898799,
   2,
   333.857990690246,
   9.537735653461,
   1.029408387251,
   330.177535482269,
   5.857280445485,
   1.018060174641),
  ('Optional',
   15,
   0.012864493997,
   3,
   322.992932559625,
   -1.327322477159,
   0.995907371012,
   325.198583476591,
   0.878328439807,
   1.002708213336),
  ('Path',
   17,
   0.014579759863,
   6,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   324.850525094826,
   0.530270058041,
   1.00163501986),
  ('REQUIRED_FIELDS',
   3,
   0.002572898799,
   2,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   330.177535482269,
   5.857280445485,
   1.018060174641),
  ('Sequence',
   4,
   0.003430531732,
   3,
   322.992932559625,
   -1.327322477159,
   0.995907371012,
   328.830985915493,
   4.510730878709,
   1.013908261383),
  ('__name__',
   7,
   0.006003430532,
   5,
   320.909137614196,
   -3.411117422589,
   0.989482255981,
   325.499503660957,
   1.179248624173,
   1.003636062213),
  ('add',
   8,
   0.006861063465,
   3,
   324.701538836133,
   0.381283799349,
   1.001175639799,
   331.016431924883,
   6.696176888098,
   1.02064680446),
  ('add_argument',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('aggregate',
   3,
   0.002572898799,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.438708412924,
   4.118453376139,
   1.012698723907),
  ('append',
   11,
   0.009433962264,
   4,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.358723937901,
   -0.961531098883,
   0.997035241913),
  ('args',
   4,
   0.003430531732,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('argv',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('bool',
   6,
   0.005145797599,
   2,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('by_seed',
   3,
   0.002572898799,
   2,
   324.320255036784,
   0.0,
   1.0,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('color',
   23,
   0.019725557461,
   3,
   324.320255036784,
   0.0,
   1.0,
   326.206222441097,
   1.885967404313,
   1.005815139126),
  ('correct',
   5,
   0.004288164666,
   2,
   324.320255036784,
   0.0,
   1.0,
   327.938575195258,
   3.618320158473,
   1.011156627137),
  ('counts',
   16,
   0.01372212693,
   5,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.702719539327,
   -0.617535497457,
   0.998095908326),
  ('cube',
   14,
   0.012006861063,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   323.3671589102,
   -0.953096126584,
   0.997061250071),
  ('cube_index',
   12,
   0.010291595197,
   2,
   324.320255036784,
   0.0,
   1.0,
   320.803407546442,
   -3.516847490343,
   0.989156250849),
  ('cubes',
   30,
   0.025728987993,
   8,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   324.339842076269,
   0.019587039484,
   1.00006039413),
  ('data',
   26,
   0.022298456261,
   3,
   324.320255036784,
   0.0,
   1.0,
   321.146695647526,
   -3.173559389258,
   0.990214735774),
  ('default_factory',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('deficient',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('dict',
   11,
   0.009433962264,
   7,
   324.320255036784,
   0.0,
   1.0,
   328.006152282215,
   3.68589724543,
   1.011364992436),
  ('digest',
   4,
   0.003430531732,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('directory',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('duplicate_of',
   7,
   0.006003430532,
   4,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   330.732381521178,
   6.412126484393,
   1.019770971393),
  ('entry',
   8,
   0.006861063465,
   2,
   324.320255036784,
   0.0,
   1.0,
   328.34975875758,
   4.029503720795,
   1.012424459028),
  ('error',
   44,
   0.037735849057,
   6,
   324.320255036784,
   0.0,
   1.0,
   325.426938001718,
   1.106682964934,
   1.003412315289),
  ('errors',
   5,
   0.004288164666,
   4,
   321.95103508691,
   -2.369219949874,
   0.992694813497,
   328.111468047289,
   3.791213010504,
   1.01168972012),
  ('event',
   17,
   0.014579759863,
   2,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   322.161409610006,
   -2.158845426779,
   0.993343476415),
  ('event_colors',
   6,
   0.005145797599,
   3,
   324.320255036784,
   0.0,
   1.0,
   328.499054820416,
   4.178799783631,
   1.012884794331),
  ('events',
   10,
   0.008576329331,
   5,
   320.909137614196,
   -3.411117422589,
   0.989482255981,
   329.923708920188,
   5.603453883403,
   1.017277532921),
  ('exc',
   4,
   0.003430531732,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('expected_color',
   5,
   0.004288164666,
   3,
   324.320255036784,
   0.0,
   1.0,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('field',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('filename_seed',
   5,
   0.004288164666,
   3,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   330.600045946801,
   6.279790910017,
   1.019362931585),
  ('final',
   5,
   0.004288164666,
   1,
   324.320255036784,
   0.0,
   1.0,
   323.195280670846,
   -1.124974365938,
   0.996531285517),
  ('final_entries',
   5,
   0.004288164666,
   4,
   321.95103508691,
   -2.369219949874,
   0.992694813497,
   323.358723937901,
   -0.961531098883,
   0.997035241913),
  ('float',
   10,
   0.008576329331,
   5,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.111468047289,
   3.791213010504,
   1.01168972012),
  ('fmt',
   12,
   0.010291595197,
   3,
   322.992932559625,
   -1.327322477159,
   0.995907371012,
   333.838426176312,
   9.518171139527,
   1.029348062576),
  ('found',
   5,
   0.004288164666,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('get',
   23,
   0.019725557461,
   6,
   322.540793964433,
   -1.779461072351,
   0.994513259518,
   325.359429115753,
   1.039174078968,
   1.003204160279),
  ('glob',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('group',
   7,
   0.006003430532,
   3,
   324.320255036784,
   0.0,
   1.0,
   333.28843875827,
   8.968183721485,
   1.02765224676),
  ('headers',
   5,
   0.004288164666,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   326.197984556995,
   1.877729520211,
   1.005789738664),
  ('help',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('i',
   6,
   0.005145797599,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   318.981327728584,
   -5.3389273082,
   0.983538100919),
  ('in_box',
   4,
   0.003430531732,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('inputs',
   4,
   0.003430531732,
   2,
   327.28311953907,
   2.962864502285,
   1.009135613506,
   324.066165413534,
   -0.254089623251,
   0.999216547165),
  ('int',
   21,
   0.018010291595,
   7,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   318.348688256291,
   -5.971566780493,
   0.981587438072),
  ('is_file',
   4,
   0.003430531732,
   3,
   324.701538836133,
   0.381283799349,
   1.001175639799,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('is_int',
   11,
   0.009433962264,
   4,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.124812030075,
   0.804556993291,
   1.002480748522),
  ('is_number',
   6,
   0.005145797599,
   4,
   323.67088710332,
   -0.649367933465,
   0.997997757083,
   326.837783912764,
   2.517528875979,
   1.007762478097),
  ('isinstance',
   14,
   0.012006861063,
   7,
   324.320255036784,
   0.0,
   1.0,
   327.596399260946,
   3.276144224162,
   1.010101571435),
  ('item',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('items',
   3,
   0.002572898799,
   3,
   324.701538836133,
   0.381283799349,
   1.001175639799,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('join',
   4,
   0.003430531732,
   3,
   322.992932559625,
   -1.327322477159,
   0.995907371012,
   328.830985915493,
   4.510730878709,
   1.013908261383),
  ('json',
   4,
   0.003430531732,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.438708412924,
   4.118453376139,
   1.012698723907),
  ('key',
   3,
   0.002572898799,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('key_color',
   3,
   0.002572898799,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('label',
   18,
   0.015437392796,
   3,
   324.320255036784,
   0.0,
   1.0,
   322.543046981374,
   -1.77720805541,
   0.994520206408),
  ('len',
   13,
   0.01114922813,
   7,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.006152282215,
   3.68589724543,
   1.011364992436),
  ('line',
   4,
   0.003430531732,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('lines',
   8,
   0.006861063465,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.583157014785,
   -0.737098021999,
   0.997727252583),
  ('list',
   13,
   0.01114922813,
   6,
   322.540793964433,
   -1.779461072351,
   0.994513259518,
   323.320255036784,
   -1.0,
   0.99691662798),
  ('match',
   15,
   0.012864493997,
   3,
   324.320255036784,
   0.0,
   1.0,
   325.124812030075,
   0.804556993291,
   1.002480748522),
  ('matches',
   7,
   0.006003430532,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   324.066165413534,
   -0.254089623251,
   0.999216547165),
  ('message',
   4,
   0.003430531732,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.438708412924,
   4.118453376139,
   1.012698723907),
  ('name',
   36,
   0.030874785592,
   9,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   324.066835648489,
   -0.253419388296,
   0.999218613749),
  ('object',
   4,
   0.003430531732,
   2,
   324.320255036784,
   0.0,
   1.0,
   330.177535482269,
   5.857280445485,
   1.018060174641),
  ('parser',
   5,
   0.004288164666,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   321.4986784613,
   -2.821576575484,
   0.991300029734),
  ('path',
   30,
   0.025728987993,
   7,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   327.596399260946,
   3.276144224162,
   1.010101571435),
  ('paths',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('pos',
   5,
   0.004288164666,
   1,
   324.320255036784,
   0.0,
   1.0,
   323.195280670846,
   -1.124974365938,
   0.996531285517),
  ('print',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('r',
   32,
   0.027444253859,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   330.269143133948,
   5.948888097164,
   1.018342635111),
  ('re',
   4,
   0.003430531732,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('report',
   104,
   0.089193825043,
   9,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   325.405512871027,
   1.085257834242,
   1.003346253641),
  ('reports',
   19,
   0.016295025729,
   4,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   324.708311004106,
   0.388055967322,
   1.001196520912),
  ('resolved',
   4,
   0.003430531732,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.79068839429,
   1.470433357505,
   1.004533893072),
  ('row',
   4,
   0.003430531732,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('rows',
   5,
   0.004288164666,
   2,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   326.197984556995,
   1.877729520211,
   1.005789738664),
  ('seed',
   12,
   0.010291595197,
   5,
   320.909137614196,
   -3.411117422589,
   0.989482255981,
   329.923708920188,
   5.603453883403,
   1.017277532921),
  ('seen',
   4,
   0.003430531732,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('seen_cubes',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('seen_final',
   3,
   0.002572898799,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.770142020272,
   -3.550113016512,
   0.989053680856),
  ('set',
   6,
   0.005145797599,
   3,
   324.320255036784,
   0.0,
   1.0,
   327.884879431238,
   3.564624394453,
   1.010991063121),
  ('sorted',
   21,
   0.018010291595,
   8,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.006152282215,
   3.68589724543,
   1.011364992436),
  ('status',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024),
  ('str',
   22,
   0.018867924528,
   9,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.006152282215,
   3.68589724543,
   1.011364992436),
  ('sum',
   6,
   0.005145797599,
   2,
   324.320255036784,
   0.0,
   1.0,
   328.34975875758,
   4.029503720795,
   1.012424459028),
  ('summary',
   9,
   0.007718696398,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.34975875758,
   4.029503720795,
   1.012424459028),
  ('total_counted',
   3,
   0.002572898799,
   1,
   329.006152282215,
   4.68589724543,
   1.014448364457,
   325.39185762368,
   1.071602586896,
   1.003304149433),
  ('type',
   6,
   0.005145797599,
   4,
   324.320255036784,
   0.0,
   1.0,
   327.242105263158,
   2.921850226373,
   1.009009151236),
  ('unique',
   6,
   0.005145797599,
   1,
   324.320255036784,
   0.0,
   1.0,
   320.613152165585,
   -3.7071028712,
   0.988569622731),
  ('valid',
   6,
   0.005145797599,
   4,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   325.852259029446,
   1.532003992661,
   1.004723738246),
  ('value',
   30,
   0.025728987993,
   4,
   324.320255036784,
   0.0,
   1.0,
   313.034491510368,
   -11.285763526417,
   0.965201792515),
  ('verified',
   18,
   0.015437392796,
   6,
   322.540793964433,
   -1.779461072351,
   0.994513259518,
   325.359429115753,
   1.039174078968,
   1.003204160279),
  ('verified_percent',
   3,
   0.002572898799,
   3,
   322.992932559625,
   -1.327322477159,
   0.995907371012,
   324.066165413534,
   -0.254089623251,
   0.999216547165),
  ('warn',
   3,
   0.002572898799,
   3,
   329.410006489208,
   5.089751452423,
   1.015693597219,
   330.600045946801,
   6.279790910017,
   1.019362931585),
  ('warnings',
   4,
   0.003430531732,
   3,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   328.830985915493,
   4.510730878709,
   1.013908261383),
  ('widths',
   3,
   0.002572898799,
   1,
   322.640235370506,
   -1.680019666279,
   0.994819874367,
   323.696497357341,
   -0.623757679443,
   0.998076723024)])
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


def blocks_of(ids):
    n = len(ids)
    if n == 0:
        return []
    m = 10 if n >= 10 else n
    base, extra = divmod(n, m)
    sizes = [base + 1 if i < extra else base
             for i in range(m)]
    blocks, pos = [], 0
    for size in sizes:
        blocks.append(ids[pos:pos + size])
        pos += size
    return blocks


def incidence_g(ids):
    g = {}
    for block in blocks_of(ids):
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
        ("chao2", chao2), ("chao2_bc", chao2_bc),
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


def ice_profile(ids):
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
    ice = [ice_row(ids, t) for t in (3, 5, 10)]
    raw = {t: ice_raw(ids, t)["s_ice"]
           for t in (3, 5, 10)}
    named = [("s_ice3", raw[3]), ("s_ice5", raw[5]),
             ("s_ice10", raw[10]),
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
        (label, r12(raw[5] - v), r12(ratio(raw[5], v)))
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
    primary = raw[5]
    eligible_ids = sorted(
        x for x, f in freq.items() if f >= 3)
    per_id, raw_td, raw_tr, raw_od = [], {}, {}, {}
    for ident in eligible_ids:
        last = max(i for i, x in enumerate(ids)
                   if x == ident)
        occ_seq = ids[:last] + ids[last + 1:]
        type_seq = [x for x in ids if x != ident]
        occ_est = ice_raw(occ_seq, 5)["s_ice"]
        type_est = ice_raw(type_seq, 5)["s_ice"]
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
        "incidence": incidence, "ice": ice,
        "ice_pairwise": pairwise,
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
            r"analyze_results identifier-ice",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-ice", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_ice_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_ice_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_analyze_results_identifier_ice_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_analyze_results_identifier_ice_incidence_exact():
    profile = ice_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_analyze_results_identifier_ice_exact():
    profile = ice_profile(identifier_stream())
    assert profile["ice"] == EXPECTED_ICE
    assert [row[0] for row in EXPECTED_ICE] == [3, 5, 10]
    for row in EXPECTED_ICE:
        assert row[1] + row[2] == EXPECTED_DISTINCT
        assert 0.0 < row[4] <= 1.0
        assert row[5] >= 0.0
        assert row[6] >= EXPECTED_DISTINCT
        assert abs(row[7] - (row[6]
                             - EXPECTED_DISTINCT)) < 1e-9
        assert abs(row[8] - EXPECTED_DISTINCT
                   / row[6]) < 1e-9
        assert abs(row[10] + row[12] - 1.0) < 1e-9
        assert abs(row[11] + row[13] - 1.0) < 1e-9


def test_analyze_results_identifier_ice_pairwise_exact():
    profile = ice_profile(identifier_stream())
    assert profile["ice_pairwise"] == (
        EXPECTED_ICE_PAIRWISE)
    assert len(EXPECTED_ICE_PAIRWISE) == 6


def test_analyze_results_identifier_ice_comparators_exact():
    profile = ice_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 12
    assert profile["comparator_pairwise"] == (
        EXPECTED_COMPARATOR_PAIRWISE)
    assert profile["shares"] == EXPECTED_SHARES
    primary = EXPECTED_ICE[1][6]
    for (label, diff, rat), value in zip(
            EXPECTED_COMPARATOR_PAIRWISE,
            EXPECTED_COMPARATORS):
        assert abs(diff - (primary - value)) < 1e-6
        if value > 0:
            assert abs(rat - primary / value) < 1e-6


def test_analyze_results_identifier_ice_spectrum_exact():
    profile = ice_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_analyze_results_identifier_ice_eligible_exact():
    profile = ice_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_analyze_results_identifier_ice_eligible_ids():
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
    primary = EXPECTED_ICE[1][6]
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert 1 <= entry[3] <= 10
        assert abs(entry[5] - (entry[4]
                               - primary)) < 1e-6
        assert abs(entry[8] - (entry[7]
                               - primary)) < 1e-6


def test_analyze_results_identifier_ice_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_analyze_results_identifier_ice_summary_exact():
    profile = ice_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_analyze_results_identifier_ice_bands_exact():
    profile = ice_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_analyze_results_identifier_ice_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_analyze_results_identifier_ice_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_analyze_results_identifier_ice_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_analyze_results_identifier_ice_distribution():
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


def test_analyze_results_identifier_ice_probes():
    empty = ice_profile([])
    assert empty["incidence"][0] == 0
    assert empty["incidence"][1] == ()
    assert empty["ice"][1][6] == 0.0
    assert empty["comparators"] == (0.0,) * 12
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = ice_profile(["a"])
    assert single["incidence"][0] == 1
    assert single["incidence"][1] == (1,)
    assert single["ice"][1][1] == 1
    assert single["ice"][1][6] == 1.0
    repeated = ice_profile(["a"] * 20)
    assert repeated["incidence"][0] == 10
    assert repeated["incidence"][2][9] == 1
    assert repeated["ice"][1][6] == 1.0
    assert repeated["eligible"][0] == 1
    mixed = ice_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["incidence"][0] == 6
    assert sum(mixed["incidence"][2]) == 3
    assert mixed["ice"][0][1] + mixed["ice"][0][2] == 3


def test_analyze_results_identifier_ice_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
