"""Static parity contract (#5775): scripts/config_check.py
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'Exception',
 'I',
 'Match',
 'OSError',
 'ValueError',
 '__doc__',
 '__file__',
 '__name__',
 'abs',
 'argparse',
 'bool',
 'dataclass',
 'default_factory',
 'description',
 'encoding',
 'ensure_ascii',
 'exit',
 'field',
 'fromstring',
 'indent',
 'isfinite',
 'len',
 'math',
 'parse_args',
 'resolve',
 'search',
 'splitlines',
 'strict',
 'strip',
 'sys']
EXPECTED_INCIDENCE = (10,
 (55, 55, 54, 54, 54, 54, 54, 54, 54, 54),
 (79, 33, 11, 4, 3, 0, 2, 0, 0, 0),
 (0.598484848485,
  0.25,
  0.083333333333,
  0.030303030303,
  0.022727272727,
  0.0,
  0.015151515152,
  0.0,
  0.0,
  0.0),
 (0.598484848485,
  0.848484848485,
  0.931818181818,
  0.962121212121,
  0.984848484848,
  0.984848484848,
  1.0,
  1.0,
  1.0,
  1.0),
 1.689393939394,
 1.0,
 1.13573214777,
 0.598484848485,
 0.0)
EXPECTED_CHAO2 = (10,
 79,
 33,
 0.9,
 217.104545454545,
 213.555882352941,
 85.104545454545,
 81.555882352941,
 0.608002009924,
 0.618105193571,
 0.391997990076,
 0.598484848485,
 0.25,
 2.393939393939,
 5.380379013812,
 4.44388044725,
 ((5, 82, 39, 200.964102564103, 198.42, 68.964102564103),
  (10, 79, 33, 217.104545454545, 213.555882352941, 85.104545454545),
  (20, 60, 42, 172.714285714286, 171.104651162791, 40.714285714286)))
EXPECTED_CHAO2_PAIRWISE = [('classic', 'bc', 3.548663101604, 1.016617023434),
 ('classic', 'jackknife1', 14.004545454545, 1.068953941184),
 ('classic', 'v', 85.104545454545, 1.644731404959),
 ('bc', 'jackknife1', 10.455882352941, 1.051481449301),
 ('bc', 'v', 81.555882352941, 1.617847593583),
 ('jackknife1', 'v', 71.1, 1.538636363636)]
EXPECTED_COMPARATORS = (230.539644970414,
 203.1,
 242.833333333333,
 163.4267955287,
 151.601829268293,
 147.015625,
 146.090909090909,
 0.942804428044,
 20.809287482061,
 5.669885490556,
 0.243542435424)
EXPECTED_COMPARATOR_PAIRWISE = [('ice5', -13.435099515869, 0.941723257544),
 ('jackknife1', 14.004545454545, 1.068953941184),
 ('jackknife2', -25.728787878788, 0.894047544768),
 ('bootstrap', 53.677749925845, 1.328451339648),
 ('ace10', 65.502716186253, 1.432070750745),
 ('chao1', 70.088920454545, 1.476744702847),
 ('chao1_bc', 71.013636363636, 1.486092097075),
 ('good_turing', 216.161741026501, 230.275271304038),
 ('margalef', 196.295257972485, 10.433060028687),
 ('menhinick', 211.43465996399, 38.290816598708),
 ('ttr', 216.861003019121, 891.444421487603)]
EXPECTED_SHARES = (0.234848484848,
 0.242424242424,
 0.765151515152,
 0.057195571956,
 0.118081180812)
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  0.234848484848,
  0.057195571956),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  0.477272727273,
  0.175276752768),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  0.621212121212,
  0.280442804428),
 (4, 8, 0.060606060606, 0.059040590406, 0.681818181818, 0.339483394834),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  0.780303030303,
  0.459409594096),
 (6, 7, 0.05303030303, 0.077490774908, 0.833333333333, 0.536900369004),
 (7, 6, 0.045454545455, 0.077490774908, 0.878787878788, 0.614391143911),
 (8, 3, 0.022727272727, 0.044280442804, 0.901515151515, 0.658671586716),
 (9, 6, 0.045454545455, 0.09963099631, 0.94696969697, 0.758302583026),
 (10, 0, 0.0, 0.0, 0.94696969697, 0.758302583026),
 ('gt10', 7, 0.05303030303, 0.241697416974, 1.0, 1.0)]
EXPECTED_ELIGIBLE = (69,
 (-16.137753030286, -17.654545454545, -29.393295454545, 1.659517045455),
 (0.925668285772, 0.918681824843, 0.864612252162, 1.007643861357),
 (-5.918730527784, -6.632486631016, -8.874545454545, 0.0),
 [(68,
   ['ParseError',
    'Report',
    'TOL',
    'add',
    'add_argument',
    'all',
    'args',
    'belt_default',
    'book',
    'book_seeds',
    'bounds',
    'c',
    'caps',
    'check',
    'checks',
    'close',
    'default',
    'defaults',
    'dict',
    'doc',
    'doc_seeds',
    'efforts',
    'elem',
    'exc',
    'failed',
    'failures',
    'float',
    'floats',
    'get',
    'group',
    'help',
    'high',
    'int',
    'json',
    'list',
    'low',
    'match',
    'object',
    'overrides',
    'parser',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
    'report',
    'root',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'seed_default',
    'seeds_match',
    'self',
    'sorted',
    'str',
    'suction',
    'tag',
    'text',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (0, []),
  (0, []),
  (0, []),
  (1, ['Path'])],
 [('report', 27, 5, -13.904545454545, 0.935954609216, -6.632486631016),
  ('float', 22, 7, -22.997966507177, 0.894069622269, -6.632486631016),
  ('str', 21, 7, -21.304545454545, 0.901869648054, -6.632486631016),
  ('text', 19, 3, -21.292383292383, 0.901925667895, -4.581016042781),
  ('add', 17, 4, -24.616083916084, 0.886616450777, -6.632486631016),
  ('int', 14, 5, -27.784545454545, 0.872022276658, -6.632486631016),
  ('group', 11, 2, -13.783116883117, 0.936513918425, -4.581016042781),
  ('ParseError',
   9,
   4,
   -24.616083916084,
   0.886616450777,
   -6.632486631016),
  ('Path', 9, 3, 1.659517045455, 1.007643861357, -6.632486631016),
  ('args', 9, 2, -5.254545454545, 0.97579716517, -6.632486631016)],
 [('Report', 3, 2, -11.841688311688, 0.945456285648, -4.581016042781),
  ('all', 3, 2, -15.792045454545, 0.927260641082, -2.140909090909),
  ('book_seeds',
   3,
   1,
   -17.654545454545,
   0.918681824843,
   -6.632486631016),
  ('defaults', 3, 1, -26.289160839161, 0.878910131595, -4.581016042781),
  ('help', 3, 1, -17.654545454545, 0.918681824843, -6.632486631016),
  ('high', 3, 1, -15.792045454545, 0.927260641082, -4.581016042781),
  ('low', 3, 1, -15.792045454545, 0.927260641082, -4.581016042781),
  ('match', 3, 1, -26.289160839161, 0.878910131595, 0.0),
  ('object', 3, 2, -22.997966507177, 0.894069622269, -4.581016042781),
  ('path', 3, 1, -22.997966507177, 0.894069622269, 0.0)],
 [('ParseError',
   9,
   0.016605166052,
   4,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   192.488461538462,
   -24.616083916084,
   0.886616450777),
  ('Path',
   9,
   0.016605166052,
   3,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   218.7640625,
   1.659517045455,
   1.007643861357),
  ('Report',
   3,
   0.005535055351,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('TOL',
   4,
   0.007380073801,
   3,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   207.23,
   -9.874545454545,
   0.954517094822),
  ('add',
   17,
   0.031365313653,
   4,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   192.488461538462,
   -24.616083916084,
   0.886616450777),
  ('add_argument',
   7,
   0.012915129151,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   211.85,
   -5.254545454545,
   0.97579716517),
  ('all',
   3,
   0.005535055351,
   2,
   214.963636363636,
   -2.140909090909,
   0.990138810376,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('args',
   9,
   0.016605166052,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   211.85,
   -5.254545454545,
   0.97579716517),
  ('belt_default',
   8,
   0.014760147601,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   199.412162162162,
   -17.692383292383,
   0.918507540893),
  ('book',
   7,
   0.012915129151,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('book_seeds',
   3,
   0.005535055351,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('bounds',
   6,
   0.011070110701,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('c',
   6,
   0.011070110701,
   2,
   208.23,
   -8.874545454545,
   0.959123170655,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('caps',
   5,
   0.009225092251,
   1,
   208.23,
   -8.874545454545,
   0.959123170655,
   197.6,
   -19.504545454545,
   0.910160584553),
  ('check',
   4,
   0.007380073801,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('checks',
   6,
   0.011070110701,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   195.812162162162,
   -21.292383292383,
   0.901925667895),
  ('close',
   5,
   0.009225092251,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   207.23,
   -9.874545454545,
   0.954517094822),
  ('default',
   5,
   0.009225092251,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('defaults',
   3,
   0.005535055351,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   190.815384615385,
   -26.289160839161,
   0.878910131595),
  ('dict',
   5,
   0.009225092251,
   4,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   195.847368421053,
   -21.257177033493,
   0.902087830593),
  ('doc',
   7,
   0.012915129151,
   2,
   208.23,
   -8.874545454545,
   0.959123170655,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('doc_seeds',
   5,
   0.009225092251,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   203.321428571429,
   -13.783116883117,
   0.936513918425),
  ('efforts',
   5,
   0.009225092251,
   1,
   208.23,
   -8.874545454545,
   0.959123170655,
   197.6,
   -19.504545454545,
   0.910160584553),
  ('elem',
   5,
   0.009225092251,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   190.815384615385,
   -26.289160839161,
   0.878910131595),
  ('exc',
   7,
   0.012915129151,
   3,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   192.488461538462,
   -24.616083916084,
   0.886616450777),
  ('failed',
   4,
   0.007380073801,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('failures',
   4,
   0.007380073801,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   211.85,
   -5.254545454545,
   0.97579716517),
  ('float',
   22,
   0.040590405904,
   7,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   194.106578947368,
   -22.997966507177,
   0.894069622269),
  ('floats',
   4,
   0.007380073801,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('get',
   5,
   0.009225092251,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('group',
   11,
   0.020295202952,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   203.321428571429,
   -13.783116883117,
   0.936513918425),
  ('help',
   3,
   0.005535055351,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('high',
   3,
   0.005535055351,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('int',
   14,
   0.025830258303,
   5,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   189.32,
   -27.784545454545,
   0.872022276658),
  ('json',
   4,
   0.007380073801,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('list',
   8,
   0.014760147601,
   4,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   203.2,
   -13.904545454545,
   0.935954609216),
  ('low',
   3,
   0.005535055351,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('match',
   3,
   0.005535055351,
   1,
   217.104545454545,
   0.0,
   1.0,
   190.815384615385,
   -26.289160839161,
   0.878910131595),
  ('object',
   3,
   0.005535055351,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   194.106578947368,
   -22.997966507177,
   0.894069622269),
  ('overrides',
   7,
   0.012915129151,
   3,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.412162162162,
   -17.692383292383,
   0.918507540893),
  ('parser',
   9,
   0.016605166052,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   207.447058823529,
   -9.657486631016,
   0.955516884224),
  ('path',
   3,
   0.005535055351,
   1,
   217.104545454545,
   0.0,
   1.0,
   194.106578947368,
   -22.997966507177,
   0.894069622269),
  ('plugin',
   4,
   0.007380073801,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('print',
   5,
   0.009225092251,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('re',
   3,
   0.005535055351,
   1,
   217.104545454545,
   0.0,
   1.0,
   190.815384615385,
   -26.289160839161,
   0.878910131595),
  ('read_text',
   6,
   0.011070110701,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   213.963636363636,
   -3.140909090909,
   0.985532734543),
  ('readme',
   3,
   0.005535055351,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   211.523529411765,
   -5.581016042781,
   0.974293416883),
  ('report',
   27,
   0.049815498155,
   5,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   203.2,
   -13.904545454545,
   0.935954609216),
  ('root',
   9,
   0.016605166052,
   5,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.412162162162,
   -17.692383292383,
   0.918507540893),
  ('run_sh',
   3,
   0.005535055351,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   211.523529411765,
   -5.581016042781,
   0.974293416883),
  ('runbook',
   3,
   0.005535055351,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   211.523529411765,
   -5.581016042781,
   0.974293416883),
  ('sdf',
   5,
   0.009225092251,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   207.23,
   -9.874545454545,
   0.954517094822),
  ('sdf_seeds',
   5,
   0.009225092251,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('search_one',
   9,
   0.016605166052,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('seed_default',
   8,
   0.014760147601,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   209.472058823529,
   -7.632486631016,
   0.964844187785),
  ('seeds_match',
   6,
   0.011070110701,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   187.71125,
   -29.393295454545,
   0.864612252162),
  ('self',
   6,
   0.011070110701,
   1,
   217.104545454545,
   0.0,
   1.0,
   190.696052631579,
   -26.408492822967,
   0.878360479429),
  ('sorted',
   3,
   0.005535055351,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('str',
   21,
   0.038745387454,
   7,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   195.8,
   -21.304545454545,
   0.901869648054),
  ('suction',
   7,
   0.012915129151,
   2,
   208.23,
   -8.874545454545,
   0.959123170655,
   205.262857142857,
   -11.841688311688,
   0.945456285648),
  ('tag',
   5,
   0.009225092251,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   190.815384615385,
   -26.289160839161,
   0.878910131595),
  ('text',
   19,
   0.035055350554,
   3,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   195.812162162162,
   -21.292383292383,
   0.901925667895),
  ('torque',
   6,
   0.011070110701,
   2,
   208.23,
   -8.874545454545,
   0.959123170655,
   209.472058823529,
   -7.632486631016,
   0.964844187785),
  ('track_bounds',
   3,
   0.005535055351,
   2,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   201.3125,
   -15.792045454545,
   0.927260641082),
  ('type',
   5,
   0.009225092251,
   1,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   199.45,
   -17.654545454545,
   0.918681824843),
  ('value',
   3,
   0.005535055351,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   194.106578947368,
   -22.997966507177,
   0.894069622269),
  ('values',
   3,
   0.005535055351,
   1,
   212.523529411765,
   -4.581016042781,
   0.978899492716,
   194.106578947368,
   -22.997966507177,
   0.894069622269),
  ('warnings',
   4,
   0.007380073801,
   2,
   210.472058823529,
   -6.632486631016,
   0.969450263618,
   211.85,
   -5.254545454545,
   0.97579716517),
  ('world',
   3,
   0.005535055351,
   3,
   208.23,
   -8.874545454545,
   0.959123170655,
   211.523529411765,
   -5.581016042781,
   0.974293416883)])
EXPECTED_SUMMARY = [0.243542435424, 4.106060606061, 3.0, 4.26624804248]
EXPECTED_BANDS = {'above_mean': ['ParseError',
                'Path',
                'add',
                'add_argument',
                'args',
                'belt_default',
                'book',
                'bounds',
                'c',
                'caps',
                'checks',
                'close',
                'default',
                'dict',
                'doc',
                'doc_seeds',
                'efforts',
                'elem',
                'exc',
                'float',
                'get',
                'group',
                'int',
                'list',
                'overrides',
                'parser',
                'print',
                'read_text',
                'report',
                'root',
                'sdf',
                'sdf_seeds',
                'search_one',
                'seed_default',
                'seeds_match',
                'self',
                'str',
                'suction',
                'tag',
                'text',
                'torque',
                'type'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'ET',
                'Exception',
                'I',
                'Match',
                'OSError',
                'Report',
                'TOL',
                'ValueError',
                '__doc__',
                '__file__',
                '__name__',
                'a',
                'abs',
                'action',
                'all',
                'append',
                'argparse',
                'argv',
                'b',
                'belt',
                'belt_mm',
                'book_seeds',
                'bool',
                'check',
                'dataclass',
                'default_factory',
                'defaults',
                'description',
                'detail',
                'dumps',
                'e',
                'encoding',
                'ensure_ascii',
                'exit',
                'failed',
                'failures',
                'field',
                'findtext',
                'flags',
                'floats',
                'fromstring',
                'help',
                'high',
                'indent',
                'isfinite',
                'iter',
                'json',
                'len',
                'low',
                'main',
                'match',
                'math',
                'name',
                'object',
                'parent',
                'parse_args',
                'parse_readme',
                'parse_run_sh',
                'parse_runbook',
                'parse_world',
                'path',
                'pattern',
                'plugin',
                'property',
                're',
                'readme',
                'resolve',
                'run_checks',
                'run_sh',
                'runbook',
                's',
                'search',
                'seed',
                'seed_values',
                'set',
                'sorted',
                'splitlines',
                'status',
                'strict',
                'strip',
                'sum',
                'sys',
                'track_bounds',
                'tuple',
                'value',
                'values',
                'warnings',
                'what',
                'world']}
EXPECTED_BAND_COUNTS = {'above_mean': 42, 'at_mean': 0, 'below_mean': 90}
EXPECTED_TOP_SHARES = [0.049815498155, 0.19557195572, 0.291512915129]
EXPECTED_TOP10 = [(1, 'report', 27),
 (2, 'float', 22),
 (3, 'str', 21),
 (4, 'text', 19),
 (5, 'add', 17),
 (6, 'int', 14),
 (7, 'group', 11),
 (8, 'ParseError', 9),
 (9, 'Path', 9),
 (10, 'args', 9)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'Exception', 1),
 (3, 'I', 1),
 (4, 'Match', 1),
 (5, 'OSError', 1),
 (6, 'ValueError', 1),
 (7, '__doc__', 1),
 (8, '__file__', 1),
 (9, '__name__', 1),
 (10, 'abs', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 31,
 2: 32,
 3: 19,
 4: 8,
 5: 13,
 6: 7,
 7: 6,
 8: 3,
 9: 6,
 11: 1,
 14: 1,
 17: 1,
 19: 1,
 21: 1,
 22: 1,
 27: 1}
EXPECTED_INCIDENCE_OF_INCIDENCES = {1: 79, 2: 33, 3: 11, 4: 4, 5: 3, 7: 2}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614")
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
            r"config_check identifier-chao2",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-chao2", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_chao2_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_chao2_maximum_exact():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_chao2_minimum_exact():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_chao2_incidence_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["incidence"] == EXPECTED_INCIDENCE
    m, sizes, q_list = EXPECTED_INCIDENCE[:3]
    assert m == len(sizes) == 10
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sum(q_list) == EXPECTED_DISTINCT
    assert abs(EXPECTED_INCIDENCE[4][-1] - 1.0) < 1e-9


def test_config_check_identifier_chao2_exact():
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


def test_config_check_identifier_chao2_pairwise_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["chao2_pairwise"] == (
        EXPECTED_CHAO2_PAIRWISE)
    assert len(EXPECTED_CHAO2_PAIRWISE) == 6


def test_config_check_identifier_chao2_comparators_exact():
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


def test_config_check_identifier_chao2_spectrum_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0


def test_config_check_identifier_chao2_eligible_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_chao2_eligible_ids():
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


def test_config_check_identifier_chao2_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_chao2_summary_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_chao2_bands_exact():
    profile = chao2_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_chao2_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_chao2_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_chao2_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_chao2_distribution():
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


def test_config_check_identifier_chao2_probes():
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


def test_config_check_identifier_chao2_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
