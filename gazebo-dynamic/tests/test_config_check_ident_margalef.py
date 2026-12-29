"""Static parity contract (#5475): scripts/config_check.py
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
EXPECTED_RICHNESS = (20.809287482061,
 47.91515515202,
 14.423898947652,
 20.968137004824,
 5.669885490556,
 0.243542435424,
 6.29526600144,
 2.733999286538,
 9.082149041354,
 23.280893453646,
 15.139401991505,
 -0.158849522764,
 20.565745046636,
 -15.298251514269,
 5.426343055131,
 20.7245945694,
 3.670142459971,
 0.992424242424,
 85.444195570279,
 0.270404828491,
 23.280893453646,
 86.096441337991,
 0.234848484848,
 0.242424242424,
 0.765151515152,
 0.057195571956,
 0.118081180812)
EXPECTED_SENSITIVITY = (0.158849522764,
 -0.006098792224,
 1.007633587786,
 -0.158849522764,
 -0.006091389322,
 0.158849522764,
 -0.038346916098,
 -0.164940912085)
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
 (-0.119154286849, -0.128403071109, -0.140626310597, 0.010143207113),
 (0.99427398526, 0.993829530626, 0.99324213716, 1.000487436541),
 [(62,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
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
    'floats',
    'get',
    'help',
    'high',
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
    'suction',
    'tag',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world']),
  (6, ['add', 'float', 'group', 'int', 'str', 'text']),
  (0, []),
  (1, ['report'])],
 [('report', 27, 0.010143207113, 1.000487436541),
  ('float', 22, -0.022021965714, 0.998941724183),
  ('str', 21, -0.028406031822, 0.998634934913),
  ('text', 19, -0.041125785259, 0.998023681239),
  ('add', 17, -0.053781517123, 0.997415504151),
  ('int', 14, -0.072646327278, 0.996508946914),
  ('group', 11, -0.091370282984, 0.995609158504),
  ('ParseError', 9, -0.103775592011, 0.995013015602),
  ('Path', 9, -0.103775592011, 0.995013015602),
  ('args', 9, -0.103775592011, 0.995013015602)],
 [('Report', 3, -0.140626310597, 0.99324213716),
  ('all', 3, -0.140626310597, 0.99324213716),
  ('book_seeds', 3, -0.140626310597, 0.99324213716),
  ('defaults', 3, -0.140626310597, 0.99324213716),
  ('help', 3, -0.140626310597, 0.99324213716),
  ('high', 3, -0.140626310597, 0.99324213716),
  ('low', 3, -0.140626310597, 0.99324213716),
  ('match', 3, -0.140626310597, 0.99324213716),
  ('object', 3, -0.140626310597, 0.99324213716),
  ('path', 3, -0.140626310597, 0.99324213716)],
 [('ParseError',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('Path',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('Report',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('TOL',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('add',
   17,
   0.031365313653,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.755505964938,
   -0.053781517123,
   0.997415504151),
  ('add_argument',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('all',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('args',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('belt_default',
   8,
   0.014760147601,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.699332228958,
   -0.109955253103,
   0.99471604911),
  ('book',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('book_seeds',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('bounds',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('c',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('caps',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('check',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('checks',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('close',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('default',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('defaults',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('dict',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('doc',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('doc_seeds',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('efforts',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('elem',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('exc',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('failed',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('failures',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('float',
   22,
   0.040590405904,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.787265516347,
   -0.022021965714,
   0.998941724183),
  ('floats',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('get',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('group',
   11,
   0.020295202952,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.717917199076,
   -0.091370282984,
   0.995609158504),
  ('help',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('high',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('int',
   14,
   0.025830258303,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.736641154783,
   -0.072646327278,
   0.996508946914),
  ('json',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('list',
   8,
   0.014760147601,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.699332228958,
   -0.109955253103,
   0.99471604911),
  ('low',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('match',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('object',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('overrides',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('parser',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('path',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('plugin',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('print',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('re',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('read_text',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('readme',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('report',
   27,
   0.049815498155,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.819430689174,
   0.010143207113,
   1.000487436541),
  ('root',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('run_sh',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('runbook',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('sdf',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('sdf_seeds',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('search_one',
   9,
   0.016605166052,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.70551189005,
   -0.103775592011,
   0.995013015602),
  ('seed_default',
   8,
   0.014760147601,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.699332228958,
   -0.109955253103,
   0.99471604911),
  ('seeds_match',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('self',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('sorted',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('str',
   21,
   0.038745387454,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.780881450238,
   -0.028406031822,
   0.998634934913),
  ('suction',
   7,
   0.012915129151,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.693167806705,
   -0.116119675356,
   0.994419814929),
  ('tag',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('text',
   19,
   0.035055350554,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.768161696801,
   -0.041125785259,
   0.998023681239),
  ('torque',
   6,
   0.011070110701,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.687018556244,
   -0.122268925816,
   0.994124309834),
  ('track_bounds',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('type',
   5,
   0.009225092251,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.680884410952,
   -0.128403071109,
   0.993829530626),
  ('value',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('values',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716),
  ('warnings',
   4,
   0.007380073801,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.674765304621,
   -0.134522177439,
   0.993535474122),
  ('world',
   3,
   0.005535055351,
   20.815393698672,
   0.006106216611,
   1.000293437083,
   20.668661171464,
   -0.140626310597,
   0.99324213716)])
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
            r"config_check identifier-margalef",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-margalef", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_margalef_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_margalef_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_margalef_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_margalef_richness_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["richness"] == EXPECTED_RICHNESS
    assert len(EXPECTED_RICHNESS) == 27


def test_config_check_identifier_margalef_richness_relations():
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


def test_config_check_identifier_margalef_share_relations():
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


def test_config_check_identifier_margalef_sensitivity_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["sensitivity"] == EXPECTED_SENSITIVITY
    assert len(EXPECTED_SENSITIVITY) == 8


def test_config_check_identifier_margalef_sensitivity_rel():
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


def test_config_check_identifier_margalef_spectrum_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_config_check_identifier_margalef_spectrum_relations():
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


def test_config_check_identifier_margalef_eligible_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_margalef_eligible_ids():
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


def test_config_check_identifier_margalef_eligible_order():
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


def test_config_check_identifier_margalef_summary_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_margalef_bands_exact():
    profile = margalef_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_margalef_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_margalef_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_margalef_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_margalef_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_margalef_probes():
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


def test_config_check_identifier_margalef_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
