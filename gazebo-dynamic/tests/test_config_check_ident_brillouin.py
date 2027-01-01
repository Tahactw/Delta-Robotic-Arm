"""Static parity contract (#5505): scripts/config_check.py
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
EXPECTED_DIVERSITY = (4.152097950722,
 5.990211122791,
 1.80323322832,
 4.489573976874,
 0.924831169307,
 4.50586716263,
 6.50059221043,
 0.353769211908,
 1.085202520775,
 0.337476026152,
 0.120848708487,
 4.626715871117,
 0.474617920395,
 1.114307977805,
 63.567221401611,
 90.54682884061,
 63.567221401611,
 0.702036970433,
 1.0,
 1.424426407889,
 0.234848484848,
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
 (-0.009522213787, -0.011005301778, -0.012151387724, 0.014272665764),
 (0.997706650012, 0.997349459982, 0.997073434233, 1.00343745883),
 [(44,
   ['ParseError',
    'Path',
    'TOL',
    'add_argument',
    'args',
    'belt_default',
    'book',
    'bounds',
    'c',
    'caps',
    'check',
    'checks',
    'close',
    'default',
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
    'group',
    'json',
    'list',
    'overrides',
    'parser',
    'plugin',
    'print',
    'read_text',
    'root',
    'sdf',
    'sdf_seeds',
    'search_one',
    'seed_default',
    'seeds_match',
    'self',
    'suction',
    'tag',
    'torque',
    'type',
    'warnings']),
  (22,
   ['Report',
    'add',
    'all',
    'book_seeds',
    'defaults',
    'help',
    'high',
    'int',
    'low',
    'match',
    'object',
    'path',
    're',
    'readme',
    'run_sh',
    'runbook',
    'sorted',
    'text',
    'track_bounds',
    'value',
    'values',
    'world']),
  (0, []),
  (3, ['float', 'report', 'str'])],
 [('report', 27, 0.014272665764, 1.00343745883),
  ('float', 22, 0.00337198734, 1.00081211652),
  ('str', 21, 0.001470332158, 1.000354117888),
  ('text', 19, -0.00202898376, 0.999511335285),
  ('add', 17, -0.005095762282, 0.998772725898),
  ('Report', 3, -0.008594065118, 0.997930187289),
  ('all', 3, -0.008594065118, 0.997930187289),
  ('book_seeds', 3, -0.008594065118, 0.997930187289),
  ('defaults', 3, -0.008594065118, 0.997930187289),
  ('help', 3, -0.008594065118, 0.997930187289)],
 [('belt_default', 8, -0.012151387724, 0.997073434233),
  ('list', 8, -0.012151387724, 0.997073434233),
  ('seed_default', 8, -0.012151387724, 0.997073434233),
  ('ParseError', 9, -0.012044867459, 0.997099088797),
  ('Path', 9, -0.012044867459, 0.997099088797),
  ('args', 9, -0.012044867459, 0.997099088797),
  ('parser', 9, -0.012044867459, 0.997099088797),
  ('root', 9, -0.012044867459, 0.997099088797),
  ('search_one', 9, -0.012044867459, 0.997099088797),
  ('add_argument', 7, -0.012033857552, 0.997101740447)],
 [('ParseError',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('Path',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('Report',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('TOL',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('add',
   17,
   0.031365313653,
   4.15337345034,
   0.001275499618,
   1.00030719401,
   4.147002188439,
   -0.005095762282,
   0.998772725898),
  ('add_argument',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('all',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('args',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('belt_default',
   8,
   0.014760147601,
   4.151980156805,
   -0.000117793917,
   0.999971630265,
   4.139946562997,
   -0.012151387724,
   0.997073434233),
  ('book',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('book_seeds',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('bounds',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('c',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('caps',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('check',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('checks',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('close',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('default',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('defaults',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('dict',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('doc',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('doc_seeds',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('efforts',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('elem',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('exc',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('failed',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('failures',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('float',
   22,
   0.040590405904,
   4.1538500291,
   0.001752078378,
   1.00042197424,
   4.155469938061,
   0.00337198734,
   1.00081211652),
  ('floats',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('get',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('group',
   11,
   0.020295202952,
   4.152568795864,
   0.000470845142,
   1.000113399334,
   4.140854253919,
   -0.011243696802,
   0.997292044423),
  ('help',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('high',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('int',
   14,
   0.025830258303,
   4.153014566764,
   0.000916616042,
   1.000220759735,
   4.143302830887,
   -0.008795119835,
   0.997881764848),
  ('json',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('list',
   8,
   0.014760147601,
   4.151980156805,
   -0.000117793917,
   0.999971630265,
   4.139946562997,
   -0.012151387724,
   0.997073434233),
  ('low',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('match',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('object',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('overrides',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('parser',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('path',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('plugin',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('print',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('re',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('read_text',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('readme',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('report',
   27,
   0.049815498155,
   4.154228576997,
   0.002130626276,
   1.000513144512,
   4.166370616485,
   0.014272665764,
   1.00343745883),
  ('root',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('run_sh',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('runbook',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('sdf',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('sdf_seeds',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('search_one',
   9,
   0.016605166052,
   4.152197870364,
   9.9919643e-05,
   1.000024064857,
   4.140053083262,
   -0.012044867459,
   0.997099088797),
  ('seed_default',
   8,
   0.014760147601,
   4.151980156805,
   -0.000117793917,
   0.999971630265,
   4.139946562997,
   -0.012151387724,
   0.997073434233),
  ('seeds_match',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('self',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('sorted',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('str',
   21,
   0.038745387454,
   4.153764040161,
   0.00166608944,
   1.000401264484,
   4.153568282879,
   0.001470332158,
   1.000354117888),
  ('suction',
   7,
   0.012915129151,
   4.151733333528,
   -0.000364617193,
   0.999912184829,
   4.140064093169,
   -0.012033857552,
   0.997101740447),
  ('tag',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('text',
   19,
   0.035055350554,
   4.153579043011,
   0.001481092289,
   1.000356709381,
   4.150068966962,
   -0.00202898376,
   0.999511335285),
  ('torque',
   6,
   0.011070110701,
   4.151448396966,
   -0.000649553755,
   0.999843560108,
   4.140433794511,
   -0.011664156211,
   0.997190780095),
  ('track_bounds',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('type',
   5,
   0.009225092251,
   4.151111388544,
   -0.000986562178,
   0.999762394291,
   4.141092648944,
   -0.011005301778,
   0.997349459982),
  ('value',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('values',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289),
  ('warnings',
   4,
   0.007380073801,
   4.150698923569,
   -0.001399027153,
   0.999663055359,
   4.142091399871,
   -0.01000655085,
   0.997590001255),
  ('world',
   3,
   0.005535055351,
   4.150167163731,
   -0.001930786991,
   0.999534985202,
   4.143503885604,
   -0.008594065118,
   0.997930187289)])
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
            r"config_check identifier-brillouin",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-brillouin", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_brillouin_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_brillouin_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_brillouin_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_brillouin_diversity_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["diversity"] == EXPECTED_DIVERSITY
    assert len(EXPECTED_DIVERSITY) == 25


def test_config_check_identifier_brillouin_diversity_rel():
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


def test_config_check_identifier_brillouin_share_relations():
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


def test_config_check_identifier_brillouin_spectrum_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)


def test_config_check_identifier_brillouin_spectrum_rel():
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


def test_config_check_identifier_brillouin_eligible_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_brillouin_eligible_ids():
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


def test_config_check_identifier_brillouin_eligible_order():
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


def test_config_check_identifier_brillouin_summary_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_brillouin_bands_exact():
    profile = brillouin_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_brillouin_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_brillouin_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_brillouin_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_brillouin_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_brillouin_probes():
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


def test_config_check_identifier_brillouin_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
