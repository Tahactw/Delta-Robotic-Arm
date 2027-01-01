"""Static parity contract (#5445): scripts/config_check.py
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
EXPECTED_FISHER = (55.575846107477,
 0.102538461453,
 0.421029137178,
 132.0,
 0.0,
 0.906997837229,
 0.093002162771,
 2.375132530501,
 2.375132530501)
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  50.407172221675,
  -19.407172221675,
  0.614991848058,
  7.471919511482),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  22.859598092954,
  9.140401907046,
  1.399849632958,
  3.654786347625),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  13.822404020161,
  5.177595979839,
  1.374579991461,
  1.939423857915),
 (4,
  8,
  0.060606060606,
  0.059040590406,
  9.402667913698,
  -1.402667913698,
  0.850822348872,
  0.209246704677),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  6.822559569528,
  6.177440430472,
  1.90544323835,
  5.593321668083),
 (6,
  7,
  0.05303030303,
  0.077490774908,
  5.156705644942,
  1.843294355058,
  1.357455802595,
  0.658896263106),
 (7,
  6,
  0.045454545455,
  0.077490774908,
  4.008960743307,
  1.991039256693,
  1.496647232083,
  0.988844135806),
 (8,
  3,
  0.022727272727,
  0.044280442804,
  3.181603883252,
  -0.181603883252,
  0.942920649485,
  0.010365831707),
 (9,
  6,
  0.045454545455,
  0.09963099631,
  2.565073636471,
  3.434926363529,
  2.33911413485,
  4.599758445569),
 (10,
  0,
  0.0,
  0.0,
  2.093864616552,
  -2.093864616552,
  0.0,
  2.093864616552),
 ('gt10',
  7,
  0.05303030303,
  0.241697416974,
  11.67938965746,
  -4.67938965746,
  0.599346387551,
  1.874814370317)]
EXPECTED_TOTAL_CHI = 29.095241752839
EXPECTED_COVERAGE = (0.942804428044,
 0.057195571956,
 147.015625,
 146.090909090909,
 15.015625,
 14.090909090909,
 1.113754734848,
 1.106749311295)
EXPECTED_ELIGIBLE = (69,
 (0.271078120209, 0.269001195087, 0.009353025132, 0.444948709738),
 (0.662274210281, 0.57024579056, 0.351690048259, 2.029047898703),
 [(0, []),
  (1, ['report']),
  (4, ['add', 'float', 'str', 'text']),
  (64,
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
    'world'])],
 [('Report', 3, 0.444948709738, 0.351690048259),
  ('all', 3, 0.444948709738, 0.351690048259),
  ('book_seeds', 3, 0.444948709738, 0.351690048259),
  ('defaults', 3, 0.444948709738, 0.351690048259),
  ('help', 3, 0.444948709738, 0.351690048259),
  ('high', 3, 0.444948709738, 0.351690048259),
  ('low', 3, 0.444948709738, 0.351690048259),
  ('match', 3, 0.444948709738, 0.351690048259),
  ('object', 3, 0.444948709738, 0.351690048259),
  ('path', 3, 0.444948709738, 0.351690048259)],
 [('report', 27, 0.009353025132, 2.029047898703),
  ('float', 22, 0.017958753275, 1.745723816042),
  ('str', 21, 0.020539968025, 1.687400236817),
  ('text', 19, 0.026996136939, 1.568698377549),
  ('add', 17, 0.035743758233, 1.446799786078),
  ('int', 14, 0.055422023212, 1.256317624104),
  ('group', 11, 0.088480224678, 1.053153783235),
  ('ParseError', 9, 0.123775211443, 0.907366323098),
  ('Path', 9, 0.123775211443, 0.907366323098),
  ('args', 9, 0.123775211443, 0.907366323098)],
 [('ParseError',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('Path',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('Report',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('TOL',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('add',
   17,
   0.621932764622,
   1,
   1.607890847507,
   4.718176086738,
   0.035743758233,
   1.446799786078),
  ('add_argument',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('all',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('args',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('belt_default',
   8,
   3.181603883252,
   3,
   0.942920649485,
   19.519931793735,
   0.147878271165,
   0.830095635378),
  ('book',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('book_seeds',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('bounds',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('c',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('caps',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('check',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('checks',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('close',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('default',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('defaults',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('dict',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('doc',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('doc_seeds',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('efforts',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('elem',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('exc',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('failed',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('failures',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('float',
   22,
   0.294985680688,
   1,
   3.389995058972,
   2.370555432238,
   0.017958753275,
   1.745723816042),
  ('floats',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('get',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('group',
   11,
   1.726482435149,
   1,
   0.579212379832,
   11.67938965746,
   0.088480224678,
   1.053153783235),
  ('help',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('high',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('int',
   14,
   1.012151605142,
   1,
   0.987994283583,
   7.315707063928,
   0.055422023212,
   1.256317624104),
  ('json',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('list',
   8,
   3.181603883252,
   3,
   0.942920649485,
   19.519931793735,
   0.147878271165,
   0.830095635378),
  ('low',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('match',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('object',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('overrides',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('parser',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('path',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('plugin',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('print',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('re',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('read_text',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('readme',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('report',
   27,
   0.147533657393,
   1,
   6.778114348073,
   1.234599317369,
   0.009353025132,
   2.029047898703),
  ('root',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('run_sh',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('runbook',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('sdf',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('sdf_seeds',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('search_one',
   9,
   2.565073636471,
   6,
   2.33911413485,
   16.338327910483,
   0.123775211443,
   0.907366323098),
  ('seed_default',
   8,
   3.181603883252,
   3,
   0.942920649485,
   19.519931793735,
   0.147878271165,
   0.830095635378),
  ('seeds_match',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('self',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('sorted',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('str',
   21,
   0.340720347038,
   1,
   2.934958269128,
   2.711275779276,
   0.020539968025,
   1.687400236817),
  ('suction',
   7,
   4.008960743307,
   6,
   1.496647232083,
   23.528892537042,
   0.178249185887,
   0.748972445015),
  ('tag',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('text',
   19,
   0.457774145102,
   1,
   2.184483354291,
   3.563490075948,
   0.026996136939,
   1.568698377549),
  ('torque',
   6,
   5.156705644942,
   7,
   1.357455802595,
   28.685598181984,
   0.217315137742,
   0.662910020532),
  ('track_bounds',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('type',
   5,
   6.822559569528,
   13,
   1.90544323835,
   35.508157751512,
   0.269001195087,
   0.57024579056),
  ('value',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('values',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259),
  ('warnings',
   4,
   9.402667913698,
   8,
   0.850822348872,
   44.91082566521,
   0.340233527767,
   0.468222891762),
  ('world',
   3,
   13.822404020161,
   19,
   1.374579991461,
   58.733229685371,
   0.444948709738,
   0.351690048259)])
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
            r"config_check identifier-fisher",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-fisher", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_fisher_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_fisher_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_config_check_identifier_fisher_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_config_check_identifier_fisher_alpha_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["fisher"] == EXPECTED_FISHER
    assert len(EXPECTED_FISHER) == 9


def test_config_check_identifier_fisher_alpha_relations():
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


def test_config_check_identifier_fisher_spectrum_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [row[0] for row in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(row[1] for row in EXPECTED_SPECTRUM) == (
        EXPECTED_DISTINCT)
    assert abs(sum(row[3] for row in EXPECTED_SPECTRUM)
               - 1.0) < 1e-9


def test_config_check_identifier_fisher_spectrum_relations():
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


def test_config_check_identifier_fisher_total_chi():
    profile = fisher_profile(identifier_stream())
    assert profile["total_chi"] == EXPECTED_TOTAL_CHI
    assert abs(EXPECTED_TOTAL_CHI - sum(
        row[7] for row in EXPECTED_SPECTRUM)) < 1e-6


def test_config_check_identifier_fisher_coverage_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["coverage"] == EXPECTED_COVERAGE
    assert len(EXPECTED_COVERAGE) == 8


def test_config_check_identifier_fisher_coverage_relations():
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


def test_config_check_identifier_fisher_eligible_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_fisher_eligible_ids():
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


def test_config_check_identifier_fisher_eligible_order():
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


def test_config_check_identifier_fisher_summary_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_fisher_bands_exact():
    profile = fisher_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_fisher_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_fisher_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_config_check_identifier_fisher_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_config_check_identifier_fisher_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_config_check_identifier_fisher_probes():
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


def test_config_check_identifier_fisher_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
