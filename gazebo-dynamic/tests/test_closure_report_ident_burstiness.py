"""Static parity contract (#5204): scripts/closure_report.py
identifier-burstiness profile vs documented
identifier-burstiness anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency
of distinct identifier i, p_i = f_i/N (0.0 if N==0),
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual). Occurrence positions are 0-based
indices in the ordered sequence. Per distinct identifier:
sorted occurrence positions; inter-arrival gaps
tau_j = position[j+1] - position[j]. Sorted singleton
(f_i==1), exactly-two (f_i==2) and burstiness-eligible
(f_i>=3) identifier lists with counts. Per eligible
identifier: f_i, gap count, gap list in occurrence order,
mean gap, type-7 median gap, population std of gaps, gap
coefficient of variation sigma_tau/mu_tau (0.0 if
mu_tau==0), Goh-Barabasi burstiness
B=(sigma_tau-mu_tau)/(sigma_tau+mu_tau) (0.0 if
denominator 0), minimum gap, maximum gap, and lag-1
Pearson autocorrelation of the gap sequence over
consecutive gap pairs (0.0 if fewer than 2 pairs or either
paired series has zero population std). Aggregate over
eligible identifiers (all zero/empty if none): eligible
count, mean/median/minimum/maximum of B, mean gap CV,
mean lag-1 autocorrelation, counts and sorted lists for
B < -0.5, -0.5 <= B < 0, 0 <= B <= 0.5 and B > 0.5,
top-10 eligible ranked by B descending with identifier
ascending tie-break including f_i and B, bottom-10
eligible ranked by B ascending with identifier ascending
tie-break including f_i and B. Pooled gaps from all
identifiers with f_i>=2: pooled gap count, mean, type-7
median, population std, CV, pooled B from pooled
mean/std by the same formula, minimum, maximum, and full
gap-value distribution (gap -> number of pooled gaps).
Also summary [mu, median, population std]; counts and
sorted lists with f_i > mu, f_i == mu, f_i < mu; total
and distinct identifiers, maximum/minimum frequency with
sorted lists at each, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-burstiness`` anchors
in repo Markdown docs (exact set; no anchors invented).
Floats are rounded to 12 decimals; integer counts stay
exact. Stdlib only; target script is parsed as text,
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
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_POSITIONS = {'ArgumentParser': [291],
 'COLUMN': [0, 101, 106, 116, 125, 161],
 'DictReader': [96],
 'OSError': [334],
 'ValueError': [9, 104, 123, 335],
 '__doc__': [294],
 '__file__': [275],
 '__name__': [341],
 'abs': [254, 256, 258],
 'abspath': [272],
 'action': [311],
 'add_argument': [295, 299, 304, 309],
 'append': [118],
 'argparse': [292],
 'args': [312, 317, 321, 331, 333],
 'argv': [286, 315],
 'basename': [74, 81, 191, 227, 231],
 'ceil': [25],
 'chunk': [137, 143],
 'count': [203, 207, 208],
 'csv': [97, 320],
 'default': [303, 308],
 'default_paths': [265, 322],
 'description': [293],
 'dict': [48, 173, 217],
 'digest': [131, 142, 145, 221, 224, 235, 237],
 'digests': [172, 212, 223],
 'dirname': [269],
 'encoding': [93],
 'exc': [337],
 'exit': [342],
 'fail_mm': [152, 158, 163, 240, 243, 246, 332],
 'fieldnames': [99, 102, 107],
 'file': [325, 338],
 'file_digest': [127, 214],
 'float': [4, 6, 7, 44, 47, 89, 120, 151, 153, 302, 307],
 'floor': [21],
 'format': [168],
 'get': [114],
 'glob': [282, 283],
 'group': [78],
 'handle': [94, 98, 136, 140],
 'hashlib': [133],
 'header': [164, 167, 171],
 'help': [298],
 'here': [268, 280],
 'hexdigest': [144],
 'high': [24, 29, 36],
 'int': [31, 154, 248, 289],
 'items': [222],
 'iter': [138],
 'join': [277],
 'len': [13, 18, 49, 53],
 'line': [190, 206, 211],
 'list': [3, 43, 46, 88, 148, 266, 287],
 'low': [20, 28, 34, 38, 40],
 'main': [285, 344],
 'match': [71, 79, 80],
 'math': [22, 26],
 'max': [57, 187],
 'md5': [132],
 'nargs': [297],
 'newline': [92],
 'open': [90, 134],
 'ordered': [10, 14, 15, 19, 30, 33, 35, 37],
 'os': [76, 83, 193, 229, 233, 271, 274, 279],
 'parse_args': [313],
 'parser': [290, 296, 300, 305, 310, 314],
 'path': [68,
          75,
          77,
          82,
          84,
          86,
          91,
          105,
          124,
          128,
          135,
          177,
          181,
          192,
          194,
          196,
          213,
          215,
          220,
          228,
          230,
          232,
          238,
          270,
          273,
          278],
 'paths': [147, 178, 319, 323, 329],
 'pattern': [276, 284],
 'pct': [5, 17],
 'percentile': [1, 55],
 'print': [159, 160, 170, 210, 226, 241, 244, 264, 324, 336],
 'rank': [16, 23, 27, 32, 39],
 'raw': [112, 117, 121],
 're': [73],
 'read': [139],
 'read_closure': [85, 180],
 'reader': [95, 100, 103, 108, 111],
 'report': [146, 328],
 'row': [110, 115],
 'search': [72],
 'seed_label': [67, 195, 262, 263],
 'seen': [216, 225, 234, 236],
 'self_test': [247, 316, 318],
 'sorted': [11, 156, 281],
 'stats': [182,
           189,
           197,
           198,
           199,
           200,
           204,
           209,
           250,
           253,
           255,
           257,
           259,
           260,
           261],
 'stderr': [326, 339],
 'str': [69, 70, 87, 129, 130, 149, 174, 175, 218, 219, 267, 288],
 'strip': [113],
 'sum': [51, 60],
 'summarize': [41, 183, 251],
 'sys': [327, 340, 343],
 't': [59, 64, 65, 165, 169, 201, 205],
 'thresholds': [45, 66, 155, 162, 166, 185, 202],
 'type': [301, 306],
 'update': [141],
 'v': [61, 63],
 'values': [2,
            8,
            12,
            42,
            50,
            52,
            54,
            56,
            58,
            62,
            109,
            119,
            122,
            126,
            179,
            184,
            249,
            252],
 'warn_mm': [150, 157, 330],
 'worst': [176, 186, 188, 239, 242, 245]}
EXPECTED_SINGLETONS = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_EXACTLY_TWO = ['argv',
 'chunk',
 'csv',
 'default',
 'default_paths',
 'file',
 'file_digest',
 'glob',
 'here',
 'main',
 'math',
 'max',
 'open',
 'pattern',
 'pct',
 'percentile',
 'read_closure',
 'report',
 'row',
 'stderr',
 'sum',
 'type',
 'v']
EXPECTED_ELIGIBLE = ['COLUMN',
 'ValueError',
 'abs',
 'add_argument',
 'args',
 'basename',
 'count',
 'dict',
 'digest',
 'digests',
 'fail_mm',
 'fieldnames',
 'float',
 'handle',
 'header',
 'high',
 'int',
 'len',
 'line',
 'list',
 'low',
 'match',
 'ordered',
 'os',
 'parser',
 'path',
 'paths',
 'print',
 'rank',
 'raw',
 'reader',
 'seed_label',
 'seen',
 'self_test',
 'sorted',
 'stats',
 'str',
 'summarize',
 'sys',
 't',
 'thresholds',
 'values',
 'warn_mm',
 'worst']
EXPECTED_ELIGIBLE_DETAIL = {'COLUMN': (6,
            5,
            [101, 5, 10, 9, 36],
            32.2,
            10.0,
            36.107616924965,
            1.121354562887,
            0.057206166763,
            5,
            101,
            -0.457981800053),
 'ValueError': (4,
                3,
                [95, 19, 212],
                108.666666666667,
                95.0,
                79.382337806061,
                0.730512311099,
                -0.15572711455,
                19,
                212,
                -1.0),
 'abs': (3, 2, [2, 2], 2.0, 2.0, 0.0, 0.0, -1.0, 2, 2, 0.0),
 'add_argument': (4,
                  3,
                  [4, 5, 5],
                  4.666666666667,
                  5.0,
                  0.471404520791,
                  0.101015254455,
                  -0.816505259039,
                  4,
                  5,
                  0.0),
 'args': (5,
          4,
          [5, 4, 10, 2],
          5.25,
          4.5,
          2.947456530638,
          0.56142029155,
          -0.280885108784,
          2,
          10,
          -0.797016770219),
 'basename': (5,
              4,
              [7, 110, 36, 4],
              39.25,
              21.5,
              42.716361034152,
              1.088314930806,
              0.042290044238,
              4,
              110,
              -0.480657483299),
 'count': (3, 2, [4, 1], 2.5, 2.5, 1.5, 0.6, -0.25, 1, 4, 0.0),
 'dict': (3,
          2,
          [125, 44],
          84.5,
          84.5,
          40.5,
          0.479289940828,
          -0.352,
          44,
          125,
          0.0),
 'digest': (7,
            6,
            [11, 3, 76, 3, 11, 2],
            17.666666666667,
            7.0,
            26.354421935523,
            1.491759732199,
            0.197354394103,
            2,
            76,
            -0.358755311337),
 'digests': (3,
             2,
             [40, 11],
             25.5,
             25.5,
             14.5,
             0.56862745098,
             -0.275,
             11,
             40,
             0.0),
 'fail_mm': (7,
             6,
             [6, 5, 77, 3, 3, 86],
             30.0,
             5.5,
             36.523964735499,
             1.217465491183,
             0.098069391406,
             3,
             86,
             -0.423462435957),
 'fieldnames': (3, 2, [3, 5], 4.0, 4.0, 1.0, 0.25, -0.6, 3, 5, 0.0),
 'float': (11,
           10,
           [2, 1, 37, 3, 42, 31, 31, 2, 149, 5],
           30.3,
           18.0,
           42.565361504397,
           1.404797409386,
           0.168329110721,
           1,
           149,
           -0.365093592321),
 'handle': (4,
            3,
            [4, 38, 4],
            15.333333333333,
            4.0,
            16.027753706895,
            1.045288285232,
            0.02214273927,
            4,
            38,
            -1.0),
 'header': (3,
            2,
            [3, 4],
            3.5,
            3.5,
            0.5,
            0.142857142857,
            -0.75,
            3,
            4,
            0.0),
 'high': (3,
          2,
          [5, 7],
          6.0,
          6.0,
          1.0,
          0.166666666667,
          -0.714285714286,
          5,
          7,
          0.0),
 'int': (4,
         3,
         [123, 94, 41],
         86.0,
         94.0,
         33.95094500403,
         0.394778430279,
         -0.433919507631,
         41,
         123,
         1.0),
 'len': (4,
         3,
         [5, 31, 4],
         13.333333333333,
         5.0,
         12.498888839502,
         0.937416662963,
         -0.032302466596,
         4,
         31,
         -1.0),
 'line': (3,
          2,
          [16, 5],
          10.5,
          10.5,
          5.5,
          0.52380952381,
          -0.3125,
          5,
          16,
          0.0),
 'list': (7,
          6,
          [40, 3, 42, 60, 118, 21],
          47.333333333333,
          41.0,
          36.275182823645,
          0.766377101908,
          -0.132261054471,
          3,
          118,
          -0.068628869937),
 'low': (5,
         4,
         [8, 6, 4, 2],
         5.0,
         5.0,
         2.2360679775,
         0.4472135955,
         -0.38196601125,
         2,
         8,
         1.0),
 'match': (3,
           2,
           [8, 1],
           4.5,
           4.5,
           3.5,
           0.777777777778,
           -0.125,
           1,
           8,
           0.0),
 'ordered': (8,
             7,
             [4, 1, 4, 11, 3, 2, 2],
             3.857142857143,
             3.0,
             3.090472521826,
             0.80123361677,
             -0.110350140803,
             1,
             11,
             -0.012859590611),
 'os': (8,
        7,
        [7, 110, 36, 4, 38, 3, 5],
        29.0,
        7.0,
        35.960295565288,
        1.240010191906,
        0.107146919587,
        3,
        110,
        -0.155688698183),
 'parser': (6,
            5,
            [6, 4, 5, 5, 4],
            4.8,
            5.0,
            0.748331477355,
            0.155902391116,
            -0.730249902909,
            4,
            6,
            -0.707106781187),
 'path': (26,
          25,
          [7,
           2,
           5,
           2,
           2,
           5,
           14,
           19,
           4,
           7,
           42,
           4,
           11,
           2,
           2,
           17,
           2,
           5,
           8,
           2,
           2,
           6,
           32,
           3,
           5],
          8.4,
          5.0,
          9.720082304178,
          1.157152655259,
          0.072851893386,
          2,
          42,
          -0.110812542977),
 'paths': (5,
           4,
           [31, 141, 4, 6],
           45.5,
           18.5,
           56.153806638553,
           1.234149596452,
           0.104804797684,
           4,
           141,
           -0.342160458782),
 'print': (10,
           9,
           [1, 10, 40, 16, 15, 3, 20, 60, 12],
           19.666666666667,
           15.0,
           17.807613852257,
           0.905471890793,
           -0.04960876603,
           1,
           60,
           -0.120234715695),
 'rank': (5,
          4,
          [7, 4, 5, 7],
          5.75,
          6.0,
          1.299038105677,
          0.225919670552,
          -0.631428264055,
          4,
          7,
          -0.5),
 'raw': (3, 2, [5, 4], 4.5, 4.5, 0.5, 0.111111111111, -0.8, 4, 5, 0.0),
 'reader': (5, 4, [5, 3, 5, 3], 4.0, 4.0, 1.0, 0.25, -0.6, 3, 5, -1.0),
 'seed_label': (4,
                3,
                [128, 67, 1],
                65.333333333333,
                67.0,
                51.860925132083,
                0.793789670389,
                -0.114957920103,
                1,
                128,
                1.0),
 'seen': (4,
          3,
          [9, 9, 2],
          6.666666666667,
          9.0,
          3.299831645537,
          0.494974746831,
          -0.337815240184,
          2,
          9,
          0.0),
 'self_test': (3,
               2,
               [69, 2],
               35.5,
               35.5,
               33.5,
               0.943661971831,
               -0.028985507246,
               2,
               69,
               0.0),
 'sorted': (3,
            2,
            [145, 125],
            135.0,
            135.0,
            10.0,
            0.074074074074,
            -0.862068965517,
            125,
            145,
            0.0),
 'stats': (15,
           14,
           [7, 8, 1, 1, 1, 4, 5, 41, 3, 2, 2, 2, 1, 1],
           5.642857142857,
           2.0,
           10.054189907391,
           1.781755173462,
           0.281029466906,
           1,
           41,
           0.002138922726),
 'str': (12,
         11,
         [1, 17, 42, 1, 19, 25, 1, 43, 1, 48, 21],
         19.909090909091,
         19.0,
         17.259803777746,
         0.866930783357,
         -0.071276995285,
         1,
         48,
         -0.612489960603),
 'summarize': (3,
               2,
               [142, 68],
               105.0,
               105.0,
               37.0,
               0.352380952381,
               -0.478873239437,
               68,
               142,
               0.0),
 'sys': (3,
         2,
         [13, 3],
         8.0,
         8.0,
         5.0,
         0.625,
         -0.230769230769,
         3,
         13,
         0.0),
 't': (7,
       6,
       [5, 1, 100, 4, 32, 4],
       24.333333333333,
       4.5,
       35.424410918022,
       1.45579770896,
       0.18560067358,
       1,
       100,
       -0.459603010542),
 'thresholds': (7,
                6,
                [21, 89, 7, 4, 19, 17],
                26.166666666667,
                18.0,
                28.777402399954,
                1.099773340126,
                0.047516242929,
                4,
                89,
                -0.181344216516),
 'values': (18,
            17,
            [6, 4, 30, 8, 2, 2, 2, 2, 4, 47, 10, 3, 4, 53, 5, 65, 3],
            14.705882352941,
            4.0,
            19.961034707008,
            1.357350360077,
            0.151589838375,
            2,
            65,
            -0.247695731372),
 'warn_mm': (3,
             2,
             [7, 173],
             90.0,
             90.0,
             83.0,
             0.922222222222,
             -0.040462427746,
             7,
             173,
             0.0),
 'worst': (6,
           5,
           [10, 2, 51, 3, 3],
           13.8,
           3.0,
           18.819139193916,
           1.36370573869,
           0.153870988565,
           2,
           51,
           -0.408552243746)}
EXPECTED_AGGREGATE = (44,
 -0.227486276572,
 -0.128630527236,
 -1.0,
 0.281029466906,
 0.750661600653,
 -0.177454665696,
 [(10,
   ['abs',
    'add_argument',
    'fieldnames',
    'header',
    'high',
    'parser',
    'rank',
    'raw',
    'reader',
    'sorted']),
  (20,
   ['ValueError',
    'args',
    'count',
    'dict',
    'digests',
    'int',
    'len',
    'line',
    'list',
    'low',
    'match',
    'ordered',
    'print',
    'seed_label',
    'seen',
    'self_test',
    'str',
    'summarize',
    'sys',
    'warn_mm']),
  (14,
   ['COLUMN',
    'basename',
    'digest',
    'fail_mm',
    'float',
    'handle',
    'os',
    'path',
    'paths',
    'stats',
    't',
    'thresholds',
    'values',
    'worst']),
  (0, [])],
 [('stats', 15, 0.281029466906),
  ('digest', 7, 0.197354394103),
  ('t', 7, 0.18560067358),
  ('float', 11, 0.168329110721),
  ('worst', 6, 0.153870988565),
  ('values', 18, 0.151589838375),
  ('os', 8, 0.107146919587),
  ('paths', 5, 0.104804797684),
  ('fail_mm', 7, 0.098069391406),
  ('path', 26, 0.072851893386)],
 [('abs', 3, -1.0),
  ('sorted', 3, -0.862068965517),
  ('add_argument', 4, -0.816505259039),
  ('raw', 3, -0.8),
  ('header', 3, -0.75),
  ('parser', 6, -0.730249902909),
  ('high', 3, -0.714285714286),
  ('rank', 5, -0.631428264055),
  ('fieldnames', 3, -0.6),
  ('reader', 5, -0.6)])
EXPECTED_POOLED = (243,
 24.736625514403,
 6.0,
 39.744924568328,
 1.606723784745,
 0.232753385033,
 1,
 223,
 {1: 17,
  2: 28,
  3: 20,
  4: 27,
  5: 27,
  6: 7,
  7: 10,
  8: 6,
  9: 4,
  10: 5,
  11: 5,
  12: 3,
  13: 3,
  14: 1,
  15: 1,
  16: 2,
  17: 3,
  19: 4,
  20: 1,
  21: 3,
  25: 1,
  29: 1,
  30: 1,
  31: 4,
  32: 2,
  36: 3,
  37: 1,
  38: 2,
  40: 3,
  41: 2,
  42: 4,
  43: 1,
  44: 2,
  47: 1,
  48: 1,
  51: 1,
  53: 1,
  54: 1,
  57: 1,
  59: 1,
  60: 2,
  65: 1,
  67: 1,
  68: 1,
  69: 1,
  76: 1,
  77: 1,
  86: 1,
  87: 1,
  89: 1,
  94: 1,
  95: 2,
  100: 1,
  101: 1,
  110: 2,
  118: 1,
  123: 1,
  125: 2,
  128: 1,
  130: 1,
  141: 1,
  142: 1,
  145: 1,
  149: 1,
  173: 1,
  182: 1,
  212: 1,
  223: 1})
EXPECTED_SUMMARY = [3.382352941176, 2.0, 3.741772982411]
EXPECTED_BANDS = {'above_mean': ['COLUMN',
                'ValueError',
                'add_argument',
                'args',
                'basename',
                'digest',
                'fail_mm',
                'float',
                'handle',
                'int',
                'len',
                'list',
                'low',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'print',
                'rank',
                'reader',
                'seed_label',
                'seen',
                'stats',
                'str',
                't',
                'thresholds',
                'values',
                'worst'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'DictReader',
                'OSError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'abspath',
                'action',
                'append',
                'argparse',
                'argv',
                'ceil',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'description',
                'dict',
                'digests',
                'dirname',
                'encoding',
                'exc',
                'exit',
                'fieldnames',
                'file',
                'file_digest',
                'floor',
                'format',
                'get',
                'glob',
                'group',
                'hashlib',
                'header',
                'help',
                'here',
                'hexdigest',
                'high',
                'items',
                'iter',
                'join',
                'line',
                'main',
                'match',
                'math',
                'max',
                'md5',
                'nargs',
                'newline',
                'open',
                'parse_args',
                'pattern',
                'pct',
                'percentile',
                'raw',
                're',
                'read',
                'read_closure',
                'report',
                'row',
                'search',
                'self_test',
                'sorted',
                'stderr',
                'strip',
                'sum',
                'summarize',
                'sys',
                'type',
                'update',
                'v',
                'warn_mm']}
EXPECTED_BAND_COUNTS = {'above_mean': 29, 'at_mean': 0, 'below_mean': 73}
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26),
 (2, 'values', 18),
 (3, 'stats', 15),
 (4, 'str', 12),
 (5, 'float', 11),
 (6, 'print', 10),
 (7, 'ordered', 8),
 (8, 'os', 8),
 (9, 'digest', 7),
 (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'DictReader', 1),
 (3, 'OSError', 1),
 (4, '__doc__', 1),
 (5, '__file__', 1),
 (6, '__name__', 1),
 (7, 'abspath', 1),
 (8, 'action', 1),
 (9, 'append', 1),
 (10, 'argparse', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 35,
 2: 23,
 3: 15,
 4: 7,
 5: 6,
 6: 3,
 7: 5,
 8: 2,
 10: 1,
 11: 1,
 12: 1,
 15: 1,
 18: 1,
 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db")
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


def lag1(gaps):
    pairs = list(zip(gaps[:-1], gaps[1:]))
    if len(pairs) < 2:
        return 0.0
    left = [p[0] for p in pairs]
    right = [p[1] for p in pairs]
    ls = pop_std(left)
    rs = pop_std(right)
    if ls == 0 or rs == 0:
        return 0.0
    lm = mean_of(left)
    rm = mean_of(right)
    cov = sum((a - lm) * (b - rm)
              for a, b in pairs) / len(pairs)
    return cov / (ls * rs)


def burstiness_of(gaps):
    mu = mean_of(gaps)
    sigma = pop_std(gaps)
    cv = sigma / mu if mu else 0.0
    denom = sigma + mu
    b = (sigma - mu) / denom if denom else 0.0
    return mu, sigma, cv, b


def positions_of(ids):
    out = {}
    for index, ident in enumerate(ids):
        out.setdefault(ident, []).append(index)
    return out


def gaps_of(positions):
    return [b - a for a, b in
            zip(positions[:-1], positions[1:])]


def burstiness_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    positions = positions_of(ids)
    singletons = sorted(x for x, f in freq.items()
                        if f == 1)
    exactly_two = sorted(x for x, f in freq.items()
                         if f == 2)
    eligible = sorted(x for x, f in freq.items()
                      if f >= 3)
    detail = {}
    raw = {}
    for ident in eligible:
        gaps = gaps_of(positions[ident])
        mu, sigma, cv, b = burstiness_of(gaps)
        lag = lag1(gaps)
        raw[ident] = (cv, b, lag)
        detail[ident] = (
            freq[ident], len(gaps), gaps,
            rounded(mu), rounded(float(median_of(gaps))),
            rounded(sigma), rounded(cv), rounded(b),
            min(gaps), max(gaps), rounded(lag))
    if eligible:
        bs = [raw[x][1] for x in eligible]
        bands = [
            sorted(x for x in eligible
                   if raw[x][1] < -0.5),
            sorted(x for x in eligible
                   if -0.5 <= raw[x][1] < 0),
            sorted(x for x in eligible
                   if 0 <= raw[x][1] <= 0.5),
            sorted(x for x in eligible
                   if raw[x][1] > 0.5)]
        top_b = sorted(eligible,
                       key=lambda x: (-raw[x][1], x))[:10]
        bottom_b = sorted(eligible,
                          key=lambda x: (raw[x][1], x))[:10]
        aggregate = (
            len(eligible), rounded(mean_of(bs)),
            rounded(float(median_of(bs))),
            rounded(min(bs)), rounded(max(bs)),
            rounded(mean_of([raw[x][0]
                             for x in eligible])),
            rounded(mean_of([raw[x][2]
                             for x in eligible])),
            [(len(band), band) for band in bands],
            [(x, freq[x], rounded(raw[x][1]))
             for x in top_b],
            [(x, freq[x], rounded(raw[x][1]))
             for x in bottom_b])
    else:
        aggregate = (0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                     [(0, []), (0, []), (0, []), (0, [])],
                     [], [])
    pooled_gaps = []
    for ident, f in freq.items():
        if f >= 2:
            pooled_gaps += gaps_of(positions[ident])
    if pooled_gaps:
        mu, sigma, cv, b = burstiness_of(pooled_gaps)
        pooled = (
            len(pooled_gaps), rounded(mu),
            rounded(float(median_of(pooled_gaps))),
            rounded(sigma), rounded(cv), rounded(b),
            min(pooled_gaps), max(pooled_gaps),
            dict(sorted(Counter(pooled_gaps).items())))
    else:
        pooled = (0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, {})
    if total and distinct:
        mu = total / distinct
        vals = list(freq.values())
        summary = [rounded(mu),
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
        summary = [0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {
        "positions": positions,
        "singletons": singletons,
        "exactly_two": exactly_two,
        "eligible": eligible,
        "detail": detail,
        "aggregate": aggregate,
        "pooled": pooled,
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
            r"closure_report identifier-burstiness",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-burstiness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_burstiness_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_burstiness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_burstiness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_closure_report_identifier_burstiness_positions_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["positions"] == EXPECTED_POSITIONS
    for ident, positions in EXPECTED_POSITIONS.items():
        assert positions == sorted(positions)
        assert len(positions) == \
            frequencies(identifier_stream())[ident]


def test_closure_report_identifier_burstiness_classes_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["singletons"] == EXPECTED_SINGLETONS
    assert len(EXPECTED_SINGLETONS) == \
        len(profile["singletons"])
    assert profile["exactly_two"] == EXPECTED_EXACTLY_TWO
    assert len(EXPECTED_EXACTLY_TWO) == \
        len(profile["exactly_two"])
    assert profile["eligible"] == EXPECTED_ELIGIBLE
    assert len(EXPECTED_ELIGIBLE) == \
        len(profile["eligible"])
    assert len(EXPECTED_SINGLETONS) + \
        len(EXPECTED_EXACTLY_TWO) + \
        len(EXPECTED_ELIGIBLE) == EXPECTED_DISTINCT


def test_closure_report_identifier_burstiness_detail_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_ELIGIBLE_DETAIL


def test_closure_report_identifier_burstiness_detail_identities():
    for ident, entry in EXPECTED_ELIGIBLE_DETAIL.items():
        f_i, gap_count, gaps = entry[0], entry[1], entry[2]
        assert f_i >= 3
        assert gap_count == f_i - 1 == len(gaps)
        positions = EXPECTED_POSITIONS[ident]
        assert gaps == gaps_of(positions)
        assert entry[8] == min(gaps)
        assert entry[9] == max(gaps)
        assert -1.0 <= entry[7] <= 1.0
        assert -1.0 <= entry[10] <= 1.0


def test_closure_report_identifier_burstiness_aggregate_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_burstiness_aggregate_ids():
    count = EXPECTED_AGGREGATE[0]
    assert count == len(EXPECTED_ELIGIBLE)
    bands = EXPECTED_AGGREGATE[7]
    assert sum(band[0] for band in bands) == count
    merged = sorted(x for _, band in bands for x in band)
    assert merged == EXPECTED_ELIGIBLE
    assert len(EXPECTED_AGGREGATE[8]) == min(10, count)
    assert len(EXPECTED_AGGREGATE[9]) == min(10, count)
    if count:
        assert EXPECTED_AGGREGATE[3] <= \
            EXPECTED_AGGREGATE[4]


def test_closure_report_identifier_burstiness_pooled_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["pooled"] == EXPECTED_POOLED


def test_closure_report_identifier_burstiness_pooled_ids():
    count, dist = EXPECTED_POOLED[0], EXPECTED_POOLED[8]
    assert sum(dist.values()) == count
    if count:
        assert EXPECTED_POOLED[6] == min(dist)
        assert EXPECTED_POOLED[7] == max(dist)
        assert sum(g * n for g, n in dist.items()) == \
            round(EXPECTED_POOLED[1] * count)


def test_closure_report_identifier_burstiness_summary_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_closure_report_identifier_burstiness_top_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_burstiness_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_closure_report_identifier_burstiness_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_closure_report_identifier_burstiness_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_burstiness_probes():
    # a at 0,2,3,7: gaps 2,1,4; b singleton; c exactly two.
    ids = ["a", "b", "a", "a", "c", "d", "c", "a"]
    profile = burstiness_profile(ids)
    assert profile["positions"]["a"] == [0, 2, 3, 7]
    assert profile["singletons"] == ["b", "d"]
    assert profile["exactly_two"] == ["c"]
    assert profile["eligible"] == ["a"]
    entry = profile["detail"]["a"]
    assert entry[:3] == (4, 3, [2, 1, 4])
    assert entry[3] == 2.333333333333
    assert entry[4] == 2.0
    assert entry[8] == 1 and entry[9] == 4
    # Perfectly periodic gaps: B == -1, CV == 0.
    periodic = burstiness_profile(
        ["a", "x", "a", "y", "a", "z", "a"])
    entry = periodic["detail"]["a"]
    assert entry[2] == [2, 2, 2]
    assert entry[6] == 0.0
    assert entry[7] == -1.0
    assert entry[10] == 0.0
    # Empty edge: every pinned float is 0.0.
    empty = burstiness_profile([])
    assert empty["positions"] == {}
    assert empty["aggregate"] == (
        0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        [(0, []), (0, []), (0, []), (0, [])], [], [])
    assert empty["pooled"] == \
        (0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, {})
    assert empty["summary"] == [0.0, 0.0, 0.0]
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == \
        {"a": 2, "b": 1, "C": 1, "c": 3}
    profile = burstiness_profile(ids)
    assert profile["summary"] == \
        [1.75, 1.5, 0.829156197589]
    assert profile["bands"] == {
        "above_mean": ["a", "c"],
        "at_mean": [],
        "below_mean": ["C", "b"]}


def test_closure_report_identifier_burstiness_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
