"""Static parity contract (#5205): scripts/config_check.py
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
EXPECTED_POSITIONS = {'ArgumentParser': [431],
 'ET': [164, 167],
 'Exception': [44],
 'I': [108],
 'Match': [66],
 'OSError': [52],
 'ParseError': [43, 53, 76, 166, 168, 185, 193, 201, 493],
 'Path': [47, 249, 253, 439, 444, 450, 455, 460, 465],
 'Report': [2, 254, 256],
 'TOL': [0, 246, 314, 317],
 'ValueError': [192],
 '__doc__': [435],
 '__file__': [445],
 '__name__': [538],
 'a': [238, 244],
 'abs': [243],
 'action': [469, 473],
 'add': [11,
         298,
         303,
         311,
         318,
         322,
         334,
         342,
         347,
         359,
         368,
         372,
         390,
         395,
         408,
         416,
         420],
 'add_argument': [436, 447, 452, 457, 462, 467, 471],
 'all': [336, 362, 410],
 'append': [19, 205],
 'argparse': [432],
 'args': [475, 481, 483, 485, 487, 491, 495, 507, 511],
 'argv': [426, 478],
 'b': [240, 245],
 'belt': [90, 96],
 'belt_default': [274, 291, 295, 300, 305, 315, 320, 324],
 'belt_mm': [103, 123],
 'book': [282, 297, 302, 307, 383, 388, 398],
 'book_seeds': [380, 385, 402],
 'bool': [242],
 'bounds': [308, 310, 313, 316, 321, 325],
 'c': [30, 33, 39, 42, 364, 366],
 'caps': [351, 358, 367, 371, 375],
 'check': [524, 528, 529, 530],
 'checks': [3, 20, 31, 40, 520, 525],
 'close': [237, 290, 294, 337, 363],
 'dataclass': [1],
 'default': [440, 451, 456, 461, 466],
 'default_factory': [9],
 'defaults': [138, 146, 149],
 'description': [433],
 'detail': [17, 24],
 'dict': [5, 100, 135, 159, 251],
 'doc': [278, 293, 301, 306, 332, 357, 379],
 'doc_seeds': [376, 384, 387, 394, 400],
 'dumps': [497, 513],
 'e': [338, 340],
 'efforts': [326, 333, 341, 346, 350],
 'elem': [179, 184, 191, 196, 204],
 'encoding': [51],
 'ensure_ascii': [522],
 'exc': [55, 56, 169, 170, 197, 500, 502],
 'exit': [539],
 'failed': [503, 515, 536, 537],
 'failures': [26, 504, 516, 532],
 'field': [8],
 'findtext': [219, 222],
 'flags': [64, 74],
 'float': [84,
           91,
           104,
           114,
           119,
           147,
           175,
           178,
           188,
           211,
           212,
           227,
           229,
           239,
           241,
           292,
           296,
           328,
           331,
           353,
           356,
           405],
 'floats': [171, 232, 233, 234],
 'fromstring': [163],
 'get': [216, 258, 262, 266, 270],
 'group': [87, 92, 105, 115, 120, 125, 128, 145, 148, 151, 154],
 'help': [446, 470, 474],
 'high': [221, 225, 230],
 'indent': [523],
 'int': [28,
         37,
         65,
         83,
         86,
         124,
         127,
         144,
         150,
         153,
         378,
         382,
         411,
         429],
 'isfinite': [198],
 'iter': [180, 214],
 'json': [494, 498, 510, 514],
 'len': [345],
 'list': [4, 10, 174, 177, 327, 352, 404, 427],
 'low': [218, 224, 228],
 'main': [425, 541],
 'match': [69, 75, 78],
 'math': [199],
 'name': [15, 23],
 'object': [102, 137, 161],
 'overrides': [250, 259, 263, 267, 271, 479, 492],
 'parent': [441, 442],
 'parse_args': [476],
 'parse_readme': [97, 279],
 'parse_run_sh': [79, 275],
 'parse_runbook': [132, 283],
 'parse_world': [156, 287],
 'parser': [430, 437, 448, 453, 458, 463, 468, 472, 477],
 'path': [46, 50, 54],
 'pattern': [58, 72],
 'plugin': [213, 217, 220, 223],
 'print': [496, 501, 512, 527, 531],
 'property': [25, 34],
 're': [67, 71, 109],
 'read_text': [45, 49, 276, 280, 284, 288],
 'readme': [261, 281, 482],
 'report': [255,
            299,
            304,
            312,
            319,
            323,
            335,
            343,
            348,
            360,
            369,
            373,
            391,
            396,
            409,
            417,
            421,
            424,
            488,
            505,
            509,
            517,
            519,
            521,
            526,
            533,
            535],
 'resolve': [443],
 'root': [162, 181, 215, 248, 260, 264, 268, 272, 490],
 'run_checks': [247, 489],
 'run_sh': [257, 277, 480],
 'runbook': [265, 285, 484],
 's': [412, 414],
 'sdf': [286, 309, 329, 354, 406],
 'sdf_seeds': [403, 407, 415, 418, 422],
 'search': [70],
 'search_one': [57, 88, 93, 106, 111, 116, 121, 139, 142],
 'seed': [85, 95],
 'seed_default': [273, 386, 389, 392, 397, 413, 419, 423],
 'seed_values': [231, 236],
 'seeds_match': [110, 126, 129, 141, 152, 155],
 'self': [12, 21, 27, 32, 36, 41],
 'set': [377, 381],
 'sorted': [393, 399, 401],
 'splitlines': [434],
 'status': [13, 22],
 'str': [6,
         7,
         14,
         16,
         18,
         48,
         59,
         61,
         63,
         68,
         81,
         99,
         101,
         134,
         136,
         158,
         160,
         173,
         252,
         428,
         499],
 'strict': [506],
 'strip': [189],
 'suction': [118, 131, 355, 361, 365, 370, 374],
 'sum': [29, 38],
 'sys': [540],
 'tag': [172, 182, 186, 194, 202],
 'text': [60,
          73,
          80,
          89,
          94,
          98,
          107,
          112,
          117,
          122,
          133,
          140,
          143,
          157,
          165,
          183,
          190,
          195,
          203],
 'torque': [113, 130, 330, 339, 344, 349],
 'track_bounds': [209, 226, 235],
 'tuple': [82, 210],
 'type': [438, 449, 454, 459, 464],
 'value': [187, 200, 207],
 'values': [176, 206, 208],
 'warnings': [35, 508, 518, 534],
 'what': [62, 77],
 'world': [269, 289, 486]}
EXPECTED_SINGLETONS = ['ArgumentParser',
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
EXPECTED_EXACTLY_TWO = ['ET',
 'a',
 'action',
 'append',
 'argv',
 'b',
 'belt',
 'belt_mm',
 'detail',
 'dumps',
 'e',
 'findtext',
 'flags',
 'iter',
 'main',
 'name',
 'parent',
 'parse_readme',
 'parse_run_sh',
 'parse_runbook',
 'parse_world',
 'pattern',
 'property',
 'run_checks',
 's',
 'seed',
 'seed_values',
 'set',
 'status',
 'sum',
 'tuple',
 'what']
EXPECTED_ELIGIBLE = ['ParseError',
 'Path',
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
 'world']
EXPECTED_ELIGIBLE_DETAIL = {'ParseError': (9,
                8,
                [10, 23, 90, 2, 17, 8, 8, 292],
                56.25,
                13.5,
                92.939160207095,
                1.652251737015,
                0.245923766554,
                2,
                292,
                -0.253024705759),
 'Path': (9,
          8,
          [202, 4, 186, 5, 6, 5, 5, 5],
          52.25,
          5.0,
          81.938620320335,
          1.568203259719,
          0.22124543981,
          4,
          202,
          -0.26783399287),
 'Report': (3,
            2,
            [252, 2],
            127.0,
            127.0,
            125.0,
            0.984251968504,
            -0.007936507937,
            2,
            252,
            0.0),
 'TOL': (4,
         3,
         [246, 68, 3],
         105.666666666667,
         68.0,
         102.71751987314,
         0.972090093437,
         -0.014152450061,
         3,
         246,
         1.0),
 'add': (17,
         16,
         [287, 5, 8, 7, 4, 12, 8, 5, 12, 9, 4, 18, 5, 13, 8, 4],
         25.5625,
         8.0,
         67.610990924183,
         2.64492874031,
         0.451292427783,
         4,
         287,
         -0.23880031603),
 'add_argument': (7,
                  6,
                  [11, 5, 5, 5, 5, 4],
                  5.833333333333,
                  5.0,
                  2.33927814127,
                  0.401019109932,
                  -0.427532276913,
                  4,
                  11,
                  0.25),
 'all': (3,
         2,
         [26, 48],
         37.0,
         37.0,
         11.0,
         0.297297297297,
         -0.541666666667,
         26,
         48,
         0.0),
 'args': (9,
          8,
          [6, 2, 2, 2, 4, 4, 12, 4],
          4.5,
          4.0,
          3.122498999199,
          0.693888666489,
          -0.180715143544,
          2,
          12,
          0.037317589627),
 'belt_default': (8,
                  7,
                  [17, 4, 5, 5, 10, 5, 4],
                  7.142857142857,
                  5.0,
                  4.453844933749,
                  0.623538290725,
                  -0.231877320927,
                  4,
                  17,
                  -0.35098523831),
 'book': (7,
          6,
          [15, 5, 5, 76, 5, 10],
          19.333333333333,
          7.5,
          25.603819159562,
          1.32433547377,
          0.139539011227,
          5,
          76,
          -0.318173835239),
 'book_seeds': (3,
                2,
                [5, 17],
                11.0,
                11.0,
                6.0,
                0.545454545455,
                -0.294117647059,
                5,
                17,
                0.0),
 'bounds': (6,
            5,
            [2, 3, 3, 5, 4],
            3.4,
            3.0,
            1.019803902719,
            0.299942324329,
            -0.538529796722,
            2,
            5,
            0.345857231933),
 'c': (6,
       5,
       [3, 6, 3, 322, 2],
       67.2,
       3.0,
       127.407064168358,
       1.895938454886,
       0.309377588248,
       2,
       322,
       -0.34452203219),
 'caps': (5,
          4,
          [7, 9, 4, 4],
          6.0,
          5.5,
          2.12132034356,
          0.353553390593,
          -0.477592250073,
          4,
          9,
          0.114707866935),
 'check': (4,
           3,
           [4, 1, 1],
           2.0,
           1.0,
           1.414213562373,
           0.707106781187,
           -0.171572875254,
           1,
           4,
           0.0),
 'checks': (6,
            5,
            [17, 11, 9, 480, 5],
            104.4,
            11.0,
            187.839931856887,
            1.799233063763,
            0.285518585112,
            5,
            480,
            -0.352132873448),
 'close': (5,
           4,
           [53, 4, 43, 26],
           31.5,
           34.5,
           18.580904176062,
           0.589869973843,
           -0.257964508359,
           4,
           53,
           -0.919832312849),
 'default': (5,
             4,
             [11, 5, 5, 5],
             6.5,
             5.0,
             2.598076211353,
             0.399704032516,
             -0.428873500068,
             5,
             11,
             0.0),
 'defaults': (3,
              2,
              [8, 3],
              5.5,
              5.5,
              2.5,
              0.454545454545,
              -0.375,
              3,
              8,
              0.0),
 'dict': (5,
          4,
          [95, 35, 24, 92],
          61.5,
          63.5,
          32.25290684574,
          0.524437509687,
          -0.311959320924,
          24,
          95,
          -0.494073792033),
 'doc': (7,
         6,
         [15, 8, 5, 26, 25, 22],
         16.833333333333,
         18.5,
         8.153049872423,
         0.484339596382,
         -0.347400557713,
         5,
         26,
         0.344770897602),
 'doc_seeds': (5,
               4,
               [8, 3, 7, 6],
               6.0,
               6.5,
               1.870828693387,
               0.311804782231,
               -0.524617097826,
               3,
               8,
               -0.817057169103),
 'efforts': (5,
             4,
             [7, 8, 5, 4],
             6.0,
             6.0,
             1.581138830084,
             0.263523138347,
             -0.582875642955,
             4,
             8,
             0.419313934689),
 'elem': (5,
          4,
          [5, 7, 5, 8],
          6.25,
          6.0,
          1.299038105677,
          0.207846096908,
          -0.655840098436,
          5,
          8,
          -0.944911182523),
 'exc': (7,
         6,
         [1, 113, 1, 27, 303, 2],
         74.5,
         14.5,
         109.553259498139,
         1.470513550311,
         0.190451718126,
         1,
         303,
         -0.467170209239),
 'failed': (4,
            3,
            [12, 21, 1],
            11.333333333333,
            12.0,
            8.178562764257,
            0.721637890964,
            -0.161684469479,
            1,
            21,
            -1.0),
 'failures': (4,
              3,
              [478, 12, 16],
              168.666666666667,
              16.0,
              218.737793310215,
              1.296864387215,
              0.129247677341,
              12,
              478,
              -1.0),
 'float': (22,
           21,
           [7,
            13,
            10,
            5,
            28,
            28,
            3,
            10,
            23,
            1,
            15,
            2,
            10,
            2,
            51,
            4,
            32,
            3,
            22,
            3,
            49],
           15.285714285714,
           10.0,
           14.671458710035,
           0.959815055797,
           -0.020504457339,
           1,
           51,
           -0.471658361461),
 'floats': (4,
            3,
            [61, 1, 1],
            21.0,
            1.0,
            28.284271247462,
            1.346870059403,
            0.147801135394,
            1,
            61,
            0.0),
 'get': (5,
         4,
         [42, 4, 4, 4],
         13.5,
         4.0,
         16.454482671904,
         1.218850568289,
         0.098632405182,
         4,
         42,
         0.0),
 'group': (11,
           10,
           [5, 13, 10, 5, 5, 3, 17, 3, 3, 3],
           6.7,
           5.0,
           4.691481642296,
           0.700221140641,
           -0.176317569634,
           3,
           17,
           -0.170248054331),
 'help': (3,
          2,
          [24, 4],
          14.0,
          14.0,
          10.0,
          0.714285714286,
          -0.166666666667,
          4,
          24,
          0.0),
 'high': (3, 2, [4, 5], 4.5, 4.5, 0.5, 0.111111111111, -0.8, 4, 5, 0.0),
 'int': (14,
         13,
         [9, 28, 18, 3, 38, 3, 17, 6, 3, 225, 4, 29, 18],
         30.846153846154,
         17.0,
         57.124487749053,
         1.85191606169,
         0.298717088183,
         3,
         225,
         -0.216034885559),
 'json': (4,
          3,
          [4, 12, 4],
          6.666666666667,
          4.0,
          3.771236166328,
          0.565685424949,
          -0.277395808973,
          4,
          12,
          -1.0),
 'list': (8,
          7,
          [6, 164, 3, 150, 25, 52, 23],
          60.428571428571,
          25.0,
          62.948634713113,
          1.041703174921,
          0.020425679616,
          3,
          164,
          -0.779633170944),
 'low': (3, 2, [6, 4], 5.0, 5.0, 1.0, 0.2, -0.666666666667, 4, 6, 0.0),
 'match': (3,
           2,
           [6, 3],
           4.5,
           4.5,
           1.5,
           0.333333333333,
           -0.5,
           3,
           6,
           0.0),
 'object': (3,
            2,
            [35, 24],
            29.5,
            29.5,
            5.5,
            0.186440677966,
            -0.685714285714,
            24,
            35,
            0.0),
 'overrides': (7,
               6,
               [9, 4, 4, 4, 208, 13],
               40.333333333333,
               6.5,
               75.057015365358,
               1.860917736331,
               0.300923625101,
               4,
               208,
               -0.215708254792),
 'parser': (9,
            8,
            [7, 11, 5, 5, 5, 5, 4, 5],
            5.875,
            5.0,
            2.087911636061,
            0.355389214649,
            -0.475590906571,
            4,
            11,
            0.207634574774),
 'path': (3, 2, [4, 4], 4.0, 4.0, 0.0, 0.0, -1.0, 4, 4, 0.0),
 'plugin': (4,
            3,
            [4, 3, 3],
            3.333333333333,
            3.0,
            0.471404520791,
            0.141421356237,
            -0.752201313801,
            3,
            4,
            0.0),
 'print': (5,
           4,
           [5, 11, 15, 4],
           8.75,
           8.0,
           4.493050188903,
           0.51349145016,
           -0.32144783493,
           4,
           15,
           -0.535259326579),
 're': (3,
        2,
        [4, 38],
        21.0,
        21.0,
        17.0,
        0.809523809524,
        -0.105263157895,
        4,
        38,
        0.0),
 'read_text': (6,
               5,
               [4, 227, 4, 4, 4],
               48.6,
               4.0,
               89.2,
               1.835390946502,
               0.294629898403,
               4,
               227,
               -0.333333333333),
 'readme': (3,
            2,
            [20, 201],
            110.5,
            110.5,
            90.5,
            0.819004524887,
            -0.099502487562,
            20,
            201,
            0.0),
 'report': (27,
            26,
            [44,
             5,
             8,
             7,
             4,
             12,
             8,
             5,
             12,
             9,
             4,
             18,
             5,
             13,
             8,
             4,
             3,
             64,
             17,
             4,
             8,
             2,
             2,
             5,
             7,
             2],
            10.769230769231,
            7.0,
            13.454503656362,
            1.249346768091,
            0.110852969239,
            2,
            64,
            -0.01437381082),
 'root': (9,
          8,
          [19, 34, 33, 12, 4, 4, 4, 218],
          41.0,
          15.5,
          67.891457489142,
          1.655889207052,
          0.246956539192,
          4,
          218,
          -0.279141233862),
 'run_sh': (3,
            2,
            [20, 203],
            111.5,
            111.5,
            91.5,
            0.820627802691,
            -0.098522167488,
            20,
            203,
            0.0),
 'runbook': (3,
             2,
             [20, 199],
             109.5,
             109.5,
             89.5,
             0.817351598174,
             -0.100502512563,
             20,
             199,
             0.0),
 'sdf': (5,
         4,
         [23, 20, 25, 52],
         30.0,
         24.0,
         12.825755338381,
         0.427525177946,
         -0.401026077087,
         20,
         52,
         0.70788082177),
 'sdf_seeds': (5,
               4,
               [4, 8, 3, 4],
               4.75,
               4.0,
               1.920286436967,
               0.404270828835,
               -0.424226693977,
               3,
               8,
               -0.5),
 'search_one': (9,
                8,
                [31, 5, 13, 5, 5, 5, 18, 3],
                10.625,
                5.0,
                9.082090893621,
                0.854785025282,
                -0.078292078456,
                3,
                31,
                -0.462954033145),
 'seed_default': (8,
                  7,
                  [113, 3, 3, 5, 16, 6, 4],
                  21.428571428571,
                  5.0,
                  37.617842054221,
                  1.755499295864,
                  0.274178729422,
                  3,
                  113,
                  -0.311436233307),
 'seeds_match': (6,
                 5,
                 [16, 3, 12, 11, 3],
                 9.0,
                 11.0,
                 5.176871642218,
                 0.575207960246,
                 -0.269673624356,
                 3,
                 16,
                 -0.689733755713),
 'self': (6,
          5,
          [9, 6, 5, 4, 5],
          5.8,
          5.0,
          1.720465053409,
          0.29663190576,
          -0.542457802492,
          4,
          9,
          0.755928946018),
 'sorted': (3,
            2,
            [6, 2],
            4.0,
            4.0,
            2.0,
            0.5,
            -0.333333333333,
            2,
            6,
            0.0),
 'str': (21,
         20,
         [1,
          7,
          2,
          2,
          30,
          11,
          2,
          2,
          5,
          13,
          18,
          2,
          33,
          2,
          22,
          2,
          13,
          79,
          176,
          71],
         24.65,
         9.0,
         40.905103593562,
         1.65943625126,
         0.247960916885,
         1,
         176,
         0.547368436523),
 'suction': (7,
             6,
             [13, 224, 6, 4, 5, 4],
             42.666666666667,
             5.5,
             81.153489690148,
             1.902034914613,
             0.31082841563,
             4,
             224,
             -0.208126289784),
 'tag': (5,
         4,
         [10, 4, 8, 8],
         7.5,
         8.0,
         2.17944947177,
         0.290593262903,
         -0.549674911135,
         4,
         10,
         -0.755928946018),
 'text': (19,
          18,
          [13, 7, 9, 5, 4, 9, 5, 5, 5, 11, 7, 3, 14, 8, 18, 7, 5, 8],
          7.944444444444,
          7.0,
          3.807481264596,
          0.479263375963,
          -0.352024279448,
          3,
          18,
          -0.122865724255),
 'torque': (6,
            5,
            [17, 200, 9, 5, 5],
            47.2,
            9.0,
            76.525551288442,
            1.621304052721,
            0.237020978957,
            5,
            200,
            -0.267365215544),
 'track_bounds': (3,
                  2,
                  [17, 9],
                  13.0,
                  13.0,
                  4.0,
                  0.307692307692,
                  -0.529411764706,
                  9,
                  17,
                  0.0),
 'type': (5,
          4,
          [11, 5, 5, 5],
          6.5,
          5.0,
          2.598076211353,
          0.399704032516,
          -0.428873500068,
          5,
          11,
          0.0),
 'value': (3,
           2,
           [13, 7],
           10.0,
           10.0,
           3.0,
           0.3,
           -0.538461538462,
           7,
           13,
           0.0),
 'values': (3,
            2,
            [30, 2],
            16.0,
            16.0,
            14.0,
            0.875,
            -0.066666666667,
            2,
            30,
            0.0),
 'warnings': (4,
              3,
              [473, 10, 16],
              166.333333333333,
              16.0,
              216.859913820471,
              1.303767016957,
              0.131856656824,
              10,
              473,
              -1.0),
 'world': (3,
           2,
           [20, 197],
           108.5,
           108.5,
           88.5,
           0.815668202765,
           -0.10152284264,
           20,
           197,
           0.0)}
EXPECTED_AGGREGATE = (69,
 -0.18406475112,
 -0.176317569634,
 -1.0,
 0.451292427783,
 0.845870868962,
 -0.164804898394,
 [(14,
   ['all',
    'bounds',
    'doc_seeds',
    'efforts',
    'elem',
    'high',
    'low',
    'object',
    'path',
    'plugin',
    'self',
    'tag',
    'track_bounds',
    'value']),
  (34,
   ['Report',
    'TOL',
    'add_argument',
    'args',
    'belt_default',
    'book_seeds',
    'caps',
    'check',
    'close',
    'default',
    'defaults',
    'dict',
    'doc',
    'failed',
    'float',
    'group',
    'help',
    'json',
    'match',
    'parser',
    'print',
    're',
    'readme',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'seeds_match',
    'sorted',
    'text',
    'type',
    'values',
    'world']),
  (21,
   ['ParseError',
    'Path',
    'add',
    'book',
    'c',
    'checks',
    'exc',
    'failures',
    'floats',
    'get',
    'int',
    'list',
    'overrides',
    'read_text',
    'report',
    'root',
    'seed_default',
    'str',
    'suction',
    'torque',
    'warnings']),
  (0, [])],
 [('add', 17, 0.451292427783),
  ('suction', 7, 0.31082841563),
  ('c', 6, 0.309377588248),
  ('overrides', 7, 0.300923625101),
  ('int', 14, 0.298717088183),
  ('read_text', 6, 0.294629898403),
  ('checks', 6, 0.285518585112),
  ('seed_default', 8, 0.274178729422),
  ('str', 21, 0.247960916885),
  ('root', 9, 0.246956539192)],
 [('path', 3, -1.0),
  ('high', 3, -0.8),
  ('plugin', 4, -0.752201313801),
  ('object', 3, -0.685714285714),
  ('low', 3, -0.666666666667),
  ('elem', 5, -0.655840098436),
  ('efforts', 5, -0.582875642955),
  ('tag', 5, -0.549674911135),
  ('self', 6, -0.542457802492),
  ('all', 3, -0.541666666667)])
EXPECTED_POOLED = (410,
 29.360975609756,
 7.0,
 66.327431981003,
 2.259033652784,
 0.386321157411,
 1,
 480,
 {1: 10,
  2: 24,
  3: 31,
  4: 56,
  5: 63,
  6: 14,
  7: 15,
  8: 20,
  9: 14,
  10: 11,
  11: 9,
  12: 10,
  13: 11,
  14: 2,
  15: 5,
  16: 5,
  17: 9,
  18: 7,
  19: 1,
  20: 6,
  21: 1,
  22: 3,
  23: 4,
  24: 3,
  25: 3,
  26: 3,
  27: 1,
  28: 3,
  29: 1,
  30: 2,
  31: 1,
  32: 1,
  33: 2,
  34: 2,
  35: 2,
  38: 2,
  42: 1,
  43: 1,
  44: 1,
  48: 1,
  49: 1,
  51: 1,
  52: 3,
  53: 1,
  61: 1,
  64: 1,
  68: 1,
  71: 1,
  76: 1,
  79: 1,
  90: 1,
  92: 1,
  95: 1,
  113: 2,
  116: 1,
  128: 1,
  131: 1,
  150: 1,
  151: 1,
  164: 1,
  176: 1,
  182: 1,
  186: 2,
  196: 1,
  197: 1,
  199: 1,
  200: 1,
  201: 1,
  202: 1,
  203: 1,
  208: 1,
  218: 1,
  224: 1,
  225: 1,
  227: 1,
  242: 1,
  246: 1,
  252: 1,
  287: 1,
  292: 1,
  303: 1,
  322: 1,
  473: 1,
  478: 1,
  480: 1})
EXPECTED_SUMMARY = [4.106060606061, 3.0, 4.26624804248]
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
            r"config_check identifier-burstiness",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-burstiness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_burstiness_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_burstiness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_burstiness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_config_check_identifier_burstiness_positions_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["positions"] == EXPECTED_POSITIONS
    for ident, positions in EXPECTED_POSITIONS.items():
        assert positions == sorted(positions)
        assert len(positions) == \
            frequencies(identifier_stream())[ident]


def test_config_check_identifier_burstiness_classes_exact():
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


def test_config_check_identifier_burstiness_detail_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_ELIGIBLE_DETAIL


def test_config_check_identifier_burstiness_detail_identities():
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


def test_config_check_identifier_burstiness_aggregate_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_config_check_identifier_burstiness_aggregate_ids():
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


def test_config_check_identifier_burstiness_pooled_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["pooled"] == EXPECTED_POOLED


def test_config_check_identifier_burstiness_pooled_ids():
    count, dist = EXPECTED_POOLED[0], EXPECTED_POOLED[8]
    assert sum(dist.values()) == count
    if count:
        assert EXPECTED_POOLED[6] == min(dist)
        assert EXPECTED_POOLED[7] == max(dist)
        assert sum(g * n for g, n in dist.items()) == \
            round(EXPECTED_POOLED[1] * count)


def test_config_check_identifier_burstiness_summary_exact():
    profile = burstiness_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_config_check_identifier_burstiness_top_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_burstiness_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_config_check_identifier_burstiness_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_config_check_identifier_burstiness_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_burstiness_probes():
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


def test_config_check_identifier_burstiness_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
