"""Static parity contract (#5234): scripts/closure_report.py
identifier-span profile vs documented identifier-span
anchors.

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
sorted occurrence positions, first, last,
span = last-first, normalized span = span/(N-1)
(0.0 if N<=1), coverage = (span+1)/N (0.0 if N==0),
density = f_i/(span+1), midpoint = (first+last)/2,
normalized midpoint = midpoint/(N-1) (0.0 if N<=1),
head gap = first, tail gap = (N-1)-last (0 if N==0).
Sorted singleton (f_i==1, span 0), exactly-two (f_i==2)
and span-eligible (f_i>=2) identifier lists with counts.
Aggregate over span-eligible identifiers (all zero/empty
if none): eligible count; mean/median/minimum/maximum of
span, normalized span, coverage, density and normalized
midpoint; counts and sorted lists for normalized span
< 0.25, 0.25 <= normalized span < 0.5,
0.5 <= normalized span < 0.75 and normalized span >= 0.75;
counts and sorted lists for density == 1.0,
0.5 <= density < 1.0, 0.1 <= density < 0.5 and
density < 0.1; top-10 eligible by span descending and
bottom-10 by span ascending (identifier ascending
tie-break) including f_i/first/last/span/normalized span;
top-10 eligible by density descending and bottom-10 by
density ascending (identifier ascending tie-break)
including f_i/span/density. Head/tail profile over all
distinct identifiers (all zero/empty if none):
mean/median/minimum/maximum of head gap and of tail gap;
sorted identifiers whose first occurrence is in the first
decile (first < ceil(N/10)) and whose last occurrence is
in the last decile (last >= N-ceil(N/10)), with counts
and their intersection; identifiers touching position 0
and identifiers touching position N-1. Also summary
[mu, median, population std]; counts and sorted lists
with f_i > mu, f_i == mu, f_i < mu; total and distinct
identifiers, maximum/minimum frequency with sorted lists
at each, top-1/top-5/top-10 frequency shares (sum of
largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 ranked by frequency descending with identifier
ascending tie-break including frequency, bottom-10 ranked
by frequency ascending with identifier ascending
tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-span`` anchors in
repo Markdown docs (exact set; no anchors invented).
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
 'argv',
 'basename',
 'chunk',
 'count',
 'csv',
 'default',
 'default_paths',
 'dict',
 'digest',
 'digests',
 'fail_mm',
 'fieldnames',
 'file',
 'file_digest',
 'float',
 'glob',
 'handle',
 'header',
 'here',
 'high',
 'int',
 'len',
 'line',
 'list',
 'low',
 'main',
 'match',
 'math',
 'max',
 'open',
 'ordered',
 'os',
 'parser',
 'path',
 'paths',
 'pattern',
 'pct',
 'percentile',
 'print',
 'rank',
 'raw',
 'read_closure',
 'reader',
 'report',
 'row',
 'seed_label',
 'seen',
 'self_test',
 'sorted',
 'stats',
 'stderr',
 'str',
 'sum',
 'summarize',
 'sys',
 't',
 'thresholds',
 'type',
 'v',
 'values',
 'warn_mm',
 'worst']
EXPECTED_DETAIL = {'ArgumentParser': ([291],
                    291,
                    291,
                    0,
                    0.0,
                    0.002898550725,
                    1.0,
                    291.0,
                    0.845930232558,
                    291,
                    53),
 'COLUMN': ([0, 101, 106, 116, 125, 161],
            0,
            161,
            161,
            0.468023255814,
            0.469565217391,
            0.037037037037,
            80.5,
            0.234011627907,
            0,
            183),
 'DictReader': ([96],
                96,
                96,
                0,
                0.0,
                0.002898550725,
                1.0,
                96.0,
                0.279069767442,
                96,
                248),
 'OSError': ([334],
             334,
             334,
             0,
             0.0,
             0.002898550725,
             1.0,
             334.0,
             0.970930232558,
             334,
             10),
 'ValueError': ([9, 104, 123, 335],
                9,
                335,
                326,
                0.947674418605,
                0.947826086957,
                0.012232415902,
                172.0,
                0.5,
                9,
                9),
 '__doc__': ([294],
             294,
             294,
             0,
             0.0,
             0.002898550725,
             1.0,
             294.0,
             0.854651162791,
             294,
             50),
 '__file__': ([275],
              275,
              275,
              0,
              0.0,
              0.002898550725,
              1.0,
              275.0,
              0.799418604651,
              275,
              69),
 '__name__': ([341],
              341,
              341,
              0,
              0.0,
              0.002898550725,
              1.0,
              341.0,
              0.991279069767,
              341,
              3),
 'abs': ([254, 256, 258],
         254,
         258,
         4,
         0.011627906977,
         0.014492753623,
         0.6,
         256.0,
         0.744186046512,
         254,
         86),
 'abspath': ([272],
             272,
             272,
             0,
             0.0,
             0.002898550725,
             1.0,
             272.0,
             0.790697674419,
             272,
             72),
 'action': ([311],
            311,
            311,
            0,
            0.0,
            0.002898550725,
            1.0,
            311.0,
            0.904069767442,
            311,
            33),
 'add_argument': ([295, 299, 304, 309],
                  295,
                  309,
                  14,
                  0.040697674419,
                  0.04347826087,
                  0.266666666667,
                  302.0,
                  0.877906976744,
                  295,
                  35),
 'append': ([118],
            118,
            118,
            0,
            0.0,
            0.002898550725,
            1.0,
            118.0,
            0.343023255814,
            118,
            226),
 'argparse': ([292],
              292,
              292,
              0,
              0.0,
              0.002898550725,
              1.0,
              292.0,
              0.848837209302,
              292,
              52),
 'args': ([312, 317, 321, 331, 333],
          312,
          333,
          21,
          0.061046511628,
          0.063768115942,
          0.227272727273,
          322.5,
          0.9375,
          312,
          11),
 'argv': ([286, 315],
          286,
          315,
          29,
          0.084302325581,
          0.086956521739,
          0.066666666667,
          300.5,
          0.873546511628,
          286,
          29),
 'basename': ([74, 81, 191, 227, 231],
              74,
              231,
              157,
              0.456395348837,
              0.457971014493,
              0.03164556962,
              152.5,
              0.443313953488,
              74,
              113),
 'ceil': ([25],
          25,
          25,
          0,
          0.0,
          0.002898550725,
          1.0,
          25.0,
          0.072674418605,
          25,
          319),
 'chunk': ([137, 143],
           137,
           143,
           6,
           0.017441860465,
           0.020289855072,
           0.285714285714,
           140.0,
           0.406976744186,
           137,
           201),
 'count': ([203, 207, 208],
           203,
           208,
           5,
           0.014534883721,
           0.017391304348,
           0.5,
           205.5,
           0.59738372093,
           203,
           136),
 'csv': ([97, 320],
         97,
         320,
         223,
         0.648255813953,
         0.649275362319,
         0.008928571429,
         208.5,
         0.606104651163,
         97,
         24),
 'default': ([303, 308],
             303,
             308,
             5,
             0.014534883721,
             0.017391304348,
             0.333333333333,
             305.5,
             0.888081395349,
             303,
             36),
 'default_paths': ([265, 322],
                   265,
                   322,
                   57,
                   0.165697674419,
                   0.168115942029,
                   0.034482758621,
                   293.5,
                   0.853197674419,
                   265,
                   22),
 'description': ([293],
                 293,
                 293,
                 0,
                 0.0,
                 0.002898550725,
                 1.0,
                 293.0,
                 0.851744186047,
                 293,
                 51),
 'dict': ([48, 173, 217],
          48,
          217,
          169,
          0.491279069767,
          0.492753623188,
          0.017647058824,
          132.5,
          0.385174418605,
          48,
          127),
 'digest': ([131, 142, 145, 221, 224, 235, 237],
            131,
            237,
            106,
            0.308139534884,
            0.310144927536,
            0.065420560748,
            184.0,
            0.53488372093,
            131,
            107),
 'digests': ([172, 212, 223],
             172,
             223,
             51,
             0.148255813953,
             0.150724637681,
             0.057692307692,
             197.5,
             0.574127906977,
             172,
             121),
 'dirname': ([269],
             269,
             269,
             0,
             0.0,
             0.002898550725,
             1.0,
             269.0,
             0.781976744186,
             269,
             75),
 'encoding': ([93],
              93,
              93,
              0,
              0.0,
              0.002898550725,
              1.0,
              93.0,
              0.270348837209,
              93,
              251),
 'exc': ([337],
         337,
         337,
         0,
         0.0,
         0.002898550725,
         1.0,
         337.0,
         0.979651162791,
         337,
         7),
 'exit': ([342],
          342,
          342,
          0,
          0.0,
          0.002898550725,
          1.0,
          342.0,
          0.994186046512,
          342,
          2),
 'fail_mm': ([152, 158, 163, 240, 243, 246, 332],
             152,
             332,
             180,
             0.523255813953,
             0.524637681159,
             0.038674033149,
             242.0,
             0.703488372093,
             152,
             12),
 'fieldnames': ([99, 102, 107],
                99,
                107,
                8,
                0.023255813953,
                0.026086956522,
                0.333333333333,
                103.0,
                0.299418604651,
                99,
                237),
 'file': ([325, 338],
          325,
          338,
          13,
          0.037790697674,
          0.040579710145,
          0.142857142857,
          331.5,
          0.963662790698,
          325,
          6),
 'file_digest': ([127, 214],
                 127,
                 214,
                 87,
                 0.252906976744,
                 0.255072463768,
                 0.022727272727,
                 170.5,
                 0.495639534884,
                 127,
                 130),
 'float': ([4, 6, 7, 44, 47, 89, 120, 151, 153, 302, 307],
           4,
           307,
           303,
           0.880813953488,
           0.88115942029,
           0.036184210526,
           155.5,
           0.452034883721,
           4,
           37),
 'floor': ([21],
           21,
           21,
           0,
           0.0,
           0.002898550725,
           1.0,
           21.0,
           0.061046511628,
           21,
           323),
 'format': ([168],
            168,
            168,
            0,
            0.0,
            0.002898550725,
            1.0,
            168.0,
            0.488372093023,
            168,
            176),
 'get': ([114],
         114,
         114,
         0,
         0.0,
         0.002898550725,
         1.0,
         114.0,
         0.331395348837,
         114,
         230),
 'glob': ([282, 283],
          282,
          283,
          1,
          0.002906976744,
          0.005797101449,
          1.0,
          282.5,
          0.821220930233,
          282,
          61),
 'group': ([78],
           78,
           78,
           0,
           0.0,
           0.002898550725,
           1.0,
           78.0,
           0.226744186047,
           78,
           266),
 'handle': ([94, 98, 136, 140],
            94,
            140,
            46,
            0.133720930233,
            0.136231884058,
            0.085106382979,
            117.0,
            0.34011627907,
            94,
            204),
 'hashlib': ([133],
             133,
             133,
             0,
             0.0,
             0.002898550725,
             1.0,
             133.0,
             0.386627906977,
             133,
             211),
 'header': ([164, 167, 171],
            164,
            171,
            7,
            0.020348837209,
            0.023188405797,
            0.375,
            167.5,
            0.486918604651,
            164,
            173),
 'help': ([298],
          298,
          298,
          0,
          0.0,
          0.002898550725,
          1.0,
          298.0,
          0.866279069767,
          298,
          46),
 'here': ([268, 280],
          268,
          280,
          12,
          0.03488372093,
          0.03768115942,
          0.153846153846,
          274.0,
          0.796511627907,
          268,
          64),
 'hexdigest': ([144],
               144,
               144,
               0,
               0.0,
               0.002898550725,
               1.0,
               144.0,
               0.418604651163,
               144,
               200),
 'high': ([24, 29, 36],
          24,
          36,
          12,
          0.03488372093,
          0.03768115942,
          0.230769230769,
          30.0,
          0.087209302326,
          24,
          308),
 'int': ([31, 154, 248, 289],
         31,
         289,
         258,
         0.75,
         0.750724637681,
         0.015444015444,
         160.0,
         0.46511627907,
         31,
         55),
 'items': ([222],
           222,
           222,
           0,
           0.0,
           0.002898550725,
           1.0,
           222.0,
           0.645348837209,
           222,
           122),
 'iter': ([138],
          138,
          138,
          0,
          0.0,
          0.002898550725,
          1.0,
          138.0,
          0.401162790698,
          138,
          206),
 'join': ([277],
          277,
          277,
          0,
          0.0,
          0.002898550725,
          1.0,
          277.0,
          0.80523255814,
          277,
          67),
 'len': ([13, 18, 49, 53],
         13,
         53,
         40,
         0.116279069767,
         0.11884057971,
         0.09756097561,
         33.0,
         0.095930232558,
         13,
         291),
 'line': ([190, 206, 211],
          190,
          211,
          21,
          0.061046511628,
          0.063768115942,
          0.136363636364,
          200.5,
          0.582848837209,
          190,
          133),
 'list': ([3, 43, 46, 88, 148, 266, 287],
          3,
          287,
          284,
          0.825581395349,
          0.826086956522,
          0.024561403509,
          145.0,
          0.421511627907,
          3,
          57),
 'low': ([20, 28, 34, 38, 40],
         20,
         40,
         20,
         0.058139534884,
         0.060869565217,
         0.238095238095,
         30.0,
         0.087209302326,
         20,
         304),
 'main': ([285, 344],
          285,
          344,
          59,
          0.171511627907,
          0.173913043478,
          0.033333333333,
          314.5,
          0.914244186047,
          285,
          0),
 'match': ([71, 79, 80],
           71,
           80,
           9,
           0.026162790698,
           0.028985507246,
           0.3,
           75.5,
           0.219476744186,
           71,
           264),
 'math': ([22, 26],
          22,
          26,
          4,
          0.011627906977,
          0.014492753623,
          0.4,
          24.0,
          0.06976744186,
          22,
          318),
 'max': ([57, 187],
         57,
         187,
         130,
         0.377906976744,
         0.379710144928,
         0.015267175573,
         122.0,
         0.354651162791,
         57,
         157),
 'md5': ([132],
         132,
         132,
         0,
         0.0,
         0.002898550725,
         1.0,
         132.0,
         0.383720930233,
         132,
         212),
 'nargs': ([297],
           297,
           297,
           0,
           0.0,
           0.002898550725,
           1.0,
           297.0,
           0.863372093023,
           297,
           47),
 'newline': ([92],
             92,
             92,
             0,
             0.0,
             0.002898550725,
             1.0,
             92.0,
             0.267441860465,
             92,
             252),
 'open': ([90, 134],
          90,
          134,
          44,
          0.127906976744,
          0.130434782609,
          0.044444444444,
          112.0,
          0.325581395349,
          90,
          210),
 'ordered': ([10, 14, 15, 19, 30, 33, 35, 37],
             10,
             37,
             27,
             0.078488372093,
             0.08115942029,
             0.285714285714,
             23.5,
             0.068313953488,
             10,
             307),
 'os': ([76, 83, 193, 229, 233, 271, 274, 279],
        76,
        279,
        203,
        0.59011627907,
        0.591304347826,
        0.039215686275,
        177.5,
        0.515988372093,
        76,
        65),
 'parse_args': ([313],
                313,
                313,
                0,
                0.0,
                0.002898550725,
                1.0,
                313.0,
                0.90988372093,
                313,
                31),
 'parser': ([290, 296, 300, 305, 310, 314],
            290,
            314,
            24,
            0.06976744186,
            0.072463768116,
            0.24,
            302.0,
            0.877906976744,
            290,
            30),
 'path': ([68,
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
          68,
          278,
          210,
          0.610465116279,
          0.611594202899,
          0.123222748815,
          173.0,
          0.502906976744,
          68,
          66),
 'paths': ([147, 178, 319, 323, 329],
           147,
           329,
           182,
           0.529069767442,
           0.530434782609,
           0.027322404372,
           238.0,
           0.691860465116,
           147,
           15),
 'pattern': ([276, 284],
             276,
             284,
             8,
             0.023255813953,
             0.026086956522,
             0.222222222222,
             280.0,
             0.813953488372,
             276,
             60),
 'pct': ([5, 17],
         5,
         17,
         12,
         0.03488372093,
         0.03768115942,
         0.153846153846,
         11.0,
         0.031976744186,
         5,
         327),
 'percentile': ([1, 55],
                1,
                55,
                54,
                0.156976744186,
                0.159420289855,
                0.036363636364,
                28.0,
                0.081395348837,
                1,
                289),
 'print': ([159, 160, 170, 210, 226, 241, 244, 264, 324, 336],
           159,
           336,
           177,
           0.514534883721,
           0.515942028986,
           0.056179775281,
           247.5,
           0.719476744186,
           159,
           8),
 'rank': ([16, 23, 27, 32, 39],
          16,
          39,
          23,
          0.066860465116,
          0.069565217391,
          0.208333333333,
          27.5,
          0.079941860465,
          16,
          305),
 'raw': ([112, 117, 121],
         112,
         121,
         9,
         0.026162790698,
         0.028985507246,
         0.3,
         116.5,
         0.338662790698,
         112,
         223),
 're': ([73],
        73,
        73,
        0,
        0.0,
        0.002898550725,
        1.0,
        73.0,
        0.212209302326,
        73,
        271),
 'read': ([139],
          139,
          139,
          0,
          0.0,
          0.002898550725,
          1.0,
          139.0,
          0.404069767442,
          139,
          205),
 'read_closure': ([85, 180],
                  85,
                  180,
                  95,
                  0.276162790698,
                  0.278260869565,
                  0.020833333333,
                  132.5,
                  0.385174418605,
                  85,
                  164),
 'reader': ([95, 100, 103, 108, 111],
            95,
            111,
            16,
            0.046511627907,
            0.049275362319,
            0.294117647059,
            103.0,
            0.299418604651,
            95,
            233),
 'report': ([146, 328],
            146,
            328,
            182,
            0.529069767442,
            0.530434782609,
            0.010928961749,
            237.0,
            0.688953488372,
            146,
            16),
 'row': ([110, 115],
         110,
         115,
         5,
         0.014534883721,
         0.017391304348,
         0.333333333333,
         112.5,
         0.327034883721,
         110,
         229),
 'search': ([72],
            72,
            72,
            0,
            0.0,
            0.002898550725,
            1.0,
            72.0,
            0.209302325581,
            72,
            272),
 'seed_label': ([67, 195, 262, 263],
                67,
                263,
                196,
                0.56976744186,
                0.571014492754,
                0.020304568528,
                165.0,
                0.479651162791,
                67,
                81),
 'seen': ([216, 225, 234, 236],
          216,
          236,
          20,
          0.058139534884,
          0.060869565217,
          0.190476190476,
          226.0,
          0.656976744186,
          216,
          108),
 'self_test': ([247, 316, 318],
               247,
               318,
               71,
               0.206395348837,
               0.208695652174,
               0.041666666667,
               282.5,
               0.821220930233,
               247,
               26),
 'sorted': ([11, 156, 281],
            11,
            281,
            270,
            0.78488372093,
            0.785507246377,
            0.011070110701,
            146.0,
            0.424418604651,
            11,
            63),
 'stats': ([182,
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
           182,
           261,
           79,
           0.229651162791,
           0.231884057971,
           0.1875,
           221.5,
           0.643895348837,
           182,
           83),
 'stderr': ([326, 339],
            326,
            339,
            13,
            0.037790697674,
            0.040579710145,
            0.142857142857,
            332.5,
            0.966569767442,
            326,
            5),
 'str': ([69, 70, 87, 129, 130, 149, 174, 175, 218, 219, 267, 288],
         69,
         288,
         219,
         0.636627906977,
         0.63768115942,
         0.054545454545,
         178.5,
         0.518895348837,
         69,
         56),
 'strip': ([113],
           113,
           113,
           0,
           0.0,
           0.002898550725,
           1.0,
           113.0,
           0.328488372093,
           113,
           231),
 'sum': ([51, 60],
         51,
         60,
         9,
         0.026162790698,
         0.028985507246,
         0.2,
         55.5,
         0.161337209302,
         51,
         284),
 'summarize': ([41, 183, 251],
               41,
               251,
               210,
               0.610465116279,
               0.611594202899,
               0.014218009479,
               146.0,
               0.424418604651,
               41,
               93),
 'sys': ([327, 340, 343],
         327,
         343,
         16,
         0.046511627907,
         0.049275362319,
         0.176470588235,
         335.0,
         0.973837209302,
         327,
         1),
 't': ([59, 64, 65, 165, 169, 201, 205],
       59,
       205,
       146,
       0.424418604651,
       0.426086956522,
       0.047619047619,
       132.0,
       0.383720930233,
       59,
       139),
 'thresholds': ([45, 66, 155, 162, 166, 185, 202],
                45,
                202,
                157,
                0.456395348837,
                0.457971014493,
                0.044303797468,
                123.5,
                0.359011627907,
                45,
                142),
 'type': ([301, 306],
          301,
          306,
          5,
          0.014534883721,
          0.017391304348,
          0.333333333333,
          303.5,
          0.88226744186,
          301,
          38),
 'update': ([141],
            141,
            141,
            0,
            0.0,
            0.002898550725,
            1.0,
            141.0,
            0.40988372093,
            141,
            203),
 'v': ([61, 63],
       61,
       63,
       2,
       0.005813953488,
       0.008695652174,
       0.666666666667,
       62.0,
       0.18023255814,
       61,
       281),
 'values': ([2,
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
            2,
            252,
            250,
            0.726744186047,
            0.727536231884,
            0.07171314741,
            127.0,
            0.369186046512,
            2,
            92),
 'warn_mm': ([150, 157, 330],
             150,
             330,
             180,
             0.523255813953,
             0.524637681159,
             0.016574585635,
             240.0,
             0.697674418605,
             150,
             14),
 'worst': ([176, 186, 188, 239, 242, 245],
           176,
           245,
           69,
           0.200581395349,
           0.202898550725,
           0.085714285714,
           210.5,
           0.611918604651,
           176,
           99)}
EXPECTED_AGGREGATE = (67,
 (89.716417910448, 46.0, 1.0, 326.0),
 (0.260803540437, 0.133720930233, 0.002906976744, 0.947674418605),
 (0.262946138871, 0.136231884058, 0.005797101449, 0.947826086957),
 (0.163059329241, 0.085714285714, 0.008928571429, 1.0),
 (0.513688823325, 0.495639534884, 0.031976744186, 0.973837209302),
 [(41,
   ['abs',
    'add_argument',
    'args',
    'argv',
    'chunk',
    'count',
    'default',
    'default_paths',
    'digests',
    'fieldnames',
    'file',
    'glob',
    'handle',
    'header',
    'here',
    'high',
    'len',
    'line',
    'low',
    'main',
    'match',
    'math',
    'open',
    'ordered',
    'parser',
    'pattern',
    'pct',
    'percentile',
    'rank',
    'raw',
    'reader',
    'row',
    'seen',
    'self_test',
    'stats',
    'stderr',
    'sum',
    'sys',
    'type',
    'v',
    'worst']),
  (9,
   ['COLUMN',
    'basename',
    'dict',
    'digest',
    'file_digest',
    'max',
    'read_closure',
    't',
    'thresholds']),
  (12,
   ['csv',
    'fail_mm',
    'os',
    'path',
    'paths',
    'print',
    'report',
    'seed_label',
    'str',
    'summarize',
    'values',
    'warn_mm']),
  (5, ['ValueError', 'float', 'int', 'list', 'sorted'])],
 [(1, ['glob']),
  (3, ['abs', 'count', 'v']),
  (28,
   ['add_argument',
    'args',
    'chunk',
    'default',
    'fieldnames',
    'file',
    'header',
    'here',
    'high',
    'line',
    'low',
    'match',
    'math',
    'ordered',
    'parser',
    'path',
    'pattern',
    'pct',
    'rank',
    'raw',
    'reader',
    'row',
    'seen',
    'stats',
    'stderr',
    'sum',
    'sys',
    'type']),
  (35,
   ['COLUMN',
    'ValueError',
    'argv',
    'basename',
    'csv',
    'default_paths',
    'dict',
    'digest',
    'digests',
    'fail_mm',
    'file_digest',
    'float',
    'handle',
    'int',
    'len',
    'list',
    'main',
    'max',
    'open',
    'os',
    'paths',
    'percentile',
    'print',
    'read_closure',
    'report',
    'seed_label',
    'self_test',
    'sorted',
    'str',
    'summarize',
    't',
    'thresholds',
    'values',
    'warn_mm',
    'worst'])],
 [('ValueError', 4, 9, 335, 326, 0.947674418605),
  ('float', 11, 4, 307, 303, 0.880813953488),
  ('list', 7, 3, 287, 284, 0.825581395349),
  ('sorted', 3, 11, 281, 270, 0.78488372093),
  ('int', 4, 31, 289, 258, 0.75),
  ('values', 18, 2, 252, 250, 0.726744186047),
  ('csv', 2, 97, 320, 223, 0.648255813953),
  ('str', 12, 69, 288, 219, 0.636627906977),
  ('path', 26, 68, 278, 210, 0.610465116279),
  ('summarize', 3, 41, 251, 210, 0.610465116279)],
 [('glob', 2, 282, 283, 1, 0.002906976744),
  ('v', 2, 61, 63, 2, 0.005813953488),
  ('abs', 3, 254, 258, 4, 0.011627906977),
  ('math', 2, 22, 26, 4, 0.011627906977),
  ('count', 3, 203, 208, 5, 0.014534883721),
  ('default', 2, 303, 308, 5, 0.014534883721),
  ('row', 2, 110, 115, 5, 0.014534883721),
  ('type', 2, 301, 306, 5, 0.014534883721),
  ('chunk', 2, 137, 143, 6, 0.017441860465),
  ('header', 3, 164, 171, 7, 0.020348837209)],
 [('glob', 2, 1, 1.0),
  ('v', 2, 2, 0.666666666667),
  ('abs', 3, 4, 0.6),
  ('count', 3, 5, 0.5),
  ('math', 2, 4, 0.4),
  ('header', 3, 7, 0.375),
  ('default', 2, 5, 0.333333333333),
  ('fieldnames', 3, 8, 0.333333333333),
  ('row', 2, 5, 0.333333333333),
  ('type', 2, 5, 0.333333333333)],
 [('csv', 2, 223, 0.008928571429),
  ('report', 2, 182, 0.010928961749),
  ('sorted', 3, 270, 0.011070110701),
  ('ValueError', 4, 326, 0.012232415902),
  ('summarize', 3, 210, 0.014218009479),
  ('max', 2, 130, 0.015267175573),
  ('int', 4, 258, 0.015444015444),
  ('warn_mm', 3, 180, 0.016574585635),
  ('dict', 3, 169, 0.017647058824),
  ('seed_label', 4, 196, 0.020304568528)])
EXPECTED_HEAD_TAIL = ((154.725490196078, 135.0, 0.0, 342.0),
 (130.343137254902, 103.0, 0.0, 327.0),
 (17,
  ['COLUMN',
   'ValueError',
   'ceil',
   'float',
   'floor',
   'high',
   'int',
   'len',
   'list',
   'low',
   'math',
   'ordered',
   'pct',
   'percentile',
   'rank',
   'sorted',
   'values']),
 (22,
  ['OSError',
   'ValueError',
   '__name__',
   'action',
   'args',
   'argv',
   'csv',
   'default_paths',
   'exc',
   'exit',
   'fail_mm',
   'file',
   'main',
   'parse_args',
   'parser',
   'paths',
   'print',
   'report',
   'self_test',
   'stderr',
   'sys',
   'warn_mm']),
 (1, ['ValueError']),
 ['COLUMN'],
 ['main'])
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


def stats4(vals):
    if not vals:
        return (0.0, 0.0, 0.0, 0.0)
    return (rounded(mean_of(vals)),
            rounded(float(median_of(vals))),
            rounded(float(min(vals))),
            rounded(float(max(vals))))


def positions_of(ids):
    out = {}
    for index, ident in enumerate(ids):
        out.setdefault(ident, []).append(index)
    return out


def span_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    positions = positions_of(ids)
    singletons = sorted(x for x, f in freq.items()
                        if f == 1)
    exactly_two = sorted(x for x, f in freq.items()
                         if f == 2)
    eligible = sorted(x for x, f in freq.items()
                      if f >= 2)
    detail = {}
    raw = {}
    for ident in sorted(freq):
        pos = positions[ident]
        first, last = pos[0], pos[-1]
        span = last - first
        norm_span = span / (total - 1) if total > 1 else 0.0
        coverage = (span + 1) / total if total else 0.0
        density = freq[ident] / (span + 1)
        midpoint = (first + last) / 2
        norm_mid = midpoint / (total - 1) \
            if total > 1 else 0.0
        head = first
        tail = (total - 1) - last if total else 0
        raw[ident] = (span, norm_span, coverage, density,
                      norm_mid, head, tail)
        detail[ident] = (
            pos, first, last, span, rounded(norm_span),
            rounded(coverage), rounded(density),
            rounded(midpoint), rounded(norm_mid),
            head, tail)
    if eligible:
        span_bands = [
            sorted(x for x in eligible
                   if raw[x][1] < 0.25),
            sorted(x for x in eligible
                   if 0.25 <= raw[x][1] < 0.5),
            sorted(x for x in eligible
                   if 0.5 <= raw[x][1] < 0.75),
            sorted(x for x in eligible
                   if raw[x][1] >= 0.75)]
        density_bands = [
            sorted(x for x in eligible
                   if raw[x][3] == 1.0),
            sorted(x for x in eligible
                   if 0.5 <= raw[x][3] < 1.0),
            sorted(x for x in eligible
                   if 0.1 <= raw[x][3] < 0.5),
            sorted(x for x in eligible
                   if raw[x][3] < 0.1)]
        top_span = sorted(
            eligible, key=lambda x: (-raw[x][0], x))[:10]
        bottom_span = sorted(
            eligible, key=lambda x: (raw[x][0], x))[:10]
        top_density = sorted(
            eligible, key=lambda x: (-raw[x][3], x))[:10]
        bottom_density = sorted(
            eligible, key=lambda x: (raw[x][3], x))[:10]

        def span_entry(x):
            return (x, freq[x], positions[x][0],
                    positions[x][-1], raw[x][0],
                    rounded(raw[x][1]))

        def density_entry(x):
            return (x, freq[x], raw[x][0],
                    rounded(raw[x][3]))

        aggregate = (
            len(eligible),
            stats4([raw[x][0] for x in eligible]),
            stats4([raw[x][1] for x in eligible]),
            stats4([raw[x][2] for x in eligible]),
            stats4([raw[x][3] for x in eligible]),
            stats4([raw[x][4] for x in eligible]),
            [(len(band), band) for band in span_bands],
            [(len(band), band)
             for band in density_bands],
            [span_entry(x) for x in top_span],
            [span_entry(x) for x in bottom_span],
            [density_entry(x) for x in top_density],
            [density_entry(x) for x in bottom_density])
    else:
        aggregate = (
            0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, [])],
            [(0, []), (0, []), (0, []), (0, [])],
            [], [], [], [])
    if distinct:
        decile = math.ceil(total / 10)
        first_decile = sorted(
            x for x in freq if positions[x][0] < decile)
        last_decile = sorted(
            x for x in freq
            if positions[x][-1] >= total - decile)
        both = sorted(set(first_decile) & set(last_decile))
        head_tail = (
            stats4([raw[x][5] for x in freq]),
            stats4([raw[x][6] for x in freq]),
            (len(first_decile), first_decile),
            (len(last_decile), last_decile),
            (len(both), both),
            sorted(x for x in freq
                   if positions[x][0] == 0),
            sorted(x for x in freq
                   if positions[x][-1] == total - 1))
    else:
        head_tail = (
            (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            (0, []), (0, []), (0, []), [], [])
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
        "head_tail": head_tail,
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
            r"closure_report identifier-span",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-span", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_span_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_span_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_span_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_closure_report_identifier_span_positions_exact():
    profile = span_profile(identifier_stream())
    assert profile["positions"] == EXPECTED_POSITIONS
    for ident, positions in EXPECTED_POSITIONS.items():
        assert positions == sorted(positions)
        assert len(positions) == \
            frequencies(identifier_stream())[ident]


def test_closure_report_identifier_span_classes_exact():
    profile = span_profile(identifier_stream())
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
        len(EXPECTED_ELIGIBLE) == EXPECTED_DISTINCT
    assert set(EXPECTED_EXACTLY_TWO) <= \
        set(EXPECTED_ELIGIBLE)


def test_closure_report_identifier_span_detail_exact():
    profile = span_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_closure_report_identifier_span_detail_identities():
    for ident, entry in EXPECTED_DETAIL.items():
        pos, first, last, span = entry[:4]
        assert pos == EXPECTED_POSITIONS[ident]
        assert first == pos[0] and last == pos[-1]
        assert span == last - first
        assert entry[9] == first
        assert entry[10] == (EXPECTED_TOTAL - 1) - last
        if len(pos) == 1:
            assert span == 0
            assert ident in EXPECTED_SINGLETONS
        assert 0.0 <= entry[4] <= 1.0
        assert 0.0 < entry[6] <= 1.0


def test_closure_report_identifier_span_aggregate_exact():
    profile = span_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_span_aggregate_ids():
    count = EXPECTED_AGGREGATE[0]
    assert count == len(EXPECTED_ELIGIBLE)
    for bands in (EXPECTED_AGGREGATE[6],
                  EXPECTED_AGGREGATE[7]):
        assert sum(band[0] for band in bands) == count
        merged = sorted(x for _, band in bands for x in band)
        assert merged == EXPECTED_ELIGIBLE
    for ranked in EXPECTED_AGGREGATE[8:]:
        assert len(ranked) == min(10, count)


def test_closure_report_identifier_span_head_tail_exact():
    profile = span_profile(identifier_stream())
    assert profile["head_tail"] == EXPECTED_HEAD_TAIL


def test_closure_report_identifier_span_head_tail_ids():
    first_decile = EXPECTED_HEAD_TAIL[2]
    last_decile = EXPECTED_HEAD_TAIL[3]
    both = EXPECTED_HEAD_TAIL[4]
    assert first_decile[0] == len(first_decile[1])
    assert last_decile[0] == len(last_decile[1])
    assert both[1] == sorted(
        set(first_decile[1]) & set(last_decile[1]))
    assert both[0] == len(both[1])
    assert EXPECTED_HEAD_TAIL[5] == [EXPECTED_FIRST]
    assert EXPECTED_HEAD_TAIL[6] == [EXPECTED_LAST]


def test_closure_report_identifier_span_summary_exact():
    profile = span_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_closure_report_identifier_span_top_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_span_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_closure_report_identifier_span_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_closure_report_identifier_span_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_span_probes():
    # a at 0,2,3,7; b/d singletons; c exactly two.
    ids = ["a", "b", "a", "a", "c", "d", "c", "a"]
    profile = span_profile(ids)
    assert profile["positions"]["a"] == [0, 2, 3, 7]
    assert profile["singletons"] == ["b", "d"]
    assert profile["exactly_two"] == ["c"]
    assert profile["eligible"] == ["a", "c"]
    assert profile["detail"]["a"] == (
        [0, 2, 3, 7], 0, 7, 7, 1.0, 1.0, 0.5, 3.5,
        0.5, 0, 0)
    assert profile["detail"]["c"] == (
        [4, 6], 4, 6, 2, 0.285714285714, 0.375,
        0.666666666667, 5.0, 0.714285714286, 4, 1)
    assert profile["aggregate"][0] == 2
    assert profile["aggregate"][8][0][0] == "a"
    assert profile["aggregate"][10][0][0] == "c"
    assert profile["head_tail"][0] == (2.5, 2.5, 0.0, 5.0)
    assert profile["head_tail"][1] == (2.25, 1.5, 0.0, 6.0)
    assert profile["head_tail"][2] == (1, ["a"])
    assert profile["head_tail"][3] == (1, ["a"])
    assert profile["head_tail"][4] == (1, ["a"])
    assert profile["head_tail"][5] == ["a"]
    assert profile["head_tail"][6] == ["a"]
    # Empty edge: every pinned float is 0.0.
    empty = span_profile([])
    assert empty["positions"] == {}
    assert empty["detail"] == {}
    assert empty["aggregate"][0] == 0
    assert empty["aggregate"][6] == \
        [(0, []), (0, []), (0, []), (0, [])]
    assert empty["head_tail"] == (
        (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
        (0, []), (0, []), (0, []), [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0]
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == \
        {"a": 2, "b": 1, "C": 1, "c": 3}
    profile = span_profile(ids)
    assert profile["summary"] == \
        [1.75, 1.5, 0.829156197589]
    assert profile["bands"] == {
        "above_mean": ["a", "c"],
        "at_mean": [],
        "below_mean": ["C", "b"]}


def test_closure_report_identifier_span_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
