"""Static parity contract (#5264): scripts/closure_report.py
identifier-dispersion profile vs documented
identifier-dispersion anchors.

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
indices in the ordered sequence, split into k=10 contiguous
segments: position pos belongs to segment
s = min(9, (pos*10)//N) (no segments if N==0). Pins the
10 segment sizes in order and each segment's
distinct-identifier count and top-5 identifiers ranked by
in-segment frequency descending, identifier ascending
tie-break, including in-segment frequency. Per distinct
identifier: its 10 segment counts in order, range
R = number of segments with count > 0, Juilland
D = 1 - (sigma/xbar)/sqrt(k-1) where xbar = f_i/k and
sigma = sqrt(sum((c_s-xbar)^2)/k) over segment counts c_s
(D = 0.0 if f_i==0), Juilland U = D*log10(f_i)
(0.0 if f_i<=1), Rosengren S = (sum(sqrt(c_s)))^2/(k*f_i)
(0.0 if f_i==0), Gries DP = 0.5*sum(|c_s/f_i - seg_size_s/N|)
(0.0 if f_i==0 or N==0) and
DPnorm = DP/(1-min(seg_size_s)/N) (0.0 if N==0 or the
denominator is 0). Sorted singleton (f_i==1), exactly-two
(f_i==2) and dispersion-eligible (f_i>=3) identifier lists
with counts. Aggregate over dispersion-eligible
identifiers (all zero/empty if none): eligible count;
mean/median/minimum/maximum of R, D, U, S, DP and DPnorm;
counts and sorted lists for R == 1, 2 <= R <= 3,
4 <= R <= 6, 7 <= R <= 9 and R == 10; counts and sorted
lists for D < 0.25, 0.25 <= D < 0.5, 0.5 <= D < 0.75 and
D >= 0.75; counts and sorted lists for DPnorm < 0.25,
0.25 <= DPnorm < 0.5, 0.5 <= DPnorm < 0.75 and
DPnorm >= 0.75; top-10 eligible ranked by D descending and
bottom-10 by D ascending (identifier ascending tie-break)
including f_i/R/D/U/S/DP/DPnorm; top-10 eligible ranked by
DPnorm descending and bottom-10 by DPnorm ascending
(identifier ascending tie-break) including f_i/R/D/DPnorm.
Also summary [mu, median, population std]; counts and
sorted lists with f_i > mu, f_i == mu, f_i < mu; total and
distinct identifiers, maximum/minimum frequency with
sorted lists at each, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-dispersion`` anchors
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
EXPECTED_SEGMENTS = [(35,
  17,
  [('ordered', 6),
   ('rank', 4),
   ('float', 3),
   ('low', 3),
   ('values', 3)]),
 (34,
  18,
  [('values', 7), ('t', 3), ('float', 2), ('len', 2), ('list', 2)]),
 (35,
  20,
  [('path', 6),
   ('match', 3),
   ('reader', 3),
   ('str', 3),
   ('basename', 2)]),
 (34,
  20,
  [('path', 4),
   ('values', 4),
   ('COLUMN', 3),
   ('raw', 3),
   ('ValueError', 2)]),
 (35,
  23,
  [('fail_mm', 3),
   ('header', 3),
   ('print', 3),
   ('thresholds', 3),
   ('digest', 2)]),
 (34,
  17,
  [('stats', 7), ('path', 5), ('worst', 3), ('line', 2), ('str', 2)]),
 (35,
  16,
  [('path', 7),
   ('digest', 4),
   ('seen', 4),
   ('print', 3),
   ('basename', 2)]),
 (34,
  19,
  [('stats', 7), ('abs', 3), ('fail_mm', 2), ('os', 2), ('path', 2)]),
 (35,
  23,
  [('parser', 5),
   ('add_argument', 4),
   ('default', 2),
   ('float', 2),
   ('glob', 2)]),
 (34,
  22,
  [('args', 5), ('paths', 3), ('sys', 3), ('file', 2), ('print', 2)])]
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
EXPECTED_DETAIL = {'ArgumentParser': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
                    1,
                    0.0,
                    0.0,
                    0.1,
                    0.898550724638,
                    0.996784565916),
 'COLUMN': ((1, 0, 1, 3, 1, 0, 0, 0, 0, 0),
            4,
            0.490824922783,
            0.381936027383,
            0.373205080757,
            0.597101449275,
            0.662379421222),
 'DictReader': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.898550724638,
                0.996784565916),
 'OSError': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
             1,
             0.0,
             0.0,
             0.1,
             0.901449275362,
             1.0),
 'ValueError': ((1, 0, 0, 2, 0, 0, 0, 0, 0, 1),
                3,
                0.447229201607,
                0.269258809241,
                0.291421356237,
                0.701449275362,
                0.778135048232),
 '__doc__': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.898550724638,
             0.996784565916),
 '__file__': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.901449275362,
              1.0),
 '__name__': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
              1,
              0.0,
              0.0,
              0.1,
              0.901449275362,
              1.0),
 'abs': ((0, 0, 0, 0, 0, 0, 0, 3, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'abspath': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.901449275362,
             1.0),
 'action': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
            1,
            0.0,
            0.0,
            0.1,
            0.901449275362,
            1.0),
 'add_argument': ((0, 0, 0, 0, 0, 0, 0, 0, 4, 0),
                  1,
                  0.0,
                  0.0,
                  0.1,
                  0.898550724638,
                  0.996784565916),
 'append': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.901449275362,
            1.0),
 'argparse': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.898550724638,
              0.996784565916),
 'args': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 5),
          1,
          0.0,
          0.0,
          0.1,
          0.901449275362,
          1.0),
 'argv': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 1),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.8,
          0.887459807074),
 'basename': ((0, 0, 2, 0, 0, 1, 2, 0, 0, 0),
              3,
              0.462516150113,
              0.32328491545,
              0.29313708499,
              0.698550724638,
              0.774919614148),
 'ceil': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'chunk': ((0, 0, 0, 1, 1, 0, 0, 0, 0, 0),
           2,
           0.333333333333,
           0.100343331888,
           0.2,
           0.8,
           0.887459807074),
 'count': ((0, 0, 0, 0, 0, 1, 2, 0, 0, 0),
           2,
           0.288541751396,
           0.137669402465,
           0.194280904158,
           0.8,
           0.887459807074),
 'csv': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 1),
         2,
         0.333333333333,
         0.100343331888,
         0.2,
         0.8,
         0.887459807074),
 'default': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.898550724638,
             0.996784565916),
 'default_paths': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 1),
                   2,
                   0.333333333333,
                   0.100343331888,
                   0.2,
                   0.802898550725,
                   0.890675241158),
 'description': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
                 1,
                 0.0,
                 0.0,
                 0.1,
                 0.898550724638,
                 0.996784565916),
 'dict': ((0, 1, 0, 0, 0, 1, 1, 0, 0, 0),
          3,
          0.490824922783,
          0.234183003006,
          0.3,
          0.701449275362,
          0.778135048232),
 'digest': ((0, 0, 0, 1, 2, 0, 4, 0, 0, 0),
            3,
            0.395782021883,
            0.334474610967,
            0.278361162489,
            0.698550724638,
            0.774919614148),
 'digests': ((0, 0, 0, 0, 1, 0, 2, 0, 0, 0),
             2,
             0.288541751396,
             0.137669402465,
             0.194280904158,
             0.797101449275,
             0.88424437299),
 'dirname': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.901449275362,
             1.0),
 'encoding': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.898550724638,
              0.996784565916),
 'exc': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'exit': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
          1,
          0.0,
          0.0,
          0.1,
          0.901449275362,
          1.0),
 'fail_mm': ((0, 0, 0, 0, 3, 0, 1, 2, 0, 1),
             4,
             0.521434494232,
             0.440663269072,
             0.378343385219,
             0.6,
             0.665594855305),
 'fieldnames': ((0, 0, 2, 1, 0, 0, 0, 0, 0, 0),
                2,
                0.288541751396,
                0.137669402465,
                0.194280904158,
                0.8,
                0.887459807074),
 'file': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 2),
          1,
          0.0,
          0.0,
          0.1,
          0.901449275362,
          1.0),
 'file_digest': ((0, 0, 0, 1, 0, 0, 1, 0, 0, 0),
                 2,
                 0.333333333333,
                 0.100343331888,
                 0.2,
                 0.8,
                 0.887459807074),
 'float': ((3, 2, 1, 1, 2, 0, 0, 0, 2, 0),
           6,
           0.683627075488,
           0.711924235789,
           0.578142767595,
           0.415283267457,
           0.460684010523),
 'floor': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.898550724638,
           0.996784565916),
 'format': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.898550724638,
            0.996784565916),
 'get': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'glob': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'group': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.898550724638,
           0.996784565916),
 'handle': ((0, 0, 2, 1, 1, 0, 0, 0, 0, 0),
            3,
            0.447229201607,
            0.269258809241,
            0.291421356237,
            0.698550724638,
            0.774919614148),
 'hashlib': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.901449275362,
             1.0),
 'header': ((0, 0, 0, 0, 3, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.898550724638,
            0.996784565916),
 'help': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'here': ((0, 0, 0, 0, 0, 0, 0, 1, 1, 0),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.8,
          0.887459807074),
 'hexdigest': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
               1,
               0.0,
               0.0,
               0.1,
               0.898550724638,
               0.996784565916),
 'high': ((2, 1, 0, 0, 0, 0, 0, 0, 0, 0),
          2,
          0.288541751396,
          0.137669402465,
          0.194280904158,
          0.8,
          0.887459807074),
 'int': ((1, 0, 0, 0, 1, 0, 0, 1, 1, 0),
         4,
         0.591751709536,
         0.356270029112,
         0.4,
         0.597101449275,
         0.662379421222),
 'items': ((0, 0, 0, 0, 0, 0, 1, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.898550724638,
           0.996784565916),
 'iter': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'join': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'len': ((2, 2, 0, 0, 0, 0, 0, 0, 0, 0),
         2,
         0.333333333333,
         0.200686663776,
         0.2,
         0.8,
         0.887459807074),
 'line': ((0, 0, 0, 0, 0, 2, 1, 0, 0, 0),
          2,
          0.288541751396,
          0.137669402465,
          0.194280904158,
          0.8,
          0.887459807074),
 'list': ((1, 2, 1, 0, 1, 0, 0, 1, 1, 0),
          6,
          0.695089322027,
          0.58741862368,
          0.587744794625,
          0.397101449275,
          0.440514469453),
 'low': ((3, 2, 0, 0, 0, 0, 0, 0, 0, 0),
         2,
         0.316869948936,
         0.221482589582,
         0.197979589711,
         0.8,
         0.887459807074),
 'main': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 1),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.8,
          0.887459807074),
 'match': ((0, 0, 3, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.898550724638,
           0.996784565916),
 'math': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'max': ((0, 1, 0, 0, 0, 1, 0, 0, 0, 0),
         2,
         0.333333333333,
         0.100343331888,
         0.2,
         0.802898550725,
         0.890675241158),
 'md5': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'nargs': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.898550724638,
           0.996784565916),
 'newline': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.898550724638,
             0.996784565916),
 'open': ((0, 0, 1, 1, 0, 0, 0, 0, 0, 0),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.8,
          0.887459807074),
 'ordered': ((6, 2, 0, 0, 0, 0, 0, 0, 0, 0),
             2,
             0.236237384174,
             0.213343616201,
             0.186602540378,
             0.8,
             0.887459807074),
 'os': ((0, 0, 2, 0, 0, 1, 2, 2, 1, 0),
        5,
        0.636758421372,
        0.575050154473,
        0.487132034356,
        0.498550724638,
        0.553054662379),
 'parse_args': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
                1,
                0.0,
                0.0,
                0.1,
                0.901449275362,
                1.0),
 'parser': ((0, 0, 0, 0, 0, 0, 0, 0, 5, 1),
            2,
            0.168520580717,
            0.1311345006,
            0.17453559925,
            0.8,
            0.887459807074),
 'path': ((0, 1, 6, 4, 0, 5, 7, 2, 1, 0),
          7,
          0.674651857937,
          0.95461439814,
          0.624801331489,
          0.446153846154,
          0.494929507791),
 'paths': ((0, 0, 0, 0, 1, 1, 0, 0, 0, 3),
           3,
           0.385363702847,
           0.26935766905,
           0.278564064606,
           0.701449275362,
           0.778135048232),
 'pattern': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.898550724638,
             0.996784565916),
 'pct': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.898550724638,
         0.996784565916),
 'percentile': ((1, 1, 0, 0, 0, 0, 0, 0, 0, 0),
                2,
                0.333333333333,
                0.100343331888,
                0.2,
                0.8,
                0.887459807074),
 'print': ((0, 0, 0, 0, 3, 0, 3, 2, 0, 2),
           4,
           0.578362978644,
           0.578362978644,
           0.395959179423,
           0.6,
           0.665594855305),
 'rank': ((4, 1, 0, 0, 0, 0, 0, 0, 0, 0),
          2,
          0.197227028081,
          0.137855776673,
          0.18,
          0.8,
          0.887459807074),
 'raw': ((0, 0, 0, 3, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 're': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
        1,
        0.0,
        0.0,
        0.1,
        0.898550724638,
        0.996784565916),
 'read': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'read_closure': ((0, 0, 1, 0, 0, 1, 0, 0, 0, 0),
                  2,
                  0.333333333333,
                  0.100343331888,
                  0.2,
                  0.8,
                  0.887459807074),
 'reader': ((0, 0, 3, 2, 0, 0, 0, 0, 0, 0),
            2,
            0.316869948936,
            0.221482589582,
            0.197979589711,
            0.8,
            0.887459807074),
 'report': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 1),
            2,
            0.333333333333,
            0.100343331888,
            0.2,
            0.8,
            0.887459807074),
 'row': ((0, 0, 0, 2, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'search': ((0, 0, 1, 0, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.898550724638,
            0.996784565916),
 'seed_label': ((0, 1, 0, 0, 0, 1, 0, 2, 0, 0),
                3,
                0.447229201607,
                0.269258809241,
                0.291421356237,
                0.704347826087,
                0.781350482315),
 'seen': ((0, 0, 0, 0, 0, 0, 4, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'self_test': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 2),
               2,
               0.288541751396,
               0.137669402465,
               0.194280904158,
               0.802898550725,
               0.890675241158),
 'sorted': ((1, 0, 0, 0, 1, 0, 0, 0, 1, 0),
            3,
            0.490824922783,
            0.234183003006,
            0.3,
            0.695652173913,
            0.771704180064),
 'stats': ((0, 0, 0, 0, 0, 7, 1, 7, 0, 0),
           3,
           0.385363702847,
           0.453222882476,
           0.263886701628,
           0.736231884058,
           0.816720257235),
 'stderr': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 2),
            1,
            0.0,
            0.0,
            0.1,
            0.901449275362,
            1.0),
 'str': ((0, 0, 3, 2, 1, 2, 2, 1, 1, 0),
         7,
         0.727834473024,
         0.785465313515,
         0.671209061874,
         0.35,
         0.388263665595),
 'strip': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.901449275362,
           1.0),
 'sum': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 'summarize': ((0, 1, 0, 0, 0, 1, 0, 1, 0, 0),
               3,
               0.490824922783,
               0.234183003006,
               0.3,
               0.704347826087,
               0.781350482315),
 'sys': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 3),
         1,
         0.0,
         0.0,
         0.1,
         0.901449275362,
         1.0),
 't': ((0, 3, 0, 0, 2, 2, 0, 0, 0, 0),
       3,
       0.47619047619,
       0.402427638102,
       0.297113699588,
       0.701449275362,
       0.778135048232),
 'thresholds': ((0, 2, 0, 0, 3, 2, 0, 0, 0, 0),
                3,
                0.47619047619,
                0.402427638102,
                0.297113699588,
                0.701449275362,
                0.778135048232),
 'type': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.898550724638,
          0.996784565916),
 'update': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.898550724638,
            0.996784565916),
 'v': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.901449275362,
       1.0),
 'values': ((3, 7, 0, 4, 0, 2, 0, 2, 0, 0),
            5,
            0.587573010161,
            0.737564244396,
            0.470859204898,
            0.504347826087,
            0.559485530547),
 'warn_mm': ((0, 0, 0, 0, 2, 0, 0, 0, 0, 1),
             2,
             0.288541751396,
             0.137669402465,
             0.194280904158,
             0.8,
             0.887459807074),
 'worst': ((0, 0, 0, 0, 0, 3, 1, 2, 0, 0),
           3,
           0.433442276267,
           0.337283649247,
           0.286525137091,
           0.701449275362,
           0.778135048232)}
EXPECTED_AGGREGATE = (44,
 (2.840909090909, 3.0, 1.0, 7.0),
 (0.354676589288, 0.385363702847, 0.0, 0.727834473024),
 (0.277994210637, 0.234183003006, 0.0, 0.95461439814),
 (0.273486956979, 0.271123932059, 0.1, 0.671209061874),
 (0.721603807918, 0.720289855072, 0.35, 0.901449275362),
 (0.800492970198, 0.799035369775, 0.388263665595, 1.0),
 [(8,
   ['abs',
    'add_argument',
    'args',
    'header',
    'match',
    'raw',
    'seen',
    'sys']),
  (26,
   ['ValueError',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fieldnames',
    'handle',
    'high',
    'len',
    'line',
    'low',
    'ordered',
    'parser',
    'paths',
    'rank',
    'reader',
    'seed_label',
    'self_test',
    'sorted',
    'stats',
    'summarize',
    't',
    'thresholds',
    'warn_mm',
    'worst']),
  (8,
   ['COLUMN',
    'fail_mm',
    'float',
    'int',
    'list',
    'os',
    'print',
    'values']),
  (2, ['path', 'str']),
  (0, [])],
 [(11,
   ['abs',
    'add_argument',
    'args',
    'header',
    'match',
    'ordered',
    'parser',
    'rank',
    'raw',
    'seen',
    'sys']),
  (24,
   ['COLUMN',
    'ValueError',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fieldnames',
    'handle',
    'high',
    'len',
    'line',
    'low',
    'paths',
    'reader',
    'seed_label',
    'self_test',
    'sorted',
    'stats',
    'summarize',
    't',
    'thresholds',
    'warn_mm',
    'worst']),
  (9,
   ['fail_mm',
    'float',
    'int',
    'list',
    'os',
    'path',
    'print',
    'str',
    'values']),
  (0, [])],
 [(0, []),
  (4, ['float', 'list', 'path', 'str']),
  (6, ['COLUMN', 'fail_mm', 'int', 'os', 'print', 'values']),
  (34,
   ['ValueError',
    'abs',
    'add_argument',
    'args',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fieldnames',
    'handle',
    'header',
    'high',
    'len',
    'line',
    'low',
    'match',
    'ordered',
    'parser',
    'paths',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'stats',
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm',
    'worst'])],
 [('str',
   12,
   7,
   0.727834473024,
   0.785465313515,
   0.671209061874,
   0.35,
   0.388263665595),
  ('list',
   7,
   6,
   0.695089322027,
   0.58741862368,
   0.587744794625,
   0.397101449275,
   0.440514469453),
  ('float',
   11,
   6,
   0.683627075488,
   0.711924235789,
   0.578142767595,
   0.415283267457,
   0.460684010523),
  ('path',
   26,
   7,
   0.674651857937,
   0.95461439814,
   0.624801331489,
   0.446153846154,
   0.494929507791),
  ('os',
   8,
   5,
   0.636758421372,
   0.575050154473,
   0.487132034356,
   0.498550724638,
   0.553054662379),
  ('int',
   4,
   4,
   0.591751709536,
   0.356270029112,
   0.4,
   0.597101449275,
   0.662379421222),
  ('values',
   18,
   5,
   0.587573010161,
   0.737564244396,
   0.470859204898,
   0.504347826087,
   0.559485530547),
  ('print',
   10,
   4,
   0.578362978644,
   0.578362978644,
   0.395959179423,
   0.6,
   0.665594855305),
  ('fail_mm',
   7,
   4,
   0.521434494232,
   0.440663269072,
   0.378343385219,
   0.6,
   0.665594855305),
  ('dict',
   3,
   3,
   0.490824922783,
   0.234183003006,
   0.3,
   0.701449275362,
   0.778135048232)],
 [('abs', 3, 1, 0.0, 0.0, 0.1, 0.901449275362, 1.0),
  ('header', 3, 1, 0.0, 0.0, 0.1, 0.898550724638, 0.996784565916),
  ('match', 3, 1, 0.0, 0.0, 0.1, 0.898550724638, 0.996784565916),
  ('raw', 3, 1, 0.0, 0.0, 0.1, 0.901449275362, 1.0),
  ('sys', 3, 1, 0.0, 0.0, 0.1, 0.901449275362, 1.0),
  ('args', 5, 1, 0.0, 0.0, 0.1, 0.901449275362, 1.0),
  ('add_argument', 4, 1, 0.0, 0.0, 0.1, 0.898550724638, 0.996784565916),
  ('seen', 4, 1, 0.0, 0.0, 0.1, 0.898550724638, 0.996784565916),
  ('parser',
   6,
   2,
   0.168520580717,
   0.1311345006,
   0.17453559925,
   0.8,
   0.887459807074),
  ('rank',
   5,
   2,
   0.197227028081,
   0.137855776673,
   0.18,
   0.8,
   0.887459807074)],
 [('abs', 3, 1, 0.0, 1.0),
  ('args', 5, 1, 0.0, 1.0),
  ('raw', 3, 1, 0.0, 1.0),
  ('sys', 3, 1, 0.0, 1.0),
  ('add_argument', 4, 1, 0.0, 0.996784565916),
  ('header', 3, 1, 0.0, 0.996784565916),
  ('match', 3, 1, 0.0, 0.996784565916),
  ('seen', 4, 1, 0.0, 0.996784565916),
  ('self_test', 3, 2, 0.288541751396, 0.890675241158),
  ('count', 3, 2, 0.288541751396, 0.887459807074)],
 [('str', 12, 7, 0.727834473024, 0.388263665595),
  ('list', 7, 6, 0.695089322027, 0.440514469453),
  ('float', 11, 6, 0.683627075488, 0.460684010523),
  ('path', 26, 7, 0.674651857937, 0.494929507791),
  ('os', 8, 5, 0.636758421372, 0.553054662379),
  ('values', 18, 5, 0.587573010161, 0.559485530547),
  ('COLUMN', 6, 4, 0.490824922783, 0.662379421222),
  ('int', 4, 4, 0.591751709536, 0.662379421222),
  ('fail_mm', 7, 4, 0.521434494232, 0.665594855305),
  ('print', 10, 4, 0.578362978644, 0.665594855305)])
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


def dispersion_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    k = 10
    if total:
        seg_of = [min(9, (pos * 10) // total)
                  for pos in range(total)]
        seg_sizes = [seg_of.count(s) for s in range(k)]
        seg_counts = {x: [0] * k for x in freq}
        for pos, ident in enumerate(ids):
            seg_counts[ident][seg_of[pos]] += 1
        segments = []
        for s in range(k):
            in_seg = Counter(
                ids[pos] for pos in range(total)
                if seg_of[pos] == s)
            top5 = sorted(in_seg.items(),
                          key=lambda kv: (-kv[1], kv[0]))[:5]
            segments.append(
                (seg_sizes[s], len(in_seg), top5))
    else:
        seg_sizes = []
        seg_counts = {}
        segments = []
    singletons = sorted(x for x, f in freq.items()
                        if f == 1)
    exactly_two = sorted(x for x, f in freq.items()
                         if f == 2)
    eligible = sorted(x for x, f in freq.items()
                      if f >= 3)
    detail = {}
    raw = {}
    for ident in sorted(freq):
        counts = seg_counts[ident]
        f_i = freq[ident]
        range_r = sum(1 for c in counts if c > 0)
        if f_i == 0:
            d_val = 0.0
        else:
            xbar = f_i / k
            sigma = math.sqrt(
                sum((c - xbar) ** 2 for c in counts) / k)
            d_val = 1 - (sigma / xbar) / math.sqrt(k - 1)
        u_val = d_val * math.log10(f_i) if f_i > 1 else 0.0
        s_val = (sum(math.sqrt(c) for c in counts) ** 2
                 / (k * f_i)) if f_i else 0.0
        if f_i == 0 or total == 0:
            dp_val = 0.0
        else:
            dp_val = 0.5 * sum(
                abs(counts[s] / f_i - seg_sizes[s] / total)
                for s in range(k))
        denom = 1 - min(seg_sizes) / total if total else 0.0
        dpnorm = dp_val / denom if total and denom else 0.0
        raw[ident] = (range_r, d_val, u_val, s_val,
                      dp_val, dpnorm)
        detail[ident] = (
            tuple(counts), range_r, rounded(d_val),
            rounded(u_val), rounded(s_val),
            rounded(dp_val), rounded(dpnorm))
    if eligible:
        r_bands = [
            sorted(x for x in eligible if raw[x][0] == 1),
            sorted(x for x in eligible
                   if 2 <= raw[x][0] <= 3),
            sorted(x for x in eligible
                   if 4 <= raw[x][0] <= 6),
            sorted(x for x in eligible
                   if 7 <= raw[x][0] <= 9),
            sorted(x for x in eligible if raw[x][0] == 10)]
        d_bands = [
            sorted(x for x in eligible if raw[x][1] < 0.25),
            sorted(x for x in eligible
                   if 0.25 <= raw[x][1] < 0.5),
            sorted(x for x in eligible
                   if 0.5 <= raw[x][1] < 0.75),
            sorted(x for x in eligible
                   if raw[x][1] >= 0.75)]
        dp_bands = [
            sorted(x for x in eligible if raw[x][5] < 0.25),
            sorted(x for x in eligible
                   if 0.25 <= raw[x][5] < 0.5),
            sorted(x for x in eligible
                   if 0.5 <= raw[x][5] < 0.75),
            sorted(x for x in eligible
                   if raw[x][5] >= 0.75)]
        top_d = sorted(
            eligible, key=lambda x: (-raw[x][1], x))[:10]
        bottom_d = sorted(
            eligible, key=lambda x: (raw[x][1], x))[:10]
        top_dp = sorted(
            eligible, key=lambda x: (-raw[x][5], x))[:10]
        bottom_dp = sorted(
            eligible, key=lambda x: (raw[x][5], x))[:10]

        def d_entry(x):
            return (x, freq[x], raw[x][0],
                    rounded(raw[x][1]), rounded(raw[x][2]),
                    rounded(raw[x][3]), rounded(raw[x][4]),
                    rounded(raw[x][5]))

        def dp_entry(x):
            return (x, freq[x], raw[x][0],
                    rounded(raw[x][1]), rounded(raw[x][5]))

        aggregate = (
            len(eligible),
            stats4([raw[x][0] for x in eligible]),
            stats4([raw[x][1] for x in eligible]),
            stats4([raw[x][2] for x in eligible]),
            stats4([raw[x][3] for x in eligible]),
            stats4([raw[x][4] for x in eligible]),
            stats4([raw[x][5] for x in eligible]),
            [(len(band), band) for band in r_bands],
            [(len(band), band) for band in d_bands],
            [(len(band), band) for band in dp_bands],
            [d_entry(x) for x in top_d],
            [d_entry(x) for x in bottom_d],
            [dp_entry(x) for x in top_dp],
            [dp_entry(x) for x in bottom_dp])
    else:
        aggregate = (
            0, (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, []), (0, [])],
            [(0, []), (0, []), (0, []), (0, [])],
            [(0, []), (0, []), (0, []), (0, [])],
            [], [], [], [])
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
        "segments": segments,
        "singletons": singletons,
        "exactly_two": exactly_two,
        "eligible": eligible,
        "detail": detail,
        "aggregate": aggregate,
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
            r"closure_report identifier-dispersion",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-dispersion", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_dispersion_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_dispersion_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_dispersion_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_closure_report_identifier_dispersion_segments_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["segments"] == EXPECTED_SEGMENTS
    assert len(EXPECTED_SEGMENTS) == 10
    assert sum(seg[0] for seg in EXPECTED_SEGMENTS) == \
        EXPECTED_TOTAL


def test_closure_report_identifier_dispersion_segment_ids():
    for size, distinct_count, top5 in EXPECTED_SEGMENTS:
        assert 0 < distinct_count <= size
        assert len(top5) == min(5, distinct_count)
        assert top5 == sorted(
            top5, key=lambda kv: (-kv[1], kv[0]))
        assert all(0 < f <= size for _, f in top5)


def test_closure_report_identifier_dispersion_classes_exact():
    profile = dispersion_profile(identifier_stream())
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


def test_closure_report_identifier_dispersion_detail_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_closure_report_identifier_dispersion_detail_ids():
    freq = frequencies(identifier_stream())
    for ident, entry in EXPECTED_DETAIL.items():
        counts, range_r = entry[0], entry[1]
        assert len(counts) == 10
        assert sum(counts) == freq[ident]
        assert range_r == sum(1 for c in counts if c > 0)
        assert 1 <= range_r <= 10
        if freq[ident] == 1:
            assert ident in EXPECTED_SINGLETONS
            assert entry[3] == 0.0
        assert entry[2] <= 1.0
        assert 0.0 < entry[4] <= 1.0
        assert 0.0 <= entry[5] <= 1.0
        assert entry[6] >= entry[5]


def test_closure_report_identifier_dispersion_aggregate_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_dispersion_aggregate_ids():
    count = EXPECTED_AGGREGATE[0]
    assert count == len(EXPECTED_ELIGIBLE)
    for bands in EXPECTED_AGGREGATE[7:10]:
        assert sum(band[0] for band in bands) == count
        merged = sorted(x for _, band in bands for x in band)
        assert merged == EXPECTED_ELIGIBLE
    for ranked in EXPECTED_AGGREGATE[10:]:
        assert len(ranked) == min(10, count)


def test_closure_report_identifier_dispersion_summary_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_closure_report_identifier_dispersion_bands_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_closure_report_identifier_dispersion_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_dispersion_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_closure_report_identifier_dispersion_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_closure_report_identifier_dispersion_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_dispersion_probes():
    # N=10: one position per segment.
    ids = ["a", "b", "a", "c", "a",
           "d", "e", "f", "g", "h"]
    profile = dispersion_profile(ids)
    assert [seg[0] for seg in profile["segments"]] == \
        [1] * 10
    assert profile["segments"][0] == (1, 1, [("a", 1)])
    assert profile["singletons"] == \
        ["b", "c", "d", "e", "f", "g", "h"]
    assert profile["exactly_two"] == []
    assert profile["eligible"] == ["a"]
    assert profile["detail"]["a"] == (
        (1, 0, 1, 0, 1, 0, 0, 0, 0, 0), 3,
        0.490824922783, 0.234183003006, 0.3, 0.7,
        0.777777777778)
    assert profile["aggregate"][0] == 1
    assert profile["aggregate"][7][1] == (1, ["a"])
    assert profile["aggregate"][10][0][0] == "a"
    # Empty edge: no segments, every float 0.0.
    empty = dispersion_profile([])
    assert empty["segments"] == []
    assert empty["detail"] == {}
    assert empty["aggregate"][0] == 0
    assert empty["aggregate"][7] == \
        [(0, []), (0, []), (0, []), (0, []), (0, [])]
    assert empty["summary"] == [0.0, 0.0, 0.0]
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == \
        {"a": 2, "b": 1, "C": 1, "c": 3}
    profile = dispersion_profile(ids)
    assert profile["summary"] == \
        [1.75, 1.5, 0.829156197589]
    assert profile["bands"] == {
        "above_mean": ["a", "c"],
        "at_mean": [],
        "below_mean": ["C", "b"]}


def test_closure_report_identifier_dispersion_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
