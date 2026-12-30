"""Static parity contract (#5265): scripts/config_check.py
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
EXPECTED_SEGMENTS = [(55,
  28,
  [('self', 6), ('str', 6), ('c', 4), ('checks', 4), ('path', 3)]),
 (54,
  24,
  [('str', 7),
   ('text', 7),
   ('search_one', 4),
   ('float', 3),
   ('group', 3)]),
 (54,
  17,
  [('group', 8),
   ('text', 7),
   ('seeds_match', 6),
   ('int', 5),
   ('search_one', 5)]),
 (54,
  24,
  [('ParseError', 5),
   ('elem', 5),
   ('float', 5),
   ('tag', 5),
   ('text', 5)]),
 (54,
  27,
  [('float', 4),
   ('get', 4),
   ('overrides', 4),
   ('root', 4),
   ('floats', 3)]),
 (55,
  22,
  [('belt_default', 8),
   ('bounds', 6),
   ('add', 5),
   ('report', 5),
   ('book', 4)]),
 (54,
  18,
  [('add', 6),
   ('report', 6),
   ('caps', 5),
   ('efforts', 5),
   ('suction', 5)]),
 (54,
  22,
  [('seed_default', 7),
   ('report', 6),
   ('add', 5),
   ('sdf_seeds', 5),
   ('doc_seeds', 4)]),
 (54,
  20,
  [('parser', 8),
   ('add_argument', 7),
   ('Path', 6),
   ('args', 5),
   ('default', 5)]),
 (54,
  23,
  [('report', 9),
   ('print', 5),
   ('args', 4),
   ('check', 4),
   ('failed', 4)])]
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
EXPECTED_DETAIL = {'ArgumentParser': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
                    1,
                    0.0,
                    0.0,
                    0.1,
                    0.90036900369,
                    1.0),
 'ET': ((0, 0, 0, 2, 0, 0, 0, 0, 0, 0),
        1,
        0.0,
        0.0,
        0.1,
        0.90036900369,
        1.0),
 'Exception': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
               1,
               0.0,
               0.0,
               0.1,
               0.89852398524,
               0.997950819672),
 'I': ((0, 1, 0, 0, 0, 0, 0, 0, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.90036900369,
       1.0),
 'Match': ((0, 1, 0, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'OSError': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.89852398524,
             0.997950819672),
 'ParseError': ((2, 1, 0, 5, 0, 0, 0, 0, 0, 1),
                4,
                0.439527927762,
                0.419416232756,
                0.35472979422,
                0.59963099631,
                0.665983606557),
 'Path': ((1, 0, 0, 0, 2, 0, 0, 0, 6, 0),
          3,
          0.328208994548,
          0.313190974578,
          0.26284010934,
          0.69926199262,
          0.776639344262),
 'Report': ((1, 0, 0, 0, 2, 0, 0, 0, 0, 0),
            2,
            0.288541751396,
            0.137669402465,
            0.194280904158,
            0.79889298893,
            0.887295081967),
 'TOL': ((1, 0, 0, 0, 1, 2, 0, 0, 0, 0),
         3,
         0.447229201607,
         0.269258809241,
         0.291421356237,
         0.69741697417,
         0.774590163934),
 'ValueError': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.90036900369,
                1.0),
 '__doc__': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.90036900369,
             1.0),
 '__file__': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 '__name__': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 'a': ((0, 0, 0, 0, 2, 0, 0, 0, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.90036900369,
       1.0),
 'abs': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.90036900369,
         1.0),
 'action': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'add': ((1, 0, 0, 0, 0, 5, 6, 5, 0, 0),
         4,
         0.527373694385,
         0.648906393419,
         0.369130315857,
         0.640438463208,
         0.711306653809),
 'add_argument': ((0, 0, 0, 0, 0, 0, 0, 0, 7, 0),
                  1,
                  0.0,
                  0.0,
                  0.1,
                  0.90036900369,
                  1.0),
 'all': ((0, 0, 0, 0, 0, 0, 2, 1, 0, 0),
         2,
         0.288541751396,
         0.137669402465,
         0.194280904158,
         0.80073800738,
         0.889344262295),
 'append': ((1, 0, 0, 1, 0, 0, 0, 0, 0, 0),
            2,
            0.333333333333,
            0.100343331888,
            0.2,
            0.79889298893,
            0.887295081967),
 'argparse': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 'args': ((0, 0, 0, 0, 0, 0, 0, 0, 5, 4),
          2,
          0.328208994548,
          0.313190974578,
          0.199380799,
          0.80073800738,
          0.889344262295),
 'argv': ((0, 0, 0, 0, 0, 0, 0, 1, 1, 0),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.80073800738,
          0.889344262295),
 'b': ((0, 0, 0, 0, 2, 0, 0, 0, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.90036900369,
       1.0),
 'belt': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'belt_default': ((0, 0, 0, 0, 0, 8, 0, 0, 0, 0),
                  1,
                  0.0,
                  0.0,
                  0.1,
                  0.89852398524,
                  0.997950819672),
 'belt_mm': ((0, 1, 1, 0, 0, 0, 0, 0, 0, 0),
             2,
             0.333333333333,
             0.100343331888,
             0.2,
             0.80073800738,
             0.889344262295),
 'book': ((0, 0, 0, 0, 0, 4, 0, 3, 0, 0),
          2,
          0.324883481964,
          0.274558393841,
          0.198974331861,
          0.79889298893,
          0.887295081967),
 'book_seeds': ((0, 0, 0, 0, 0, 0, 0, 3, 0, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.90036900369,
                1.0),
 'bool': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'bounds': ((0, 0, 0, 0, 0, 6, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.89852398524,
            0.997950819672),
 'c': ((4, 0, 0, 0, 0, 0, 2, 0, 0, 0),
       2,
       0.288541751396,
       0.224529124637,
       0.194280904158,
       0.79889298893,
       0.887295081967),
 'caps': ((0, 0, 0, 0, 0, 0, 5, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'check': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 4),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'checks': ((4, 0, 0, 0, 0, 0, 0, 0, 0, 2),
            2,
            0.288541751396,
            0.224529124637,
            0.194280904158,
            0.79889298893,
            0.887295081967),
 'close': ((0, 0, 0, 0, 1, 2, 2, 0, 0, 0),
           3,
           0.462516150113,
           0.32328491545,
           0.29313708499,
           0.69926199262,
           0.776639344262),
 'dataclass': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
               1,
               0.0,
               0.0,
               0.1,
               0.89852398524,
               0.997950819672),
 'default': ((0, 0, 0, 0, 0, 0, 0, 0, 5, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.90036900369,
             1.0),
 'default_factory': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
                     1,
                     0.0,
                     0.0,
                     0.1,
                     0.89852398524,
                     0.997950819672),
 'defaults': ((0, 0, 3, 0, 0, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 'description': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 0),
                 1,
                 0.0,
                 0.0,
                 0.1,
                 0.90036900369,
                 1.0),
 'detail': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.89852398524,
            0.997950819672),
 'dict': ((1, 1, 2, 0, 1, 0, 0, 0, 0, 0),
          4,
          0.5527864045,
          0.38638111555,
          0.389705627485,
          0.59963099631,
          0.665983606557),
 'doc': ((0, 0, 0, 0, 0, 4, 3, 0, 0, 0),
         2,
         0.324883481964,
         0.274558393841,
         0.198974331861,
         0.79889298893,
         0.887295081967),
 'doc_seeds': ((0, 0, 0, 0, 0, 0, 1, 4, 0, 0),
               2,
               0.197227028081,
               0.137855776673,
               0.18,
               0.80073800738,
               0.889344262295),
 'dumps': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 2),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'e': ((0, 0, 0, 0, 0, 0, 2, 0, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.90036900369,
       1.0),
 'efforts': ((0, 0, 0, 0, 0, 0, 5, 0, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.90036900369,
             1.0),
 'elem': ((0, 0, 0, 5, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'encoding': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.89852398524,
              0.997950819672),
 'ensure_ascii': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
                  1,
                  0.0,
                  0.0,
                  0.1,
                  0.90036900369,
                  1.0),
 'exc': ((0, 2, 0, 3, 0, 0, 0, 0, 0, 2),
         3,
         0.47619047619,
         0.402427638102,
         0.297113699588,
         0.70110701107,
         0.77868852459),
 'exit': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'failed': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 4),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'failures': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 3),
              2,
              0.236237384174,
              0.142229077467,
              0.186602540378,
              0.79889298893,
              0.887295081967),
 'field': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.89852398524,
           0.997950819672),
 'findtext': ((0, 0, 0, 0, 2, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 'flags': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'float': ((0, 3, 3, 5, 4, 2, 4, 1, 0, 0),
           7,
           0.730660775233,
           0.98085559666,
           0.667083087393,
           0.365481382087,
           0.405923994039),
 'floats': ((0, 0, 0, 1, 3, 0, 0, 0, 0, 0),
            2,
            0.236237384174,
            0.142229077467,
            0.186602540378,
            0.80073800738,
            0.889344262295),
 'fromstring': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.90036900369,
                1.0),
 'get': ((0, 0, 0, 1, 4, 0, 0, 0, 0, 0),
         2,
         0.197227028081,
         0.137855776673,
         0.18,
         0.80073800738,
         0.889344262295),
 'group': ((0, 3, 8, 0, 0, 0, 0, 0, 0, 0),
           2,
           0.252184080045,
           0.262622656272,
           0.189072354283,
           0.80073800738,
           0.889344262295),
 'help': ((0, 0, 0, 0, 0, 0, 0, 0, 3, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'high': ((0, 0, 0, 0, 3, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'indent': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'int': ((2, 3, 5, 0, 0, 0, 1, 3, 0, 0),
         5,
         0.598754772706,
         0.686249631494,
         0.470308671331,
         0.528202424881,
         0.586651053864),
 'isfinite': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.90036900369,
              1.0),
 'iter': ((0, 0, 0, 2, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'json': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 4),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'len': ((0, 0, 0, 0, 0, 0, 1, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.90036900369,
         1.0),
 'list': ((2, 0, 0, 2, 0, 0, 2, 2, 0, 0),
          4,
          0.591751709536,
          0.534405043667,
          0.4,
          0.59963099631,
          0.665983606557),
 'low': ((0, 0, 0, 0, 3, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.90036900369,
         1.0),
 'main': ((0, 0, 0, 0, 0, 0, 0, 1, 0, 1),
          2,
          0.333333333333,
          0.100343331888,
          0.2,
          0.80073800738,
          0.889344262295),
 'match': ((0, 3, 0, 0, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'math': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'name': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.89852398524,
          0.997950819672),
 'object': ((0, 1, 2, 0, 0, 0, 0, 0, 0, 0),
            2,
            0.288541751396,
            0.137669402465,
            0.194280904158,
            0.80073800738,
            0.889344262295),
 'overrides': ((0, 0, 0, 0, 4, 1, 0, 0, 1, 1),
               4,
               0.434555138712,
               0.367241696004,
               0.357142857143,
               0.59963099631,
               0.665983606557),
 'parent': ((0, 0, 0, 0, 0, 0, 0, 0, 2, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'parse_args': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.90036900369,
                1.0),
 'parse_readme': ((0, 1, 0, 0, 0, 1, 0, 0, 0, 0),
                  2,
                  0.333333333333,
                  0.100343331888,
                  0.2,
                  0.79889298893,
                  0.887295081967),
 'parse_run_sh': ((0, 1, 0, 0, 0, 1, 0, 0, 0, 0),
                  2,
                  0.333333333333,
                  0.100343331888,
                  0.2,
                  0.79889298893,
                  0.887295081967),
 'parse_runbook': ((0, 0, 1, 0, 0, 1, 0, 0, 0, 0),
                   2,
                   0.333333333333,
                   0.100343331888,
                   0.2,
                   0.79889298893,
                   0.887295081967),
 'parse_world': ((0, 0, 1, 0, 0, 1, 0, 0, 0, 0),
                 2,
                 0.333333333333,
                 0.100343331888,
                 0.2,
                 0.79889298893,
                 0.887295081967),
 'parser': ((0, 0, 0, 0, 0, 0, 0, 1, 8, 0),
            2,
            0.116528856157,
            0.111196788122,
            0.162853936105,
            0.80073800738,
            0.889344262295),
 'path': ((3, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.89852398524,
          0.997950819672),
 'pattern': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.90036900369,
             1.0),
 'plugin': ((0, 0, 0, 1, 3, 0, 0, 0, 0, 0),
            2,
            0.236237384174,
            0.142229077467,
            0.186602540378,
            0.80073800738,
            0.889344262295),
 'print': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 5),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'property': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
              1,
              0.0,
              0.0,
              0.1,
              0.89852398524,
              0.997950819672),
 're': ((0, 2, 1, 0, 0, 0, 0, 0, 0, 0),
        2,
        0.288541751396,
        0.137669402465,
        0.194280904158,
        0.80073800738,
        0.889344262295),
 'read_text': ((2, 0, 0, 0, 0, 4, 0, 0, 0, 0),
               2,
               0.288541751396,
               0.224529124637,
               0.194280904158,
               0.79704797048,
               0.885245901639),
 'readme': ((0, 0, 0, 0, 1, 1, 0, 0, 1, 0),
            3,
            0.490824922783,
            0.234183003006,
            0.3,
            0.69926199262,
            0.776639344262),
 'report': ((0, 0, 0, 0, 1, 5, 6, 6, 0, 9),
            5,
            0.597864259879,
            0.855761237476,
            0.459219562981,
            0.562593959273,
            0.624848208865),
 'resolve': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
             1,
             0.0,
             0.0,
             0.1,
             0.90036900369,
             1.0),
 'root': ((0, 0, 1, 2, 4, 1, 0, 0, 0, 1),
          5,
          0.547905347565,
          0.522834573796,
          0.457134840264,
          0.5,
          0.555327868852),
 'run_checks': ((0, 0, 0, 0, 1, 0, 0, 0, 0, 1),
                2,
                0.333333333333,
                0.100343331888,
                0.2,
                0.80073800738,
                0.889344262295),
 'run_sh': ((0, 0, 0, 0, 1, 1, 0, 0, 1, 0),
            3,
            0.490824922783,
            0.234183003006,
            0.3,
            0.69926199262,
            0.776639344262),
 'runbook': ((0, 0, 0, 0, 1, 1, 0, 0, 1, 0),
             3,
             0.490824922783,
             0.234183003006,
             0.3,
             0.69926199262,
             0.776639344262),
 's': ((0, 0, 0, 0, 0, 0, 0, 2, 0, 0),
       1,
       0.0,
       0.0,
       0.1,
       0.90036900369,
       1.0),
 'sdf': ((0, 0, 0, 0, 0, 2, 2, 1, 0, 0),
         3,
         0.462516150113,
         0.32328491545,
         0.29313708499,
         0.69926199262,
         0.776639344262),
 'sdf_seeds': ((0, 0, 0, 0, 0, 0, 0, 5, 0, 0),
               1,
               0.0,
               0.0,
               0.1,
               0.90036900369,
               1.0),
 'search': ((0, 1, 0, 0, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'search_one': ((0, 4, 5, 0, 0, 0, 0, 0, 0, 0),
                2,
                0.328208994548,
                0.313190974578,
                0.199380799,
                0.80073800738,
                0.889344262295),
 'seed': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'seed_default': ((0, 0, 0, 0, 0, 1, 0, 7, 0, 0),
                  2,
                  0.129974457591,
                  0.117378631215,
                  0.166143782777,
                  0.79889298893,
                  0.887295081967),
 'seed_values': ((0, 0, 0, 0, 2, 0, 0, 0, 0, 0),
                 1,
                 0.0,
                 0.0,
                 0.1,
                 0.90036900369,
                 1.0),
 'seeds_match': ((0, 0, 6, 0, 0, 0, 0, 0, 0, 0),
                 1,
                 0.0,
                 0.0,
                 0.1,
                 0.90036900369,
                 1.0),
 'self': ((6, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.89852398524,
          0.997950819672),
 'set': ((0, 0, 0, 0, 0, 0, 1, 1, 0, 0),
         2,
         0.333333333333,
         0.100343331888,
         0.2,
         0.80073800738,
         0.889344262295),
 'sorted': ((0, 0, 0, 0, 0, 0, 0, 3, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'splitlines': ((0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
                1,
                0.0,
                0.0,
                0.1,
                0.90036900369,
                1.0),
 'status': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.89852398524,
            0.997950819672),
 'str': ((6, 7, 4, 1, 1, 0, 0, 1, 0, 1),
         7,
         0.608286899071,
         0.804288674686,
         0.586211304967,
         0.508785802144,
         0.565085870414),
 'strict': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'strip': ((0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'suction': ((0, 0, 2, 0, 0, 0, 5, 0, 0, 0),
             2,
             0.260753585892,
             0.220362344364,
             0.190350790291,
             0.80073800738,
             0.889344262295),
 'sum': ((2, 0, 0, 0, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.89852398524,
         0.997950819672),
 'sys': ((0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
         1,
         0.0,
         0.0,
         0.1,
         0.90036900369,
         1.0),
 'tag': ((0, 0, 0, 5, 0, 0, 0, 0, 0, 0),
         1,
         0.0,
         0.0,
         0.1,
         0.90036900369,
         1.0),
 'text': ((0, 7, 7, 5, 0, 0, 0, 0, 0, 0),
          3,
          0.48282796586,
          0.617417999984,
          0.298233258592,
          0.70110701107,
          0.77868852459),
 'torque': ((0, 0, 2, 0, 0, 0, 4, 0, 0, 0),
            2,
            0.288541751396,
            0.224529124637,
            0.194280904158,
            0.80073800738,
            0.889344262295),
 'track_bounds': ((0, 0, 0, 1, 2, 0, 0, 0, 0, 0),
                  2,
                  0.288541751396,
                  0.137669402465,
                  0.194280904158,
                  0.80073800738,
                  0.889344262295),
 'tuple': ((0, 1, 0, 1, 0, 0, 0, 0, 0, 0),
           2,
           0.333333333333,
           0.100343331888,
           0.2,
           0.80073800738,
           0.889344262295),
 'type': ((0, 0, 0, 0, 0, 0, 0, 0, 5, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'value': ((0, 0, 0, 3, 0, 0, 0, 0, 0, 0),
           1,
           0.0,
           0.0,
           0.1,
           0.90036900369,
           1.0),
 'values': ((0, 0, 0, 3, 0, 0, 0, 0, 0, 0),
            1,
            0.0,
            0.0,
            0.1,
            0.90036900369,
            1.0),
 'warnings': ((1, 0, 0, 0, 0, 0, 0, 0, 0, 3),
              2,
              0.236237384174,
              0.142229077467,
              0.186602540378,
              0.79889298893,
              0.887295081967),
 'what': ((0, 2, 0, 0, 0, 0, 0, 0, 0, 0),
          1,
          0.0,
          0.0,
          0.1,
          0.90036900369,
          1.0),
 'world': ((0, 0, 0, 0, 1, 1, 0, 0, 1, 0),
           3,
           0.490824922783,
           0.234183003006,
           0.3,
           0.69926199262,
           0.776639344262)}
EXPECTED_AGGREGATE = (69,
 (2.188405797101, 2.0, 1.0, 7.0),
 (0.235567548508, 0.252184080045, 0.0, 0.730660775233),
 (0.198696927409, 0.137855776673, 0.0, 0.98085559666),
 (0.208791566369, 0.189072354283, 0.1, 0.667083087393),
 (0.786945347375, 0.80073800738, 0.365481382087, 0.90036900369),
 (0.874025365322, 0.889344262295, 0.405923994039, 1.0),
 [(26,
   ['add_argument',
    'belt_default',
    'book_seeds',
    'bounds',
    'caps',
    'check',
    'default',
    'defaults',
    'efforts',
    'elem',
    'failed',
    'help',
    'high',
    'json',
    'low',
    'match',
    'path',
    'print',
    'sdf_seeds',
    'seeds_match',
    'self',
    'sorted',
    'tag',
    'type',
    'value',
    'values']),
  (33,
   ['Path',
    'Report',
    'TOL',
    'all',
    'args',
    'book',
    'c',
    'checks',
    'close',
    'doc',
    'doc_seeds',
    'exc',
    'failures',
    'floats',
    'get',
    'group',
    'object',
    'parser',
    'plugin',
    're',
    'read_text',
    'readme',
    'run_sh',
    'runbook',
    'sdf',
    'search_one',
    'seed_default',
    'suction',
    'text',
    'torque',
    'track_bounds',
    'warnings',
    'world']),
  (8,
   ['ParseError',
    'add',
    'dict',
    'int',
    'list',
    'overrides',
    'report',
    'root']),
  (2, ['float', 'str']),
  (0, [])],
 [(34,
   ['add_argument',
    'belt_default',
    'book_seeds',
    'bounds',
    'caps',
    'check',
    'default',
    'defaults',
    'doc_seeds',
    'efforts',
    'elem',
    'failed',
    'failures',
    'floats',
    'get',
    'help',
    'high',
    'json',
    'low',
    'match',
    'parser',
    'path',
    'plugin',
    'print',
    'sdf_seeds',
    'seed_default',
    'seeds_match',
    'self',
    'sorted',
    'tag',
    'type',
    'value',
    'values',
    'warnings']),
  (27,
   ['ParseError',
    'Path',
    'Report',
    'TOL',
    'all',
    'args',
    'book',
    'c',
    'checks',
    'close',
    'doc',
    'exc',
    'group',
    'object',
    'overrides',
    're',
    'read_text',
    'readme',
    'run_sh',
    'runbook',
    'sdf',
    'search_one',
    'suction',
    'text',
    'torque',
    'track_bounds',
    'world']),
  (8, ['add', 'dict', 'float', 'int', 'list', 'report', 'root', 'str']),
  (0, [])],
 [(0, []),
  (1, ['float']),
  (9,
   ['ParseError',
    'add',
    'dict',
    'int',
    'list',
    'overrides',
    'report',
    'root',
    'str']),
  (59,
   ['Path',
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
    'json',
    'low',
    'match',
    'object',
    'parser',
    'path',
    'plugin',
    'print',
    're',
    'read_text',
    'readme',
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
    'text',
    'torque',
    'track_bounds',
    'type',
    'value',
    'values',
    'warnings',
    'world'])],
 [('float',
   22,
   7,
   0.730660775233,
   0.98085559666,
   0.667083087393,
   0.365481382087,
   0.405923994039),
  ('str',
   21,
   7,
   0.608286899071,
   0.804288674686,
   0.586211304967,
   0.508785802144,
   0.565085870414),
  ('int',
   14,
   5,
   0.598754772706,
   0.686249631494,
   0.470308671331,
   0.528202424881,
   0.586651053864),
  ('report',
   27,
   5,
   0.597864259879,
   0.855761237476,
   0.459219562981,
   0.562593959273,
   0.624848208865),
  ('list',
   8,
   4,
   0.591751709536,
   0.534405043667,
   0.4,
   0.59963099631,
   0.665983606557),
  ('dict',
   5,
   4,
   0.5527864045,
   0.38638111555,
   0.389705627485,
   0.59963099631,
   0.665983606557),
  ('root',
   9,
   5,
   0.547905347565,
   0.522834573796,
   0.457134840264,
   0.5,
   0.555327868852),
  ('add',
   17,
   4,
   0.527373694385,
   0.648906393419,
   0.369130315857,
   0.640438463208,
   0.711306653809),
  ('readme',
   3,
   3,
   0.490824922783,
   0.234183003006,
   0.3,
   0.69926199262,
   0.776639344262),
  ('run_sh',
   3,
   3,
   0.490824922783,
   0.234183003006,
   0.3,
   0.69926199262,
   0.776639344262)],
 [('book_seeds', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('bounds', 6, 1, 0.0, 0.0, 0.1, 0.89852398524, 0.997950819672),
  ('defaults', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('help', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('high', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('low', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('match', 3, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('path', 3, 1, 0.0, 0.0, 0.1, 0.89852398524, 0.997950819672),
  ('seeds_match', 6, 1, 0.0, 0.0, 0.1, 0.90036900369, 1.0),
  ('self', 6, 1, 0.0, 0.0, 0.1, 0.89852398524, 0.997950819672)],
 [('add_argument', 7, 1, 0.0, 1.0),
  ('book_seeds', 3, 1, 0.0, 1.0),
  ('caps', 5, 1, 0.0, 1.0),
  ('check', 4, 1, 0.0, 1.0),
  ('default', 5, 1, 0.0, 1.0),
  ('defaults', 3, 1, 0.0, 1.0),
  ('efforts', 5, 1, 0.0, 1.0),
  ('elem', 5, 1, 0.0, 1.0),
  ('failed', 4, 1, 0.0, 1.0),
  ('help', 3, 1, 0.0, 1.0)],
 [('float', 22, 7, 0.730660775233, 0.405923994039),
  ('root', 9, 5, 0.547905347565, 0.555327868852),
  ('str', 21, 7, 0.608286899071, 0.565085870414),
  ('int', 14, 5, 0.598754772706, 0.586651053864),
  ('report', 27, 5, 0.597864259879, 0.624848208865),
  ('ParseError', 9, 4, 0.439527927762, 0.665983606557),
  ('dict', 5, 4, 0.5527864045, 0.665983606557),
  ('list', 8, 4, 0.591751709536, 0.665983606557),
  ('overrides', 7, 4, 0.434555138712, 0.665983606557),
  ('add', 17, 4, 0.527373694385, 0.711306653809)])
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
            r"config_check identifier-dispersion",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-dispersion", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_dispersion_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_dispersion_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_dispersion_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert all(freq[x] == EXPECTED_MIN_FREQUENCY
               for x in EXPECTED_MIN_SORTED)


def test_config_check_identifier_dispersion_segments_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["segments"] == EXPECTED_SEGMENTS
    assert len(EXPECTED_SEGMENTS) == 10
    assert sum(seg[0] for seg in EXPECTED_SEGMENTS) == \
        EXPECTED_TOTAL


def test_config_check_identifier_dispersion_segment_ids():
    for size, distinct_count, top5 in EXPECTED_SEGMENTS:
        assert 0 < distinct_count <= size
        assert len(top5) == min(5, distinct_count)
        assert top5 == sorted(
            top5, key=lambda kv: (-kv[1], kv[0]))
        assert all(0 < f <= size for _, f in top5)


def test_config_check_identifier_dispersion_classes_exact():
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


def test_config_check_identifier_dispersion_detail_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["detail"] == EXPECTED_DETAIL
    assert len(EXPECTED_DETAIL) == EXPECTED_DISTINCT


def test_config_check_identifier_dispersion_detail_ids():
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


def test_config_check_identifier_dispersion_aggregate_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_config_check_identifier_dispersion_aggregate_ids():
    count = EXPECTED_AGGREGATE[0]
    assert count == len(EXPECTED_ELIGIBLE)
    for bands in EXPECTED_AGGREGATE[7:10]:
        assert sum(band[0] for band in bands) == count
        merged = sorted(x for _, band in bands for x in band)
        assert merged == EXPECTED_ELIGIBLE
    for ranked in EXPECTED_AGGREGATE[10:]:
        assert len(ranked) == min(10, count)


def test_config_check_identifier_dispersion_summary_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY


def test_config_check_identifier_dispersion_bands_exact():
    profile = dispersion_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in
            EXPECTED_BANDS.items()} == \
        EXPECTED_BAND_COUNTS


def test_config_check_identifier_dispersion_shares_exact():
    assert top_shares(identifier_stream()) == \
        EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= \
        EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_dispersion_top10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_TOP10


def test_config_check_identifier_dispersion_bottom10_exact():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))[:10]
    assert [(i + 1, x, f)
            for i, (x, f) in enumerate(ranked)] == \
        EXPECTED_BOTTOM10


def test_config_check_identifier_dispersion_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_dispersion_probes():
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


def test_config_check_identifier_dispersion_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
