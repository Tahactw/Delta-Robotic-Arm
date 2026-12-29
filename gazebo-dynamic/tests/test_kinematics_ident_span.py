"""Identifier-span parity for kinematics.py (Issue #5240, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std. Positions 0-based in sequence.
Per distinct identifier: [id, sorted positions, first, last, span=last-first,
normalized span span/(N-1) (0.0 if N<=1), coverage (span+1)/N (0.0 if N==0),
density f_i/(span+1), midpoint (first+last)/2, normalized midpoint
midpoint/(N-1) (0.0 if N<=1), head gap first, tail gap (N-1)-last (0 if N==0)].
Singletons f_i==1, exactly-two f_i==2, span-eligible f_i>=2 lists+counts.
Aggregate eligible: [count, mean/median/min/max of span, normalized span,
coverage, density, normalized midpoint]; normalized-span bands <0.25,
[0.25,0.5), [0.5,0.75), >=0.75 lists+counts; density bands ==1.0, [0.5,1.0),
[0.1,0.5), <0.1 lists+counts; top/bottom-10 eligible by span (id asc tie)
[id,f_i,first,last,span,normalized span]; top/bottom-10 by density
[id,f_i,span,density].
Head/tail over all distinct: mean/median/min/max head gap and tail gap;
first-decile (first<ceil(N/10)) and last-decile (last>=N-ceil(N/10)) lists,
counts, intersection; touching position 0 / N-1 lists.
Lists f_i>mu, f_i==mu, f_i<mu. Floats rounded to 12dp.
Code-only divergence pinned: no identifier-span anchors in Markdown.
"""
import ast
import collections
import math
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"


def _identifiers():
    tree = ast.parse(TARGET.read_text(encoding="utf-8"))
    out = []
    for idx, node in enumerate(ast.walk(tree)):
        value = None
        if isinstance(node, ast.Name):
            value = node.id
        elif isinstance(node, ast.arg):
            value = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            value = node.name
        elif isinstance(node, ast.Attribute):
            value = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            value = node.arg
        if value is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, value))
    return [v for _, _, _, v in sorted(out)]

def _profile(seq, freq):
    total = len(seq); n = len(freq)
    def r(x):
        v = round(x, 12); return 0.0 if v == 0 else v
    def q50(vals):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * 0.5
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q50(vals)), r(min(vals)), r(max(vals))]
    positions = {}
    for i, x in enumerate(seq): positions.setdefault(x, []).append(i)
    per_id = []
    for x in sorted(positions):
        pos = positions[x]; first, last = pos[0], pos[-1]; span = last - first
        nspan = span / (total - 1) if total > 1 else 0.0
        cov = (span + 1) / total if total else 0.0
        dens = freq[x] / (span + 1)
        mid = (first + last) / 2
        nmid = mid / (total - 1) if total > 1 else 0.0
        head = first; tail = (total - 1) - last if total else 0
        per_id.append([x, pos, first, last, span, r(nspan), r(cov), r(dens),
                       r(mid), r(nmid), head, tail])
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 2)
    elig = [p for p in per_id if freq[p[0]] >= 2]
    # indices: 0 id,4 span,5 nspan,6 cov,7 dens,9 nmid
    agg = [len(elig), agg4([p[4] for p in elig]), agg4([p[5] for p in elig]),
           agg4([p[6] for p in elig]), agg4([p[7] for p in elig]),
           agg4([p[9] for p in elig])]
    span_bands = [sorted(p[0] for p in elig if p[5] < 0.25),
                  sorted(p[0] for p in elig if 0.25 <= p[5] < 0.5),
                  sorted(p[0] for p in elig if 0.5 <= p[5] < 0.75),
                  sorted(p[0] for p in elig if p[5] >= 0.75)]
    dens_bands = [sorted(p[0] for p in elig if p[7] == 1.0),
                  sorted(p[0] for p in elig if 0.5 <= p[7] < 1.0),
                  sorted(p[0] for p in elig if 0.1 <= p[7] < 0.5),
                  sorted(p[0] for p in elig if p[7] < 0.1)]
    def span_row(p): return [p[0], freq[p[0]], p[2], p[3], p[4], p[5]]
    def dens_row(p): return [p[0], freq[p[0]], p[4], p[7]]
    top_span = [span_row(p) for p in sorted(elig, key=lambda p: (-p[4], p[0]))[:10]]
    bot_span = [span_row(p) for p in sorted(elig, key=lambda p: (p[4], p[0]))[:10]]
    top_dens = [dens_row(p) for p in sorted(elig, key=lambda p: (-p[7], p[0]))[:10]]
    bot_dens = [dens_row(p) for p in sorted(elig, key=lambda p: (p[7], p[0]))[:10]]
    head_agg = agg4([p[10] for p in per_id]); tail_agg = agg4([p[11] for p in per_id])
    dec = math.ceil(total / 10) if total else 0
    first_dec = sorted(p[0] for p in per_id if p[2] < dec)
    last_dec = sorted(p[0] for p in per_id if total and p[3] >= total - dec)
    both_dec = sorted(set(first_dec) & set(last_dec))
    touch_first = sorted(p[0] for p in per_id if p[2] == 0)
    touch_last = sorted(p[0] for p in per_id if total and p[3] == total - 1)
    head_tail = [head_agg, tail_agg, first_dec, last_dec, both_dec,
                 [len(first_dec), len(last_dec), len(both_dec)],
                 touch_first, touch_last]
    if n == 0 or total == 0:
        return (per_id, singletons, exactly_two, eligible_ids,
                [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, span_bands, [len(x) for x in span_bands],
                dens_bands, [len(x) for x in dens_bands],
                top_span, bot_span, top_dens, bot_dens, head_tail,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return (per_id, singletons, exactly_two, eligible_ids,
            [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, span_bands, [len(x) for x in span_bands],
            dens_bands, [len(x) for x in dens_bands],
            top_span, bot_span, top_dens, bot_dens, head_tail,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


class TestKinematicsIdentSpan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.per_id, cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.elig_counts, cls.agg, cls.span_bands, cls.span_band_counts,
         cls.dens_bands, cls.dens_band_counts, cls.top_span, cls.bot_span,
         cls.top_dens, cls.bot_dens, cls.head_tail, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.ids, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 26)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['np'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])

    def test_span_profile(self):
        self.assertEqual(self.per_id, [['A', [43, 48, 186, 200], 43, 200, 157, 0.785, 0.786069651741, 0.025316455696, 121.5, 0.6075, 43, 0], ['L1', [2, 79, 83, 142], 2, 142, 140, 0.7, 0.701492537313, 0.028368794326, 72.0, 0.36, 2, 58], ['L2', [3, 69, 76], 3, 76, 73, 0.365, 0.36815920398, 0.040540540541, 39.5, 0.1975, 3, 124], ['L2e', [72, 82], 72, 82, 10, 0.05, 0.054726368159, 0.181818181818, 77.0, 0.385, 72, 118], ['PHIS', [5, 27, 176], 5, 176, 171, 0.855, 0.855721393035, 0.017441860465, 90.5, 0.4525, 5, 24], ['Rb', [0, 38], 0, 38, 38, 0.19, 0.194029850746, 0.051282051282, 19.0, 0.095, 0, 162], ['Rp', [1, 45, 190], 1, 190, 189, 0.945, 0.945273631841, 0.015789473684, 95.5, 0.4775, 1, 10], ['S', [37, 49, 141], 37, 141, 104, 0.52, 0.522388059701, 0.028571428571, 89.0, 0.445, 37, 59], ['ValueError', [22, 70, 88, 94, 157], 22, 157, 135, 0.675, 0.676616915423, 0.036764705882, 89.5, 0.4475, 22, 43], ['ZB', [4, 42], 4, 42, 38, 0.19, 0.194029850746, 0.051282051282, 23.0, 0.115, 4, 158], ['__name__', [161], 161, 161, 0, 0.0, 0.004975124378, 1.0, 161.0, 0.805, 161, 39], ['a', [128, 138, 143], 128, 143, 15, 0.075, 0.07960199005, 0.1875, 135.5, 0.6775, 128, 57], ['abs', [67], 67, 67, 0, 0.0, 0.004975124378, 1.0, 67.0, 0.335, 67, 133], ['all', [17, 152], 17, 152, 135, 0.675, 0.676616915423, 0.014705882353, 84.5, 0.4225, 17, 48], ['append', [133, 139], 133, 139, 6, 0.03, 0.034825870647, 0.285714285714, 136.0, 0.68, 133, 61], ['arctan2', [135], 135, 135, 0, 0.0, 0.004975124378, 1.0, 135.0, 0.675, 135, 65], ['array', [29, 40, 56, 105, 112, 146, 149, 178, 187], 29, 187, 158, 0.79, 0.791044776119, 0.056603773585, 108.0, 0.54, 29, 13], ['asarray', [11], 11, 11, 0, 0.0, 0.004975124378, 1.0, 11.0, 0.055, 11, 189], ['b', [131, 137, 145], 131, 145, 14, 0.07, 0.074626865672, 0.2, 138.0, 0.69, 131, 55], ['base', [103, 118, 120], 103, 120, 17, 0.085, 0.089552238806, 0.166666666667, 111.5, 0.5575, 103, 80], ['c', [78, 92, 104], 78, 104, 26, 0.13, 0.134328358209, 0.111111111111, 91.0, 0.455, 78, 96], ['cands', [117, 124], 117, 124, 7, 0.035, 0.039800995025, 0.25, 120.5, 0.6025, 117, 76], ['cos', [31, 61, 180], 31, 180, 149, 0.745, 0.746268656716, 0.02, 105.5, 0.5275, 31, 20], ['d', [47, 52, 54, 65], 47, 65, 18, 0.09, 0.094527363184, 0.210526315789, 56.0, 0.28, 47, 135], ['deg2rad', [6], 6, 6, 0, 0.0, 0.004975124378, 1.0, 6.0, 0.03, 6, 194], ['dt', [64, 68, 77], 64, 77, 13, 0.065, 0.069651741294, 0.214285714286, 70.5, 0.3525, 64, 123], ['du', [50, 80, 85, 107, 115], 50, 115, 65, 0.325, 0.328358208955, 0.075757575758, 82.5, 0.4125, 50, 85], ['dz', [51, 81, 86, 108, 114], 51, 114, 63, 0.315, 0.318407960199, 0.078125, 82.5, 0.4125, 51, 86], ['e', [122, 130, 164, 198], 122, 198, 76, 0.38, 0.383084577114, 0.051948051948, 160.0, 0.8, 122, 2], ['elbows', [25, 140, 160], 25, 160, 135, 0.675, 0.676616915423, 0.022058823529, 92.5, 0.4625, 25, 40], ['enumerate', [175], 175, 175, 0, 0.0, 0.004975124378, 1.0, 175.0, 0.875, 175, 25], ['float', [14], 14, 14, 0, 0.0, 0.004975124378, 1.0, 14.0, 0.07, 14, 186], ['h', [99, 111], 99, 111, 12, 0.06, 0.064676616915, 0.153846153846, 105.0, 0.525, 99, 89], ['h2', [90, 93, 96, 98, 102], 90, 102, 12, 0.06, 0.064676616915, 0.384615384615, 96.0, 0.48, 90, 98], ['i', [173, 193, 199], 173, 199, 26, 0.13, 0.134328358209, 0.111111111111, 186.0, 0.93, 173, 1], ['ik', [8, 165], 8, 165, 157, 0.785, 0.786069651741, 0.012658227848, 86.5, 0.4325, 8, 35], ['isfinite', [19, 154], 19, 154, 135, 0.675, 0.676616915423, 0.014705882353, 86.5, 0.4325, 19, 46], ['key', [125], 125, 125, 0, 0.0, 0.004975124378, 1.0, 125.0, 0.625, 125, 75], ['linalg', [196], 196, 196, 0, 0.0, 0.004975124378, 1.0, 196.0, 0.98, 196, 4], ['max', [75, 97, 123], 75, 123, 48, 0.24, 0.243781094527, 0.061224489796, 99.0, 0.495, 75, 77], ['negb', [129, 132], 129, 132, 3, 0.015, 0.019900497512, 0.5, 130.5, 0.6525, 129, 68], ['norm', [195], 195, 195, 0, 0.0, 0.004975124378, 1.0, 195.0, 0.975, 195, 5], ['np', [7, 12, 18, 20, 30, 32, 35, 41, 57, 59, 62, 74, 101, 106, 113, 136, 147, 150, 153, 155, 171, 179, 181, 184, 188, 197], 7, 197, 190, 0.95, 0.950248756219, 0.13612565445, 102.0, 0.51, 7, 3], ['p', [9, 10, 13, 16, 21, 23, 44, 71, 89, 95, 158, 162, 166, 168, 189], 9, 189, 180, 0.9, 0.900497512438, 0.082872928177, 99.0, 0.495, 9, 11], ['perp', [110, 119, 121], 110, 121, 11, 0.055, 0.059701492537, 0.25, 115.5, 0.5775, 110, 79], ['phi', [26, 33, 36, 60, 63, 174, 182, 185], 26, 185, 159, 0.795, 0.796019900498, 0.05, 105.5, 0.5275, 26, 15], ['print', [167, 192], 167, 192, 25, 0.125, 0.129353233831, 0.076923076923, 179.5, 0.8975, 167, 8], ['q', [163, 172], 163, 172, 9, 0.045, 0.049751243781, 0.2, 167.5, 0.8375, 163, 28], ['qs', [24, 134, 148, 151, 156, 159], 24, 159, 135, 0.675, 0.676616915423, 0.044117647059, 91.5, 0.4575, 24, 41], ['r2', [84, 87, 91, 109, 116], 84, 116, 32, 0.16, 0.164179104478, 0.151515151515, 100.0, 0.5, 84, 84], ['rad2deg', [170], 170, 170, 0, 0.0, 0.004975124378, 1.0, 170.0, 0.85, 170, 30], ['round', [169, 194], 169, 194, 25, 0.125, 0.129353233831, 0.076923076923, 181.5, 0.9075, 169, 6], ['shape', [15], 15, 15, 0, 0.0, 0.004975124378, 1.0, 15.0, 0.075, 15, 185], ['sin', [34, 58, 183], 34, 183, 149, 0.745, 0.746268656716, 0.02, 108.5, 0.5425, 34, 17], ['sqrt', [73, 100], 73, 100, 27, 0.135, 0.139303482587, 0.071428571429, 86.5, 0.4325, 73, 100], ['t', [55, 66], 55, 66, 11, 0.055, 0.059701492537, 0.166666666667, 60.5, 0.3025, 55, 134], ['u', [28, 39, 46, 53, 144, 177, 191], 28, 191, 163, 0.815, 0.81592039801, 0.042682926829, 109.5, 0.5475, 28, 9], ['v', [126, 127], 126, 127, 1, 0.005, 0.009950248756, 1.0, 126.5, 0.6325, 126, 73]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ValueError', 'ZB', 'a', 'all', 'append', 'array', 'b', 'base', 'c', 'cands', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h', 'h2', 'i', 'ik', 'isfinite', 'max', 'negb', 'np', 'p', 'perp', 'phi', 'print', 'q', 'qs', 'r2', 'round', 'sin', 'sqrt', 't', 'u', 'v'])
        self.assertEqual(self.elig_counts, [12, 16, 46])
        self.assertEqual(self.agg, [46, [75.260869565217, 43.0, 1, 190], [0.376304347826, 0.215, 0.005, 0.95], [0.37940731127, 0.218905472637, 0.009950248756, 0.950248756219], [0.131078167257, 0.076340326341, 0.012658227848, 1.0], [0.512391304348, 0.495, 0.095, 0.93]])
        self.assertEqual(self.span_bands, [['L2e', 'Rb', 'ZB', 'a', 'append', 'b', 'base', 'c', 'cands', 'd', 'dt', 'h', 'h2', 'i', 'max', 'negb', 'perp', 'print', 'q', 'r2', 'round', 'sqrt', 't', 'v'], ['L2', 'du', 'dz', 'e'], ['L1', 'S', 'ValueError', 'all', 'cos', 'elbows', 'isfinite', 'qs', 'sin'], ['A', 'PHIS', 'Rp', 'array', 'ik', 'np', 'p', 'phi', 'u']])
        self.assertEqual(self.span_band_counts, [24, 4, 9, 9])
        self.assertEqual(self.dens_bands, [['v'], ['negb'], ['L2e', 'a', 'append', 'b', 'base', 'c', 'cands', 'd', 'dt', 'h', 'h2', 'i', 'np', 'perp', 'q', 'r2', 't'], ['A', 'L1', 'L2', 'PHIS', 'Rb', 'Rp', 'S', 'ValueError', 'ZB', 'all', 'array', 'cos', 'du', 'dz', 'e', 'elbows', 'ik', 'isfinite', 'max', 'p', 'phi', 'print', 'qs', 'round', 'sin', 'sqrt', 'u']])
        self.assertEqual(self.dens_band_counts, [1, 1, 17, 27])
        self.assertEqual(self.top_span, [['np', 26, 7, 197, 190, 0.95], ['Rp', 3, 1, 190, 189, 0.945], ['p', 15, 9, 189, 180, 0.9], ['PHIS', 3, 5, 176, 171, 0.855], ['u', 7, 28, 191, 163, 0.815], ['phi', 8, 26, 185, 159, 0.795], ['array', 9, 29, 187, 158, 0.79], ['A', 4, 43, 200, 157, 0.785], ['ik', 2, 8, 165, 157, 0.785], ['cos', 3, 31, 180, 149, 0.745]])
        self.assertEqual(self.bot_span, [['v', 2, 126, 127, 1, 0.005], ['negb', 2, 129, 132, 3, 0.015], ['append', 2, 133, 139, 6, 0.03], ['cands', 2, 117, 124, 7, 0.035], ['q', 2, 163, 172, 9, 0.045], ['L2e', 2, 72, 82, 10, 0.05], ['perp', 3, 110, 121, 11, 0.055], ['t', 2, 55, 66, 11, 0.055], ['h', 2, 99, 111, 12, 0.06], ['h2', 5, 90, 102, 12, 0.06]])
        self.assertEqual(self.top_dens, [['v', 2, 1, 1.0], ['negb', 2, 3, 0.5], ['h2', 5, 12, 0.384615384615], ['append', 2, 6, 0.285714285714], ['cands', 2, 7, 0.25], ['perp', 3, 11, 0.25], ['dt', 3, 13, 0.214285714286], ['d', 4, 18, 0.210526315789], ['b', 3, 14, 0.2], ['q', 2, 9, 0.2]])
        self.assertEqual(self.bot_dens, [['ik', 2, 157, 0.012658227848], ['all', 2, 135, 0.014705882353], ['isfinite', 2, 135, 0.014705882353], ['Rp', 3, 189, 0.015789473684], ['PHIS', 3, 171, 0.017441860465], ['cos', 3, 149, 0.02], ['sin', 3, 149, 0.02], ['elbows', 3, 135, 0.022058823529], ['A', 4, 157, 0.025316455696], ['L1', 4, 140, 0.028368794326]])
        self.assertEqual(self.head_tail, [[73.327586206897, 59.5, 0.0, 196], [66.98275862069, 58.5, 0.0, 194], ['L1', 'L2', 'PHIS', 'Rb', 'Rp', 'ZB', 'all', 'asarray', 'deg2rad', 'float', 'ik', 'isfinite', 'np', 'p', 'shape'], ['A', 'Rp', 'array', 'cos', 'e', 'i', 'linalg', 'norm', 'np', 'p', 'phi', 'print', 'round', 'sin', 'u'], ['Rp', 'np', 'p'], [15, 15, 3], ['Rb'], ['A']])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_span_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-span" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
