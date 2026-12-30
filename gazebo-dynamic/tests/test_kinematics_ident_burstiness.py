"""Identifier-burstiness parity for kinematics.py (Issue #5210, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std. Positions 0-based in sequence.
Per identifier: sorted occurrence positions; gaps tau_j between successive
occurrences. Singletons f_i==1, exactly-two f_i==2, eligible f_i>=3 pinned.
Per eligible: [id, f_i, gap count, gaps, mean gap, type-7 median gap,
pop std gaps, CV sigma/mu (0.0 if mu==0), Goh-Barabasi
B=(sigma-mu)/(sigma+mu) (0.0 if denom 0), min gap, max gap, lag-1 Pearson
autocorrelation of gap pairs (0.0 if <2 pairs or zero pop std either side)].
Aggregate eligible: [count, mean/median/min/max B, mean CV, mean lag-1];
B bands <-0.5, [-0.5,0), [0,0.5], >0.5 lists+counts; top/bottom-10 by B
(id asc tie-break) with f_i,B. Pooled gaps (f_i>=2): [count, mean, median,
pop std, CV, pooled B, min, max] + full gap-value distribution.
Lists f_i>mu, f_i==mu, f_i<mu. Floats rounded to 12dp.
Code-only divergence pinned: no identifier-burstiness anchors in Markdown.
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
    positions = {}
    for i, x in enumerate(seq): positions.setdefault(x, []).append(i)
    pos_list = [[x, positions[x]] for x in sorted(positions)]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    eligible = []
    for x in eligible_ids:
        pos = positions[x]; gaps = [pos[j+1]-pos[j] for j in range(len(pos)-1)]
        mg = mean(gaps); sg = pstd(gaps, mg)
        cv = sg / mg if mg else 0.0
        b = (sg - mg) / (sg + mg) if (sg + mg) else 0.0
        pairs = list(zip(gaps[:-1], gaps[1:]))
        if len(pairs) < 2: ac = 0.0
        else:
            a = [p[0] for p in pairs]; c = [p[1] for p in pairs]
            ma, mc = mean(a), mean(c); sa, sc = pstd(a, ma), pstd(c, mc)
            ac = (sum((u-ma)*(v-mc) for u, v in pairs) / len(pairs)) / (sa*sc) if sa and sc else 0.0
        eligible.append([x, freq[x], len(gaps), gaps, r(mg), r(q50(gaps)), r(sg), r(cv), r(b), min(gaps), max(gaps), r(ac)])
    if eligible:
        bs = [e[8] for e in eligible]
        agg = [len(eligible), r(mean(bs)), r(q50(bs)), r(min(bs)), r(max(bs)),
               r(mean([e[7] for e in eligible])), r(mean([e[11] for e in eligible]))]
    else:
        agg = [0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    bands = [sorted(e[0] for e in eligible if e[8] < -0.5),
             sorted(e[0] for e in eligible if -0.5 <= e[8] < 0),
             sorted(e[0] for e in eligible if 0 <= e[8] <= 0.5),
             sorted(e[0] for e in eligible if e[8] > 0.5)]
    band_counts = [len(x) for x in bands]
    top_b = [[e[0], e[1], e[8]] for e in sorted(eligible, key=lambda e: (-e[8], e[0]))[:10]]
    bot_b = [[e[0], e[1], e[8]] for e in sorted(eligible, key=lambda e: (e[8], e[0]))[:10]]
    pooled_gaps = []
    for x, f in freq.items():
        if f >= 2:
            pos = positions[x]; pooled_gaps += [pos[j+1]-pos[j] for j in range(len(pos)-1)]
    if pooled_gaps:
        mg = mean(pooled_gaps); sg = pstd(pooled_gaps, mg)
        pooled = [len(pooled_gaps), r(mg), r(q50(pooled_gaps)), r(sg),
                  r(sg/mg if mg else 0.0), r((sg-mg)/(sg+mg) if (sg+mg) else 0.0),
                  min(pooled_gaps), max(pooled_gaps)]
    else:
        pooled = [0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0]
    gap_dist = [[k, v] for k, v in sorted(collections.Counter(pooled_gaps).items())]
    if n == 0 or total == 0:
        return (pos_list, singletons, exactly_two, eligible_ids, eligible, agg,
                bands, band_counts, top_b, bot_b, pooled, gap_dist,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return (pos_list, singletons, exactly_two, eligible_ids, eligible, agg,
            bands, band_counts, top_b, bot_b, pooled, gap_dist,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


class TestKinematicsIdentBurstiness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.pos_list, cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.eligible, cls.agg, cls.bands, cls.band_counts, cls.top_b,
         cls.bot_b, cls.pooled, cls.gap_dist, cls.mean, cls.median,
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

    def test_burstiness_profile(self):
        self.assertEqual(self.pos_list, [['A', [43, 48, 186, 200]], ['L1', [2, 79, 83, 142]], ['L2', [3, 69, 76]], ['L2e', [72, 82]], ['PHIS', [5, 27, 176]], ['Rb', [0, 38]], ['Rp', [1, 45, 190]], ['S', [37, 49, 141]], ['ValueError', [22, 70, 88, 94, 157]], ['ZB', [4, 42]], ['__name__', [161]], ['a', [128, 138, 143]], ['abs', [67]], ['all', [17, 152]], ['append', [133, 139]], ['arctan2', [135]], ['array', [29, 40, 56, 105, 112, 146, 149, 178, 187]], ['asarray', [11]], ['b', [131, 137, 145]], ['base', [103, 118, 120]], ['c', [78, 92, 104]], ['cands', [117, 124]], ['cos', [31, 61, 180]], ['d', [47, 52, 54, 65]], ['deg2rad', [6]], ['dt', [64, 68, 77]], ['du', [50, 80, 85, 107, 115]], ['dz', [51, 81, 86, 108, 114]], ['e', [122, 130, 164, 198]], ['elbows', [25, 140, 160]], ['enumerate', [175]], ['float', [14]], ['h', [99, 111]], ['h2', [90, 93, 96, 98, 102]], ['i', [173, 193, 199]], ['ik', [8, 165]], ['isfinite', [19, 154]], ['key', [125]], ['linalg', [196]], ['max', [75, 97, 123]], ['negb', [129, 132]], ['norm', [195]], ['np', [7, 12, 18, 20, 30, 32, 35, 41, 57, 59, 62, 74, 101, 106, 113, 136, 147, 150, 153, 155, 171, 179, 181, 184, 188, 197]], ['p', [9, 10, 13, 16, 21, 23, 44, 71, 89, 95, 158, 162, 166, 168, 189]], ['perp', [110, 119, 121]], ['phi', [26, 33, 36, 60, 63, 174, 182, 185]], ['print', [167, 192]], ['q', [163, 172]], ['qs', [24, 134, 148, 151, 156, 159]], ['r2', [84, 87, 91, 109, 116]], ['rad2deg', [170]], ['round', [169, 194]], ['shape', [15]], ['sin', [34, 58, 183]], ['sqrt', [73, 100]], ['t', [55, 66]], ['u', [28, 39, 46, 53, 144, 177, 191]], ['v', [126, 127]]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.eligible, [['A', 4, 3, [5, 138, 14], 52.333333333333, 14.0, 60.68680984274, 1.159620570243, 0.073911395568, 5, 138, -1.0], ['L1', 4, 3, [77, 4, 59], 46.666666666667, 59.0, 31.05192783423, 0.665398453591, -0.200913808757, 4, 77, -1.0], ['L2', 3, 2, [66, 7], 36.5, 36.5, 29.5, 0.808219178082, -0.106060606061, 7, 66, 0.0], ['PHIS', 3, 2, [22, 149], 85.5, 85.5, 63.5, 0.74269005848, -0.147651006711, 22, 149, 0.0], ['Rp', 3, 2, [44, 145], 94.5, 94.5, 50.5, 0.534391534392, -0.303448275862, 44, 145, 0.0], ['S', 3, 2, [12, 92], 52.0, 52.0, 40.0, 0.769230769231, -0.130434782609, 12, 92, 0.0], ['ValueError', 5, 4, [48, 18, 6, 63], 33.75, 33.0, 22.785686296445, 0.675131445821, -0.193936156467, 6, 63, -0.567622450766], ['a', 3, 2, [10, 5], 7.5, 7.5, 2.5, 0.333333333333, -0.5, 5, 10, 0.0], ['array', 9, 8, [11, 16, 49, 7, 34, 3, 29, 9], 19.75, 13.5, 14.972892172189, 0.758121122642, -0.137578050933, 3, 49, -0.675945858199], ['b', 3, 2, [6, 8], 7.0, 7.0, 1.0, 0.142857142857, -0.75, 6, 8, 0.0], ['base', 3, 2, [15, 2], 8.5, 8.5, 6.5, 0.764705882353, -0.133333333333, 2, 15, 0.0], ['c', 3, 2, [14, 12], 13.0, 13.0, 1.0, 0.076923076923, -0.857142857143, 12, 14, 0.0], ['cos', 3, 2, [30, 119], 74.5, 74.5, 44.5, 0.597315436242, -0.252100840336, 30, 119, 0.0], ['d', 4, 3, [5, 2, 11], 6.0, 5.0, 3.741657386774, 0.623609564462, -0.231823243578, 2, 11, -1.0], ['dt', 3, 2, [4, 9], 6.5, 6.5, 2.5, 0.384615384615, -0.444444444444, 4, 9, 0.0], ['du', 5, 4, [30, 5, 22, 8], 16.25, 15.0, 10.207227831297, 0.628137097311, -0.228397782535, 5, 30, -0.988379741446], ['dz', 5, 4, [30, 5, 22, 6], 15.75, 14.0, 10.638961415477, 0.675489613681, -0.193680929842, 5, 30, -0.964769062188], ['e', 4, 3, [8, 34, 34], 25.333333333333, 34.0, 12.256517540567, 0.483809902917, -0.347881555493, 8, 34, 0.0], ['elbows', 3, 2, [115, 20], 67.5, 67.5, 47.5, 0.703703703704, -0.173913043478, 20, 115, 0.0], ['h2', 5, 4, [3, 3, 2, 4], 3.0, 3.0, 0.707106781187, 0.235702260396, -0.618512860339, 2, 4, -0.866025403784], ['i', 3, 2, [20, 6], 13.0, 13.0, 7.0, 0.538461538462, -0.3, 6, 20, 0.0], ['max', 3, 2, [22, 26], 24.0, 24.0, 2.0, 0.083333333333, -0.846153846154, 22, 26, 0.0], ['np', 26, 25, [5, 6, 2, 10, 2, 3, 6, 16, 2, 3, 12, 27, 5, 7, 23, 11, 3, 3, 2, 16, 8, 2, 3, 4, 9], 7.6, 5.0, 6.596969000988, 0.868022236972, -0.070651066361, 2, 27, 0.06164689718], ['p', 15, 14, [1, 3, 3, 5, 2, 21, 27, 18, 6, 63, 4, 4, 2, 21], 12.857142857143, 4.5, 16.278193752279, 1.266081736288, 0.117419302238, 1, 63, -0.070400690105], ['perp', 3, 2, [9, 2], 5.5, 5.5, 3.5, 0.636363636364, -0.222222222222, 2, 9, 0.0], ['phi', 8, 7, [7, 3, 24, 3, 111, 8, 3], 22.714285714286, 7.0, 36.694547223237, 1.615483211086, 0.235322944715, 3, 111, -0.280750914481], ['qs', 6, 5, [110, 14, 3, 5, 3], 27.0, 5.0, 41.698920849346, 1.544404475902, 0.213961451907, 3, 110, 0.96884123694], ['r2', 5, 4, [3, 4, 18, 7], 8.0, 5.5, 5.958187643906, 0.744773455488, -0.146280620965, 3, 18, -0.25612889731], ['sin', 3, 2, [24, 125], 74.5, 74.5, 50.5, 0.677852348993, -0.192, 24, 125, 0.0], ['u', 7, 6, [11, 7, 7, 91, 33, 14], 27.166666666667, 12.5, 29.879852000228, 1.099871852769, 0.047560927414, 7, 91, -0.05918685046]])
        self.assertEqual(self.agg, [30, -0.234679510393, -0.193808543154, -0.857142857143, 0.235322944715, 0.694588445231, -0.223290724487])
        self.assertEqual(self.bands, [['b', 'c', 'h2', 'max'], ['L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'base', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'i', 'np', 'perp', 'r2', 'sin'], ['A', 'p', 'phi', 'qs', 'u'], []])
        self.assertEqual(self.band_counts, [4, 21, 5, 0])
        self.assertEqual(self.top_b, [['phi', 8, 0.235322944715], ['qs', 6, 0.213961451907], ['p', 15, 0.117419302238], ['A', 4, 0.073911395568], ['u', 7, 0.047560927414], ['np', 26, -0.070651066361], ['L2', 3, -0.106060606061], ['S', 3, -0.130434782609], ['base', 3, -0.133333333333], ['array', 9, -0.137578050933]])
        self.assertEqual(self.bot_b, [['c', 3, -0.857142857143], ['max', 3, -0.846153846154], ['b', 3, -0.75], ['h2', 5, -0.618512860339], ['a', 3, -0.5], ['dt', 3, -0.444444444444], ['e', 4, -0.347881555493], ['Rp', 3, -0.303448275862], ['i', 3, -0.3], ['cos', 3, -0.252100840336]])
        self.assertEqual(self.pooled, [143, 24.20979020979, 9.0, 35.345023318461, 1.459947525864, 0.186974527313, 1, 157])
        self.assertEqual(self.gap_dist, [[1, 2], [2, 11], [3, 17], [4, 7], [5, 9], [6, 8], [7, 8], [8, 5], [9, 5], [10, 3], [11, 5], [12, 4], [14, 4], [15, 1], [16, 3], [18, 3], [20, 2], [21, 2], [22, 4], [23, 1], [24, 2], [25, 2], [26, 1], [27, 3], [29, 1], [30, 3], [33, 1], [34, 3], [38, 2], [44, 1], [48, 1], [49, 1], [59, 1], [63, 2], [66, 1], [77, 1], [91, 1], [92, 1], [110, 1], [111, 1], [115, 1], [119, 1], [125, 1], [135, 2], [138, 1], [145, 1], [149, 1], [157, 1]])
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

    def test_no_documented_identifier_burstiness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-burstiness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
