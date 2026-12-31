"""Identifier-burstiness parity for hw_interface_check.py (Issue #5209, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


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


class TestHwInterfaceCheckIdentBurstiness(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['get'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])

    def test_burstiness_profile(self):
        self.assertEqual(self.pos_list, [['EXPECTED', [0, 26]], ['PID', [1, 41]], ['Path', [141, 147, 168, 174]], ['REQUIRED_SIGNALS', [2, 13]], ['__file__', [142, 148, 175]], ['__name__', [196]], ['append', [16, 31, 47, 61, 70, 74, 85, 96, 130]], ['args', [160, 165, 169, 170]], ['argv', [159, 161, 162, 163]], ['bad', [149, 151]], ['check', [3, 150, 153, 155, 184]], ['cols', [76, 80, 81]], ['contract', [4, 11, 22, 78, 122, 126]], ['count', [128]], ['dict', [101]], ['dumps', [124]], ['e', [189, 192]], ['ensure_ascii', [127]], ['enumerate', [115]], ['errors', [5, 17, 32, 48, 62, 71, 75, 86, 97, 131, 132, 183, 190, 194, 195]], ['exists', [143, 176]], ['exit', [197]], ['file', [180]], ['float', [92]], ['freeze', [55, 59, 60]], ['get', [7, 10, 21, 27, 34, 42, 43, 50, 51, 56, 57, 64, 66, 68, 72, 77]], ['good', [134, 152, 154, 156]], ['i', [82, 83, 113, 120]], ['isfinite', [93]], ['isinstance', [90, 99, 110]], ['items', [25, 40, 104]], ['json', [125, 136, 186]], ['k', [102, 109]], ['key', [23, 29, 33, 36, 38, 45, 49, 53]], ['len', [79]], ['limits', [20, 28, 35, 44, 52, 58, 65]], ['list', [112]], ['loads', [135, 185]], ['main', [158, 199]], ['math', [94]], ['missing', [12, 15, 19]], ['names', [6, 14]], ['parent', [138, 139, 144, 145, 171, 172]], ['path', [89, 98, 108, 119, 167, 177, 179, 188]], ['print', [157, 178, 191, 193]], ['range', [84]], ['read_text', [137, 187]], ['resolve', [140, 146, 173]], ['s', [8, 9]], ['self_test', [133, 166]], ['sorted', [18]], ['stderr', [181]], ['suction', [63, 67, 69, 73]], ['sys', [164, 182, 198]], ['text', [123, 129]], ['v', [88, 91, 95, 100, 105, 111, 116]], ['walk', [87, 106, 117, 121]], ['want', [24, 30, 37, 39, 46, 54]], ['x', [103, 107, 114, 118]]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.eligible, [['Path', 4, 3, [6, 21, 6], 11.0, 6.0, 7.071067811865, 0.642824346533, -0.217415607591, 6, 21, -1.0], ['__file__', 3, 2, [6, 27], 16.5, 16.5, 10.5, 0.636363636364, -0.222222222222, 6, 27, 0.0], ['append', 9, 8, [15, 16, 14, 9, 4, 11, 11, 34], 14.25, 12.5, 8.272696053887, 0.580540073957, -0.265390250431, 4, 34, 0.142344896475], ['args', 4, 3, [5, 4, 1], 3.333333333333, 4.0, 1.699673171198, 0.509901951359, -0.324589320651, 1, 5, 1.0], ['argv', 4, 3, [2, 1, 1], 1.333333333333, 1.0, 0.471404520791, 0.353553390593, -0.477592250073, 1, 2, 0.0], ['check', 5, 4, [147, 3, 2, 29], 45.25, 16.0, 59.73430756274, 1.320095194757, 0.137966405637, 2, 147, -0.476723287515], ['cols', 3, 2, [4, 1], 2.5, 2.5, 1.5, 0.6, -0.25, 1, 4, 0.0], ['contract', 6, 5, [7, 11, 56, 44, 4], 24.4, 11.0, 21.359775279717, 0.875400626218, -0.06643880355, 4, 56, -0.032504719485], ['errors', 15, 14, [12, 15, 16, 14, 9, 4, 11, 11, 34, 1, 51, 7, 4, 1], 13.571428571429, 11.0, 13.107872692798, 0.965843251048, -0.017375113165, 1, 51, -0.331758632081], ['freeze', 3, 2, [4, 1], 2.5, 2.5, 1.5, 0.6, -0.25, 1, 4, 0.0], ['get', 16, 15, [3, 11, 6, 7, 8, 1, 7, 1, 5, 1, 7, 2, 2, 4, 5], 4.666666666667, 5.0, 2.913569784455, 0.624336382383, -0.231272057741, 1, 11, -0.231133589502], ['good', 4, 3, [18, 2, 2], 7.333333333333, 2.0, 7.542472332657, 1.028518954453, 0.014059003191, 2, 18, 0.0], ['i', 4, 3, [1, 30, 7], 12.666666666667, 7.0, 12.498888839502, 0.986754382066, -0.006666962989, 1, 30, -1.0], ['isinstance', 3, 2, [9, 11], 10.0, 10.0, 1.0, 0.1, -0.818181818182, 9, 11, 0.0], ['items', 3, 2, [15, 64], 39.5, 39.5, 24.5, 0.620253164557, -0.234375, 15, 64, 0.0], ['json', 3, 2, [11, 50], 30.5, 30.5, 19.5, 0.639344262295, -0.22, 11, 50, 0.0], ['key', 8, 7, [6, 4, 3, 2, 7, 4, 4], 4.285714285714, 4.0, 1.577908716741, 0.368178700573, -0.46179735086, 2, 7, -0.256776295507], ['limits', 7, 6, [8, 7, 9, 8, 6, 7], 7.5, 7.5, 0.957427107756, 0.127656947701, -0.773589037054, 6, 9, -0.038461538462], ['missing', 3, 2, [3, 4], 3.5, 3.5, 0.5, 0.142857142857, -0.75, 3, 4, 0.0], ['parent', 6, 5, [1, 5, 1, 26, 1], 6.8, 1.0, 9.724196624915, 1.430028915429, 0.1769645261, 1, 26, -0.488102147417], ['path', 8, 7, [9, 10, 11, 48, 10, 2, 9], 14.142857142857, 10.0, 14.095881581193, 0.99667849564, -0.001663514866, 2, 48, -0.076470588235], ['print', 4, 3, [21, 13, 2], 12.0, 13.0, 7.788880963699, 0.649073413642, -0.212802282455, 2, 21, 1.0], ['resolve', 3, 2, [6, 27], 16.5, 16.5, 10.5, 0.636363636364, -0.222222222222, 6, 27, 0.0], ['suction', 4, 3, [4, 2, 4], 3.333333333333, 4.0, 0.942809041582, 0.282842712475, -0.559037581577, 2, 4, -1.0], ['sys', 3, 2, [18, 16], 17.0, 17.0, 1.0, 0.058823529412, -0.888888888889, 16, 18, 0.0], ['v', 7, 6, [3, 4, 5, 5, 6, 5], 4.666666666667, 5.0, 0.942809041582, 0.20203050891, -0.663851279293, 3, 6, 0.620173672946], ['walk', 4, 3, [19, 11, 4], 11.333333333333, 11.0, 6.128258770283, 0.540728715025, -0.298087054844, 4, 19, 1.0], ['want', 6, 5, [6, 7, 2, 7, 8], 6.0, 7.0, 2.09761769634, 0.34960294939, -0.481917330504, 2, 8, -0.310252613997], ['x', 4, 3, [4, 7, 4], 5.0, 4.0, 1.414213562373, 0.282842712475, -0.559037581577, 4, 7, -1.0]])
        self.assertEqual(self.agg, [29, -0.315359434338, -0.25, -0.888888888889, 0.1769645261, 0.59142889643, -0.085505684234])
        self.assertEqual(self.bands, [['isinstance', 'limits', 'missing', 'suction', 'sys', 'v', 'x'], ['Path', '__file__', 'append', 'args', 'argv', 'cols', 'contract', 'errors', 'freeze', 'get', 'i', 'items', 'json', 'key', 'path', 'print', 'resolve', 'walk', 'want'], ['check', 'good', 'parent'], []])
        self.assertEqual(self.band_counts, [7, 19, 3, 0])
        self.assertEqual(self.top_b, [['parent', 6, 0.1769645261], ['check', 5, 0.137966405637], ['good', 4, 0.014059003191], ['path', 8, -0.001663514866], ['i', 4, -0.006666962989], ['errors', 15, -0.017375113165], ['contract', 6, -0.06643880355], ['print', 4, -0.212802282455], ['Path', 4, -0.217415607591], ['json', 3, -0.22]])
        self.assertEqual(self.bot_b, [['sys', 3, -0.888888888889], ['isinstance', 3, -0.818181818182], ['limits', 7, -0.773589037054], ['missing', 3, -0.75], ['v', 7, -0.663851279293], ['suction', 4, -0.559037581577], ['x', 4, -0.559037581577], ['want', 6, -0.481917330504], ['argv', 4, -0.477592250073], ['key', 8, -0.46179735086]])
        self.assertEqual(self.pooled, [141, 12.290780141844, 7.0, 17.291222307718, 1.406844977143, 0.169036635515, 1, 147])
        self.assertEqual(self.gap_dist, [[1, 15], [2, 12], [3, 6], [4, 18], [5, 7], [6, 10], [7, 13], [8, 5], [9, 6], [10, 2], [11, 11], [12, 1], [13, 1], [14, 2], [15, 3], [16, 3], [18, 2], [19, 1], [21, 2], [26, 2], [27, 2], [29, 1], [30, 1], [33, 2], [34, 2], [40, 1], [41, 1], [44, 1], [48, 1], [50, 3], [51, 1], [56, 1], [64, 1], [147, 1]])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_burstiness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-burstiness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
