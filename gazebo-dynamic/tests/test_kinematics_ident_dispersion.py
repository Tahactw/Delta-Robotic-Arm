"""Identifier-dispersion parity for kinematics.py (Issue #5270, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std. Positions 0-based in sequence.
Segments k=10: pos in segment s=min(9,(pos*10)//N) (none if N==0); pin
segment sizes, per-segment distinct count + top-5 (freq desc, id asc).
Per distinct identifier: [id, f_i, 10 segment counts, R=#segments count>0,
Juilland D=1-(sigma/xbar)/sqrt(k-1), xbar=f_i/k,
sigma=sqrt(sum((c_s-xbar)^2)/k) (D=0.0 if f_i==0), Juilland U=D*log10(f_i)
(0.0 if f_i<=1), Rosengren S=(sum(sqrt(c_s)))^2/(k*f_i) (0.0 if f_i==0),
Gries DP=0.5*sum(|c_s/f_i-seg_size_s/N|) (0.0 if f_i==0 or N==0),
DPnorm=DP/(1-min(seg_size_s)/N) (0.0 if N==0 or denominator 0)];
floats rounded to 12 decimal places.
Eligible f_i>=3 aggregates, R/D/DPnorm bands, top/bottom-10 by D and DPnorm
per Issue. Zero identifier-dispersion anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
MD_ANCHORS = []

def _profile(seq, freq):
    total = len(seq); n = len(freq); k = 10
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
    seg_sizes = [0] * k
    seg_counts = {x: [0] * k for x in freq}
    seg_freq = [collections.Counter() for _ in range(k)]
    for pos, x in enumerate(seq):
        s = min(9, (pos * 10) // total) if total else 0
        seg_sizes[s] += 1; seg_counts[x][s] += 1; seg_freq[s][x] += 1
    seg_top = []
    for s in range(k):
        ranked = sorted(seg_freq[s].items(), key=lambda kv: (-kv[1], kv[0]))
        seg_top.append([len(seg_freq[s]), [[a, b] for a, b in ranked[:5]]])
    seg_distinct = [t[0] for t in seg_top]
    per_id = []
    for x in sorted(freq):
        c = seg_counts[x]; f = freq[x]; R = sum(1 for v in c if v > 0)
        if f == 0:
            D = U = S = DP = DPnorm = 0.0
        else:
            xbar = f / k
            sigma = math.sqrt(sum((v - xbar) ** 2 for v in c) / k)
            D = 1 - (sigma / xbar) / math.sqrt(k - 1)
            U = D * math.log10(f) if f > 1 else 0.0
            S = (sum(math.sqrt(v) for v in c)) ** 2 / (k * f)
            if total == 0:
                DP = DPnorm = 0.0
            else:
                DP = 0.5 * sum(abs(c[s] / f - seg_sizes[s] / total) for s in range(k))
                den = 1 - min(seg_sizes) / total
                DPnorm = DP / den if den != 0 else 0.0
        per_id.append([x, f, c, R, r(D), r(U), r(S), r(DP), r(DPnorm)])
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    # indices: 0 id,1 f,2 counts,3 R,4 D,5 U,6 S,7 DP,8 DPnorm
    agg = [len(elig)] + [agg4([p[i] for p in elig]) for i in (3, 4, 5, 6, 7, 8)]
    r_bands = [sorted(p[0] for p in elig if p[3] == 1),
               sorted(p[0] for p in elig if 2 <= p[3] <= 3),
               sorted(p[0] for p in elig if 4 <= p[3] <= 6),
               sorted(p[0] for p in elig if 7 <= p[3] <= 9),
               sorted(p[0] for p in elig if p[3] == 10)]
    def bands(idx):
        return [sorted(p[0] for p in elig if p[idx] < 0.25),
                sorted(p[0] for p in elig if 0.25 <= p[idx] < 0.5),
                sorted(p[0] for p in elig if 0.5 <= p[idx] < 0.75),
                sorted(p[0] for p in elig if p[idx] >= 0.75)]
    d_bands = bands(4); dpn_bands = bands(8)
    def d_row(p): return [p[0], p[1], p[3], p[4], p[5], p[6], p[7], p[8]]
    def dpn_row(p): return [p[0], p[1], p[3], p[8]]
    top_d = [d_row(p) for p in sorted(elig, key=lambda p: (-p[4], p[0]))[:10]]
    bot_d = [d_row(p) for p in sorted(elig, key=lambda p: (p[4], p[0]))[:10]]
    top_dpn = [dpn_row(p) for p in sorted(elig, key=lambda p: (-p[8], p[0]))[:10]]
    bot_dpn = [dpn_row(p) for p in sorted(elig, key=lambda p: (p[8], p[0]))[:10]]
    if n == 0 or total == 0:
        return (seg_sizes, seg_top, seg_distinct, per_id, singletons, exactly_two,
                eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, r_bands, [len(x) for x in r_bands], d_bands,
                [len(x) for x in d_bands], dpn_bands, [len(x) for x in dpn_bands],
                top_d, bot_d, top_dpn, bot_dpn,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (seg_sizes, seg_top, seg_distinct, per_id, singletons, exactly_two,
            eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, r_bands, [len(x) for x in r_bands], d_bands,
            [len(x) for x in d_bands], dpn_bands, [len(x) for x in dpn_bands],
            top_d, bot_d, top_dpn, bot_dpn,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


def _ids():
    tree = ast.parse(TARGET.read_text())
    out = []
    for idx, node in enumerate(ast.walk(tree)):
        v = None
        if isinstance(node, ast.Name):
            v = node.id
        elif isinstance(node, ast.arg):
            v = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            v = node.name
        elif isinstance(node, ast.Attribute):
            v = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            v = node.arg
        if v is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, v))
    return [v for _, _, _, v in sorted(out)]


class TestKinematicsIdentDispersion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.seg_sizes, cls.seg_top, cls.seg_distinct, cls.per_id,
         cls.singletons, cls.exactly_two, cls.eligible_ids, cls.elig_counts,
         cls.agg, cls.r_bands, cls.r_band_counts, cls.d_bands,
         cls.d_band_counts, cls.dpn_bands, cls.dpn_band_counts,
         cls.top_d, cls.bot_d, cls.top_dpn, cls.bot_dpn,
         cls.mean, cls.median, cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])

    def test_segments_and_per_id(self):
        self.assertEqual(self.seg_sizes, [21, 20, 20, 20, 20, 20, 20, 20, 20, 20])
        self.assertEqual(self.seg_top, [[15, [['np', 4], ['p', 4], ['L1', 1], ['L2', 1], ['PHIS', 1]]], [13, [['np', 3], ['phi', 3], ['array', 2], ['p', 2], ['u', 2]]], [14, [['d', 3], ['np', 3], ['A', 2], ['u', 2], ['Rp', 1]]], [16, [['dt', 3], ['L2', 2], ['np', 2], ['L1', 1], ['L2e', 1]]], [12, [['h2', 4], ['r2', 3], ['ValueError', 2], ['dz', 2], ['p', 2]]], [11, [['base', 3], ['np', 3], ['array', 2], ['du', 2], ['dz', 2]]], [14, [['a', 2], ['append', 2], ['b', 2], ['e', 2], ['negb', 2]]], [13, [['np', 4], ['qs', 4], ['array', 2], ['L1', 1], ['S', 1]]], [16, [['p', 3], ['np', 2], ['q', 2], ['PHIS', 1], ['__name__', 1]]], [14, [['np', 4], ['A', 2], ['i', 2], ['phi', 2], ['Rp', 1]]]])
        self.assertEqual(self.seg_distinct, [15, 13, 14, 16, 12, 11, 14, 13, 16, 14])
        self.assertEqual(self.per_id, [['A', 4, [0, 0, 2, 0, 0, 0, 0, 0, 0, 2], 2, 0.333333333333, 0.200686663776, 0.2, 0.800995024876, 0.889502762431], ['L1', 4, [1, 0, 0, 1, 1, 0, 0, 1, 0, 0], 4, 0.591751709536, 0.356270029112, 0.4, 0.597014925373, 0.662983425414], ['L2', 3, [1, 0, 0, 2, 0, 0, 0, 0, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.796019900498, 0.883977900552], ['L2e', 2, [0, 0, 0, 1, 1, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['PHIS', 3, [1, 1, 0, 0, 0, 0, 0, 0, 1, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.696517412935, 0.773480662983], ['Rb', 2, [1, 1, 0, 0, 0, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.796019900498, 0.883977900552], ['Rp', 3, [1, 0, 1, 0, 0, 0, 0, 0, 0, 1], 3, 0.490824922783, 0.234183003006, 0.3, 0.696517412935, 0.773480662983], ['S', 3, [0, 1, 1, 0, 0, 0, 0, 1, 0, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['ValueError', 5, [0, 1, 0, 1, 2, 0, 0, 1, 0, 0], 4, 0.5527864045, 0.38638111555, 0.389705627485, 0.601990049751, 0.668508287293], ['ZB', 2, [1, 0, 1, 0, 0, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.796019900498, 0.883977900552], ['__name__', 1, [0, 0, 0, 0, 0, 0, 0, 0, 1, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['a', 3, [0, 0, 0, 0, 0, 0, 2, 1, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['abs', 1, [0, 0, 0, 1, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['all', 2, [1, 0, 0, 0, 0, 0, 0, 1, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.796019900498, 0.883977900552], ['append', 2, [0, 0, 0, 0, 0, 0, 2, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['arctan2', 1, [0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['array', 9, [0, 2, 1, 0, 0, 2, 0, 2, 1, 1], 6, 0.692347264336, 0.660667190924, 0.582842712475, 0.402985074627, 0.447513812155], ['asarray', 1, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.89552238806, 0.994475138122], ['b', 3, [0, 0, 0, 0, 0, 0, 2, 1, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['base', 3, [0, 0, 0, 0, 0, 3, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['c', 3, [0, 0, 0, 1, 1, 1, 0, 0, 0, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['cands', 2, [0, 0, 0, 0, 0, 1, 1, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['cos', 3, [0, 1, 0, 1, 0, 0, 0, 0, 1, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['d', 4, [0, 0, 3, 1, 0, 0, 0, 0, 0, 0], 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.800995024876, 0.889502762431], ['deg2rad', 1, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.89552238806, 0.994475138122], ['dt', 3, [0, 0, 0, 3, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['du', 5, [0, 0, 1, 1, 1, 2, 0, 0, 0, 0], 4, 0.5527864045, 0.38638111555, 0.389705627485, 0.601990049751, 0.668508287293], ['dz', 5, [0, 0, 1, 0, 2, 2, 0, 0, 0, 0], 3, 0.462516150113, 0.32328491545, 0.29313708499, 0.701492537313, 0.779005524862], ['e', 4, [0, 0, 0, 0, 0, 0, 2, 0, 1, 1], 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.701492537313, 0.779005524862], ['elbows', 3, [0, 1, 0, 0, 0, 0, 1, 1, 0, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['enumerate', 1, [0, 0, 0, 0, 0, 0, 0, 0, 1, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['float', 1, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.89552238806, 0.994475138122], ['h', 2, [0, 0, 0, 0, 1, 1, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['h2', 5, [0, 0, 0, 0, 4, 1, 0, 0, 0, 0], 2, 0.197227028081, 0.137855776673, 0.18, 0.800995024876, 0.889502762431], ['i', 3, [0, 0, 0, 0, 0, 0, 0, 0, 1, 2], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['ik', 2, [1, 0, 0, 0, 0, 0, 0, 0, 1, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.796019900498, 0.883977900552], ['isfinite', 2, [1, 0, 0, 0, 0, 0, 0, 1, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.796019900498, 0.883977900552], ['key', 1, [0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['linalg', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['max', 3, [0, 0, 0, 1, 1, 0, 1, 0, 0, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['negb', 2, [0, 0, 0, 0, 0, 0, 2, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['norm', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['np', 26, [4, 3, 3, 2, 0, 3, 1, 4, 2, 4], 9, 0.835817327245, 1.182659241824, 0.868223040684, 0.205702257941, 0.228431789205], ['p', 15, [4, 2, 1, 1, 2, 0, 0, 1, 3, 1], 8, 0.73240900936, 0.861379833962, 0.743491294393, 0.330348258706, 0.366850828729], ['perp', 3, [0, 0, 0, 0, 0, 2, 1, 0, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['phi', 8, [0, 3, 1, 1, 0, 0, 0, 0, 1, 2], 5, 0.591751709536, 0.534405043667, 0.472207071315, 0.502487562189, 0.558011049724], ['print', 2, [0, 0, 0, 0, 0, 0, 0, 0, 1, 1], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['q', 2, [0, 0, 0, 0, 0, 0, 0, 0, 2, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['qs', 6, [0, 1, 0, 0, 0, 0, 1, 4, 0, 0], 3, 0.333333333333, 0.259383750128, 0.266666666667, 0.701492537313, 0.779005524862], ['r2', 5, [0, 0, 0, 0, 3, 2, 0, 0, 0, 0], 2, 0.316869948936, 0.221482589582, 0.197979589711, 0.800995024876, 0.889502762431], ['rad2deg', 1, [0, 0, 0, 0, 0, 0, 0, 0, 1, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['round', 2, [0, 0, 0, 0, 0, 0, 0, 0, 1, 1], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['shape', 1, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.89552238806, 0.994475138122], ['sin', 3, [0, 1, 1, 0, 0, 0, 0, 0, 0, 1], 3, 0.490824922783, 0.234183003006, 0.3, 0.701492537313, 0.779005524862], ['sqrt', 2, [0, 0, 0, 1, 1, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['t', 2, [0, 0, 1, 1, 0, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.800995024876, 0.889502762431], ['u', 7, [0, 2, 2, 0, 0, 0, 0, 1, 1, 1], 5, 0.628083348766, 0.530792007008, 0.48529375355, 0.502487562189, 0.558011049724], ['v', 2, [0, 0, 0, 0, 0, 0, 2, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])

    def test_aggregates_bands_rankings(self):
        self.assertEqual(self.agg, [30, [3.266666666667, 3.0, 1, 9], [0.429126256553, 0.490824922783, 0.0, 0.835817327245], [0.300497606543, 0.234183003006, 0.0, 1.182659241824], [0.317289362872, 0.3, 0.1, 0.868223040684], [0.681881617553, 0.701492537313, 0.205702257941, 0.900497512438], [0.757227652642, 0.779005524862, 0.228431789205, 1.0]])
        self.assertEqual(self.r_bands, [['base', 'dt'], ['A', 'L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'c', 'cos', 'd', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'qs', 'r2', 'sin'], ['L1', 'ValueError', 'array', 'du', 'phi', 'u'], ['np', 'p'], []])
        self.assertEqual(self.r_band_counts, [2, 20, 6, 2, 0])
        self.assertEqual(self.d_bands, [['base', 'd', 'dt', 'h2'], ['A', 'L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'c', 'cos', 'dz', 'e', 'elbows', 'i', 'max', 'perp', 'qs', 'r2', 'sin'], ['L1', 'ValueError', 'array', 'du', 'p', 'phi', 'u'], ['np']])
        self.assertEqual(self.d_band_counts, [4, 18, 7, 1])
        self.assertEqual(self.dpn_bands, [['np'], ['array', 'p'], ['L1', 'ValueError', 'du', 'phi', 'u'], ['A', 'L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'qs', 'r2', 'sin']])
        self.assertEqual(self.dpn_band_counts, [1, 2, 5, 22])
        self.assertEqual(self.top_d, [['np', 26, 9, 0.835817327245, 1.182659241824, 0.868223040684, 0.205702257941, 0.228431789205], ['p', 15, 8, 0.73240900936, 0.861379833962, 0.743491294393, 0.330348258706, 0.366850828729], ['array', 9, 6, 0.692347264336, 0.660667190924, 0.582842712475, 0.402985074627, 0.447513812155], ['u', 7, 5, 0.628083348766, 0.530792007008, 0.48529375355, 0.502487562189, 0.558011049724], ['L1', 4, 4, 0.591751709536, 0.356270029112, 0.4, 0.597014925373, 0.662983425414], ['phi', 8, 5, 0.591751709536, 0.534405043667, 0.472207071315, 0.502487562189, 0.558011049724], ['ValueError', 5, 4, 0.5527864045, 0.38638111555, 0.389705627485, 0.601990049751, 0.668508287293], ['du', 5, 4, 0.5527864045, 0.38638111555, 0.389705627485, 0.601990049751, 0.668508287293], ['PHIS', 3, 3, 0.490824922783, 0.234183003006, 0.3, 0.696517412935, 0.773480662983], ['Rp', 3, 3, 0.490824922783, 0.234183003006, 0.3, 0.696517412935, 0.773480662983]])
        self.assertEqual(self.bot_d, [['base', 3, 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['dt', 3, 1, 0.0, 0.0, 0.1, 0.900497512438, 1.0], ['h2', 5, 2, 0.197227028081, 0.137855776673, 0.18, 0.800995024876, 0.889502762431], ['d', 4, 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.800995024876, 0.889502762431], ['L2', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.796019900498, 0.883977900552], ['a', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['b', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['i', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['perp', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.800995024876, 0.889502762431], ['r2', 5, 2, 0.316869948936, 0.221482589582, 0.197979589711, 0.800995024876, 0.889502762431]])
        self.assertEqual(self.top_dpn, [['base', 3, 1, 1.0], ['dt', 3, 1, 1.0], ['A', 4, 2, 0.889502762431], ['a', 3, 2, 0.889502762431], ['b', 3, 2, 0.889502762431], ['d', 4, 2, 0.889502762431], ['h2', 5, 2, 0.889502762431], ['i', 3, 2, 0.889502762431], ['perp', 3, 2, 0.889502762431], ['r2', 5, 2, 0.889502762431]])
        self.assertEqual(self.bot_dpn, [['np', 26, 9, 0.228431789205], ['p', 15, 8, 0.366850828729], ['array', 9, 6, 0.447513812155], ['phi', 8, 5, 0.558011049724], ['u', 7, 5, 0.558011049724], ['L1', 4, 4, 0.662983425414], ['ValueError', 5, 4, 0.668508287293], ['du', 5, 4, 0.668508287293], ['PHIS', 3, 3, 0.773480662983], ['Rp', 3, 3, 0.773480662983]])

    def test_no_md_anchors(self):
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-dispersion" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
