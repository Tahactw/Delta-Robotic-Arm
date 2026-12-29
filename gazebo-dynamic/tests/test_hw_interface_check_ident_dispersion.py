"""Identifier-dispersion parity for hw_interface_check.py (Issue #5269, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentDispersion(unittest.TestCase):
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
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_segments_and_per_id(self):
        self.assertEqual(self.seg_sizes, [20, 20, 20, 20, 20, 20, 20, 20, 20, 20])
        self.assertEqual(self.seg_top, [[12, [['missing', 3], ['REQUIRED_SIGNALS', 2], ['contract', 2], ['errors', 2], ['get', 2]]], [9, [['key', 5], ['want', 4], ['get', 3], ['limits', 3], ['EXPECTED', 1]]], [9, [['get', 6], ['key', 3], ['limits', 3], ['freeze', 2], ['want', 2]]], [9, [['get', 5], ['suction', 4], ['append', 3], ['errors', 3], ['cols', 1]]], [12, [['v', 3], ['append', 2], ['cols', 2], ['errors', 2], ['i', 2]]], [11, [['v', 4], ['x', 4], ['k', 2], ['path', 2], ['walk', 2]]], [15, [['contract', 2], ['errors', 2], ['json', 2], ['parent', 2], ['text', 2]]], [11, [['check', 3], ['good', 3], ['Path', 2], ['__file__', 2], ['bad', 2]]], [11, [['args', 4], ['argv', 3], ['path', 3], ['Path', 2], ['parent', 2]]], [14, [['errors', 4], ['e', 2], ['print', 2], ['sys', 2], ['__name__', 1]]]])
        self.assertEqual(self.seg_distinct, [12, 9, 9, 9, 12, 11, 15, 11, 11, 14])
        self.assertEqual(self.per_id, [['EXPECTED', 2, [1, 1, 0, 0, 0, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['PID', 2, [1, 0, 1, 0, 0, 0, 0, 0, 0, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['Path', 4, [0, 0, 0, 0, 0, 0, 0, 2, 2, 0], 2, 0.333333333333, 0.200686663776, 0.2, 0.8, 0.888888888889], ['REQUIRED_SIGNALS', 2, [2, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['__file__', 3, [0, 0, 0, 0, 0, 0, 0, 2, 1, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['__name__', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['append', 9, [1, 1, 1, 3, 2, 0, 1, 0, 0, 0], 6, 0.650593291405, 0.620823775015, 0.567434382723, 0.4, 0.444444444444], ['args', 4, [0, 0, 0, 0, 0, 0, 0, 0, 4, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['argv', 4, [0, 0, 0, 0, 0, 0, 0, 1, 3, 0], 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.8, 0.888888888889], ['bad', 2, [0, 0, 0, 0, 0, 0, 0, 2, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['check', 5, [1, 0, 0, 0, 0, 0, 0, 3, 0, 1], 3, 0.385363702847, 0.26935766905, 0.278564064606, 0.7, 0.777777777778], ['cols', 3, [0, 0, 0, 1, 2, 0, 0, 0, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['contract', 6, [2, 1, 0, 1, 0, 0, 2, 0, 0, 0], 4, 0.555555555556, 0.432306250213, 0.388561808316, 0.6, 0.666666666667], ['count', 1, [0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['dict', 1, [0, 0, 0, 0, 0, 1, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['dumps', 1, [0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['e', 2, [0, 0, 0, 0, 0, 0, 0, 0, 0, 2], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['ensure_ascii', 1, [0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['enumerate', 1, [0, 0, 0, 0, 0, 1, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['errors', 15, [2, 1, 1, 3, 2, 0, 2, 0, 0, 4], 7, 0.714550387141, 0.840376464471, 0.663296469428, 0.366666666667, 0.407407407407], ['exists', 2, [0, 0, 0, 0, 0, 0, 0, 1, 1, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['exit', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['file', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['float', 1, [0, 0, 0, 0, 1, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['freeze', 3, [0, 0, 2, 1, 0, 0, 0, 0, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['get', 16, [2, 3, 6, 5, 0, 0, 0, 0, 0, 0], 4, 0.541666666667, 0.652231657272, 0.383358982831, 0.6, 0.666666666667], ['good', 4, [0, 0, 0, 0, 0, 0, 1, 3, 0, 0], 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.8, 0.888888888889], ['i', 4, [0, 0, 0, 0, 2, 1, 1, 0, 0, 0], 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778], ['isfinite', 1, [0, 0, 0, 0, 1, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['isinstance', 3, [0, 0, 0, 0, 2, 1, 0, 0, 0, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['items', 3, [0, 1, 1, 0, 0, 1, 0, 0, 0, 0], 3, 0.490824922783, 0.234183003006, 0.3, 0.7, 0.777777777778], ['json', 3, [0, 0, 0, 0, 0, 0, 2, 0, 0, 1], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['k', 2, [0, 0, 0, 0, 0, 2, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['key', 8, [0, 5, 3, 0, 0, 0, 0, 0, 0, 0], 2, 0.307781344757, 0.277954250633, 0.196824583655, 0.8, 0.888888888889], ['len', 1, [0, 0, 0, 1, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['limits', 7, [0, 3, 3, 1, 0, 0, 0, 0, 0, 0], 3, 0.434555138712, 0.367241696004, 0.284688617575, 0.7, 0.777777777778], ['list', 1, [0, 0, 0, 0, 0, 1, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['loads', 2, [0, 0, 0, 0, 0, 0, 1, 0, 0, 1], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['main', 2, [0, 0, 0, 0, 0, 0, 0, 1, 0, 1], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['math', 1, [0, 0, 0, 0, 1, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['missing', 3, [3, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['names', 2, [2, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['parent', 6, [0, 0, 0, 0, 0, 0, 2, 2, 2, 0], 3, 0.490824922783, 0.381936027383, 0.3, 0.7, 0.777777777778], ['path', 8, [0, 0, 0, 0, 2, 2, 0, 0, 3, 1], 4, 0.551236266072, 0.497815952357, 0.386486435447, 0.6, 0.666666666667], ['print', 4, [0, 0, 0, 0, 0, 0, 0, 1, 1, 2], 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778], ['range', 1, [0, 0, 0, 0, 1, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['read_text', 2, [0, 0, 0, 0, 0, 0, 1, 0, 0, 1], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['resolve', 3, [0, 0, 0, 0, 0, 0, 0, 2, 1, 0], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['s', 2, [2, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['self_test', 2, [0, 0, 0, 0, 0, 0, 1, 0, 1, 0], 2, 0.333333333333, 0.100343331888, 0.2, 0.8, 0.888888888889], ['sorted', 1, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['stderr', 1, [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['suction', 4, [0, 0, 0, 4, 0, 0, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['sys', 3, [0, 0, 0, 0, 0, 0, 0, 0, 1, 2], 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['text', 2, [0, 0, 0, 0, 0, 0, 2, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['v', 7, [0, 0, 0, 0, 3, 4, 0, 0, 0, 0], 2, 0.324883481964, 0.274558393841, 0.198974331861, 0.8, 0.888888888889], ['walk', 4, [0, 0, 0, 0, 1, 2, 1, 0, 0, 0], 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778], ['want', 6, [0, 4, 2, 0, 0, 0, 0, 0, 0, 0], 2, 0.288541751396, 0.224529124637, 0.194280904158, 0.8, 0.888888888889], ['x', 4, [0, 0, 0, 0, 0, 4, 0, 0, 0, 0], 1, 0.0, 0.0, 0.1, 0.9, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])

    def test_aggregates_bands_rankings(self):
        self.assertEqual(self.agg, [29, [2.620689655172, 2.0, 1, 7], [0.341505703392, 0.307781344757, 0.0, 0.714550387141], [0.252755907847, 0.224529124637, 0.0, 0.840376464471], [0.253445036523, 0.196824583655, 0.1, 0.663296469428], [0.740229885057, 0.8, 0.366666666667, 0.9], [0.822477650064, 0.888888888889, 0.407407407407, 1.0]])
        self.assertEqual(self.r_bands, [['args', 'missing', 'suction', 'x'], ['Path', '__file__', 'argv', 'check', 'cols', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'parent', 'print', 'resolve', 'sys', 'v', 'walk', 'want'], ['append', 'contract', 'get', 'path'], ['errors'], []])
        self.assertEqual(self.r_band_counts, [4, 20, 4, 1, 0])
        self.assertEqual(self.d_bands, [['args', 'argv', 'good', 'missing', 'suction', 'x'], ['Path', '__file__', 'check', 'cols', 'freeze', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'parent', 'print', 'resolve', 'sys', 'v', 'walk', 'want'], ['append', 'contract', 'errors', 'get', 'path'], []])
        self.assertEqual(self.d_band_counts, [6, 18, 5, 0])
        self.assertEqual(self.dpn_bands, [[], ['append', 'errors'], ['contract', 'get', 'path'], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x']])
        self.assertEqual(self.dpn_band_counts, [0, 2, 3, 24])
        self.assertEqual(self.top_d, [['errors', 15, 7, 0.714550387141, 0.840376464471, 0.663296469428, 0.366666666667, 0.407407407407], ['append', 9, 6, 0.650593291405, 0.620823775015, 0.567434382723, 0.4, 0.444444444444], ['contract', 6, 4, 0.555555555556, 0.432306250213, 0.388561808316, 0.6, 0.666666666667], ['path', 8, 4, 0.551236266072, 0.497815952357, 0.386486435447, 0.6, 0.666666666667], ['get', 16, 4, 0.541666666667, 0.652231657272, 0.383358982831, 0.6, 0.666666666667], ['items', 3, 3, 0.490824922783, 0.234183003006, 0.3, 0.7, 0.777777777778], ['parent', 6, 3, 0.490824922783, 0.381936027383, 0.3, 0.7, 0.777777777778], ['i', 4, 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778], ['print', 4, 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778], ['walk', 4, 3, 0.447229201607, 0.269258809241, 0.291421356237, 0.7, 0.777777777778]])
        self.assertEqual(self.bot_d, [['args', 4, 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['missing', 3, 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['suction', 4, 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['x', 4, 1, 0.0, 0.0, 0.1, 0.9, 1.0], ['argv', 4, 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.8, 0.888888888889], ['good', 4, 2, 0.236237384174, 0.142229077467, 0.186602540378, 0.8, 0.888888888889], ['__file__', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['cols', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['freeze', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889], ['isinstance', 3, 2, 0.288541751396, 0.137669402465, 0.194280904158, 0.8, 0.888888888889]])
        self.assertEqual(self.top_dpn, [['args', 4, 1, 1.0], ['missing', 3, 1, 1.0], ['suction', 4, 1, 1.0], ['x', 4, 1, 1.0], ['Path', 4, 2, 0.888888888889], ['__file__', 3, 2, 0.888888888889], ['argv', 4, 2, 0.888888888889], ['cols', 3, 2, 0.888888888889], ['freeze', 3, 2, 0.888888888889], ['good', 4, 2, 0.888888888889]])
        self.assertEqual(self.bot_dpn, [['errors', 15, 7, 0.407407407407], ['append', 9, 6, 0.444444444444], ['contract', 6, 4, 0.666666666667], ['get', 16, 4, 0.666666666667], ['path', 8, 4, 0.666666666667], ['check', 5, 3, 0.777777777778], ['i', 4, 3, 0.777777777778], ['items', 3, 3, 0.777777777778], ['limits', 7, 3, 0.777777777778], ['parent', 6, 3, 0.777777777778]])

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
