"""Identifier-brunet parity for hw_interface_check.py (Issue #5419, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp.
Brunet W_a=N**(V**(-a)) for a in (0.165,0.17,0.20) (0.0 if N==0 or
V==0): pin a,W_a,ln,log10,1/W_a; pairs diffs W.165-W.17,W.17-W.20,
W.165-W.20 and ratios W.17/W.165,W.20/W.17,W.20/W.165.
Honore R_ln=100*ln(N)/(1-V1/V), R_log10=100*log10(N)/(1-V1/V)
(0.0 if N<=1 or V==0 or V1==V): pin V1,V2,V1/V,V2/V,(V-V1)/V,
R_ln,R_log10,ratio; sensitivity R_ln at V1-1 floored 0 / V1+1
capped V and each minus R_ln.
Spectrum k=1..10 and f_i>10: V_k, type share V_k/V, token share;
shares hapax V1/N, dis 2*V2/N, repeat type (V-V1)/V, repeat token
(N-V1)/N.
Leave-one-occurrence-out eligible f_i>=3: N'=N-1,V'=V,V1'=V1,
per-id [id,f_i,delta_W,delta_R] with delta_W=W_0.165(N',V')-
W_0.165(N,V), delta_R=R_ln(N',V',V1')-R_ln(N,V,V1); aggregate
count + mean/median/min/max of delta_W and delta_R over rounded
per-id values; delta_W bands (-inf,-0.01),[-0.01,-0.001),
[-0.001,0),[0,inf); top/bottom-10 eligible by delta_W.
Zero identifier-brunet anchors in repo Markdown (code search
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
    total = len(seq); n = len(freq)
    def r(x):
        v = round(x, 12); return 0.0 if v == 0 else v
    def q(vals, p):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * p
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q(vals, 0.5)), r(min(vals)), r(max(vals))]
    def brunet(N, V, a):
        if N == 0 or V == 0: return 0.0
        return N ** (V ** (-a))
    def honore(N, V, V1, logf):
        if N <= 1 or V == 0 or V1 == V: return 0.0
        return 100 * logf(N) / (1 - V1 / V)
    V1 = sum(1 for f in freq.values() if f == 1)
    V2 = sum(1 for f in freq.values() if f == 2)
    brunet_rows = []
    ws = []
    for a in (0.165, 0.17, 0.20):
        w = brunet(total, n, a); ws.append(w)
        brunet_rows.append([a, r(w), r(math.log(w)) if w > 0 else 0.0,
                            r(math.log10(w)) if w > 0 else 0.0,
                            r(1 / w) if w else 0.0])
    brunet_pairs = [r(ws[0] - ws[1]), r(ws[1] - ws[2]), r(ws[0] - ws[2]),
                    r(ws[1] / ws[0]) if ws[0] else 0.0,
                    r(ws[2] / ws[1]) if ws[1] else 0.0,
                    r(ws[2] / ws[0]) if ws[0] else 0.0]
    r_ln = honore(total, n, V1, math.log)
    r_log10 = honore(total, n, V1, math.log10)
    honore_row = [V1, V2,
                  r(V1 / n) if n else 0.0, r(V2 / n) if n else 0.0,
                  r((n - V1) / n) if n else 0.0,
                  r(r_ln), r(r_log10),
                  r(r_ln / r_log10) if r_log10 else 0.0]
    r_minus = honore(total, n, max(V1 - 1, 0), math.log)
    r_plus = honore(total, n, min(V1 + 1, n), math.log)
    sensitivity = [r(r_minus), r(r_minus - r_ln), r(r_plus), r(r_plus - r_ln)]
    spectrum = []
    for k in range(1, 11):
        vk = sum(1 for f in freq.values() if f == k)
        spectrum.append([k, vk, r(vk / n) if n else 0.0,
                         r(k * vk / total) if total else 0.0])
    vk_gt = sum(1 for f in freq.values() if f > 10)
    tok_gt = sum(f for f in freq.values() if f > 10)
    spectrum.append([">10", vk_gt, r(vk_gt / n) if n else 0.0,
                     r(tok_gt / total) if total else 0.0])
    shares = [r(V1 / total) if total else 0.0,
              r(2 * V2 / total) if total else 0.0,
              r((n - V1) / n) if n else 0.0,
              r((total - V1) / total) if total else 0.0]
    # Leave-one-occurrence-out, eligible f_i>=3.
    d_w = brunet(total - 1, n, 0.165) - ws[0] if total >= 1 else 0.0
    d_r = honore(total - 1, n, V1, math.log) - r_ln if total >= 1 else 0.0
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    per_id = [[x, freq[x], r(d_w), r(d_r)] for x in eligible_ids]
    dws = [p[2] for p in per_id]; drs = [p[3] for p in per_id]
    bands = [sorted(p[0] for p in per_id if p[2] < -0.01),
             sorted(p[0] for p in per_id if -0.01 <= p[2] < -0.001),
             sorted(p[0] for p in per_id if -0.001 <= p[2] < 0),
             sorted(p[0] for p in per_id if p[2] >= 0)]
    agg = [len(per_id), agg4(dws), agg4(drs)]
    top_elig = [[p[0], p[1], p[2], p[3]] for p in sorted(per_id, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2], p[3]] for p in sorted(per_id, key=lambda p: (p[2], p[0]))[:10]]
    ttr = r(n / total) if total else 0.0
    if n == 0 or total == 0:
        return (brunet_rows, brunet_pairs, honore_row, sensitivity,
                spectrum, shares, per_id, singletons, exactly_two,
                eligible_ids,
                [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                ttr, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q(fs, 0.5); sd = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (brunet_rows, brunet_pairs, honore_row, sensitivity,
            spectrum, shares, per_id, singletons, exactly_two,
            eligible_ids,
            [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
            ttr, r(mu), r(med), r(sd), lists, [len(x) for x in lists], top)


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


class TestHwInterfaceCheckIdentBrunet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.brunet_rows, cls.brunet_pairs, cls.honore_row,
         cls.sensitivity, cls.spectrum, cls.shares, cls.per_id,
         cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.elig_counts, cls.agg, cls.bands, cls.band_counts,
         cls.top_elig, cls.bot_elig, cls.ttr, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.ttr, 0.295)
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

    def test_brunet(self):
        self.assertEqual(self.brunet_rows, [[0.165, 14.933855392529, 2.703630809463, 1.174171941653, 0.06696194477], [0.17, 14.140854974338, 2.649068123587, 1.150475668259, 0.070717081946], [0.2, 10.423404937625, 2.344053752393, 1.018009609949, 0.09593794024]])
        self.assertEqual(self.brunet_pairs, [0.793000418191, 3.717450036713, 4.510450454904, 0.946899149794, 0.737112781125, 0.69797146575])

    def test_honore_spectrum(self):
        self.assertEqual(self.honore_row, [16, 14, 0.271186440678, 0.237288135593, 0.728813559322, 726.978429363568, 315.72272033529, 2.302585092994])
        self.assertEqual(self.sensitivity, [710.456192332578, -16.52223703099, 744.28743958651, 17.309010222942])
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14], [3, 9, 0.152542372881, 0.135], [4, 9, 0.152542372881, 0.18], [5, 1, 0.016949152542, 0.025], [6, 3, 0.050847457627, 0.09], [7, 2, 0.033898305085, 0.07], [8, 2, 0.033898305085, 0.08], [9, 1, 0.016949152542, 0.045], [10, 0, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155]])
        self.assertEqual(self.shares, [0.08, 0.14, 0.728813559322, 0.92])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, -0.038149079835, -0.687767366486], ['__file__', 3, -0.038149079835, -0.687767366486], ['append', 9, -0.038149079835, -0.687767366486], ['args', 4, -0.038149079835, -0.687767366486], ['argv', 4, -0.038149079835, -0.687767366486], ['check', 5, -0.038149079835, -0.687767366486], ['cols', 3, -0.038149079835, -0.687767366486], ['contract', 6, -0.038149079835, -0.687767366486], ['errors', 15, -0.038149079835, -0.687767366486], ['freeze', 3, -0.038149079835, -0.687767366486], ['get', 16, -0.038149079835, -0.687767366486], ['good', 4, -0.038149079835, -0.687767366486], ['i', 4, -0.038149079835, -0.687767366486], ['isinstance', 3, -0.038149079835, -0.687767366486], ['items', 3, -0.038149079835, -0.687767366486], ['json', 3, -0.038149079835, -0.687767366486], ['key', 8, -0.038149079835, -0.687767366486], ['limits', 7, -0.038149079835, -0.687767366486], ['missing', 3, -0.038149079835, -0.687767366486], ['parent', 6, -0.038149079835, -0.687767366486], ['path', 8, -0.038149079835, -0.687767366486], ['print', 4, -0.038149079835, -0.687767366486], ['resolve', 3, -0.038149079835, -0.687767366486], ['suction', 4, -0.038149079835, -0.687767366486], ['sys', 3, -0.038149079835, -0.687767366486], ['v', 7, -0.038149079835, -0.687767366486], ['walk', 4, -0.038149079835, -0.687767366486], ['want', 6, -0.038149079835, -0.687767366486], ['x', 4, -0.038149079835, -0.687767366486]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.038149079835, -0.038149079835, -0.038149079835, -0.038149079835], [-0.687767366486, -0.687767366486, -0.687767366486, -0.687767366486]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], []])
        self.assertEqual(self.band_counts, [29, 0, 0, 0])
        self.assertEqual(self.top_elig, [['Path', 4, -0.038149079835, -0.687767366486], ['__file__', 3, -0.038149079835, -0.687767366486], ['append', 9, -0.038149079835, -0.687767366486], ['args', 4, -0.038149079835, -0.687767366486], ['argv', 4, -0.038149079835, -0.687767366486], ['check', 5, -0.038149079835, -0.687767366486], ['cols', 3, -0.038149079835, -0.687767366486], ['contract', 6, -0.038149079835, -0.687767366486], ['errors', 15, -0.038149079835, -0.687767366486], ['freeze', 3, -0.038149079835, -0.687767366486]])
        self.assertEqual(self.bot_elig, [['Path', 4, -0.038149079835, -0.687767366486], ['__file__', 3, -0.038149079835, -0.687767366486], ['append', 9, -0.038149079835, -0.687767366486], ['args', 4, -0.038149079835, -0.687767366486], ['argv', 4, -0.038149079835, -0.687767366486], ['check', 5, -0.038149079835, -0.687767366486], ['cols', 3, -0.038149079835, -0.687767366486], ['contract', 6, -0.038149079835, -0.687767366486], ['errors', 15, -0.038149079835, -0.687767366486], ['freeze', 3, -0.038149079835, -0.687767366486]])
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-brunet" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
