"""Identifier-brunet parity for kinematics.py (Issue #5420, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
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


class TestKinematicsIdentBrunet(unittest.TestCase):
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
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.ttr, 0.28855721393)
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

    def test_brunet(self):
        self.assertEqual(self.brunet_rows, [[0.165, 15.086791436124, 2.713819621684, 1.178596886578, 0.066283146038], [0.17, 14.285979436181, 2.659278597293, 1.154910020648, 0.069998700787], [0.2, 10.53070884452, 2.354295640549, 1.022457605459, 0.094960369218]])
        self.assertEqual(self.brunet_pairs, [0.800811999943, 3.755270591661, 4.556082591604, 0.946919661259, 0.737135937481, 0.698008512221])

    def test_honore_spectrum(self):
        self.assertEqual(self.honore_row, [12, 16, 0.206896551724, 0.275862068966, 0.793103448276, 668.677575363971, 290.402981153018, 2.302585092994])
        self.assertEqual(self.sensitivity, [654.450392909418, -14.227182454553, 683.537077038725, 14.859501674755])
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801], [3, 15, 0.258620689655, 0.223880597015], [4, 4, 0.068965517241, 0.07960199005], [5, 5, 0.086206896552, 0.124378109453], [6, 1, 0.01724137931, 0.029850746269], [7, 1, 0.01724137931, 0.034825870647], [8, 1, 0.01724137931, 0.039800995025], [9, 1, 0.01724137931, 0.044776119403], [10, 0, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502]])
        self.assertEqual(self.shares, [0.059701492537, 0.1592039801, 0.793103448276, 0.940298507463])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, -0.038455963572, -0.628863929653], ['L1', 4, -0.038455963572, -0.628863929653], ['L2', 3, -0.038455963572, -0.628863929653], ['PHIS', 3, -0.038455963572, -0.628863929653], ['Rp', 3, -0.038455963572, -0.628863929653], ['S', 3, -0.038455963572, -0.628863929653], ['ValueError', 5, -0.038455963572, -0.628863929653], ['a', 3, -0.038455963572, -0.628863929653], ['array', 9, -0.038455963572, -0.628863929653], ['b', 3, -0.038455963572, -0.628863929653], ['base', 3, -0.038455963572, -0.628863929653], ['c', 3, -0.038455963572, -0.628863929653], ['cos', 3, -0.038455963572, -0.628863929653], ['d', 4, -0.038455963572, -0.628863929653], ['dt', 3, -0.038455963572, -0.628863929653], ['du', 5, -0.038455963572, -0.628863929653], ['dz', 5, -0.038455963572, -0.628863929653], ['e', 4, -0.038455963572, -0.628863929653], ['elbows', 3, -0.038455963572, -0.628863929653], ['h2', 5, -0.038455963572, -0.628863929653], ['i', 3, -0.038455963572, -0.628863929653], ['max', 3, -0.038455963572, -0.628863929653], ['np', 26, -0.038455963572, -0.628863929653], ['p', 15, -0.038455963572, -0.628863929653], ['perp', 3, -0.038455963572, -0.628863929653], ['phi', 8, -0.038455963572, -0.628863929653], ['qs', 6, -0.038455963572, -0.628863929653], ['r2', 5, -0.038455963572, -0.628863929653], ['sin', 3, -0.038455963572, -0.628863929653], ['u', 7, -0.038455963572, -0.628863929653]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.038455963572, -0.038455963572, -0.038455963572, -0.038455963572], [-0.628863929653, -0.628863929653, -0.628863929653, -0.628863929653]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], []])
        self.assertEqual(self.band_counts, [30, 0, 0, 0])
        self.assertEqual(self.top_elig, [['A', 4, -0.038455963572, -0.628863929653], ['L1', 4, -0.038455963572, -0.628863929653], ['L2', 3, -0.038455963572, -0.628863929653], ['PHIS', 3, -0.038455963572, -0.628863929653], ['Rp', 3, -0.038455963572, -0.628863929653], ['S', 3, -0.038455963572, -0.628863929653], ['ValueError', 5, -0.038455963572, -0.628863929653], ['a', 3, -0.038455963572, -0.628863929653], ['array', 9, -0.038455963572, -0.628863929653], ['b', 3, -0.038455963572, -0.628863929653]])
        self.assertEqual(self.bot_elig, [['A', 4, -0.038455963572, -0.628863929653], ['L1', 4, -0.038455963572, -0.628863929653], ['L2', 3, -0.038455963572, -0.628863929653], ['PHIS', 3, -0.038455963572, -0.628863929653], ['Rp', 3, -0.038455963572, -0.628863929653], ['S', 3, -0.038455963572, -0.628863929653], ['ValueError', 5, -0.038455963572, -0.628863929653], ['a', 3, -0.038455963572, -0.628863929653], ['array', 9, -0.038455963572, -0.628863929653], ['b', 3, -0.038455963572, -0.628863929653]])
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
