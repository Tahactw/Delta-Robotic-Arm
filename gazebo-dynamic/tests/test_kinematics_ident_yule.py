"""Identifier-yule parity for kinematics.py (Issue #5360, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, V_k distinct count with f_i==k,
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Indices [TTR,C,R,R_c,U,a2,S,K,1/K,repeat,hapax_type,hapax_token,dis]
per Issue formulas (12dp, 0.0 on invalid/zero denominator/log argument);
pairs [C-TTR,R-TTR,U-R,S-C,C/S,TTR/C,a2*U,K/10^4] from raw values.
Spectrum rows [k,V_k,V_k/n,k*V_k/N,k^2*V_k/sum_j(j^2*V_j)] by k asc.
Per identifier [id,f_i,c_i=f_i^2/sum_j(f_j^2)]; singleton/exactly-two/
eligible (f_i>=3) lists+counts; eligible c_i aggregate, bands
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,1.0], top/bottom-10 eligible.
Zero identifier-yule anchors in repo Markdown (code search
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
    def safe(fn):
        try:
            v = fn()
        except (ValueError, ZeroDivisionError, OverflowError):
            return 0.0
        return v if math.isfinite(v) else 0.0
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
    spectrum = collections.Counter(freq.values())
    V = {k: spectrum[k] for k in sorted(spectrum)}
    V1 = V.get(1, 0); V2 = V.get(2, 0)
    sumsq = sum(k * k * vk for k, vk in V.items())
    # Raw (unrounded) indices; pairwise values from raw, then rounded.
    TTR = safe(lambda: n / total)
    C = safe(lambda: math.log(n) / math.log(total)) if n > 0 and total > 1 else 0.0
    R = safe(lambda: n / math.sqrt(total))
    Rc = safe(lambda: n / math.sqrt(2 * total))
    U = safe(lambda: math.log(total) ** 2 / (math.log(total) - math.log(n))) if n > 0 and total > 1 else 0.0
    a2 = safe(lambda: (math.log(total) - math.log(n)) / math.log(total) ** 2) if n > 0 and total > 1 else 0.0
    S = safe(lambda: math.log(math.log(n)) / math.log(math.log(total))) if n > 1 and total > 1 else 0.0
    K = safe(lambda: 10 ** 4 * (sumsq - total) / (total * total))
    indices = [r(TTR), r(C), r(R), r(Rc), r(U), r(a2), r(S), r(K),
               r(1 / K) if K else 0.0,
               r((total - n) / total) if total else 0.0,
               r(V1 / n) if n else 0.0,
               r(V1 / total) if total else 0.0,
               r(V2 / n) if n else 0.0]
    pairs = [r(C - TTR), r(R - TTR), r(U - R), r(S - C),
             r(C / S) if S else 0.0, r(TTR / C) if C else 0.0,
             r(a2 * U), r(K / 10 ** 4)]
    spectrum_rows = [[k, vk, r(vk / n) if n else 0.0,
                      r(k * vk / total) if total else 0.0,
                      r(k * k * vk / sumsq) if sumsq else 0.0]
                     for k, vk in V.items()]
    per_id = [[x, freq[x], r(freq[x] * freq[x] / sumsq) if sumsq else 0.0]
              for x in sorted(freq)]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    cs = [p[2] for p in elig]
    bands = [sorted(p[0] for p in elig if p[2] < 0.001),
             sorted(p[0] for p in elig if 0.001 <= p[2] < 0.01),
             sorted(p[0] for p in elig if 0.01 <= p[2] < 0.05),
             sorted(p[0] for p in elig if 0.05 <= p[2] <= 1.0)]
    agg = [len(elig), agg4(cs)]
    top_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (p[2], p[0]))[:10]]
    if n == 0 or total == 0:
        return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
                eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
            eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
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


class TestKinematicsIdentYule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.indices, cls.pairs, cls.spectrum_rows, cls.per_id, cls.singletons,
         cls.exactly_two, cls.eligible_ids, cls.elig_counts, cls.agg, cls.bands,
         cls.band_counts, cls.top_elig, cls.bot_elig, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts, cls.top_shares) = _profile(cls.seq, cls.freq)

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

    def test_indices_pairs_spectrum(self):
        self.assertEqual(self.indices, [0.28855721393, 0.765643892052, 4.09100457198, 2.892777074712, 22.629258330415, 0.044190577764, 0.839936895457, 329.199772282864, 0.003037669173, 0.71144278607, 0.206896551724, 0.059701492537, 0.275862068966])
        self.assertEqual(self.pairs, [0.477086678122, 3.80244735805, 18.538253758435, 0.074293003404, 0.911549303518, 0.376881755246, 1.0, 0.032919977228])
        self.assertEqual(self.spectrum_rows, [[1, 12, 0.206896551724, 0.059701492537, 0.00783801437], [2, 16, 0.275862068966, 0.1592039801, 0.041802743305], [3, 15, 0.258620689655, 0.223880597015, 0.088177661659], [4, 4, 0.068965517241, 0.07960199005, 0.041802743305], [5, 5, 0.086206896552, 0.124378109453, 0.081645983018], [6, 1, 0.01724137931, 0.029850746269, 0.023514043109], [7, 1, 0.01724137931, 0.034825870647, 0.032005225343], [8, 1, 0.01724137931, 0.039800995025, 0.041802743305], [9, 1, 0.01724137931, 0.044776119403, 0.052906596995], [15, 1, 0.01724137931, 0.074626865672, 0.146962769432], [26, 1, 0.01724137931, 0.129353233831, 0.441541476159]])

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['A', 4, 0.010450685826], ['L1', 4, 0.010450685826], ['L2', 3, 0.005878510777], ['L2e', 2, 0.002612671457], ['PHIS', 3, 0.005878510777], ['Rb', 2, 0.002612671457], ['Rp', 3, 0.005878510777], ['S', 3, 0.005878510777], ['ValueError', 5, 0.016329196604], ['ZB', 2, 0.002612671457], ['__name__', 1, 0.000653167864], ['a', 3, 0.005878510777], ['abs', 1, 0.000653167864], ['all', 2, 0.002612671457], ['append', 2, 0.002612671457], ['arctan2', 1, 0.000653167864], ['array', 9, 0.052906596995], ['asarray', 1, 0.000653167864], ['b', 3, 0.005878510777], ['base', 3, 0.005878510777], ['c', 3, 0.005878510777], ['cands', 2, 0.002612671457], ['cos', 3, 0.005878510777], ['d', 4, 0.010450685826], ['deg2rad', 1, 0.000653167864], ['dt', 3, 0.005878510777], ['du', 5, 0.016329196604], ['dz', 5, 0.016329196604], ['e', 4, 0.010450685826], ['elbows', 3, 0.005878510777], ['enumerate', 1, 0.000653167864], ['float', 1, 0.000653167864], ['h', 2, 0.002612671457], ['h2', 5, 0.016329196604], ['i', 3, 0.005878510777], ['ik', 2, 0.002612671457], ['isfinite', 2, 0.002612671457], ['key', 1, 0.000653167864], ['linalg', 1, 0.000653167864], ['max', 3, 0.005878510777], ['negb', 2, 0.002612671457], ['norm', 1, 0.000653167864], ['np', 26, 0.441541476159], ['p', 15, 0.146962769432], ['perp', 3, 0.005878510777], ['phi', 8, 0.041802743305], ['print', 2, 0.002612671457], ['q', 2, 0.002612671457], ['qs', 6, 0.023514043109], ['r2', 5, 0.016329196604], ['rad2deg', 1, 0.000653167864], ['round', 2, 0.002612671457], ['shape', 1, 0.000653167864], ['sin', 3, 0.005878510777], ['sqrt', 2, 0.002612671457], ['t', 2, 0.002612671457], ['u', 7, 0.032005225343], ['v', 2, 0.002612671457]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.031678641411, 0.008164598302, 0.005878510777, 0.441541476159]])
        self.assertEqual(self.bands, [[], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'phi', 'qs', 'r2', 'u'], ['array', 'np', 'p']])
        self.assertEqual(self.band_counts, [0, 15, 12, 3])
        self.assertEqual(self.top_elig, [['np', 26, 0.441541476159], ['p', 15, 0.146962769432], ['array', 9, 0.052906596995], ['phi', 8, 0.041802743305], ['u', 7, 0.032005225343], ['qs', 6, 0.023514043109], ['ValueError', 5, 0.016329196604], ['du', 5, 0.016329196604], ['dz', 5, 0.016329196604], ['h2', 5, 0.016329196604]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.005878510777], ['PHIS', 3, 0.005878510777], ['Rp', 3, 0.005878510777], ['S', 3, 0.005878510777], ['a', 3, 0.005878510777], ['b', 3, 0.005878510777], ['base', 3, 0.005878510777], ['c', 3, 0.005878510777], ['cos', 3, 0.005878510777], ['dt', 3, 0.005878510777]])

    def test_no_md_anchors(self):
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-yule" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
