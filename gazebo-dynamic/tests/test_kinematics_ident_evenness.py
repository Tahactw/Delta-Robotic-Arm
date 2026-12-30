"""Identifier-evenness parity for kinematics.py (Issue #5060, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Indices: H=-sum(p_i ln p_i), Hmax=ln(n), Pielou J=H/Hmax,
Heip=(exp(H)-1)/(n-1), Buzas-Gibson=exp(H)/n,
Alatalo=((1/sum(p_i^2))-1)/(exp(H)-1),
Brillouin HB=(lgamma(N+1)-sum(lgamma(f_i+1)))/N,
HBmax=(lgamma(N+1)-r*lgamma(q+1)-(n-r)*lgamma(q))/N, q=N//n, r=N-q*n,
E_HB=HB/HBmax, lambda=sum(p_i^2), D2=1/lambda, E_D=D2/n, exp(H).
Each 0.0 if denominator 0/undefined (n<=1 J/Heip, exp(H)==1 Alatalo,
N==0 HB). Diffs J-BuzasGibson, J-Heip, E_HB-J, E_D-J; floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-evenness anchors in Markdown.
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
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
    return out


def _q50(fs):
    if not fs:
        return 0.0
    h = (len(fs) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    r = lambda x: round(x, 12)
    if n == 0:
        return ([0.0] * 13, 0.0, 0.0, 0.0, [0.0] * 4,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs] if total else []
    h = -sum(p * math.log(p) for p in ps) if total else 0.0
    hmax = math.log(n) if n > 0 else 0.0
    j = h / hmax if n > 1 and hmax else 0.0
    exp_h = math.exp(h) if total else 0.0
    heip = (exp_h - 1) / (n - 1) if n > 1 else 0.0
    bg = exp_h / n if n else 0.0
    lam = sum(p * p for p in ps)
    d2 = 1 / lam if lam else 0.0
    alatalo = (d2 - 1) / (exp_h - 1) if exp_h != 1 else 0.0
    hb = (math.lgamma(total + 1)
          - sum(math.lgamma(f + 1) for f in fs)) / total if total else 0.0
    q = total // n
    rem = total - q * n
    hbmax = (math.lgamma(total + 1) - rem * math.lgamma(q + 1)
             - (n - rem) * math.lgamma(q)) / total if total and q > 0 else 0.0
    e_hb = hb / hbmax if hbmax else 0.0
    e_d = d2 / n if n else 0.0
    indices = [h, hmax, j, heip, bg, alatalo, hb, hbmax, e_hb, lam, d2, e_d, exp_h]
    diffs = [j - bg, j - heip, e_hb - j, e_d - j]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in indices], r(mu), r(med), r(s),
            [r(x) for x in diffs], lists, [len(x) for x in lists], top)


class TestKinematicsIdentEvenness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.indices, cls.mean, cls.median, cls.pop_std, cls.diffs,
         cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_evenness_profile(self):
        self.assertEqual(self.indices, [3.710525481442, 4.060443010546, 0.913822819777, 0.699566317292, 0.704746208373, 0.63670110466, 3.314661965358, 3.973483700666, 0.834195435306, 0.037895101606, 26.388634879164, 0.454976463434, 40.875280085633])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.diffs, [0.209076611404, 0.214256502485, -0.079627384471, -0.458846356343])
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_evenness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-evenness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
