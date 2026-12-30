"""Identifier-dominance parity for kinematics.py (Issue #5000, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n
(0.0 if n==0), median type-7 Q(0.5), population std.
Indices: Berger-Parker d=fmax/N; Simpson lambda=sum(p_i^2);
Gini-Simpson 1-lambda; inverse Simpson 1/lambda; Brillouin
HB=(ln(N!)-sum(ln(f_i!)))/N via math.lgamma; Margalef (n-1)/ln(N);
Menhinick n/sqrt(N); McIntosh U=sqrt(sum(f_i^2)), diversity
(N-U)/(N-sqrt(N)). Each 0.0 if denominator 0/undefined (N<=1 for
Margalef/McIntosh diversity). Ratios d/mu, lambda*n, HB/ln(n),
(1-lambda)/d, U/N, U/sqrt(N) (0.0 if denominator 0); floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-dominance anchors in Markdown.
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
        return ([0.0] * 9, 0.0, 0.0, 0.0, [0.0] * 6,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    d = max(fs) / total if total else 0.0
    lam = sum((f / total) ** 2 for f in fs) if total else 0.0
    gini = 1 - lam if total else 0.0
    inv = 1 / lam if lam else 0.0
    hb = ((math.lgamma(total + 1)
           - sum(math.lgamma(f + 1) for f in fs)) / total) if total else 0.0
    marg = (n - 1) / math.log(total) if total > 1 else 0.0
    men = n / math.sqrt(total) if total else 0.0
    u = math.sqrt(sum(f * f for f in fs))
    mcdiv = ((total - u) / (total - math.sqrt(total))
             if total > 1 and (total - math.sqrt(total)) != 0 else 0.0)
    indices = [d, lam, gini, inv, hb, marg, men, u, mcdiv]
    ratios = [d / mu if mu else 0.0, lam * n,
              hb / math.log(n) if n > 1 else 0.0,
              gini / d if d else 0.0, u / total if total else 0.0,
              u / math.sqrt(total) if total else 0.0]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in indices], r(mu), r(med), r(s),
            [r(x) for x in ratios], lists,
            [len(x) for x in lists], top)


class TestKinematicsIdentDominance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.indices, cls.mean, cls.median, cls.pop_std, cls.ratios,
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

    def test_dominance_profile(self):
        self.assertEqual(self.indices, [0.129353233831, 0.037895101606, 0.962104898394, 26.388634879164, 3.314661965358, 10.748014867744, 4.09100457198, 39.127995093028, 0.866447879031])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.ratios, [0.037325808767, 2.197915893171, 0.816330128695, 7.437810945274, 0.194666642254, 2.75987597962])
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_dominance_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-dominance" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
