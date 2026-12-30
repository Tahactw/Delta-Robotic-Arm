"""Identifier-lmoment parity for kinematics.py (Issue #4910, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Frequencies sorted ascending x_(1)<=...<=x_(n); unbiased PWM
b_r=(1/n)*sum_i [C(i-1,r)/C(n-1,r)]*x_(i), r in [0,1,2,3], i 1-indexed,
b_r=0.0 if n<=r. L1=b0, L2=2*b1-b0, L3=6*b2-6*b1+b0,
L4=20*b3-30*b2+12*b1-b0; tau=L2/L1, tau3=L3/L2, tau4=L4/L2
(0.0 if denominator 0); L2/mu,L3/mu,L4/mu (0.0 if mu==0), mu-L2, mu+L2;
floats rounded 12dp. Bands f<mu-L2, mu-L2<=f<mu, mu<=f<mu+L2,
f>=mu+L2 use exact comparisons before rounding; empty if n==0.
Code-only divergence pinned: no identifier-lmoment anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, [0.0] * 4, [0.0] * 4, [0.0] * 3,
                [0.0] * 3, 0.0, 0.0, [[] for _ in range(4)], [0] * 4,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    b = []
    for rr in range(4):
        if n <= rr:
            b.append(0.0)
        else:
            b.append(sum((math.comb(i, rr) / math.comb(n - 1, rr)) * fs[i]
                         for i in range(n)) / n)
    L = [b[0], 2 * b[1] - b[0], 6 * b[2] - 6 * b[1] + b[0],
         20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]]
    ratios = [L[1] / L[0] if L[0] else 0.0,
              L[2] / L[1] if L[1] else 0.0,
              L[3] / L[1] if L[1] else 0.0]
    over = [L[i] / mu if mu else 0.0 for i in (1, 2, 3)]
    lo, hi = mu - L[1], mu + L[1]
    bands = [sorted(x for x, f in freq.items() if f < lo),
             sorted(x for x, f in freq.items() if lo <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < hi),
             sorted(x for x, f in freq.items() if f >= hi)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), [r(x) for x in b], [r(x) for x in L],
            [r(x) for x in ratios], [r(x) for x in over], r(lo), r(hi),
            bands, [len(x) for x in bands], top)


class TestKinematicsIdentLmoment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.b, cls.L, cls.ratios,
         cls.over_mu, cls.mu_minus_L2, cls.mu_plus_L2, cls.bands,
         cls.band_counts, cls.top_shares) = _profile(cls.freq)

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

    def test_lmoments_ratios(self):
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.b, [3.465517241379, 2.46037507562, 2.003489326765, 1.731544181771])
        self.assertEqual(self.L, [3.465517241379, 1.455232909861, 0.72420274825, 0.585187498527])
        self.assertEqual(self.ratios, [0.419917954089, 0.497654185349, 0.402126350058])
        self.assertEqual(self.over_mu, [0.419917954089, 0.208973927356, 0.168860074202])
        self.assertEqual(self.mu_minus_L2, 2.010284331518)
        self.assertEqual(self.mu_plus_L2, 4.92075015124)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['L2e', 'Rb', 'ZB', '__name__', 'abs', 'all', 'append', 'arctan2', 'asarray', 'cands', 'deg2rad', 'enumerate', 'float', 'h', 'ik', 'isfinite', 'key', 'linalg', 'negb', 'norm', 'print', 'q', 'rad2deg', 'round', 'shape', 'sqrt', 't', 'v'], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'd', 'e'], ['ValueError', 'array', 'du', 'dz', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u']])
        self.assertEqual(self.band_counts, [28, 15, 4, 11])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_lmoment_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-lmoment" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
