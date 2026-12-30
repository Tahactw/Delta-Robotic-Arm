"""Identifier-midrange parity for kinematics.py (Issue #4940, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
fmin=min f_i, fmax=max f_i (both 0 if n==0); midrange M=(fmin+fmax)/2,
range R=fmax-fmin, half-range H=R/2. Pin M-mu, M-median, ratios
R/mu, M/mu, H/mu, R/(fmax+fmin), M/(mu+median) (0.0 if denominator 0),
mu-H, mu+H, M-H, M+H; floats rounded 12dp. Lists f_i<M, f_i==M, f_i>M,
|f_i-M|<=H/2, |f_i-M|>H/2 use exact comparisons before rounding.
Code-only divergence pinned: no identifier-midrange anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, 0, 0, 0.0, 0.0, 0.0, [0.0] * 2,
                [0.0] * 5, [0.0] * 4, [[] for _ in range(5)], [0] * 5,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fmin, fmax = min(fs), max(fs)
    mid = (fmin + fmax) / 2
    rng = fmax - fmin
    half = rng / 2
    ratios = [rng / mu if mu else 0.0, mid / mu if mu else 0.0,
              half / mu if mu else 0.0,
              rng / (fmax + fmin) if (fmax + fmin) else 0.0,
              mid / (mu + med) if (mu + med) else 0.0]
    lists = [sorted(x for x, f in freq.items() if f < mid),
             sorted(x for x, f in freq.items() if f == mid),
             sorted(x for x, f in freq.items() if f > mid),
             sorted(x for x, f in freq.items() if abs(f - mid) <= half / 2),
             sorted(x for x, f in freq.items() if abs(f - mid) > half / 2)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), fmin, fmax, r(mid), r(float(rng)), r(half),
            [r(mid - mu), r(mid - med)], [r(x) for x in ratios],
            [r(mu - half), r(mu + half), r(mid - half), r(mid + half)],
            lists, [len(x) for x in lists], top)


class TestKinematicsIdentMidrange(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.fmin, cls.fmax,
         cls.midrange, cls.range_, cls.half_range, cls.diffs, cls.ratios,
         cls.bounds, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.freq)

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

    def test_midrange_profile(self):
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.fmin, 1)
        self.assertEqual(self.fmax, 26)
        self.assertEqual(self.midrange, 13.5)
        self.assertEqual(self.range_, 25.0)
        self.assertEqual(self.half_range, 12.5)
        self.assertEqual(self.diffs, [10.034482758621, 10.5])
        self.assertEqual(self.ratios, [7.213930348259, 3.89552238806, 3.606965174129, 0.925925925926, 2.088])
        self.assertEqual(self.bounds, [-9.034482758621, 15.965517241379, 1.0, 26.0])
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ValueError', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'array', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'd', 'deg2rad', 'dt', 'du', 'dz', 'e', 'elbows', 'enumerate', 'float', 'h', 'h2', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'phi', 'print', 'q', 'qs', 'r2', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'u', 'v'], [], ['np', 'p'], ['array', 'p', 'phi'], ['A', 'L1', 'L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ValueError', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'd', 'deg2rad', 'dt', 'du', 'dz', 'e', 'elbows', 'enumerate', 'float', 'h', 'h2', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'np', 'perp', 'print', 'q', 'qs', 'r2', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'u', 'v']])
        self.assertEqual(self.counts, [56, 0, 2, 3, 55])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_midrange_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-midrange" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
