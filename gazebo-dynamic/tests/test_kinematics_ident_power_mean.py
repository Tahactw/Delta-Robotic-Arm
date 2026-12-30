"""Identifier-power-mean parity for kinematics.py (Issue #4880, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n, median type-7 Q(0.5), population std. Power mean
M(p)=((1/n)*sum(f_i**p))**(1/p) for p in [-3,-2,-1,-0.5,0.5,1,2,3],
M(0)=exp(mean ln f_i); ratios M(p)/mu, successive increments in p order
[-3,-2,-1,-0.5,0,0.5,1,2,3], spread M(3)-M(-3); floats rounded 12dp,
all 0.0 if n==0 (ratios 0.0 if mu==0). Bands f<M(-1),
M(-1)<=f<M(0), M(0)<=f<mu, mu<=f<M(2), f>=M(2) use exact comparisons
before rounding; empty if n==0.
Code-only divergence pinned: no identifier-power-mean anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"
PS = [-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3]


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
        return (0.0, 0.0, 0.0, [0.0] * 9, [0.0] * 9, [0.0] * 8, 0.0,
                [[] for _ in range(5)], [0] * 5, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)

    def power_mean(p):
        if p == 0:
            return math.exp(sum(math.log(f) for f in fs) / n)
        return (sum(f ** p for f in fs) / n) ** (1 / p)

    ms = [power_mean(p) for p in PS]
    ratios = [r(m / mu) if mu else 0.0 for m in ms]
    increments = [r(ms[i + 1] - ms[i]) for i in range(8)]
    bands = [sorted(x for x, f in freq.items() if f < ms[2]),
             sorted(x for x, f in freq.items() if ms[2] <= f < ms[4]),
             sorted(x for x, f in freq.items() if ms[4] <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < ms[7]),
             sorted(x for x, f in freq.items() if f >= ms[7])]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), [r(m) for m in ms], ratios, increments,
            r(ms[-1] - ms[0]), bands, [len(b) for b in bands], top)


class TestKinematicsIdentPowerMean(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.power_means, cls.ratios,
         cls.increments, cls.spread, cls.bands, cls.band_counts,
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

    def test_power_means_ratios_increments(self):
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.power_means, [1.581271382727, 1.785226203609, 2.097591293817, 2.312878387194, 2.58760008928, 2.953905393404, 3.465517241379, 5.137757460618, 7.47007230749])
        self.assertEqual(self.ratios, [0.456287264667, 0.515139899549, 0.605275099708, 0.667397743569, 0.746670672528, 0.852370710535, 1.0, 1.482536978686, 2.155543252908])
        self.assertEqual(self.increments, [0.203954820882, 0.312365090208, 0.215287093377, 0.274721702085, 0.366305304124, 0.511611847975, 1.672240219239, 2.332314846872])
        self.assertEqual(self.spread, 5.888800924763)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['L2e', 'Rb', 'ZB', '__name__', 'abs', 'all', 'append', 'arctan2', 'asarray', 'cands', 'deg2rad', 'enumerate', 'float', 'h', 'ik', 'isfinite', 'key', 'linalg', 'negb', 'norm', 'print', 'q', 'rad2deg', 'round', 'shape', 'sqrt', 't', 'v'], [], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'r2'], ['array', 'np', 'p', 'phi', 'qs', 'u']])
        self.assertEqual(self.band_counts, [28, 0, 15, 9, 6])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_power_mean_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-power-mean" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
