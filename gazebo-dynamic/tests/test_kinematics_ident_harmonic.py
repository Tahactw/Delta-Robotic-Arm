"""Identifier-harmonic parity for kinematics.py (Issue #4850, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
H=n/sum(1/f_i), G=exp(mean ln f_i), mu=N/n, median type-7 Q(0.5),
Q=sqrt(mean f_i^2), C=sum(f_i^2)/sum(f_i), population std; ratios
H/mu,G/mu,median/mu,Q/mu,C/mu,H/G,G/median (0.0 if denominator 0),
floats rounded 12dp. Bands f<H, H<=f<G, G<=f<mu, mu<=f<Q, f>=Q use
exact comparisons before rounding; empty if n==0.
Code-only divergence pinned: no identifier-harmonic anchors in repo Markdown.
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
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, [0.0] * 7,
                [[] for _ in range(5)], [0] * 5, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    var = sum((f - mu) ** 2 for f in fs) / n
    s = math.sqrt(var)
    harm = n / sum(1 / f for f in fs)
    geo = math.exp(sum(math.log(f) for f in fs) / n)
    quad = math.sqrt(sum(f * f for f in fs) / n)
    contra = sum(f * f for f in fs) / total if total else 0.0
    ratio = lambda a, b: r(a / b) if b else 0.0
    ratios = [ratio(harm, mu), ratio(geo, mu), ratio(med, mu),
              ratio(quad, mu), ratio(contra, mu), ratio(harm, geo),
              ratio(geo, med)]
    bands = [sorted(x for x, f in freq.items() if f < harm),
             sorted(x for x, f in freq.items() if harm <= f < geo),
             sorted(x for x, f in freq.items() if geo <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < quad),
             sorted(x for x, f in freq.items() if f >= quad)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(harm), r(geo), r(mu), r(med), r(quad), r(contra), r(s),
            ratios, bands, [len(b) for b in bands], top)


class TestKinematicsIdentHarmonic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.harmonic, cls.geometric, cls.mean, cls.median, cls.quadratic,
         cls.contraharmonic, cls.pop_std, cls.ratios, cls.bands,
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

    def test_means_median_std_ratios_top_shares(self):
        self.assertEqual(self.harmonic, 2.097591293817)
        self.assertEqual(self.geometric, 2.58760008928)
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.quadratic, 5.137757460618)
        self.assertEqual(self.contraharmonic, 7.616915422886)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.ratios, [0.605275099708, 0.746670672528, 0.865671641791, 1.482536978686, 2.197915893171, 0.810631945217, 0.862533363093])
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['L2e', 'Rb', 'ZB', '__name__', 'abs', 'all', 'append', 'arctan2', 'asarray', 'cands', 'deg2rad', 'enumerate', 'float', 'h', 'ik', 'isfinite', 'key', 'linalg', 'negb', 'norm', 'print', 'q', 'rad2deg', 'round', 'shape', 'sqrt', 't', 'v'], [], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'r2'], ['array', 'np', 'p', 'phi', 'qs', 'u']])
        self.assertEqual(self.band_counts, [28, 0, 15, 9, 6])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_harmonic_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-harmonic" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
