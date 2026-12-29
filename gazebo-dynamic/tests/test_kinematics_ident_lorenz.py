"""Identifier-lorenz parity for kinematics.py (Issue #4583, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Frequencies sorted ascending; Lorenz L(k/n)=sum smallest k / N;
decile k_d=floor(d*n/10); edge cases per Issue.
Code-only divergence pinned: no identifier-lorenz anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import statistics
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


def _lorenz(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return [0.0] * 9, 0.0, 0.0, 0.0, 0.0, [(0.0, 0.0)]
    xs = sorted(freq.values())
    cum = [0]
    for x in xs:
        cum.append(cum[-1] + x)

    def share_k(k):
        return round(cum[k] / total, 12)

    deciles = [share_k(math.floor(d * n / 10)) for d in range(1, 10)]
    points = [(round(k / n, 12), share_k(k)) for k in
              [0, math.floor(n / 4), math.floor(n / 2), math.floor(3 * n / 4), n]]
    return (deciles, share_k(math.floor(n / 2)), share_k(math.floor(n / 4)),
            round(1 - deciles[8], 12),
            round(1 - share_k(math.floor(3 * n / 4)), 12), points)


class TestKinematicsIdentLorenz(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.deciles, cls.bottom_half, cls.bottom_quartile, cls.top_decile,
         cls.top_quartile, cls.points) = _lorenz(cls.freq)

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

    def test_mean_median_and_decile_shares(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.465517241379)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3.0)
        self.assertEqual(self.deciles, [0.024875621891, 0.054726368159, 0.109452736318, 0.169154228856, 0.233830845771, 0.308457711443, 0.398009950249, 0.502487562189, 0.646766169154])

    def test_half_quartile_top_shares_points_top10_and_fof(self):
        self.assertEqual(self.bottom_half, 0.233830845771)
        self.assertEqual(self.bottom_quartile, 0.07960199005)
        self.assertEqual(self.top_decile, 0.353233830846)
        self.assertEqual(self.top_quartile, 0.557213930348)
        self.assertEqual(self.points, [(0.0, 0.0), (0.241379310345, 0.07960199005), (0.5, 0.233830845771), (0.741379310345, 0.442786069652), (1.0, 1.0)])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_lorenz_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-lorenz" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
