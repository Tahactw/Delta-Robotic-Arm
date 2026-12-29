"""Identifier-zipf parity for kinematics.py (Issue #4520, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Rank by frequency descending, identifier ascending; x=ln(rank),
y=ln(frequency); OLS slope b, intercept a, exponent s=-b, Pearson r, R^2
per Issue formulas incl. edge cases.
Code-only divergence pinned: no identifier-zipf anchors in repo Markdown.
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


def _zipf(freq):
    ranked = sorted(freq.items(), key=lambda kv: (-kv[1], kv[0]))
    n = len(ranked)
    total = sum(freq.values())
    xs = [math.log(r) for r in range(1, n + 1)]
    ys = [math.log(f) for _, f in ranked]
    mx = sum(xs) / n if n else 0.0
    my = sum(ys) / n if n else 0.0
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if n <= 1 or sxx == 0:
        b = 0.0
        a = math.log(max(freq.values())) if total > 0 else 0.0
    else:
        b = sxy / sxx
        a = my - b * mx
    r = sxy / math.sqrt(sxx * syy) if sxx and syy else 0.0
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    r2 = (1 - ss_res / syy) if syy else (1.0 if ss_res == 0 else 0.0)
    return ranked, a, b, -b, r, r2


class TestKinematicsIdentZipf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked, cls.a, cls.b, cls.s, cls.r, cls.r2 = _zipf(cls.freq)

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

    def test_mean_median_and_zipf_fit(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.465517241379)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3.0)
        self.assertEqual(round(self.b, 12), -0.744586632106)
        self.assertEqual(round(self.a, 12), 3.267374671914)
        self.assertEqual(round(self.s, 12), 0.744586632106)
        self.assertEqual(round(self.r, 12), -0.953028682143)
        self.assertEqual(round(self.r2, 12), 0.908263668987)

    def test_top10_predicted_and_frequency_of_frequencies(self):
        top10 = [
            (i + 1, ident, f, round(math.exp(self.a + self.b * math.log(i + 1)), 12))
            for i, (ident, f) in enumerate(self.ranked[:10])
        ]
        self.assertEqual(top10, [(1, 'np', 26, 26.242354039265), (2, 'p', 15, 15.662456567399), (3, 'array', 9, 11.580963215352), (4, 'phi', 8, 9.347962662139), (5, 'u', 7, 7.916971268638), (6, 'qs', 6, 6.911968838531), (7, 'ValueError', 5, 6.162459625151), (8, 'du', 5, 5.579227342576), (9, 'dz', 5, 5.110772790988), (10, 'h2', 5, 4.725156076122)])
        n = len(self.distinct)
        self.assertEqual(round(math.exp(self.a + self.b * math.log(n)), 12), 1.276373796301)
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_zipf_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-zipf" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
