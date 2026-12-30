"""Identifier-herfindahl parity for kinematics.py (Issue #4550, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
HHI=sum(p_i^2), p_i=f_i/N; effective=1/HHI; Simpson=1-HHI;
normalized=(HHI-1/n)/(1-1/n); edge cases per Issue.
Code-only divergence pinned: no identifier-herfindahl anchors in repo Markdown.
"""
import ast
import collections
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


def _herfindahl(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0:
        return 0.0, 0.0, 0.0, 0.0
    hhi = sum((f / total) ** 2 for f in freq.values())
    effective = 1 / hhi if hhi else 0.0
    simpson = 1 - hhi
    normalized = 1.0 if n <= 1 else (hhi - 1 / n) / (1 - 1 / n)
    return hhi, effective, simpson, normalized


class TestKinematicsIdentHerfindahl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.hhi, cls.effective, cls.simpson, cls.normalized = _herfindahl(cls.freq)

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

    def test_mean_median_and_herfindahl(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.465517241379)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3.0)
        self.assertEqual(round(self.hhi, 12), 0.037895101606)
        self.assertEqual(round(self.effective, 12), 26.388634879164)
        self.assertEqual(round(self.simpson, 12), 0.962104898394)
        self.assertEqual(round(self.normalized, 12), 0.021016068301)

    def test_top_shares_top10_and_frequency_of_frequencies(self):
        total = len(self.ids)
        for k, expected in [(1, 0.129353233831), (5, 0.323383084577), (10, 0.452736318408)]:
            self.assertEqual(round(sum(f for _, f in self.ranked[:k]) / total, 12), expected)
        top10 = [(ident, f, round(f / total, 12)) for ident, f in self.ranked[:10]]
        self.assertEqual(top10, [('np', 26, 0.129353233831), ('p', 15, 0.074626865672), ('array', 9, 0.044776119403), ('phi', 8, 0.039800995025), ('u', 7, 0.034825870647), ('qs', 6, 0.029850746269), ('ValueError', 5, 0.024875621891), ('du', 5, 0.024875621891), ('dz', 5, 0.024875621891), ('h2', 5, 0.024875621891)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_herfindahl_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-herfindahl" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
